#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# BUILD: CELL_SUBSET_CONSENSUS_HMR_LITE_CORE_v20260726_5_1
"""
main_cogaps.py

CoGAPS HMR-lite with cell-subset consensus and a true serial
Broad -> Fine workflow:
  1. Broad anchors, default [3, 6, 9, 12]
  2. Select one adjacent broad bracket from SSR gain deceleration
  3. Fine sweep only over every integer K inside that bracket
  4. Select K* from the continuous fine grid
  5. Phase 2 fixed shared gene profile at K* only
  6. Write posterior summaries and run patternMarkers
  7. Write transparent K-selection and pattern cell-support audits

Each Phase-1 subset retains the standard genes x cells orientation. The shared
gene-loading matrix A is aligned across cell subsets, converted into a consensus
A, and fixed natively in Phase 2. Cell activities P are then refitted within
each subset and stitched back to the original cell order.

Cell-subset checkpoints live under a dedicated intermediate directory and are
never mixed with legacy gene-subset checkpoints.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import logging
import os
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import h5py
import numpy as np
import pandas as pd
import psutil
import scipy.sparse as sp
from scipy.cluster.hierarchy import cophenet, fcluster, linkage
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import squareform
from sklearn.metrics import silhouette_score


# ── Standalone H5AD I/O and preprocessing ─────────────────────────────
def _read_h5ad_index(grp: h5py.Group) -> np.ndarray:
    """Read the row index (barcodes / gene names) from an obs/var group."""
    for key in ("_index", "index", "name"):
        if key in grp and isinstance(grp[key], h5py.Dataset):
            return grp[key][:].astype(str)
    for key in grp.keys():
        item = grp[key]
        if isinstance(item, h5py.Dataset) and item.dtype.kind in ("S", "U", "O"):
            return item[:].astype(str)
    raise KeyError(f"no index dataset in {grp.name}")


def load_h5ad_to_csr(path: str | Path, return_barcodes: bool = False):
    """Load an .h5ad and return D (float32 CSR, genes x cells)."""
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"Input file not found: {path}")

    with h5py.File(path, "r") as f:
        if "X" not in f:
            raise ValueError(f"No /X group found in {path}")

        xg = f["X"]
        if isinstance(xg, h5py.Group):
            encoding_type = xg.attrs.get("encoding-type")
            if isinstance(encoding_type, (bytes, np.bytes_)):
                encoding_type = encoding_type.decode("utf-8")
            if encoding_type != "csr_matrix":
                raise ValueError(
                    f"{path}: sparse /X must use CSR encoding "
                    f"(encoding-type='csr_matrix'); found {encoding_type!r}."
                )
            data = np.asarray(xg["data"], dtype=np.float32)
            indices = np.asarray(xg["indices"], dtype=np.int32)
            indptr = np.asarray(xg["indptr"], dtype=np.int32)
            if "shape" in xg:
                shape = tuple(int(s) for s in xg["shape"][:])
            else:
                shape = (indptr.shape[0] - 1, int(indices.max()) + 1)
            D = sp.csr_matrix((data, indices, indptr), shape=shape)
            max_col = (int(indices.max()) + 1) if indices.size else 0
        else:
            D = sp.csr_matrix(np.asarray(xg, dtype=np.float32))
            max_col = D.shape[1]

        barcodes = None
        if return_barcodes:
            if "obs" not in f:
                raise ValueError(f"{path}: missing /obs group required for barcodes")
            obs_idx = _read_h5ad_index(f["obs"])
            n_cells = D.shape[1]
            if obs_idx.shape[0] == n_cells:
                barcodes = obs_idx
            elif obs_idx.shape[0] > n_cells and max_col <= n_cells:
                barcodes = obs_idx[:n_cells]
            else:
                raise ValueError(
                    f"{path}: obs has {obs_idx.shape[0]} barcodes but X has {n_cells} "
                    f"cells, and the surplus is not safely trailing all-zero "
                    f"(max nonzero col={max_col})."
                )

    if np.any(np.isnan(D.data)):
        raise ValueError("D contains NaN values.")
    if D.min() < 0:
        raise ValueError(f"D contains negative values: min={D.min()}")
    if D.max() > 50.0:
        raise ValueError(
            f"D max value {D.max()} is unexpectedly large for the expected "
            "log1p(CPT10k) input."
        )

    if return_barcodes:
        return D, barcodes
    return D


def estimate_phi_empirical(D: sp.csr_matrix) -> np.ndarray:
    """Initial phi_i estimate: Var(D[i,:]) computed sparsely."""
    N = D.shape[0]
    M = D.shape[1]
    sum_x = np.zeros(N, dtype=np.float64)
    sum_x2 = np.zeros(N, dtype=np.float64)

    data = D.data.astype(np.float64)
    indptr = D.indptr
    for i in range(N):
        row_data = data[indptr[i] : indptr[i + 1]]
        sum_x[i] = float(row_data.sum())
        sum_x2[i] = float(np.dot(row_data, row_data))

    mean_x = sum_x / M
    mean_x2 = sum_x2 / M
    phi = mean_x2 - mean_x * mean_x
    phi = np.clip(phi, 1e-12, None)
    return phi.astype(np.float32)


def filter_outlier_genes(
    D: sp.csr_matrix,
    phi: np.ndarray,
    percentile: float = 99.0,
) -> tuple[sp.csr_matrix, np.ndarray, np.ndarray]:
    """Drop genes with phi above the given percentile."""
    cap = np.percentile(phi, percentile)
    keep_mask = phi <= cap
    D_filtered = D[keep_mask, :].copy()
    phi_filtered = phi[keep_mask].copy()
    return D_filtered, phi_filtered, keep_mask


logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    datefmt="%H:%M:%S",
)
log = logging.getLogger("cogaps_hmr_lite")


# ── Stable configuration ───────────────────────────────────────────────
MASTER_SEED: int = 42
PHI_CAP_PERCENTILE: float = 99.0

CELLS_PER_SET_MIN: int = 2000
CELLS_PER_SET_MAX: int = 5000
CELLS_PER_SET_TARGET: int = 3500

CORES_RESERVED: int = 3
MEM_SAFETY_FACTOR: float = 1.35

CPCC_LOW_LOADING_PCTL: float = 5.0
CPPC_HEURISTIC_THRESHOLD: float = 0.70
SCALE_RATIO_WARN: float = 2.0

DEFAULT_BROAD_K: Tuple[int, ...] = (3, 6, 9, 12)
DEFAULT_SEARCH_K_MIN: int = 3
DEFAULT_SEARCH_K_MAX: int = 12


# ── Cell partitioning ──────────────────────────────────────────────────
def compute_n_partitions(
    M: int,
    K_grid_size: int,
    available_slots: int,
) -> int:
    """Choose a stable partition count independent of the K grid.

    The partition count depends only on the number of cells and the prespecified
    target cells per subset. It does not change with the scheduling K grid.

    K_grid_size and available_slots remain in the signature for backward
    compatibility but intentionally do not affect the answer.
    """
    del K_grid_size, available_slots

    p_min = max(1, int(np.ceil(M / CELLS_PER_SET_MAX)))
    p_max = max(1, int(np.floor(M / CELLS_PER_SET_MIN)))
    if p_min > p_max:
        return p_min

    p_target = max(1, int(round(M / CELLS_PER_SET_TARGET)))
    return int(np.clip(p_target, p_min, p_max))


def partition_cells(
    M: int,
    n_partitions: int,
    seed: int = MASTER_SEED,
) -> List[np.ndarray]:
    """Randomly split cell indices into disjoint, roughly equal subsets."""
    if n_partitions < 1:
        raise ValueError("n_partitions must be >= 1")
    if n_partitions > M:
        raise ValueError(
            f"n_partitions={n_partitions} exceeds the number of cells M={M}."
        )
    rng = np.random.default_rng(seed)
    idx = rng.permutation(M)
    parts = np.array_split(idx, n_partitions)
    return [np.sort(p) for p in parts]


def _partition_hash(indices: np.ndarray) -> str:
    arr = np.asarray(indices, dtype=np.int64)
    return hashlib.sha256(arr.tobytes()).hexdigest()


def _existing_partition_count(part_dir: str) -> int:
    paths = sorted(Path(part_dir).glob("partition_*.mtx"))
    if not paths:
        return 0

    ids: List[int] = []
    for path in paths:
        stem = path.stem
        try:
            ids.append(int(stem.split("_")[-1]))
        except ValueError as exc:
            raise ValueError(f"Invalid partition filename: {path}") from exc

    expected = list(range(max(ids) + 1))
    if sorted(ids) != expected:
        raise ValueError(
            f"Existing partition files are not contiguous: found {sorted(ids)}, "
            f"expected {expected}."
        )
    return len(ids)


def _matrix_market_shape(path: str) -> Tuple[int, int]:
    with open(path, "r", encoding="utf-8") as f:
        header = f.readline().strip()
        if not header.startswith("%%MatrixMarket"):
            raise ValueError(f"Not a MatrixMarket file: {path}")
        for line in f:
            line = line.strip()
            if not line or line.startswith("%"):
                continue
            fields = line.split()
            if len(fields) < 2:
                break
            return int(fields[0]), int(fields[1])
    raise ValueError(f"Cannot read MatrixMarket dimensions: {path}")


def validate_or_write_partition_manifest(
    manifest_path: str,
    cell_partitions: Sequence[np.ndarray],
    N: int,
    M: int,
    seed: int,
    part_dir: str,
) -> None:
    current = {
        "schema_version": 2,
        "partition_axis": "cells",
        "matrix_orientation_for_cogaps": "genes_by_cell_subset",
        "N_genes_after_filter": int(N),
        "M_cells": int(M),
        "seed": int(seed),
        "n_partitions": int(len(cell_partitions)),
        "partition_hashes": [_partition_hash(p) for p in cell_partitions],
        "partition_sizes": [int(len(p)) for p in cell_partitions],
    }

    if os.path.exists(manifest_path):
        with open(manifest_path, "r", encoding="utf-8") as f:
            saved = json.load(f)
        keys = (
            "schema_version",
            "partition_axis",
            "matrix_orientation_for_cogaps",
            "N_genes_after_filter",
            "M_cells",
            "seed",
            "n_partitions",
            "partition_hashes",
            "partition_sizes",
        )
        mismatches = [key for key in keys if saved.get(key) != current.get(key)]
        if mismatches:
            raise RuntimeError(
                "Partition manifest mismatch for keys: "
                + ", ".join(mismatches)
                + ". Refusing to reuse checkpoints with a different cell partitioning."
            )
        return

    existing_count = _existing_partition_count(part_dir)
    if existing_count:
        if existing_count != len(cell_partitions):
            raise RuntimeError(
                f"Found {existing_count} legacy partition files but current run expects "
                f"{len(cell_partitions)}."
            )
        for p, indices in enumerate(cell_partitions):
            path = os.path.join(part_dir, f"partition_{p}.mtx")
            rows, cols = _matrix_market_shape(path)
            expected = (N, len(indices))
            if (rows, cols) != expected:
                raise RuntimeError(
                    f"Legacy partition shape mismatch for P={p}: found {(rows, cols)}, "
                    f"expected {expected}."
                )
        log.warning(
            "Adopting existing cell-subset matrices after deterministic seed/shape checks; "
            "writing a new partition manifest."
        )

    with open(manifest_path, "w", encoding="utf-8") as f:
        json.dump(current, f, indent=2)


# ── Utilities ──────────────────────────────────────────────────────────
def write_mtx_fixed(path: str, mat: sp.spmatrix, precision: int = 10) -> None:
    coo = mat.tocoo()
    lines = [
        "%%MatrixMarket matrix coordinate real general\n",
        f"{coo.shape[0]} {coo.shape[1]} {coo.nnz}\n",
    ]
    fmt = f"%d %d %.{precision}f\n"
    lines.extend(
        fmt % (coo.row[i] + 1, coo.col[i] + 1, coo.data[i])
        for i in range(coo.nnz)
    )
    with open(path, "w", encoding="utf-8") as f:
        f.writelines(lines)


def job_prefix(
    out_dir: str,
    K: int,
    p: int,
    seed: int,
    phase: str = "PHASE1",
) -> str:
    return os.path.join(out_dir, f"cogaps_{phase}_K{K}_P{p}_seed{seed}")


def job_complete(prefix: str) -> bool:
    meta = prefix + "_meta.json"
    needed = [
        meta,
        prefix + "_A_samples.bin",
        prefix + "_A_samples.shape",
        prefix + "_P_samples.bin",
        prefix + "_P_samples.shape",
        prefix + "_A_sd.csv",
        prefix + "_P_sd.csv",
    ]
    if not all(os.path.exists(f) for f in needed):
        return False
    try:
        with open(meta, "r", encoding="utf-8") as f:
            m = json.load(f)
        return int(m.get("nSnapshots_returned", 0)) > 0
    except (OSError, ValueError, TypeError, json.JSONDecodeError):
        return False


def _read_fortran_bin(prefix: str) -> np.ndarray:
    with open(prefix + ".shape", "r", encoding="utf-8") as f:
        shape = tuple(int(x) for x in f.read().strip().split(","))
    flat = np.fromfile(prefix + ".bin", dtype=np.float64)
    expected = int(np.prod(shape))
    if flat.size != expected:
        raise ValueError(
            f"Binary size mismatch for {prefix}: found {flat.size}, expected {expected}."
        )
    return flat.reshape(shape, order="F")


def _write_fortran_bin(arr: np.ndarray, prefix: str) -> None:
    arr = np.asarray(arr, dtype=np.float64, order="F")
    with open(prefix + ".bin", "wb") as f:
        f.write(arr.tobytes())
    with open(prefix + ".shape", "w", encoding="utf-8") as f:
        f.write(",".join(str(x) for x in arr.shape))


def load_partition_run(prefix: str) -> Dict[str, np.ndarray]:
    A = _read_fortran_bin(prefix + "_A_samples")
    P = _read_fortran_bin(prefix + "_P_samples")
    P = np.transpose(P, (0, 2, 1))
    Asd = pd.read_csv(prefix + "_A_sd.csv", index_col=0).values.astype(np.float32)
    Psd = pd.read_csv(prefix + "_P_sd.csv", index_col=0).values.astype(np.float32)
    return {
        "A_samples": A.astype(np.float32),
        "P_samples": P.astype(np.float32),
        "Asd": Asd,
        "Psd": Psd,
    }


# ── Hungarian alignment ────────────────────────────────────────────────
def _cosine_sim_matrix(P1: np.ndarray, P2: np.ndarray) -> np.ndarray:
    n1 = np.linalg.norm(P1, axis=1, keepdims=True).clip(1e-30)
    n2 = np.linalg.norm(P2, axis=1, keepdims=True).clip(1e-30)
    return (P1 / n1) @ (P2 / n2).T


def hungarian_match(P1: np.ndarray, P2: np.ndarray):
    S = _cosine_sim_matrix(P1, P2)
    row_ind, col_ind = linear_sum_assignment(-S)
    order = np.argsort(row_ind)
    return col_ind[order], S[row_ind, col_ind]


# ── Stitch Phase 1: Hungarian + scale correction ──────────────────────
def stitch_partitions_phase1(
    pcr: Dict[int, dict],
    cell_partitions: List[np.ndarray],
    M: int,
    K: int,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, Dict]:
    """Align shared gene loadings A, then stitch disjoint cell activities P."""
    n_parts = len(cell_partitions)
    ref = 0
    A_means = {p: pcr[p]["A_samples"].mean(axis=0) for p in range(n_parts)}
    cross_perms = {0: np.arange(K)}
    cross_cosines: Dict[int, float] = {}

    for p in range(1, n_parts):
        perm, sims = hungarian_match(A_means[ref].T, A_means[p].T)
        cross_perms[p] = perm
        cross_cosines[p] = float(np.median(sims))

    scale_factors = {0: np.ones(K)}
    for p in range(1, n_parts):
        ratios = np.ones(K)
        for k in range(K):
            ref_vals = A_means[ref][:, k]
            p_vals = A_means[p][:, cross_perms[p][k]]
            mask = (ref_vals > 1e-10) & (p_vals > 1e-10)
            if mask.any():
                ratios[k] = np.median(ref_vals[mask] / p_vals[mask])
        scale_factors[p] = ratios

    S = pcr[0]["A_samples"].shape[0]
    N = pcr[0]["A_samples"].shape[1]
    P_stitched = np.empty((S, K, M), dtype=np.float32)
    Psd_stitched = np.empty((M, K), dtype=np.float32)
    Asd_aligned: List[np.ndarray] = []
    A_mean_aligned: List[np.ndarray] = []

    for p in range(n_parts):
        perm = cross_perms[p]
        scale = scale_factors[p]
        cell_idx = cell_partitions[p]
        aligned_A = (
            pcr[p]["A_samples"][:, :, perm] * scale[None, None, :]
        )
        aligned_Asd = pcr[p]["Asd"][:, perm] * scale[None, :]
        aligned_P = (
            pcr[p]["P_samples"][:, perm, :] / scale[None, :, None]
        )
        aligned_Psd = pcr[p]["Psd"][:, perm] / scale[None, :]
        if aligned_A.shape != (S, N, K):
            raise ValueError(
                f"Aligned A shape mismatch for subset {p}: {aligned_A.shape}"
            )
        if aligned_P.shape != (S, K, len(cell_idx)):
            raise ValueError(
                f"Aligned P shape mismatch for subset {p}: {aligned_P.shape}"
            )
        P_stitched[:, :, cell_idx] = aligned_P
        Psd_stitched[cell_idx, :] = aligned_Psd
        Asd_aligned.append(aligned_Asd)
        A_mean_aligned.append(A_means[p][:, perm] * scale[None, :])

    Asd_stack = np.stack(Asd_aligned, axis=0)
    A_mean_stack = np.stack(A_mean_aligned, axis=0)
    within_var = np.mean(Asd_stack**2, axis=0)
    between_var = np.var(A_mean_stack, axis=0)
    Asd_total = np.sqrt(within_var + between_var).astype(np.float32)

    consensus_A_mean = np.median(A_mean_stack, axis=0)
    A_ref = pcr[0]["A_samples"]
    diag = {
        "cross_cosines": cross_cosines,
        "scale_factors": {
            p: scale_factors[p].tolist() for p in range(n_parts)
        },
        "consensus_A_mean": consensus_A_mean,
    }
    return A_ref, P_stitched, Asd_total, Psd_stitched, diag


# ── Stitch Phase 2 ─────────────────────────────────────────────────────
def stitch_partitions_phase2(
    pcr: Dict[int, dict],
    cell_partitions: List[np.ndarray],
    M: int,
    K: int,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Stitch refitted P after natively fixing the shared gene-loading A."""
    n_parts = len(cell_partitions)
    S = pcr[0]["A_samples"].shape[0]
    N = pcr[0]["A_samples"].shape[1]
    P_stitched = np.empty((S, K, M), dtype=np.float32)
    Psd_stitched = np.empty((M, K), dtype=np.float32)

    for p in range(n_parts):
        cell_idx = cell_partitions[p]
        cur_P = pcr[p]["P_samples"]
        if cur_P.shape != (S, K, len(cell_idx)):
            raise ValueError(
                f"Phase-2 P shape mismatch for subset {p}: {cur_P.shape}"
            )
        P_stitched[:, :, cell_idx] = cur_P
        Psd_stitched[cell_idx, :] = pcr[p]["Psd"]

    A_ref = pcr[0]["A_samples"]
    Asd_ref = pcr[0].get(
        "Asd_phase1",
        np.zeros((N, K), dtype=np.float32),
    )
    return A_ref, P_stitched, Asd_ref, Psd_stitched


# ── Consensus A extraction ─────────────────────────────────────────────
def extract_consensus_A(
    pcr: Dict[int, dict],
    cell_partitions: List[np.ndarray],
    K: int,
    out_dir: str,
) -> str:
    """Write aligned consensus gene loadings for worker --fixedA."""
    n_parts = len(cell_partitions)
    A_means = {p: pcr[p]["A_samples"].mean(axis=0) for p in range(n_parts)}
    aligned = [A_means[0]]

    for p in range(1, n_parts):
        perm, _ = hungarian_match(A_means[0].T, A_means[p].T)
        ratios = np.ones(K)
        for k in range(K):
            ref_vals = A_means[0][:, k]
            cur_vals = A_means[p][:, perm[k]]
            mask = (ref_vals > 1e-10) & (cur_vals > 1e-10)
            if mask.any():
                ratios[k] = np.median(ref_vals[mask] / cur_vals[mask])
        aligned.append(A_means[p][:, perm] * ratios[None, :])

    consensus_A = np.median(np.stack(aligned, axis=0), axis=0)
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, f"consensus_A_K{K}.csv")
    pd.DataFrame(
        consensus_A,
        columns=[f"Pattern_{k + 1}" for k in range(K)],
    ).to_csv(path)
    log.info("  Consensus A saved: %s", path)
    return path


# ── CoGAPS job runner ──────────────────────────────────────────────────
def build_cmd(
    args,
    mtx_path: str,
    K: int,
    p: int,
    out_dir: str,
    niter: Optional[int] = None,
    fixedA: Optional[str] = None,
) -> List[str]:
    cmd = [
        args.rscript_bin,
        args.r_script,
        "--input",
        mtx_path,
        "--K",
        str(K),
        "--partition",
        str(p),
        "--seed",
        str(args.seed),
        "--niter",
        str(niter if niter is not None else args.niter),
        "--nsnap",
        str(args.nsnap),
        "--phase",
        args.phase,
        "--threads",
        str(args.nthreads_per_job),
        "--async",
        args.async_updates,
        "--sparse",
        args.sparse,
        "--outdir",
        out_dir,
    ]
    if fixedA:
        cmd += ["--fixedA", fixedA]
    if args.rlib:
        cmd += ["--rlib", os.path.expanduser(args.rlib)]
    return cmd


def run_job(
    args,
    mtx_path: str,
    K: int,
    p: int,
    out_dir: str,
    timeout_h: float,
    fixedA: Optional[str] = None,
):
    phase = "PHASE2" if fixedA else "PHASE1"
    cmd = build_cmd(args, mtx_path, K, p, out_dir, fixedA=fixedA)
    proc = subprocess.run(
        cmd,
        capture_output=True,
        text=True,
        timeout=timeout_h * 3600,
        check=False,
    )
    if proc.returncode != 0:
        log.error(
            "job K=%d P=%d %s FAILED:\n%s",
            K,
            p,
            phase,
            proc.stderr[-1200:],
        )
        raise RuntimeError(f"CoGAPS {phase} failed: K={K} P={p}")
    return K, p, job_prefix(out_dir, K, p, args.seed, phase)


def run_phase1_grid(
    args,
    Ks: Sequence[int],
    n_partitions: int,
    part_mtx: Dict[int, str],
    runs_dir: str,
    max_concurrent: int,
    stage_name: str,
) -> None:
    """Run one Phase-1 K grid and stop if any required job is incomplete."""
    Ks = sorted(set(int(k) for k in Ks))
    all_jobs = [(K, p) for K in Ks for p in range(n_partitions)]
    done = [
        (K, p)
        for K, p in all_jobs
        if job_complete(job_prefix(runs_dir, K, p, args.seed, "PHASE1"))
    ]
    done_set = set(done)
    todo = [(K, p) for K, p in all_jobs if (K, p) not in done_set]

    log.info("=== %s ===", stage_name)
    log.info(
        "  K grid: %s | Total: %d | Complete: %d | To run: %d",
        Ks,
        len(all_jobs),
        len(done),
        len(todo),
    )

    failures: List[Tuple[int, int, str]] = []
    if todo:
        workers = max(1, min(max_concurrent, len(todo)))
        with ThreadPoolExecutor(max_workers=workers) as pool:
            futures = {
                pool.submit(
                    run_job,
                    args,
                    part_mtx[p],
                    K,
                    p,
                    runs_dir,
                    args.job_timeout_h,
                ): (K, p)
                for K, p in todo
            }
            for future in as_completed(futures):
                K, p = futures[future]
                try:
                    future.result()
                    log.info("  Phase 1 done K=%d P=%d", K, p)
                except Exception as exc:  # noqa: BLE001
                    failures.append((K, p, str(exc)))
                    log.error("  Phase 1 K=%d P=%d failed: %s", K, p, exc)

    missing = [
        (K, p)
        for K, p in all_jobs
        if not job_complete(job_prefix(runs_dir, K, p, args.seed, "PHASE1"))
    ]
    if missing:
        preview = ", ".join(f"K={K}/P={p}" for K, p in missing[:20])
        if len(missing) > 20:
            preview += f", ... (+{len(missing) - 20} more)"
        raise RuntimeError(
            f"{stage_name} incomplete: {len(missing)} jobs missing or invalid: "
            f"{preview}. Re-run the same command to resume checkpoints."
        )


# ── ChiSq diagnostics ──────────────────────────────────────────────────
def plot_chiSq_diagnostics(
    chiSq_traces: Dict[int, pd.DataFrame],
    out_dir: str,
) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    from scipy.ndimage import uniform_filter1d

    pdf_path = os.path.join(out_dir, "chiSq_diagnostics.pdf")
    with PdfPages(pdf_path) as pdf:
        for K, df in sorted(chiSq_traces.items()):
            if df.empty or len(df) < 2:
                continue
            fig, axes = plt.subplots(2, 2, figsize=(12, 10))
            fig.suptitle(f"ChiSq Diagnostics K={K}")

            axes[0, 0].plot(df["iteration"], df["chiSq"], "k-", lw=0.8)
            axes[0, 0].set_title("Raw ChiSq Trajectory")
            axes[0, 0].set_xlabel("Iteration")
            axes[0, 0].set_ylabel("ChiSq")

            axes[0, 1].plot(
                df["iteration"], df["chiSq"], "k-", alpha=0.3, lw=0.5
            )
            w = max(3, min(len(df), len(df) // 10 or 3))
            axes[0, 1].plot(
                df["iteration"],
                uniform_filter1d(df["chiSq"].to_numpy(), size=w),
                lw=1.5,
            )
            axes[0, 1].set_title("Smoothed (visual aid only)")
            axes[0, 1].set_xlabel("Iteration")
            axes[0, 1].set_ylabel("ChiSq")

            axes[1, 0].plot(df["iteration"], df["chiSq"], "k-", lw=0.8)
            sampling = df[df.get("phase", pd.Series(index=df.index, dtype=str)) == "sampling"]
            if not sampling.empty:
                boundary = float(sampling["iteration"].min())
                axes[1, 0].axvline(boundary, linestyle="--", lw=1.0)
                axes[1, 0].set_title("Equilibration / sampling boundary")
            else:
                axes[1, 0].text(
                    0.5, 0.95, "Phase boundary unavailable in legacy trace",
                    transform=axes[1, 0].transAxes, ha="center", va="top",
                )
                axes[1, 0].set_title("Phase boundary status")
            axes[1, 0].set_xlabel("Iteration")
            axes[1, 0].set_ylabel("ChiSq")

            if "phase" in df.columns and (df["phase"] == "sampling").any():
                late = df[df["phase"] == "sampling"]
                zoom_title = "Sampling-phase zoom"
            else:
                zoom_start = df["iteration"].quantile(0.5)
                late = df[df["iteration"] >= zoom_start]
                zoom_title = "Late-trace zoom (legacy trace)"
            axes[1, 1].plot(late["iteration"], late["chiSq"], "k-", lw=0.8)
            axes[1, 1].set_title(zoom_title)
            axes[1, 1].set_xlabel("Iteration")
            axes[1, 1].set_ylabel("ChiSq")

            plt.tight_layout()
            pdf.savefig(fig)
            plt.close(fig)
    log.info("  ChiSq diagnostics saved: %s", pdf_path)


def _load_median_chisq_trace(
    runs_dir: str,
    K: int,
    n_partitions: int,
    seed: int,
) -> Optional[pd.DataFrame]:
    dfs: List[pd.DataFrame] = []
    for p in range(n_partitions):
        prefix = job_prefix(runs_dir, K, p, seed, "PHASE1")
        path = prefix + "_chiSq_trace.txt"
        if not os.path.exists(path):
            continue
        df = pd.read_csv(path, sep="\t")
        if df.empty or len(df) <= 1:
            continue
        if "global_iteration" in df.columns:
            df = df.rename(columns={"global_iteration": "iteration"})
        elif "iteration" not in df.columns:
            continue
        keep = ["iteration", "chiSq"]
        if "phase" in df.columns:
            keep.append("phase")
        dfs.append(df[keep].copy())

    if not dfs:
        return None

    merged = pd.concat(dfs, ignore_index=True)
    out = (merged.groupby("iteration", as_index=False)["chiSq"]
           .median().sort_values("iteration"))
    if all("phase" in df.columns for df in dfs):
        phase_map = (merged.dropna(subset=["phase"])
                     .groupby("iteration")["phase"]
                     .agg(lambda x: x.mode().iat[0] if not x.mode().empty else "unknown"))
        out["phase"] = out["iteration"].map(phase_map).fillna("unknown")
    return out


# ── Metrics ────────────────────────────────────────────────────────────
def _cpcc_from_consensus(C_bar: np.ndarray) -> float:
    N = C_bar.shape[0]
    d_cond = np.empty(N * (N - 1) // 2, dtype=np.float64)
    idx = 0
    for i in range(N - 1):
        length = N - i - 1
        d_cond[idx : idx + length] = 1.0 - C_bar[i, i + 1 :]
        idx += length
    np.clip(d_cond, 0.0, None, out=d_cond)
    Z = linkage(d_cond, method="average")
    c_corr, _ = cophenet(Z, d_cond)
    return float(c_corr)


def compute_ssr(
    A_samples: np.ndarray,
    P_samples: np.ndarray,
    D_csr: sp.csr_matrix,
) -> Dict[str, float]:
    S = A_samples.shape[0]
    dense_D = D_csr.toarray()
    ssr_vals = np.empty(S, dtype=np.float64)
    for s in range(S):
        pred = A_samples[s] @ P_samples[s]
        ssr_vals[s] = np.mean((dense_D - pred) ** 2)
    return {
        "median": float(np.median(ssr_vals)),
        "ci_lower": float(np.percentile(ssr_vals, 2.5)),
        "ci_upper": float(np.percentile(ssr_vals, 97.5)),
    }


def posterior_consensus_cpcc_silhouette(
    P_cell_samples: np.ndarray,
    K: int,
    max_cells: int = 0,
    seed: int = MASTER_SEED,
) -> Dict[str, float | int]:
    """Supplemental cell-clustering diagnostics across posterior snapshots.

    With disjoint cell subsets, the same cell is not observed in several
    partitions, so a cross-partition cell co-assignment matrix is undefined.
    After pattern alignment and cell stitching, posterior snapshots supply the
    repeated cell assignments used here. These diagnostics remain auxiliary and
    do not enter K selection.
    """
    n_snapshots, _, n_cells = P_cell_samples.shape
    kept = np.arange(n_cells)
    if max_cells and n_cells > max_cells:
        rng = np.random.default_rng(seed)
        kept = np.sort(rng.choice(kept, size=max_cells, replace=False))

    C_bar = np.zeros((kept.size, kept.size), dtype=np.float64)
    for s in range(n_snapshots):
        labels = np.argmax(P_cell_samples[s][:, kept], axis=0)
        C_bar += (labels[:, None] == labels[None, :]).astype(np.float64)
    C_bar /= float(n_snapshots)

    cpcc = _cpcc_from_consensus(C_bar)
    d = np.clip(1.0 - C_bar, 0.0, None)
    np.fill_diagonal(d, 0.0)
    Z = linkage(squareform(d, checks=False), method="average")
    labels = fcluster(Z, t=K, criterion="maxclust")
    n_lab = len(np.unique(labels))
    sil = (
        float(silhouette_score(d, labels, metric="precomputed"))
        if 2 <= n_lab < kept.size
        else float("nan")
    )
    return {
        "cpcc": cpcc,
        "silhouette": sil,
        "N_filtered": int(kept.size),
        "n_clusters_found": int(n_lab),
        "diagnostic_scope": "posterior_consensus_cell_clustering_after_cell_stitching",
    }

def collect_phase1_metrics(
    Ks: Sequence[int],
    args,
    runs_dir: str,
    n_partitions: int,
    cell_partitions: List[np.ndarray],
    M: int,
    D_csr: sp.csr_matrix,
    metrics: Dict[int, Dict],
    stitch_diags: Dict[int, Dict],
    chiSq_traces: Dict[int, pd.DataFrame],
    Asd_by_K: Dict[int, np.ndarray],
    P_mean_by_K: Dict[int, np.ndarray],
) -> None:
    for K in sorted(set(int(k) for k in Ks)):
        if K in metrics:
            continue
        if not all(
            job_complete(job_prefix(runs_dir, K, p, args.seed, "PHASE1"))
            for p in range(n_partitions)
        ):
            raise RuntimeError(f"Cannot score incomplete Phase 1 K={K}.")

        log.info("---- K = %d (Phase 1 metrics) ----", K)
        pcr = {
            p: load_partition_run(
                job_prefix(runs_dir, K, p, args.seed, "PHASE1")
            )
            for p in range(n_partitions)
        }
        A_ref, P_stitched, Asd, _, sdiag = stitch_partitions_phase1(
            pcr, cell_partitions, M, K
        )
        stitch_diags[K] = sdiag
        Asd_by_K[K] = Asd
        # Preserve the original biological meaning of the novelty criterion:
        # compare pattern activity across cells, not gene loading profiles.
        P_mean_by_K[K] = P_stitched.mean(axis=0).astype(np.float32)

        trace = _load_median_chisq_trace(
            runs_dir, K, n_partitions, args.seed
        )
        if trace is not None:
            chiSq_traces[K] = trace

        cs = posterior_consensus_cpcc_silhouette(
            P_stitched,
            K,
            max_cells=args.max_genes_cpcc,  # legacy CLI name; now limits cells
            seed=args.seed,
        )
        ssr = compute_ssr(
            A_ref,
            P_stitched,
            D_csr,
        )
        cross_values = list(sdiag.get("cross_cosines", {}).values())
        consistency = (
            float(np.median(cross_values)) if cross_values else 1.0
        )
        metrics[K] = {
            "K": int(K),
            "cpcc": float(cs["cpcc"]),
            "silhouette": float(cs["silhouette"]),
            "ssr_median": float(ssr["median"]),
            "ssr_ci_lower": float(ssr["ci_lower"]),
            "ssr_ci_upper": float(ssr["ci_upper"]),
            "cross_partition_consistency": consistency,
            "N_filtered": int(cs["N_filtered"]),
        }
        log.info(
            "  CPCC=%.4f | Silhouette=%.4f | SSR=%.6g | consistency=%.4f",
            cs["cpcc"],
            cs["silhouette"],
            ssr["median"],
            consistency,
        )


def select_fine_bracket(
    broad_metrics: Dict[int, Dict],
    broad_grid: Sequence[int],
) -> Dict[str, object]:
    """Choose one adjacent broad interval for the fine sweep.

    For each broad interval, compute relative SSR improvement per added pattern.
    The chosen bracket is the interval immediately before the largest decrease
    in that improvement rate. This is a discrete elbow rule without an arbitrary
    numerical cutoff. If no positive deceleration is observed, the last broad
    interval is selected because saturation has not yet appeared.

    Cross-partition consistency is used only as a deterministic tie-breaker.
    """
    Ks = sorted(set(int(k) for k in broad_grid))
    if len(Ks) < 3:
        raise ValueError("Broad sweep requires at least three strictly increasing K anchors.")
    if any(k not in broad_metrics for k in Ks):
        missing = [k for k in Ks if k not in broad_metrics]
        raise ValueError(f"Missing broad metrics for K={missing}")

    ssr = [float(broad_metrics[k]["ssr_median"]) for k in Ks]
    gains: List[float] = []
    interval_labels: List[str] = []
    for left_k, right_k, left_ssr, right_ssr in zip(
        Ks[:-1], Ks[1:], ssr[:-1], ssr[1:]
    ):
        delta_k = right_k - left_k
        denominator = max(abs(left_ssr), np.finfo(float).eps)
        raw_gain = (left_ssr - right_ssr) / denominator / delta_k
        gains.append(float(max(0.0, raw_gain)))
        interval_labels.append(f"{left_k}-{right_k}")

    decelerations = [
        float(gains[i] - gains[i + 1]) for i in range(len(gains) - 1)
    ]

    if decelerations:
        max_deceleration = max(decelerations)
    else:
        max_deceleration = float("-inf")

    if decelerations and max_deceleration > 0.0:
        candidate_indices = [
            i
            for i, value in enumerate(decelerations)
            if np.isclose(value, max_deceleration, rtol=1e-12, atol=1e-15)
        ]

        def tie_key(i: int) -> Tuple[float, int]:
            right_anchor = Ks[i + 1]
            consistency = float(
                broad_metrics[right_anchor].get(
                    "cross_partition_consistency", 1.0
                )
            )
            return consistency, -i

        chosen_i = max(candidate_indices, key=tie_key)
        reason = "maximum_positive_ssr_gain_deceleration"
    else:
        chosen_i = len(Ks) - 2
        reason = "no_positive_deceleration_use_upper_interval"

    fine_low = Ks[chosen_i]
    fine_high = Ks[chosen_i + 1]
    return {
        "method": "broad_ssr_gain_deceleration",
        "reason": reason,
        "broad_K": Ks,
        "broad_ssr": {str(k): float(broad_metrics[k]["ssr_median"]) for k in Ks},
        "interval_gain_rate": {
            label: gains[i] for i, label in enumerate(interval_labels)
        },
        "gain_deceleration": {
            f"at_K{Ks[i + 1]}": decelerations[i]
            for i in range(len(decelerations))
        },
        "broad_consistency": {
            str(k): float(
                broad_metrics[k].get("cross_partition_consistency", 1.0)
            )
            for k in Ks
        },
        "fine_low": int(fine_low),
        "fine_high": int(fine_high),
        "fine_K": list(range(fine_low, fine_high + 1)),
    }


def _rank01_tie_aware(
    values: Sequence[float],
    higher_better: bool = True,
) -> np.ndarray:
    """Map finite values to [0, 1] using average ranks for exact ties.

    Missing values receive a neutral score of 0.5. The transformation uses
    ordinal information only; it intentionally does not preserve effect-size
    differences between candidates.
    """
    arr = np.asarray(values, dtype=float)
    finite = np.isfinite(arr)
    out = np.full(arr.shape, 0.5, dtype=float)
    n_finite = int(finite.sum())
    if n_finite <= 1:
        return out

    # pandas rank(method="average") prevents equal raw values from being
    # assigned different scores merely because one K appears earlier.
    ranks = pd.Series(arr[finite]).rank(method="average", ascending=True).to_numpy()
    scaled = (ranks - 1.0) / float(n_finite - 1)
    out[finite] = scaled if higher_better else 1.0 - scaled
    return out


def _pareto_dominance_audit(
    Ks: Sequence[int],
    ssr: Sequence[float],
    consistency: Sequence[float],
    novelty: Sequence[float],
) -> Dict[str, object]:
    """Audit Pareto dominance without changing K selection.

    A candidate is evaluated only when all three raw criteria are finite.
    Candidate A dominates B when A is no worse on every criterion and strictly
    better on at least one criterion. SSR is minimized; consistency and novelty
    are maximized. The first Fine-grid K is normally not evaluable because its
    incremental novelty is undefined.
    """
    k_list = [int(k) for k in Ks]
    raw = {
        int(k): np.asarray([float(ssr[i]), float(consistency[i]), float(novelty[i])])
        for i, k in enumerate(k_list)
    }
    complete = {k: bool(np.all(np.isfinite(v))) for k, v in raw.items()}
    dominated_by: Dict[int, List[int]] = {k: [] for k in k_list}

    for k_b in k_list:
        if not complete[k_b]:
            continue
        b = raw[k_b]
        for k_a in k_list:
            if k_a == k_b or not complete[k_a]:
                continue
            a = raw[k_a]
            no_worse = (
                a[0] <= b[0]
                and a[1] >= b[1]
                and a[2] >= b[2]
            )
            strictly_better = (
                a[0] < b[0]
                or a[1] > b[1]
                or a[2] > b[2]
            )
            if no_worse and strictly_better:
                dominated_by[k_b].append(k_a)

    return {
        "method": "raw_three_criterion_pareto_audit",
        "selection_rule_changed": False,
        "criteria_direction": {
            "ssr_median": "minimize",
            "cross_partition_consistency": "maximize",
            "incremental_pattern_novelty": "maximize",
        },
        "per_K": {
            str(k): {
                "evaluable": complete[k],
                "dominated": bool(dominated_by[k]) if complete[k] else None,
                "dominated_by": dominated_by[k],
            }
            for k in k_list
        },
    }


def select_k_hmr_lite(
    metrics: Dict[int, Dict],
    stitch_diags: Dict[int, Dict],
    P_mean_by_K: Dict[int, np.ndarray],
) -> Dict[str, object]:
    """Select K* from a continuous fine grid using three evidence layers."""
    Ks = sorted(metrics)
    if len(Ks) < 2:
        raise ValueError("Fine-grid K selection requires at least two completed K values.")
    if any((b - a) != 1 for a, b in zip(Ks[:-1], Ks[1:])):
        raise ValueError(f"Fine grid must be continuous; received {Ks}")

    ssr = [float(metrics[k]["ssr_median"]) for k in Ks]
    consistency = []
    for k in Ks:
        vals = list(stitch_diags.get(k, {}).get("cross_cosines", {}).values())
        consistency.append(float(np.median(vals)) if vals else 1.0)

    # Novelty is undefined for the first K, so the main selection rule retains
    # the existing neutral score. The raw value remains missing in all audits.
    novelty: List[float] = [float("nan")]
    for prev_k, cur_k in zip(Ks[:-1], Ks[1:]):
        prev = P_mean_by_K[prev_k]
        cur = P_mean_by_K[cur_k]
        sim = _cosine_sim_matrix(prev, cur)
        rows, cols = linear_sum_assignment(-sim)
        unmatched = sorted(set(range(cur.shape[0])) - set(cols.tolist()))
        if unmatched:
            novelty.append(
                float(np.mean(1.0 - sim[:, unmatched].max(axis=0)))
            )
        else:
            novelty.append(float(np.mean(1.0 - sim[rows, cols])))

    residual_score = _rank01_tie_aware(ssr, higher_better=False)
    consistency_score = _rank01_tie_aware(consistency, higher_better=True)
    novelty_score = _rank01_tie_aware(novelty, higher_better=True)
    composite = (
        residual_score + consistency_score + novelty_score
    ) / 3.0

    # np.argmax returns the first maximum, so exact composite-score ties select
    # the smaller K as an explicit parsimony rule.
    K_star = Ks[int(np.argmax(composite))]
    pareto = _pareto_dominance_audit(Ks, ssr, consistency, novelty)
    selected_pareto = pareto["per_K"][str(K_star)]

    return {
        "K_star": int(K_star),
        "method": "hmr_lite_fine_continuous_three_layer_rank",
        "fine_K": Ks,
        "rank_transform": {
            "range": [0.0, 1.0],
            "tie_method": "average_rank",
            "missing_value_score": 0.5,
            "uses_effect_size_magnitude": False,
        },
        "tie_break_rule": "smaller_K_on_exact_composite_tie",
        "composite_scores": {
            str(k): float(composite[i]) for i, k in enumerate(Ks)
        },
        "rank_scores": {
            "residual": {
                str(k): float(residual_score[i]) for i, k in enumerate(Ks)
            },
            "consistency": {
                str(k): float(consistency_score[i]) for i, k in enumerate(Ks)
            },
            "novelty": {
                str(k): float(novelty_score[i]) for i, k in enumerate(Ks)
            },
        },
        "layer1_residual": {str(k): float(ssr[i]) for i, k in enumerate(Ks)},
        "layer2_consistency": {
            str(k): float(consistency[i]) for i, k in enumerate(Ks)
        },
        "layer3_novelty": {
            str(k): (None if not np.isfinite(novelty[i]) else float(novelty[i]))
            for i, k in enumerate(Ks)
        },
        "pareto_audit": pareto,
        "selected_K_pareto_status": selected_pareto,
        "cpcc_auxiliary": {
            str(k): float(metrics[k]["cpcc"]) for k in Ks
        },
        "silhouette_auxiliary": {
            str(k): float(metrics[k].get("silhouette", np.nan)) for k in Ks
        },
    }


def build_boundary_audit(
    K_star: int,
    fine_grid: Sequence[int],
    search_k_min: int,
    search_k_max: int,
) -> Dict[str, object]:
    """Describe boundary status without treating it as an automatic failure."""
    fine = sorted(set(int(k) for k in fine_grid))
    fine_low, fine_high = fine[0], fine[-1]
    at_fine_low = K_star == fine_low
    at_fine_high = K_star == fine_high
    at_search_low = K_star == int(search_k_min)
    at_search_high = K_star == int(search_k_max)

    if at_search_high:
        interpretation = (
            "selected_at_prespecified_global_upper_bound; no closed interior "
            "optimum is demonstrated beyond the evaluated domain"
        )
    elif at_fine_high or at_fine_low:
        interpretation = (
            "selected_at_local_fine_bracket_boundary; review adjacent broad-anchor "
            "metrics, but this is not by itself a failure"
        )
    else:
        interpretation = "selected_interior_to_the_fine_bracket"

    return {
        "K_star": int(K_star),
        "fine_low": int(fine_low),
        "fine_high": int(fine_high),
        "search_K_min": int(search_k_min),
        "search_K_max": int(search_k_max),
        "at_fine_lower_boundary": bool(at_fine_low),
        "at_fine_upper_boundary": bool(at_fine_high),
        "at_global_search_lower_boundary": bool(at_search_low),
        "at_global_search_upper_boundary": bool(at_search_high),
        "interior_to_fine_bracket": bool(not at_fine_low and not at_fine_high),
        "interpretation": interpretation,
    }


def write_k_selection_audit_csv(
    metrics: Dict[int, Dict],
    broad_grid: Sequence[int],
    fine_grid: Sequence[int],
    selection: Dict[str, object],
    boundary_audit: Dict[str, object],
    out_dir: str,
) -> str:
    """Write one flat, human-readable table for K-selection review."""
    broad_set = set(int(k) for k in broad_grid)
    fine_set = set(int(k) for k in fine_grid)
    evaluated = sorted(set(metrics).intersection(broad_set | fine_set))
    K_star = int(selection["K_star"])
    pareto_by_k = selection["pareto_audit"]["per_K"]
    rank_scores = selection["rank_scores"]

    rows: List[Dict[str, object]] = []
    for k in evaluated:
        key = str(k)
        in_fine = k in fine_set
        row = {
            "K": int(k),
            "in_broad_grid": k in broad_set,
            "in_fine_grid": in_fine,
            "selected_K_star": k == K_star,
            "ssr_median": metrics[k].get("ssr_median"),
            "ssr_ci_lower": metrics[k].get("ssr_ci_lower"),
            "ssr_ci_upper": metrics[k].get("ssr_ci_upper"),
            "cross_partition_consistency": metrics[k].get(
                "cross_partition_consistency"
            ),
            "incremental_pattern_novelty": (
                selection["layer3_novelty"].get(key) if in_fine else None
            ),
            "residual_rank_01": (
                rank_scores["residual"].get(key) if in_fine else None
            ),
            "consistency_rank_01": (
                rank_scores["consistency"].get(key) if in_fine else None
            ),
            "novelty_rank_01": (
                rank_scores["novelty"].get(key) if in_fine else None
            ),
            "composite_score": (
                selection["composite_scores"].get(key) if in_fine else None
            ),
            "pareto_evaluable": (
                pareto_by_k[key]["evaluable"] if in_fine else None
            ),
            "pareto_dominated": (
                pareto_by_k[key]["dominated"] if in_fine else None
            ),
            "pareto_dominated_by": (
                ";".join(str(x) for x in pareto_by_k[key]["dominated_by"])
                if in_fine
                else None
            ),
            "cpcc_auxiliary": metrics[k].get("cpcc"),
            "silhouette_auxiliary": metrics[k].get("silhouette"),
            "selected_at_fine_lower_boundary": (
                boundary_audit["at_fine_lower_boundary"] if k == K_star else False
            ),
            "selected_at_fine_upper_boundary": (
                boundary_audit["at_fine_upper_boundary"] if k == K_star else False
            ),
            "selected_at_global_upper_boundary": (
                boundary_audit["at_global_search_upper_boundary"]
                if k == K_star
                else False
            ),
        }
        rows.append(row)

    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, "k_selection_audit5.1_cell_subset.csv")
    pd.DataFrame(rows).to_csv(path, index=False)
    log.info("  K-selection audit table saved: %s", path)
    return path


# ── Posterior writer ───────────────────────────────────────────────────
def write_posteriors(
    A_ref: np.ndarray,
    P_stitched: np.ndarray,
    Asd: np.ndarray,
    Psd: np.ndarray,
    gene_names: np.ndarray,
    cell_barcodes: np.ndarray,
    K: int,
    out_dir: str,
) -> None:
    os.makedirs(out_dir, exist_ok=True)
    pat_cols = [f"Pattern_{k + 1}" for k in range(K)]

    A_mean = A_ref.mean(axis=0)
    pd.DataFrame(A_mean, index=gene_names, columns=pat_cols).to_csv(
        os.path.join(out_dir, "A_posterior_mean.csv")
    )
    pd.DataFrame(Asd, index=gene_names, columns=pat_cols).to_csv(
        os.path.join(out_dir, "A_posterior_sd.csv")
    )

    P_mean = P_stitched.mean(axis=0).T
    pd.DataFrame(P_mean, index=cell_barcodes, columns=pat_cols).to_csv(
        os.path.join(out_dir, "P_posterior_mean.csv")
    )
    pd.DataFrame(Psd, index=cell_barcodes, columns=pat_cols).to_csv(
        os.path.join(out_dir, "P_posterior_sd.csv")
    )
    log.info("  Saved A/P posterior mean and SD -> %s", out_dir)


def write_pattern_cell_support_audit(
    P_stitched: np.ndarray,
    cell_barcodes: np.ndarray,
    K: int,
    out_dir: str,
    top_n_cells: int = 20,
) -> Tuple[str, str]:
    """Summarize whether each final pattern is concentrated in very few cells.

    This is a descriptive audit, not a hard pass/fail filter. It uses the final
    posterior-mean P activity and therefore requires no additional CoGAPS run.
    """
    os.makedirs(out_dir, exist_ok=True)
    P_mean = np.asarray(P_stitched, dtype=np.float64).mean(axis=0).T
    if P_mean.shape != (len(cell_barcodes), K):
        raise ValueError(
            "P posterior mean shape mismatch for cell-support audit: "
            f"found {P_mean.shape}, expected {(len(cell_barcodes), K)}."
        )

    summary_rows: List[Dict[str, object]] = []
    top_rows: List[Dict[str, object]] = []
    n_cells = P_mean.shape[0]

    for pattern_idx in range(K):
        activity = np.clip(P_mean[:, pattern_idx], 0.0, None)
        total = float(activity.sum())
        order = np.argsort(-activity, kind="stable")
        sorted_activity = activity[order]

        if total > 0.0:
            fractions = sorted_activity / total
            cumulative = np.cumsum(fractions)
            effective_n = float(total * total / np.dot(activity, activity))
            cells_50 = int(np.searchsorted(cumulative, 0.50, side="left") + 1)
            cells_80 = int(np.searchsorted(cumulative, 0.80, side="left") + 1)
        else:
            fractions = np.zeros_like(sorted_activity)
            effective_n = 0.0
            cells_50 = 0
            cells_80 = 0

        def top_share(frac: float) -> float:
            n_top = max(1, int(np.ceil(frac * n_cells)))
            return float(fractions[:n_top].sum())

        summary_rows.append(
            {
                "pattern": f"Pattern_{pattern_idx + 1}",
                "n_cells": int(n_cells),
                "n_cells_positive_activity": int(np.count_nonzero(activity > 0.0)),
                "total_activity": total,
                "max_single_cell_share": float(fractions[0]) if n_cells else 0.0,
                "top_1pct_cell_share": top_share(0.01),
                "top_5pct_cell_share": top_share(0.05),
                "top_10pct_cell_share": top_share(0.10),
                "effective_support_cells_inverse_simpson": effective_n,
                "effective_support_fraction": (
                    effective_n / float(n_cells) if n_cells else 0.0
                ),
                "cells_required_for_50pct_activity": cells_50,
                "cells_required_for_80pct_activity": cells_80,
            }
        )

        for rank_idx, cell_idx in enumerate(order[: min(top_n_cells, n_cells)], start=1):
            top_rows.append(
                {
                    "pattern": f"Pattern_{pattern_idx + 1}",
                    "rank_within_pattern": rank_idx,
                    "cell_barcode": str(cell_barcodes[cell_idx]),
                    "posterior_mean_activity": float(activity[cell_idx]),
                    "fraction_of_pattern_activity": float(
                        activity[cell_idx] / total if total > 0.0 else 0.0
                    ),
                }
            )

    summary_path = os.path.join(out_dir, "pattern_cell_support_audit.csv")
    top_path = os.path.join(out_dir, "pattern_top_cells.csv")
    pd.DataFrame(summary_rows).to_csv(summary_path, index=False)
    pd.DataFrame(top_rows).to_csv(top_path, index=False)
    log.info("  Pattern cell-support audit saved: %s", summary_path)
    log.info("  Pattern top-cell table saved: %s", top_path)
    return summary_path, top_path


# ── PatternMarkers ─────────────────────────────────────────────────────
def run_patternmarkers_r(
    args,
    a_mean: str,
    p_mean: str,
    a_sd: str,
    p_sd: str,
    out_dir: str,
) -> None:
    pm_script = args.pm_r_script
    if not os.path.exists(pm_script):
        raise FileNotFoundError(f"run_patternmarkers.R not found: {pm_script}")
    cmd = [
        args.rscript_bin,
        pm_script,
        "--input",
        a_mean,
        "--pmatrix",
        p_mean,
        "--asd",
        a_sd,
        "--psd",
        p_sd,
        "--outdir",
        out_dir,
    ]
    if args.rlib:
        cmd += ["--rlib", os.path.expanduser(args.rlib)]

    log.info("  Running patternMarkers with uncertainty ...")
    ret = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if ret.stdout:
        log.info(ret.stdout.rstrip())
    if ret.returncode != 0:
        log.error("patternMarkers FAILED:\n%s", ret.stderr[-1500:])
        raise RuntimeError("patternMarkers step failed")
    log.info("  patternMarkers done -> %s", out_dir)


# ── Config & args ──────────────────────────────────────────────────────
def _load_config(path: str) -> Dict[str, object]:
    with open(path, "r", encoding="utf-8") as f:
        cfg = json.load(f)
    flat: Dict[str, object] = {}
    for key, value in cfg.items():
        if key.startswith("_"):
            continue
        if isinstance(value, dict):
            for nested_key, nested_value in value.items():
                if not nested_key.startswith("_"):
                    flat[nested_key] = nested_value
        else:
            flat[key] = value
    return flat


def _validate_hmr_args(parser: argparse.ArgumentParser, args) -> None:
    broad = [int(k) for k in args.broad_K]
    if len(broad) < 3:
        parser.error("--broad_K requires at least three K anchors")
    if broad != sorted(set(broad)):
        parser.error("--broad_K must be strictly increasing with no duplicates")
    if args.search_K_min >= args.search_K_max:
        parser.error("search_K_min must be smaller than search_K_max")
    if broad[0] != args.search_K_min or broad[-1] != args.search_K_max:
        parser.error(
            "broad_K must span the full search domain: its first value must equal "
            "search_K_min and its last value must equal search_K_max"
        )
    if any(k < 2 for k in broad):
        parser.error("All K values must be >= 2")
    args.broad_K = broad


def parse_args():
    parser = argparse.ArgumentParser(
        description="CoGAPS HMR-lite with cell-subset consensus"
    )
    parser.add_argument("--config", default=None)
    parser.add_argument("--input", default=None)
    parser.add_argument("--output", default="./results")

    parser.add_argument(
        "--broad_K",
        nargs="+",
        type=int,
        default=list(DEFAULT_BROAD_K),
        help="Sparse broad anchors, e.g. --broad_K 3 6 9 12",
    )
    parser.add_argument(
        "--search_K_min", type=int, default=DEFAULT_SEARCH_K_MIN
    )
    parser.add_argument(
        "--search_K_max", type=int, default=DEFAULT_SEARCH_K_MAX
    )

    parser.add_argument("--seed", type=int, default=MASTER_SEED)
    parser.add_argument("--niter", type=int, default=50000)
    parser.add_argument("--nsnap", type=int, default=50)
    parser.add_argument("--phase", default="sampling")
    parser.add_argument(
        "--async_updates", choices=["TRUE", "FALSE"], default="TRUE"
    )
    parser.add_argument("--sparse", choices=["TRUE", "FALSE"], default="TRUE")
    parser.add_argument("--n_core", type=int, default=0)
    parser.add_argument("--nthreads_per_job", type=int, default=4)
    parser.add_argument("--n_partitions", type=int, default=0)
    parser.add_argument("--job_timeout_h", type=float, default=72.0)
    parser.add_argument("--max_genes_cpcc", type=int, default=0)
    parser.add_argument("--pm_r_script", default="./run_patternmarkers.R")
    parser.add_argument(
        "--r_script",
        default="./cogaps_worker.R",
    )
    parser.add_argument("--rscript_bin", default="Rscript")
    parser.add_argument("--rlib", default="")

    pre, _ = parser.parse_known_args()
    if pre.config:
        if not os.path.exists(pre.config):
            parser.error(f"--config not found: {pre.config}")
        cfg = _load_config(pre.config)
        known = {action.dest for action in parser._actions}
        unknown = sorted(set(cfg) - known)
        if unknown:
            parser.error(
                "Unknown config keys: "
                + ", ".join(unknown)
                + ". Old K_min/K_max/K_step keys are deliberately rejected; "
                "use broad_K/search_K_min/search_K_max."
            )
        parser.set_defaults(**cfg)

    args = parser.parse_args()
    if not args.input:
        parser.error("--input required")
    if args.niter < 1 or args.nsnap < 1:
        parser.error("niter and nsnap must be positive")
    if args.nthreads_per_job < 1:
        parser.error("nthreads_per_job must be >= 1")
    if args.n_partitions < 0:
        parser.error("n_partitions must be >= 0")
    _validate_hmr_args(parser, args)
    return args


def _stitch_diag_for_json(diag: Dict) -> Dict[str, object]:
    result = dict(diag)
    consensus = result.pop("consensus_A_mean", None)
    if consensus is not None:
        arr = np.asarray(consensus)
        result["consensus_A_mean_shape"] = list(arr.shape)
    return result


# ── Main ───────────────────────────────────────────────────────────────
def main() -> None:
    args = parse_args()
    if not os.path.exists(args.r_script):
        log.error("R executor not found: %s", args.r_script)
        sys.exit(1)
    if shutil.which(args.rscript_bin) is None:
        log.error("Rscript not found: %s", args.rscript_bin)
        sys.exit(1)
    help_cmd = [args.rscript_bin, args.r_script, "--help"]
    if args.rlib:
        help_cmd += ["--rlib", os.path.expanduser(args.rlib)]
    try:
        worker_help = subprocess.run(
            help_cmd,
            capture_output=True,
            text=True,
            timeout=60,
            check=False,
        )
    except (OSError, subprocess.TimeoutExpired) as exc:
        log.error("Cannot validate R worker fixed-A support: %s", exc)
        sys.exit(1)
    help_text = (worker_help.stdout or "") + (worker_help.stderr or "")
    if worker_help.returncode != 0 or "--fixedA" not in help_text:
        log.error(
            "R worker must support --fixedA for cell-subset Phase 2. "
            "Use the cogaps_worker.R supplied with this repository."
        )
        sys.exit(1)

    n_core = (
        args.n_core
        if args.n_core > 0
        else (psutil.cpu_count(logical=False) or 1)
    )
    t_start = time.time()

    # Stage 0: Load & Preprocess
    log.info("=== Stage 0: Load & Preprocess ===")
    D_csr, cell_barcodes = load_h5ad_to_csr(
        args.input, return_barcodes=True
    )
    phi = estimate_phi_empirical(D_csr)
    D_csr, phi, keep_mask = filter_outlier_genes(
        D_csr, phi, PHI_CAP_PERCENTILE
    )
    del phi
    N, M = D_csr.shape
    log.info("  After filter: %d genes x %d cells", N, M)

    with h5py.File(args.input, "r") as f:
        if "var" not in f:
            raise ValueError(
                f"{args.input}: missing /var group required for gene names"
            )
        raw_gene_names = _read_h5ad_index(f["var"])
    if raw_gene_names.shape[0] != keep_mask.shape[0]:
        raise ValueError(
            f"var has {raw_gene_names.shape[0]} gene names but X has "
            f"{keep_mask.shape[0]} gene rows; gene-axis alignment is invalid."
        )
    gene_names = raw_gene_names[keep_mask]

    broad_grid = list(args.broad_K)

    # Stage 1: Stable cell partitioning and checkpoint identity. The dedicated
    # directory prevents accidental reuse of legacy gene-subset checkpoints.
    inter = os.path.join(args.output, "intermediate_cell_subset")
    part_dir = os.path.join(inter, "partitions")
    runs_dir = os.path.join(inter, "cogaps_runs")
    os.makedirs(part_dir, exist_ok=True)
    os.makedirs(runs_dir, exist_ok=True)

    prelim_slots = max(
        1,
        (n_core - CORES_RESERVED) // max(1, args.nthreads_per_job),
    )
    existing_partition_count = _existing_partition_count(part_dir)
    if args.n_partitions > 0:
        n_partitions = args.n_partitions
        if (
            existing_partition_count
            and existing_partition_count != n_partitions
        ):
            raise RuntimeError(
                f"Configured n_partitions={n_partitions}, but found "
                f"{existing_partition_count} existing partition files."
            )
    elif existing_partition_count:
        n_partitions = existing_partition_count
        log.info(
            "  Reusing existing partition count: n_partitions=%d",
            n_partitions,
        )
    else:
        n_partitions = compute_n_partitions(
            M,
            len(broad_grid),
            prelim_slots,
        )

    cell_partitions = partition_cells(M, n_partitions, seed=args.seed)
    log.info(
        "=== Stage 1: %d stable cell subsets (~%d cells each) ===",
        n_partitions,
        M // n_partitions,
    )

    manifest_path = os.path.join(inter, "partition_manifest_cell_v2.json")
    validate_or_write_partition_manifest(
        manifest_path,
        cell_partitions,
        N,
        M,
        args.seed,
        part_dir,
    )

    part_mtx: Dict[int, str] = {}
    for p, cidx in enumerate(cell_partitions):
        path = os.path.join(part_dir, f"partition_{p}.mtx")
        if not os.path.exists(path):
            write_mtx_fixed(path, D_csr[:, cidx])
        else:
            found_shape = _matrix_market_shape(path)
            expected_shape = (N, len(cidx))
            if found_shape != expected_shape:
                raise RuntimeError(
                    f"Partition P={p} shape mismatch: found {found_shape}, "
                    f"expected {expected_shape}."
                )
        part_mtx[p] = path

    max_concurrent = max(
        1,
        (n_core - CORES_RESERVED) // max(1, args.nthreads_per_job),
    )

    metrics: Dict[int, Dict] = {}
    stitch_diags: Dict[int, Dict] = {}
    chiSq_traces: Dict[int, pd.DataFrame] = {}
    Asd_by_K: Dict[int, np.ndarray] = {}
    P_mean_by_K: Dict[int, np.ndarray] = {}

    # Stage 2: Broad sweep only
    try:
        run_phase1_grid(
            args,
            broad_grid,
            n_partitions,
            part_mtx,
            runs_dir,
            max_concurrent,
            "Stage 2: Phase 1 BROAD sweep",
        )
    except RuntimeError as exc:
        log.error("%s", exc)
        sys.exit(2)

    # Stage 3: Broad metrics and bracket selection
    log.info("=== Stage 3: Broad metrics and Fine bracket ===")
    collect_phase1_metrics(
        broad_grid,
        args,
        runs_dir,
        n_partitions,
        cell_partitions,
        M,
        D_csr,
        metrics,
        stitch_diags,
        chiSq_traces,
        Asd_by_K,
        P_mean_by_K,
    )
    broad_metrics = {K: metrics[K] for K in broad_grid}
    bracket = select_fine_bracket(broad_metrics, broad_grid)
    fine_grid = [int(k) for k in bracket["fine_K"]]
    log.info(
        "  Fine bracket selected: [%d, %d] -> %s (%s)",
        bracket["fine_low"],
        bracket["fine_high"],
        fine_grid,
        bracket["reason"],
    )

    # Stage 4: Fine sweep only inside the selected bracket
    try:
        run_phase1_grid(
            args,
            fine_grid,
            n_partitions,
            part_mtx,
            runs_dir,
            max_concurrent,
            "Stage 4: Phase 1 FINE sweep",
        )
    except RuntimeError as exc:
        log.error("%s", exc)
        sys.exit(2)

    collect_phase1_metrics(
        fine_grid,
        args,
        runs_dir,
        n_partitions,
        cell_partitions,
        M,
        D_csr,
        metrics,
        stitch_diags,
        chiSq_traces,
        Asd_by_K,
        P_mean_by_K,
    )

    if chiSq_traces:
        plot_chiSq_diagnostics(chiSq_traces, args.output)

    # Stage 5: Select K* from the continuous fine grid only
    log.info("=== Stage 5: K-selection within Fine grid ===")
    fine_metrics = {K: metrics[K] for K in fine_grid}
    fine_stitch_diags = {K: stitch_diags[K] for K in fine_grid}
    fine_P_mean = {K: P_mean_by_K[K] for K in fine_grid}
    selection = select_k_hmr_lite(
        fine_metrics,
        fine_stitch_diags,
        fine_P_mean,
    )
    K_star = int(selection["K_star"])
    boundary_audit = build_boundary_audit(
        K_star,
        fine_grid,
        args.search_K_min,
        args.search_K_max,
    )
    log.info("  K* = %d (method=%s)", K_star, selection["method"])
    if boundary_audit["at_global_search_upper_boundary"]:
        log.warning(
            "Selected K* equals the prespecified search_K_max=%d. Report this as "
            "an upper-bound selection rather than a demonstrated closed interior optimum.",
            args.search_K_max,
        )
    elif (
        boundary_audit["at_fine_lower_boundary"]
        or boundary_audit["at_fine_upper_boundary"]
    ):
        log.warning(
            "Selected K*=%d lies on the local Fine bracket boundary [%d, %d]. "
            "This is an audit flag, not an automatic failure.",
            K_star,
            boundary_audit["fine_low"],
            boundary_audit["fine_high"],
        )

    selected_pareto = selection["selected_K_pareto_status"]
    if selected_pareto["evaluable"] and selected_pareto["dominated"]:
        log.warning(
            "Pareto audit flag: selected K*=%d is dominated by %s. The audit does "
            "not alter the prespecified rank-aggregation selection or stop Phase 2.",
            K_star,
            selected_pareto["dominated_by"],
        )
    elif not selected_pareto["evaluable"]:
        log.warning(
            "Pareto audit is not evaluable for selected K*=%d because at least one "
            "raw criterion is undefined.",
            K_star,
        )

    # Save K-selection evidence immediately, before the expensive Phase 2 and
    # downstream biological annotation steps.
    k_selection_audit_path = write_k_selection_audit_csv(
        metrics,
        broad_grid,
        fine_grid,
        selection,
        boundary_audit,
        args.output,
    )

    # Stage 6: Phase 2 natively fixes the shared gene-loading matrix A.
    log.info(
        "=== Stage 6: Phase 2 fixed shared-gene-profile consensus for K* = %d ===",
        K_star,
    )
    pcr_p1 = {
        p: load_partition_run(
            job_prefix(runs_dir, K_star, p, args.seed, "PHASE1")
        )
        for p in range(n_partitions)
    }
    final_dir = os.path.join(args.output, f"K{K_star}")
    consensus_A_path = extract_consensus_A(
        pcr_p1,
        cell_partitions,
        K_star,
        final_dir,
    )

    jobs_p2 = [(K_star, p) for p in range(n_partitions)]
    todo_p2 = [
        (K, p)
        for K, p in jobs_p2
        if not job_complete(
            job_prefix(runs_dir, K, p, args.seed, "PHASE2")
        )
    ]
    failures_p2: List[Tuple[int, int, str]] = []
    if todo_p2:
        workers = max(1, min(max_concurrent, len(todo_p2)))
        with ThreadPoolExecutor(max_workers=workers) as pool:
            futures = {
                pool.submit(
                    run_job,
                    args,
                    part_mtx[p],
                    K_star,
                    p,
                    runs_dir,
                    args.job_timeout_h,
                    consensus_A_path,
                ): (K_star, p)
                for _, p in todo_p2
            }
            for future in as_completed(futures):
                K_failed, p_failed = futures[future]
                try:
                    future.result()
                    log.info(
                        "  Phase 2 done K=%d P=%d",
                        K_failed,
                        p_failed,
                    )
                except Exception as exc:  # noqa: BLE001
                    failures_p2.append(
                        (K_failed, p_failed, str(exc))
                    )
                    log.error(
                        "  Phase 2 K=%d P=%d failed: %s",
                        K_failed,
                        p_failed,
                        exc,
                    )

    missing_p2 = [
        (K_star, p)
        for p in range(n_partitions)
        if not job_complete(
            job_prefix(runs_dir, K_star, p, args.seed, "PHASE2")
        )
    ]
    if missing_p2:
        preview = ", ".join(f"K={K}/P={p}" for K, p in missing_p2)
        log.error(
            "Phase 2 incomplete; refusing partial assembly: %s",
            preview,
        )
        sys.exit(3)

    pcr_p2 = {
        p: load_partition_run(
            job_prefix(runs_dir, K_star, p, args.seed, "PHASE2")
        )
        for p in range(n_partitions)
    }
    for p in range(n_partitions):
        pcr_p2[p]["Asd_phase1"] = Asd_by_K[K_star]

    A_stitched, P_ref, Asd, Psd = stitch_partitions_phase2(
        pcr_p2,
        cell_partitions,
        M,
        K_star,
    )

    # Stage 7: Posterior outputs and patternMarkers
    log.info(
        "=== Stage 7: Posteriors + patternMarkers for K* = %d ===",
        K_star,
    )
    write_posteriors(
        A_stitched,
        P_ref,
        Asd,
        Psd,
        gene_names,
        cell_barcodes,
        K_star,
        final_dir,
    )
    pattern_support_path, pattern_top_cells_path = (
        write_pattern_cell_support_audit(
            P_ref,
            cell_barcodes,
            K_star,
            final_dir,
        )
    )
    run_patternmarkers_r(
        args,
        os.path.join(final_dir, "A_posterior_mean.csv"),
        os.path.join(final_dir, "P_posterior_mean.csv"),
        os.path.join(final_dir, "A_posterior_sd.csv"),
        os.path.join(final_dir, "P_posterior_sd.csv"),
        final_dir,
    )

    # Stage 8: Diagnostics and audit log
    log.info("=== Stage 8: Saving diagnostics ===")
    evaluated_K = sorted(set(broad_grid + fine_grid))
    report = {
        "build": "CELL_SUBSET_CONSENSUS_HMR_LITE_CORE_v20260726_5_1",
        "config": {
            "backend": "cogaps_r",
            "phase12": True,
            "broad_K": broad_grid,
            "search_K_min": args.search_K_min,
            "search_K_max": args.search_K_max,
            "fine_K": fine_grid,
            "evaluated_K": evaluated_K,
            "K_star": K_star,
            "seed": args.seed,
            "niter": args.niter,
            "nsnap": args.nsnap,
            "n_partitions": n_partitions,
            "partition_axis": "cells",
            "matrix_orientation": "genes_by_cell_subset",
            "partition_manifest": manifest_path,
        },
        "broad_bracket_selection": bracket,
        "metrics_phase1": {str(k): metrics[k] for k in evaluated_K},
        "fine_selection": selection,
        "boundary_audit": boundary_audit,
        "audit_outputs": {
            "k_selection_csv": k_selection_audit_path,
            "pattern_cell_support_csv": pattern_support_path,
            "pattern_top_cells_csv": pattern_top_cells_path,
        },
        "final_output_provenance": {
            "A_posterior_mean": "Aligned Phase 1 consensus gene loadings fixed natively in Phase 2",
            "A_posterior_sd": "Phase 1 aligned within-subset loading SD plus between-subset dispersion",
            "P_posterior_mean": "Phase 2 sample factors stitched across disjoint cell subsets",
            "P_posterior_sd": "Phase 2 native factor SD stitched across disjoint cell subsets",
            "A_fixed_in_phase2": True,
            "phase2_loading_sd_used": False,
            "phase2_factor_sd_used": True,
            "scope": "representation uncertainty input; not multi-seed or formal multi-chain convergence"
        },
        "stitch_phase1": {
            str(k): _stitch_diag_for_json(stitch_diags[k])
            for k in evaluated_K
        },
        "phase2_failures": [list(x) for x in failures_p2],
    }
    with open(
        os.path.join(args.output, "k_selection_log5.1_cell_subset.json"),
        "w",
        encoding="utf-8",
    ) as f:
        json.dump(report, f, indent=2, allow_nan=True)

    log.info(
        "=== Done: K* = %d, elapsed = %.1f h ===",
        K_star,
        (time.time() - t_start) / 3600,
    )


if __name__ == "__main__":
    main()
