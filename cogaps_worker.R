#!/usr/bin/env Rscript
# =====================================================================
# cogaps_worker2.3_cell_subset.R
# CoGAPS executor with Phase 1/2 + native Asd/Psd + chiSq log
# =====================================================================
# Phase 1: independent run per partition (default)
# Phase 2: fixed-A re-run via --fixedA for cell-subset consensus
# Backward compatibility: --fixedP remains supported for gene subsets
# Outputs: snapshot binaries + point estimates + native SD + chiSq trace
# =====================================================================

.parse_rlib <- function() {
    a <- commandArgs(trailingOnly = TRUE)
    i <- which(a == "--rlib")
    if (length(i) == 1 && i < length(a)) return(a[i + 1])
    NA_character_
}
.rlib <- .parse_rlib()
if (!is.na(.rlib) && nzchar(.rlib)) {
    .libPaths(c(path.expand(.rlib), .libPaths()))
}

suppressPackageStartupMessages({
    library(CoGAPS)
    library(optparse)
})

opt <- parse_args(OptionParser(option_list = list(
    make_option("--input",     type = "character"),
    make_option("--K",         type = "integer"),
    make_option("--partition", type = "integer", default = 0L),
    make_option("--seed",      type = "integer", default = 42L),
    make_option("--niter",     type = "integer", default = 50000L),
    make_option("--nsnap",     type = "integer", default = 50L),
    make_option("--phase",     type = "character", default = "sampling"),
    make_option("--threads",   type = "integer", default = 4L),
    make_option("--async",     type = "character", default = "TRUE"),
    make_option("--sparse",    type = "character", default = "TRUE"),
    make_option("--outdir",    type = "character"),
    make_option("--rlib",      type = "character", default = NA_character_),
    make_option(
        "--fixedA",
        type = "character",
        default = NA_character_,
        help = "Phase 2: path to consensus A CSV (genes x patterns)"
    ),
    make_option(
        "--fixedP",
        type = "character",
        default = NA_character_,
        help = "Legacy Phase 2: path to consensus P CSV (cells x patterns)"
    )
)))

as_bool <- function(x) {
    toupper(as.character(x)) %in% c("TRUE", "T", "1", "YES")
}
async <- as_bool(opt$async)
sparse <- as_bool(opt$sparse)
stopifnot(!is.null(opt$input), !is.null(opt$K), !is.null(opt$outdir))
if (!file.exists(opt$input)) stop("input not found: ", opt$input)
dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)

has_fixed_a <- !is.na(opt$fixedA) && nzchar(opt$fixedA)
has_fixed_p <- !is.na(opt$fixedP) && nzchar(opt$fixedP)
if (has_fixed_a && has_fixed_p) {
    stop("Specify only one of --fixedA or --fixedP.")
}
is_phase2 <- has_fixed_a || has_fixed_p
phase_label <- if (is_phase2) "PHASE2" else "PHASE1"

prefix <- file.path(
    opt$outdir,
    sprintf(
        "cogaps_%s_K%d_P%d_seed%d",
        phase_label,
        opt$K,
        opt$partition,
        opt$seed
    )
)

cat(sprintf(
    paste0(
        "[worker] %s | CoGAPS %s | K=%d P=%d seed=%d ",
        "niter=%d nsnap=%d async=%s sparse=%s threads=%d\n"
    ),
    phase_label,
    as.character(packageVersion("CoGAPS")),
    opt$K,
    opt$partition,
    opt$seed,
    opt$niter,
    opt$nsnap,
    async,
    sparse,
    opt$threads
))

# ---- parameters --------------------------------------------------------
params <- CogapsParams(nPatterns = opt$K)
params <- setParam(params, "nIterations", opt$niter)
params <- setParam(params, "seed", opt$seed)
params <- setParam(params, "sparseOptimization", sparse)

# ---- Phase 2: load and fix the requested consensus matrix -------------
fixed_path <- NA_character_
fixed_matrix_name <- NA_character_
if (is_phase2) {
    fixed_path <- if (has_fixed_a) opt$fixedA else opt$fixedP
    fixed_matrix_name <- if (has_fixed_a) "A" else "P"
    if (!file.exists(fixed_path)) {
        stop("fixed", fixed_matrix_name, " not found: ", fixed_path)
    }

    fixed_df <- read.csv(
        fixed_path,
        row.names = 1L,
        check.names = FALSE
    )
    fixed_matrix <- as.matrix(fixed_df)
    n_patterns_fixed <- ncol(fixed_matrix)
    if (n_patterns_fixed != opt$K) {
        stop(sprintf(
            "fixed%s has %d patterns but --K=%d",
            fixed_matrix_name,
            n_patterns_fixed,
            opt$K
        ))
    }
    if (any(!is.finite(fixed_matrix)) || any(fixed_matrix < 0)) {
        stop("fixed", fixed_matrix_name, " contains invalid values.")
    }

    cat(sprintf(
        "[worker] Phase 2: fixing %s (%d rows x %d patterns) from %s\n",
        fixed_matrix_name,
        nrow(fixed_matrix),
        n_patterns_fixed,
        fixed_path
    ))
    params <- setFixedPatterns(
        params,
        fixed_matrix,
        whichMatrixFixed = fixed_matrix_name
    )
}

# ---- run with message capture for chiSq -------------------------------
t0 <- proc.time()[["elapsed"]]

# Parsing diagnostics must never invalidate an otherwise completed fit.
msg_lines <- character(0)
msg_con <- textConnection("msg_lines", "w", local = TRUE)
out_sink0 <- sink.number(type = "output")
msg_sink0 <- sink.number(type = "message")
sink(msg_con, type = "message")
sink(msg_con, type = "output")

cogaps_error <- NULL
res <- tryCatch(
    CoGAPS(
        opt$input,
        params,
        nThreads = opt$threads,
        asynchronousUpdates = async,
        nSnapshots = opt$nsnap,
        snapshotPhase = opt$phase,
        outputFrequency = max(1L, as.integer(opt$niter / 20L)),
        messages = TRUE
    ),
    error = function(e) {
        cogaps_error <<- e
        NULL
    },
    finally = {
        while (sink.number(type = "message") > msg_sink0) {
            sink(type = "message")
        }
        while (sink.number(type = "output") > out_sink0) {
            sink(type = "output")
        }
        close(msg_con)
    }
)

elapsed <- proc.time()[["elapsed"]] - t0

raw_log_path <- paste0(prefix, "_chiSq_raw_log.txt")
writeLines(msg_lines, raw_log_path)

if (is.null(res)) {
    stop(sprintf(
        "CoGAPS failed after %.1f s: %s; raw log: %s",
        elapsed,
        conditionMessage(cogaps_error),
        raw_log_path
    ))
}
cat(sprintf("[worker] CoGAPS finished in %.1f s\n", elapsed))

# ---- parse chiSq from captured messages -------------------------------
# Preserve the actual phase so repeated phase-local iteration numbers are not
# silently collapsed.
parse_chisq_messages <- function(lines) {
    number <- paste0(
        "[-+]?(?:[0-9]+(?:,[0-9]{3})*|[0-9]*\\.[0-9]+)",
        "(?:[eE][-+]?[0-9]+)?"
    )
    patterns <- c(
        paste0(
            "(?i)\\b([0-9]+(?:,[0-9]{3})*)\\s+of\\s+",
            "[0-9]+(?:,[0-9]{3})*.*?ChiSq\\s*[:=]\\s*(",
            number,
            ")"
        ),
        paste0(
            "(?i)Iteration\\s*[:=]?\\s*([0-9]+(?:,[0-9]{3})*)",
            ".*?ChiSq\\s*[:=]\\s*(",
            number,
            ")"
        )
    )

    current_phase <- "unknown"
    rows <- list()
    for (line in lines) {
        if (grepl("equilibration", line, ignore.case = TRUE)) {
            current_phase <- "equilibration"
        }
        if (grepl("sampling", line, ignore.case = TRUE)) {
            current_phase <- "sampling"
        }
        for (pat in patterns) {
            hit <- tryCatch(
                regmatches(line, regexec(pat, line, perl = TRUE)),
                error = function(e) list(character(0))
            )
            if (length(hit) == 1L && length(hit[[1L]]) >= 3L) {
                iter <- suppressWarnings(as.integer(
                    gsub(",", "", hit[[1L]][2L], fixed = TRUE)
                ))
                chisq <- suppressWarnings(as.numeric(
                    gsub(",", "", hit[[1L]][3L], fixed = TRUE)
                ))
                if (!is.na(iter) && is.finite(chisq)) {
                    rows[[length(rows) + 1L]] <- data.frame(
                        phase = current_phase,
                        phase_iteration = iter,
                        chiSq = chisq,
                        stringsAsFactors = FALSE
                    )
                    break
                }
            }
        }
    }
    if (length(rows) == 0L) {
        return(data.frame(
            phase = character(0),
            phase_iteration = integer(0),
            global_iteration = integer(0),
            chiSq = numeric(0)
        ))
    }
    out <- unique(do.call(rbind, rows))
    phase_order <- c("equilibration", "sampling", "unknown")
    out$phase <- factor(out$phase, levels = phase_order)
    out <- out[order(out$phase, out$phase_iteration), , drop = FALSE]
    offsets <- c(equilibration = 0L, sampling = 0L, unknown = 0L)
    eq <- out$phase == "equilibration"
    if (any(eq)) offsets["sampling"] <- max(out$phase_iteration[eq])
    sm <- out$phase == "sampling"
    offsets["unknown"] <- offsets["sampling"] +
        if (any(sm)) max(out$phase_iteration[sm]) else 0L
    out$global_iteration <- out$phase_iteration +
        offsets[as.character(out$phase)]
    out$phase <- as.character(out$phase)
    out[, c("phase", "phase_iteration", "global_iteration", "chiSq")]
}

chiSq_trace <- tryCatch(
    parse_chisq_messages(msg_lines),
    error = function(e) {
        cat(sprintf(
            "[worker] WARNING: chiSq parser error ignored: %s\n",
            conditionMessage(e)
        ))
        data.frame(
            phase = character(0),
            phase_iteration = integer(0),
            global_iteration = integer(0),
            chiSq = numeric(0)
        )
    }
)

chiSq_path <- paste0(prefix, "_chiSq_trace.txt")
if (nrow(chiSq_trace) > 0L) {
    write.table(
        chiSq_trace,
        chiSq_path,
        row.names = FALSE,
        sep = "\t",
        quote = FALSE
    )
    cat(sprintf(
        "[worker] chiSq trace: %d points -> %s\n",
        nrow(chiSq_trace),
        chiSq_path
    ))
} else {
    writeLines(
        "phase\tphase_iteration\tglobal_iteration\tchiSq",
        chiSq_path
    )
    cat(sprintf(
        "[worker] WARNING: no chiSq points parsed; raw log preserved: %s\n",
        raw_log_path
    ))
}

# ---- point estimates + native Asd/Psd ---------------------------------
A_point <- as.matrix(getFeatureLoadings(res))
P_point <- as.matrix(getSampleFactors(res))
N <- nrow(A_point)
K <- ncol(A_point)
M <- nrow(P_point)
cat(sprintf(
    "[worker] A=%d x %d   P=%d x %d\n",
    N,
    K,
    M,
    K
))

Asd <- as.matrix(res@loadingStdDev)
Psd <- as.matrix(res@factorStdDev)
cat(sprintf(
    "[worker] Asd=%d x %d   Psd=%d x %d\n",
    nrow(Asd),
    ncol(Asd),
    nrow(Psd),
    ncol(Psd)
))

# ---- snapshots --------------------------------------------------------
md <- res@metadata
detect_key <- function(names_vec, which) {
    cand <- c(
        paste0("samplingSnapshots", which),
        paste0("equilibrationSnapshots", which)
    )
    hit <- cand[cand %in% names_vec]
    if (length(hit) >= 1) return(hit[1])
    fuzzy <- names_vec[
        grepl("napshot", names_vec) & grepl(which, names_vec)
    ]
    if (length(fuzzy) >= 1) return(fuzzy[1])
    NA_character_
}
keyA <- detect_key(names(md), "A")
keyP <- detect_key(names(md), "P")
if (is.na(keyA) || is.na(keyP)) {
    stop(
        "no snapshot payload in metadata. Keys: ",
        paste(names(md), collapse = ", ")
    )
}

to_3d <- function(raw, nr, nc) {
    if (is.list(raw)) {
        nS <- length(raw)
        if (nS == 0) stop("snapshot list empty")
        out <- array(0.0, dim = c(nS, nr, nc))
        for (s in seq_len(nS)) {
            Ms <- as.matrix(raw[[s]])
            if (!all(dim(Ms) == c(nr, nc))) {
                stop(sprintf(
                    "snapshot %d dim %s != %d x %d",
                    s,
                    paste(dim(Ms), collapse = "x"),
                    nr,
                    nc
                ))
            }
            out[s, , ] <- Ms
        }
        return(out)
    }
    if (is.array(raw)) {
        d <- dim(raw)
        if (length(d) != 3L) {
            stop("snapshot array must be 3D; got ", paste(d, collapse = "x"))
        }
        candidates <- list(
            c(1L, 2L, 3L),
            c(3L, 1L, 2L),
            c(2L, 1L, 3L),
            c(1L, 3L, 2L),
            c(2L, 3L, 1L),
            c(3L, 2L, 1L)
        )
        valid <- Filter(
            function(perm) d[perm[2L]] == nr && d[perm[3L]] == nc,
            candidates
        )
        if (length(valid) == 0L) {
            stop(
                "cannot map snapshot array dim ",
                paste(d, collapse = "x"),
                " to rows=",
                nr,
                " cols=",
                nc
            )
        }
        if (length(valid) > 1L) {
            cat(
                "[worker] WARNING: ambiguous snapshot axes; using ",
                paste(valid[[1L]], collapse = ","),
                "\n",
                sep = ""
            )
        }
        return(aperm(raw, valid[[1L]]))
    }
    stop("unrecognised snapshot class: ", paste(class(raw), collapse = "/"))
}

A_snap <- to_3d(md[[keyA]], N, K)
P_snap <- to_3d(md[[keyP]], M, K)
nSnap <- dim(A_snap)[1]
if (dim(P_snap)[1] != nSnap) {
    stop(
        "A/P snapshot counts differ: ",
        nSnap,
        " vs ",
        dim(P_snap)[1]
    )
}
cat(sprintf(
    "[worker] snapshots: A=(%d,%d,%d) P=(%d,%d,%d)\n",
    dim(A_snap)[1],
    dim(A_snap)[2],
    dim(A_snap)[3],
    dim(P_snap)[1],
    dim(P_snap)[2],
    dim(P_snap)[3]
))

# ---- write outputs ----------------------------------------------------
write_bin <- function(arr, pfx) {
    con <- file(paste0(pfx, ".bin"), "wb")
    writeBin(as.double(arr), con)
    close(con)
    writeLines(
        paste(dim(arr), collapse = ","),
        paste0(pfx, ".shape")
    )
}
write_bin(A_snap, paste0(prefix, "_A_samples"))
write_bin(P_snap, paste0(prefix, "_P_samples"))

write.csv(A_point, paste0(prefix, "_A_point.csv"))
write.csv(P_point, paste0(prefix, "_P_point.csv"))
write.csv(Asd, paste0(prefix, "_A_sd.csv"))
write.csv(Psd, paste0(prefix, "_P_sd.csv"))

meta <- list(
    cogaps_version = as.character(packageVersion("CoGAPS")),
    phase = phase_label,
    K = opt$K,
    partition = opt$partition,
    seed = opt$seed,
    nIterations = opt$niter,
    nSnapshots_requested = opt$nsnap,
    nSnapshots_returned = nSnap,
    snapshotPhase = opt$phase,
    asynchronousUpdates = async,
    sparseOptimization = sparse,
    nThreads = opt$threads,
    N_genes = N,
    M_cells = M,
    snap_key_A = keyA,
    snap_key_P = keyP,
    meanChiSq = tryCatch(
        getMeanChiSq(res),
        error = function(e) NA_real_
    ),
    elapsed_sec = elapsed,
    whichMatrixFixed = fixed_matrix_name,
    fixedA = if (has_fixed_a) opt$fixedA else NA_character_,
    fixedP = if (has_fixed_p) opt$fixedP else NA_character_,
    chiSq_points_parsed = nrow(chiSq_trace),
    chiSq_has_phase_labels = any(chiSq_trace$phase != "unknown"),
    uncertainty_A = if (has_fixed_a) {
        "fixed A; Phase-1 consensus uncertainty is retained downstream"
    } else {
        "native loadingStdDev for this partition run"
    },
    uncertainty_P = if (has_fixed_p) {
        "fixed P; do not interpret native factor SD as Phase-2 uncertainty"
    } else {
        "native factorStdDev for this partition run"
    }
)

json_scalar <- function(v) {
    if (length(v) != 1L || is.na(v)) return("null")
    if (is.logical(v)) return(tolower(as.character(v)))
    if (is.numeric(v)) {
        if (!is.finite(v)) return("null")
        return(format(v, scientific = FALSE, trim = TRUE, digits = 17L))
    }
    escaped <- gsub("\\\\", "\\\\\\\\", as.character(v))
    escaped <- gsub('"', '\\\\"', escaped, fixed = TRUE)
    paste0('"', escaped, '"')
}
kv <- paste0(
    '  "',
    names(meta),
    '": ',
    vapply(meta, json_scalar, character(1)),
    collapse = ",\n"
)
writeLines(
    paste0("{\n", kv, "\n}\n"),
    paste0(prefix, "_meta.json")
)

cat(sprintf("[worker] wrote prefix: %s\n[worker] DONE\n", prefix))
