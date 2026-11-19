# PSPF-CoGAPS

CoGAPS HMR-lite code used to generate the expression representation for the
PSPF workflow. The repository contains the executable analysis code and
configuration, but does not include study input data or generated outputs.

## Repository structure

~~~text
PSPF-CoGAPS/
├── README.md                 # Installation, input contract, and usage
├── .Rprofile                 # Activates the project-local renv library
├── requirements.txt         # Pinned Python dependencies
├── renv.lock                # Pinned R dependency environment
├── renv/
│   ├── activate.R            # renv 1.2.4 project autoloader
│   └── .gitignore            # Ignores local renv runtime state
├── cogaps_config.json        # Main pipeline configuration
├── main_cogaps.py            # HMR-lite controller and posterior assembly
├── cogaps_worker.R           # CoGAPS Phase 1 and Phase 2 worker
├── run_patternmarkers.R      # PatternMarkers annotation
├── run_cogaps.sh             # Explicit native/Apptainer tmux launcher
├── scripts/
│   └── bootstrap_option2_renv.R
│                              # Verified project-local renv bootstrap
├── data/
│   └── README.md             # Input-data layout; study data are not tracked
└── results/
    └── .gitkeep              # Placeholder; generated outputs are not tracked
~~~

No generated CoGAPS output is committed to the repository. Running the pipeline
creates the configured output directory locally.

## Workflow

~~~text
cogaps_input.h5ad
        |
        v
main_cogaps.py
        |
        +-- load and validate genes x cells expression matrix
        |
        +-- partition cells
        |
        +-- Broad K scan
        |       |
        |       +-- cogaps_worker.R: independent Phase 1 fits
        |
        +-- data-driven Fine K sweep
        |       |
        |       +-- cogaps_worker.R: Phase 1 fits
        |
        +-- select K*
        |
        +-- align subset loadings and construct consensus A
        |
        +-- cogaps_worker.R: Phase 2 fixed-A fits at K*
        |
        +-- assemble posterior A/P mean and SD
        |
        +-- run_patternmarkers.R
        |
        v
results/
~~~

The partitions are subsets of cells from one supplied input matrix. The workflow
does not merge multiple cohorts into a single CoGAPS output.

## Clone the repository

~~~bash
git clone https://github.com/AlexanderWilliams1/PSPF-CoGAPS.git
cd PSPF-CoGAPS
~~~

To fetch later updates:

~~~bash
git pull
~~~

## Software requirements

Choose one execution mode before installing or launching:

- **Option 1 / Apptainer:** Apptainer and the archived SIF; Python and R are
  supplied by the image.
- **Option 2 / native:** Python 3.12.13, R 4.5.3 (including `Rscript`), and
  the system build prerequisites below.
- **tmux:** only when using `run_cogaps.sh`.

`run_cogaps.sh` defaults to `RUN_MODE=native`. For Option 1, set
`RUN_MODE=apptainer` and use `APPTAINER_IMAGE` to specify the SIF path.
Leave `APPTAINER_IMAGE` unset for Option 2.

## Environment setup

Two setup options are provided. For the closest reproduction of the study environment, we recommend using the archived Apptainer image.

### Option 1: Pre-built Apptainer image (preferred)

A pre-built Apptainer image containing the study environment is archived on Zenodo:

[PSPF-CoGAPS Apptainer image](https://doi.org/10.5281/zenodo.22985741)

This is the preferred option for reproducing the complete software environment used in the study.

The image can be downloaded directly from the Zenodo record. For example:

```bash
curl -L "DIRECT_ZENODO_SIF_URL" -o PSPF-CoGAPS.sif
```

or:

```bash
wget -O PSPF-CoGAPS.sif "DIRECT_ZENODO_SIF_URL"
```

After downloading, the image can be inspected with:

```bash
apptainer inspect PSPF-CoGAPS.sif
```

and used to run commands in the archived environment, for example:

```bash
apptainer exec PSPF-CoGAPS.sif python --version
apptainer exec PSPF-CoGAPS.sif Rscript --version
```

For automated or agent-based reproduction, use this archived image in preference to reconstructing the environment manually.

#### Run with the archived image

Use the explicit Apptainer mode:

```bash
chmod +x run_cogaps.sh
RUN_MODE=apptainer \
APPTAINER_IMAGE=/absolute/path/to/PSPF-CoGAPS.sif \
./run_cogaps.sh
```

This mode runs Python and R from the SIF. It intentionally does not activate
the checkout's `.venv` or project `renv` library; the launcher supplies a
private writable container home and uses the image's frozen R library.

### Option 2: Manual environment setup

This is the native execution mode: it reconstructs the language-level
dependencies used by the pipeline and then runs them without setting
`APPTAINER_IMAGE`. The archived Apptainer image remains the reference for the
complete study environment, including operating-system libraries.

The package closure below was clean-room restored using the archived image's
validated interpreter versions. It does not by itself prove installation of R
and Python from a blank operating-system image; provision those exact
interpreters before continuing.

#### Prerequisites

The validated study environment uses:

- Python 3.12.13
- R 4.5.3
- Bioconductor 3.22

Installing the locked R packages from source requires a working C/C++ build
toolchain and `make`. The clean-room restoration also required CMake and libuv
development support. On Ubuntu 24.04, install:

```bash
sudo apt-get update
sudo apt-get install -y \
    build-essential \
    cmake \
    libuv1-dev \
    tmux
```

The Ubuntu package manager resolves the corresponding libuv runtime dependency.

Check the interpreter versions before installing the language-level
dependencies:

```bash
python3 -c 'import sys; assert sys.version_info[:3] == (3, 12, 13), sys.version'
Rscript -e 'stopifnot(as.character(getRversion()) == "4.5.3")'
```

#### Python environment

Python package versions are pinned in `requirements.txt`.

From the repository root:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m pip check
```

#### R environment

R package versions in `renv.lock` were derived from the archived study
Apptainer image. The lockfile records the direct R dependencies required by
this pipeline and their recursive `Depends`, `Imports`, and `LinkingTo`
dependencies.

The tracked `.Rprofile` sources `renv/activate.R` automatically whenever
R starts from the project root. A cold checkout must bootstrap the project
`renv` before ordinary R startup, so run the tracked bootstrap script with
`--vanilla`:

```bash
Rscript --vanilla scripts/bootstrap_option2_renv.R
```

The script downloads exactly `renv 1.2.4`, verifies its SHA-256, installs it
into the platform-specific project library, restores the lockfile into that
library, and checks `renv::status()`. It does not edit `renv.lock` or
`renv/activate.R`. Success ends with `OPTION2_RENV_BOOTSTRAP_PASS`.

CoGAPS 3.30.0 lists `Rcpp`, `BH`, and `testthat` under `LinkingTo`. Although
`testthat` is also listed under `Suggests`, it is required when this version
of CoGAPS is built from source. Its recursive dependencies are already
recorded in `renv.lock`; missing packages should not be replaced with
unpinned current versions.

Verify the restored versions:

```bash
Rscript -e 'stopifnot(
  as.character(getRversion()) == "4.5.3",
  as.character(BiocManager::version()) == "3.22",
  as.character(packageVersion("CoGAPS")) == "3.30.0"
)'
```

Then verify that the required packages load and that the restored project is
consistent:

```bash
Rscript -e '
suppressPackageStartupMessages(library(CoGAPS))
suppressPackageStartupMessages(library(optparse))
renv::status()
'
```

A successful restoration should complete without package-version mismatches,
and `renv::status()` should report:

```text
No issues found -- the project is in a consistent state.
```

The archived study environment used R 4.5.3, Bioconductor 3.22, and CoGAPS
3.30.0. The dependency lockfile was generated from the archived R library and
validated by clean-room restoration against the image-derived dependency
closure.

#### Troubleshooting

If the default Bioconductor server is inaccessible, use a mirror that provides
the same Bioconductor 3.22 release and rerun `renv::restore()`. Set the mirror
for that R session with `options(BioC_mirror = "<mirror-base-URL>")` before
calling `renv::restore()`. Do not replace the locked Bioconductor release with
the current Bioconductor release.

In some restricted container environments, process-management packages such as
`processx` may fail because of `/proc` or PID-namespace restrictions rather
than because of an R-package dependency problem. In that case, perform the
manual restoration on a normal host environment or use the archived Apptainer
image. Container-specific workarounds are not part of the standard installation
procedure.

## Input contract

Place the input at the default path:

~~~text
data/cogaps_input.h5ad
~~~

For the manuscript cohorts, generate this file with
[data_preprocess_for_PSPF](https://github.com/AlexanderWilliams1/data_preprocess_for_PSPF "View that repository" )
and copy or link the corresponding
`output/<cohort>/cogaps_input.h5ad` to the configured input path.

The loader in main_cogaps.py expects the HDF5/AnnData-like layout produced by
that preprocessing workflow:

- /X must contain a non-negative genes x cells matrix. Sparse /X is expected to follow the CSR layout used by AnnData (`encoding-type = "csr_matrix"`).
- /var must contain one gene identifier per row of /X.
- /obs must contain one cell identifier per column of /X.
- NaN and negative expression values are rejected.
- The study matrix uses log1p(CPT10k) expression generated by the preprocessing
  workflow after top-3,000 deviance-gene selection.
- Before CoGAPS fitting, empirical across-cell variance is estimated for each
  supplied gene, and genes above the 99th percentile are excluded. Genes equal
  to the percentile threshold are retained.
- The loader applies an upper-bound sanity guard for the expected log1p(CPT10k)
  input scale.

Important: conventional AnnData stores X as cells x genes. This pipeline expects
the opposite orientation and validates /var against rows and /obs against
columns. Convert the file before running if necessary.

Study data should remain outside Git history. The data directory is ignored
except for its README.

## Configuration

The default configuration is cogaps_config.json. Its portable paths are:

~~~json
{
  "paths": {
    "input": "./data/cogaps_input.h5ad",
    "output": "./results"
  }
}
~~~

The interop.rlib field is empty by default, so R uses the normal library search
path. Set it only when a custom R package library is required.

The `parallel` section separates execution-resource settings from an analytical
partitioning setting. `n_core` and `nthreads_per_job` control execution
resources. The tracked generic configuration uses `n_core = 0`, which uses the
detected physical-core count; set a positive value when an explicit local or
scheduler allocation should be respected. `n_partitions` determines how cells
are divided into independent CoGAPS subsets before alignment and consensus
construction, so changing it can change the fitted representation and should not
be treated as a hardware-only setting.

The tracked `cogaps_config.json` is a generic example with `n_partitions = 12`.
The manuscript analyses used the following frozen partition counts:

| Cohort | n_partitions |
| --- | ---: |
| Wu 2021 | 12 |
| Pal 2021 | 22 |
| Bassez 2021 | 12 |

To reproduce a manuscript cohort, set `n_partitions` to the corresponding
frozen value above before running the pipeline. In particular, Pal 2021 uses
`n_partitions = 22`, not the generic default of 12. Use a separate output
directory for each cohort.

The frozen Broad-K anchors used for the study were `[3, 6, 9, 12]`, spanning the
prespecified search range from 3 to 12.

## Run

After completing Option 2, invoke the restored project Python explicitly:

~~~bash
./.venv/bin/python main_cogaps.py --config cogaps_config.json
~~~

To launch with the archived image, use the [Option 1 launcher command](#run-with-the-archived-image),
which sets both `RUN_MODE=apptainer` and `APPTAINER_IMAGE`.

The pipeline writes generated files under:

~~~text
results/
~~~

Intermediate cell-subset checkpoints are stored beneath the output directory so
an interrupted run can resume completed work from the same input and analytical
configuration. When the input matrix or analytical settings change, use a fresh
output directory or remove the previous output before running again. Do not reuse
checkpoints across different inputs or analytical configurations.

## Optional tmux launcher

The launcher keeps a long run alive after an SSH disconnect. It has two
explicit, mutually exclusive modes.

For Option 2, after the native environment has been restored:

~~~bash
chmod +x run_cogaps.sh
./run_cogaps.sh
~~~

This defaults to `RUN_MODE=native`, `./.venv/bin/python`, and `Rscript`
from the current PATH. If R is installed at a non-default location, provide it
explicitly:

~~~bash
RSCRIPT_BIN=/absolute/path/to/Rscript ./run_cogaps.sh
~~~

For Option 1, use the archived image explicitly:

~~~bash
RUN_MODE=apptainer \
APPTAINER_IMAGE=/absolute/path/to/PSPF-CoGAPS.sif \
./run_cogaps.sh
~~~

The container mode creates `.apptainer-home/` inside the checkout for
container-private runtime state and disables the project `renv` autoloader,
so it uses the SIF's frozen R library. Do not set `APPTAINER_IMAGE` in native
mode.

For these commands, use the same launcher environment as at startup. For
Apptainer, keep both `RUN_MODE=apptainer` and `APPTAINER_IMAGE` set.

~~~bash
./run_cogaps.sh status
./run_cogaps.sh attach
./run_cogaps.sh log
./run_cogaps.sh stop
~~~

## Main outputs

After K selection and Phase 2 fitting, the pipeline writes posterior summaries
and audit files under results, including the A and P posterior means and
standard deviations and PatternMarkers outputs. Large generated files and
intermediate checkpoints are intentionally excluded from Git.

## Reproducibility note

Algorithmic settings in `cogaps_config.json`, including the random seed, K
search, CoGAPS iterations, snapshots, and partition configuration, are kept
separate from machine-specific paths. Paths and execution-resource settings can
be adapted to the local machine, whereas analytical settings such as
`n_partitions` should be changed only when intentionally defining a different
analysis configuration.
