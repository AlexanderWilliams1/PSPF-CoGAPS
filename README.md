# PSPF-CoGAPS

CoGAPS HMR-lite code used to generate the expression representation for the
PSPF workflow. The repository contains the executable analysis code and
configuration, but does not include study input data or generated outputs.

## Repository structure

~~~text
PSPF-CoGAPS/
├── README.md                 # Installation, input contract, and usage
├── requirements.txt         # Python dependencies
├── cogaps_config.json        # Main pipeline configuration
├── main_cogaps.py            # HMR-lite controller and posterior assembly
├── cogaps_worker.R           # CoGAPS Phase 1 and Phase 2 worker
├── run_patternmarkers.R      # PatternMarkers annotation
├── run_cogaps.sh             # Optional tmux/Apptainer launcher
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

If the repository is private, authenticate with GitHub first, for example with
GitHub CLI:

~~~bash
gh auth login
gh repo clone AlexanderWilliams1/PSPF-CoGAPS
cd PSPF-CoGAPS
~~~

To fetch later updates:

~~~bash
git pull
~~~

## Software requirements

The pipeline requires Python 3, R, and Rscript. The optional launcher also
requires tmux. Apptainer is optional.

Create a Python environment and install the Python dependencies:

~~~bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
~~~

Install the required R packages:

~~~r
install.packages("BiocManager")
BiocManager::install("CoGAPS")
install.packages("optparse")
~~~

The repository does not pin package versions because the uploaded source did not
contain a recorded environment lockfile. For exact study reproduction, use the
package versions recorded with the analysis environment when those are
available.

## Input contract

Place the input at the default path:

~~~text
data/cogaps_input.h5ad
~~~

The loader in main_cogaps.py expects a specific HDF5/AnnData-like layout, which is processed by [data_preprocess_for_PSPF](https://github.com/AlexanderWilliams1/data_preprocess_for_PSPF "View that repository" ):

- /X must contain a non-negative genes x cells matrix.
- /var must contain one gene identifier per row of /X.
- /obs must contain one cell identifier per column of /X.
- NaN and negative expression values are rejected.
- The study matrix used log2(CPM/10 + 1)-scale expression, and the loader uses a
  corresponding upper-bound sanity check.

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

The parallel section contains the compute settings used for the configured run,
including a high CPU and memory allowance. Adjust n_core, max_mem_gb,
nthreads_per_job, and n_partitions for the machine on which the analysis will
run. These settings control execution resources; they are not input data.

## Run

The most direct invocation is:

~~~bash
python3 main_cogaps.py --config cogaps_config.json
~~~

The pipeline writes generated files under:

~~~text
results/
~~~

Intermediate cell-subset checkpoints are stored beneath the output directory so
an interrupted run can reuse compatible completed work.

## Optional tmux launcher

The launcher keeps a long run alive after an SSH disconnect:

~~~bash
chmod +x run_cogaps.sh
./run_cogaps.sh
~~~

Useful commands are:

~~~bash
./run_cogaps.sh status
./run_cogaps.sh attach
./run_cogaps.sh log
./run_cogaps.sh stop
~~~

By default the launcher uses the system Python and R installations. To run
inside an existing Apptainer image, provide the image path explicitly:

~~~bash
APPTAINER_IMAGE=/path/to/cogaps.sif ./run_cogaps.sh
~~~

The author recommend users should modify this to their real-world runtime path.

## Main outputs

After K selection and Phase 2 fitting, the pipeline writes posterior summaries
and audit files under results, including the A and P posterior means and
standard deviations and PatternMarkers outputs. Large generated files and
intermediate checkpoints are intentionally excluded from Git.

## Reproducibility note

Algorithmic settings in cogaps_config.json, including the random seed, K search,
CoGAPS iterations, snapshots, and partition configuration, are kept separate
from machine-specific paths. Users should change paths and resource settings
without altering the analysis code.
