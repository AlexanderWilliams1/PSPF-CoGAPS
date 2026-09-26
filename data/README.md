# Input data

Place the CoGAPS input file here as:

    data/cogaps_input.h5ad

The pipeline intentionally does not track study data in Git.

## Required layout

The loader used by this repository expects:

- /X: a non-negative expression matrix stored as genes x cells.
- /var: gene identifiers aligned to the rows of /X.
- /obs: cell identifiers aligned to the columns of /X.

This is not the conventional AnnData cells x genes orientation. Do not pass a
standard cells x genes H5AD directly without converting it to the layout above.

The study input used log2(CPM/10 + 1)-scale expression. The loader rejects
negative values, NaN values, and values above its sanity bound for that scale.
