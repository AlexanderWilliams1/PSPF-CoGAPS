#!/usr/bin/env Rscript
# Bootstrap the project-local renv before .Rprofile autoloading occurs.

expected_version <- "1.2.4"
source_url <- sprintf(
    "https://cloud.r-project.org/src/contrib/renv_%s.tar.gz",
    expected_version
)
expected_sha256 <- "e63c637dc785d55848d9dbc6c9599378103803efd47c1f3f1f82057c00575e8c"

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_arg) != 1L) {
    stop("Cannot locate bootstrap_option2_renv.R from Rscript arguments.")
}
script_path <- normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE)
project <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)

if (!file.exists(file.path(project, "renv.lock")) ||
    !file.exists(file.path(project, "renv", "activate.R"))) {
    stop("Run this script from a PSPF-CoGAPS checkout containing renv.lock and renv/activate.R.")
}
if (as.character(getRversion()) != "4.5.3") {
    stop("Option 2 requires R 4.5.3; found ", getRversion(), ".")
}

tarball <- file.path(tempdir(), sprintf("renv_%s.tar.gz", expected_version))
bootstrap_lib <- file.path(tempdir(), "pspf-cogaps-renv-bootstrap")
dir.create(bootstrap_lib, recursive = TRUE, showWarnings = FALSE)

download.file(source_url, tarball, mode = "wb", quiet = TRUE)
hash_output <- system2("sha256sum", tarball, stdout = TRUE, stderr = TRUE)
if (length(hash_output) == 0L) {
    stop("sha256sum did not produce an integrity result for ", tarball)
}
observed_sha256 <- strsplit(trimws(hash_output[[1L]]), "[[:space:]]+")[[1L]][1L]
if (!identical(tolower(observed_sha256), expected_sha256)) {
    stop(
        "renv bootstrap checksum mismatch: expected ", expected_sha256,
        ", observed ", observed_sha256, "."
    )
}

utils::install.packages(
    tarball,
    repos = NULL,
    type = "source",
    lib = bootstrap_lib,
    quiet = TRUE
)
.libPaths(c(bootstrap_lib, .libPaths()))
if (as.character(utils::packageVersion("renv")) != expected_version) {
    stop("Bootstrap renv version differs from expected ", expected_version, ".")
}

renv_paths <- get("paths", envir = asNamespace("renv"))
project_lib <- renv_paths[["library"]](project = project)
dir.create(project_lib, recursive = TRUE, showWarnings = FALSE)
utils::install.packages(
    tarball,
    repos = NULL,
    type = "source",
    lib = project_lib,
    quiet = TRUE
)

.libPaths(c(project_lib, .libPaths()))
if (as.character(utils::packageVersion("renv")) != expected_version) {
    stop("Project renv version differs from expected ", expected_version, ".")
}

renv::restore(
    project = project,
    library = project_lib,
    prompt = FALSE
)
renv::load(project = project)
status <- renv::status(project = project)
if (!isTRUE(status$synchronized)) {
    stop("renv restore completed without a synchronized project library.")
}
message("OPTION2_RENV_BOOTSTRAP_PASS: ", project_lib)
