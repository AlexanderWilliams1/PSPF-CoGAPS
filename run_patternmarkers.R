#!/usr/bin/env Rscript
# =====================================================================
# run_patternmarkers4_core.R  --  patternMarkers(cut) annotation only
# =====================================================================
# Inputs: A_mean.csv, P_mean.csv, A_sd.csv, P_sd.csv
# Outputs: marker genes, scores, ranks, summary, and descriptive activity
# =====================================================================

.parse_rlib <- function() {
  a <- commandArgs(trailingOnly = TRUE)
  i <- which(a == "--rlib")
  if (length(i) == 1L && i < length(a)) return(a[i + 1L])
  NA_character_
}
.rlib <- .parse_rlib()
if (!is.na(.rlib) && nzchar(.rlib))
  .libPaths(c(path.expand(.rlib), .libPaths()))

suppressPackageStartupMessages({
  library(CoGAPS)
  library(optparse)
})

opt <- parse_args(OptionParser(option_list = list(
  make_option("--input",   type = "character", help = "A_posterior_mean.csv"),
  make_option("--pmatrix",  type = "character", help = "P_posterior_mean.csv"),
  make_option("--asd",      type = "character", default = NA_character_,
              help = "A_posterior_sd.csv (genes x K)"),
  make_option("--psd",      type = "character", default = NA_character_,
              help = "P_posterior_sd.csv (cells x K)"),
  make_option("--outdir",  type = "character", help = "Output directory"),
  make_option("--rlib",    type = "character", default = NA_character_)
)))

stopifnot(!is.null(opt$input), !is.null(opt$pmatrix), !is.null(opt$outdir))
if (!file.exists(opt$input))  stop("[patternMarkers] input not found: ", opt$input)
if (!file.exists(opt$pmatrix)) stop("[patternMarkers] pmatrix not found: ", opt$pmatrix)
dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)

# ---- load matrices -------------------------------------------------------
cat(sprintf("[patternMarkers] reading A=%s  P=%s\n", opt$input, opt$pmatrix))
A_df <- read.csv(opt$input,  row.names = 1L, check.names = FALSE)
P_df <- read.csv(opt$pmatrix, row.names = 1L, check.names = FALSE)
A    <- as.matrix(A_df)
P    <- as.matrix(P_df)
N    <- nrow(A)
K    <- ncol(A)
M    <- nrow(P)
cat(sprintf("[patternMarkers] A: %d genes x %d patterns\n", N, K))
cat(sprintf("[patternMarkers] P: %d cells  x %d patterns\n", M, K))

# ---- load Asd / Psd ------------------------------------------------------
Asd <- matrix(0, nrow = N, ncol = K)
Psd <- matrix(0, nrow = M, ncol = K)

if (!is.na(opt$asd) && nzchar(opt$asd) && file.exists(opt$asd)) {
  Asd_df <- read.csv(opt$asd, row.names = 1L, check.names = FALSE)
  Asd <- as.matrix(Asd_df)
  cat(sprintf("[patternMarkers] loaded Asd: %d x %d\n", nrow(Asd), ncol(Asd)))
} else {
  cat("[patternMarkers] WARNING: Asd not found; using zeros.\n")
}

if (!is.na(opt$psd) && nzchar(opt$psd) && file.exists(opt$psd)) {
  Psd_df <- read.csv(opt$psd, row.names = 1L, check.names = FALSE)
  Psd <- as.matrix(Psd_df)
  cat(sprintf("[patternMarkers] loaded Psd: %d x %d\n", nrow(Psd), ncol(Psd)))
} else {
  cat("[patternMarkers] WARNING: Psd not found; using zeros.\n")
}

if (ncol(A) != ncol(P))
  stop("[patternMarkers] A and P must have same number of columns.")

# Guard: clip negatives
if (any(A < 0, na.rm = TRUE)) {
  n_neg <- sum(A < 0, na.rm = TRUE)
  cat(sprintf("[patternMarkers] WARNING: %d negatives in A; clipping to 0.\n", n_neg))
  A <- pmax(A, 0)
}
if (any(P < 0, na.rm = TRUE)) {
  n_neg <- sum(P < 0, na.rm = TRUE)
  cat(sprintf("[patternMarkers] WARNING: %d negatives in P; clipping to 0.\n", n_neg))
  P <- pmax(P, 0)
}

# ---- build CogapsResult --------------------------------------------------
cat("[patternMarkers] constructing CogapsResult ...\n")

stopifnot(
  is.numeric(A),
  is.numeric(P),
  is.numeric(Asd),
  is.numeric(Psd),
  identical(dim(Asd), dim(A)),
  identical(dim(Psd), dim(P)),
  length(rownames(A)) == nrow(A),
  length(rownames(P)) == nrow(P),
  !anyNA(A),
  !anyNA(P),
  all(is.finite(A)),
  all(is.finite(P))
)

result <- new(
  "CogapsResult",
  Amean       = A,
  Pmean       = P,
  Asd         = Asd,
  Psd         = Psd,
  meanChiSq   = 0,
  geneNames   = rownames(A),
  sampleNames = rownames(P),
  diagnostics = NULL
)


# ---- patternMarkers(threshold="cut") -------------------------------------
cat("[patternMarkers] calling patternMarkers(result, threshold='cut') ...\n")
pm <- patternMarkers(result, threshold = "cut")

stopifnot(
  is.list(pm),
  "PatternMarkers" %in% names(pm),
  "PatternScores"  %in% names(pm),
  "PatternRanks"   %in% names(pm)
)

# ---- long-format marker gene table with uncertainty ----------------------
rows <- vector("list", K)
for (k in seq_len(K)) {
  genes <- pm$PatternMarkers[[k]]
  n_k   <- length(genes)
  if (n_k == 0L) {
    cat(sprintf("[patternMarkers] WARNING: pattern %d has 0 markers.\n", k))
    next
  }
  rows[[k]] <- data.frame(
    gene_id       = genes,
    pattern_id    = k,
    pattern_label = colnames(A)[k],
    marker_rank   = seq_len(n_k),
    pm_score      = as.numeric(pm$PatternScores[genes, k]),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}
marker_df <- do.call(rbind, rows)

# ---- descriptive pattern activity summary -------------------------------
pat_rows <- lapply(seq_len(K), function(k) {
  vals <- P[, k]
  data.frame(
    pattern_id = k,
    pattern_label = colnames(P)[k],
    mean_activity = mean(vals),
    median_activity = median(vals),
    n_positive_cells = sum(vals > 0),
    stringsAsFactors = FALSE
  )
})
pat_df <- do.call(rbind, pat_rows)

# ---- summary -------------------------------------------------------------
summary_df <- do.call(rbind, lapply(seq_len(K), function(k) {
  data.frame(pattern_id = k, pattern_label = colnames(A)[k],
             n_markers = length(pm$PatternMarkers[[k]]), stringsAsFactors = FALSE)
}))

# ---- write outputs -------------------------------------------------------
write.csv(marker_df,  file.path(opt$outdir, "patternmarker_genes.csv"),    row.names = FALSE)
write.csv(pat_df,     file.path(opt$outdir, "patternmarker_pattern_activity.csv"), row.names = FALSE)
write.csv(summary_df, file.path(opt$outdir, "patternmarker_summary.csv"),  row.names = FALSE)
write.csv(pm$PatternScores, file.path(opt$outdir, "patternmarker_scores.csv"))
write.csv(pm$PatternRanks,  file.path(opt$outdir, "patternmarker_ranks.csv"))


# ---- console summary -----------------------------------------------------
cat(sprintf("\n[patternMarkers] markers per pattern (threshold='cut'):\n"))
for (k in seq_len(K)) {
  n_k <- nrow(marker_df[marker_df$pattern_id == k, ])
  flag <- if (n_k < 10L || n_k > 1000L) "  <-- CHECK" else ""
  cat(sprintf("  Pattern %d (%s): %d markers%s\n", k, colnames(A)[k], n_k, flag))
}
cat(sprintf("\n[patternMarkers] outputs -> %s\n", opt$outdir))
cat("[patternMarkers] DONE\n")
