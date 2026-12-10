# Compare the pre-edit main checkout with this repository without changing draws.
# Usage from the repository root:
# Rscript --vanilla tests/verify_preservation.R PATH_TO_PRE_EDIT_LB_CHECKOUT
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L)
  stop("Supply the path to the pre-edit LB checkout (commit db17447).")
baseline <- normalizePath(args[1], mustWork = TRUE)
current <- normalizePath(".", mustWork = TRUE)
if (identical(baseline, current)) stop("Baseline and current must differ.")

#------------------------------------------------------------#
# 1. Compare every existing R program and the exact input bytes
#------------------------------------------------------------#
programs <- list.files(baseline, pattern = "\\.R$", recursive = TRUE)
tokens <- function(file) {
  parsed <- parse(file, keep.source = TRUE, encoding = "UTF-8")
  pd <- getParseData(parsed)
  out <- pd[pd$terminal & pd$token != "COMMENT", c("token", "text")]
  rownames(out) <- NULL
  out
}
for (file in programs) {
  before <- file.path(baseline, file)
  after <- file.path(current, file)
  stopifnot(file.exists(after),
            identical(parse(before, keep.source = FALSE, encoding = "UTF-8"),
                      parse(after, keep.source = FALSE, encoding = "UTF-8")),
            identical(tokens(before), tokens(after)))
}
cat("PASS:", length(programs), "existing R files: parse trees and non-comment tokens\n")
raw_bytes <- function(file) readBin(file, "raw", n = file.info(file)$size)
for (file in list.files(file.path(baseline, "data"))) {
  stopifnot(identical(raw_bytes(file.path(baseline, "data", file)),
                      raw_bytes(file.path(current, "data", file))))
}
cat("PASS: both raw-data files and SHA256SUMS are byte-identical\n")

#------------------------------------------------------------#
# 2. Compare all four cases under the same initial RNG state
#------------------------------------------------------------#
if (!requireNamespace("MTS", quietly = TRUE)) stop("Install MTS first.")
load_analysis <- function(root) {
  e <- new.env(parent = globalenv())
  sys.source(file.path(root, "R", "rw_lb.R"), envir = e,
             keep.source = FALSE)
  e
}
old <- load_analysis(baseline)
new <- load_analysis(current)
x_old <- old$read_empirical_data(file.path(baseline, "data"))
x_new <- new$read_empirical_data(file.path(current, "data"))
stopifnot(identical(x_old, x_new), identical(dim(x_new), c(159L, 2L)))
rows <- list()
for (distribution in c("Bernoulli", "Exponential")) for (m in c(3L, 5L)) {
  set.seed(20261209) # Verification only; never added to the analysis.
  initial <- .Random.seed
  before <- old$rw_lb(x_old, m, distribution, audit = TRUE)
  rng_before <- .Random.seed
  .Random.seed <- initial
  after <- new$rw_lb(x_new, m, distribution, audit = TRUE)
  rng_after <- .Random.seed
  stopifnot(identical(before$result, after$result),
            identical(before$objects, after$objects),
            identical(before$trace, after$trace),
            length(after$trace) == 199L,
            identical(rng_before, rng_after))
  cat(sprintf("PASS m=%d %s: %d calculation objects, 199 traces, final RNG\n",
              m, distribution, length(after$objects)))
  rows[[length(rows) + 1L]] <- after$result
}
print(do.call(rbind, rows), row.names = FALSE, digits = 12)
cat("Environment:", R.version.string, "; MTS",
    as.character(packageVersion("MTS")), "\n")
cat("RNG:", paste(RNGkind(), collapse = ", "), "\n")
