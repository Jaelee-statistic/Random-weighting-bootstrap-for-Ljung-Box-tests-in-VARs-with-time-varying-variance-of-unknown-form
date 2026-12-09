# Preservation tests. Fixed seeds are used only in this test file.
# Run from the repository root: Rscript --vanilla tests/compare_with_reference.R
source("R/rw_lb.R", encoding = "UTF-8")

reference_run <- function(x, m, distribution) {
  e <- new.env(parent = globalenv())
  e$var_real <- x
  # The effective original binding. output=FALSE affects console text only.
  e$VAR <- function(x, p, include.mean)
    MTS::VAR(x, p, include.mean = include.mean, output = FALSE)
  e$trace <- list()
  expressions <- parse("reference/original_calculations.R", encoding = "UTF-8")
  transform <- function(z) {
    if (!is.call(z)) return(z)
    if (identical(z[[1]], as.name("sample")) && distribution == "Exponential")
      return(quote(rexp(1, rate = 1)))
    for (j in seq_along(z)[-1L]) z[[j]] <- transform(z[[j]])
    z
  }
  for (expr in expressions) {
    expr <- transform(expr)
    if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
        identical(expr[[2]], as.name("lag_max"))) expr[[3]] <- m
    if (is.call(expr) && identical(expr[[1]], as.name("for")) &&
        identical(expr[[2]], as.name("k"))) {
      expr[[4]] <- as.call(c(as.list(expr[[4]]), list(quote(
        trace[[k]] <- list(weights = block_w, theta = BWB_theta_real_199,
          residuals = resi_BWB_real_199, gamma = Gam_BWB_real_199,
          statistic = LB_BWB_real_199,
          rng = get(".Random.seed", envir = .GlobalEnv))
      ))))
    }
    invisible(capture.output(eval(expr, envir = e)))
  }
  e
}

compare_case <- function(x, m, distribution, label) {
  set.seed(20261209)
  reference <- reference_run(x, m, distribution)
  reference_rng <- .Random.seed
  set.seed(20261209)
  revised <- rw_lb(x, m, distribution, audit = TRUE)
  revised_rng <- .Random.seed
  # Compare every original calculation object, including the final loop indices,
  # unused critical value, coefficient matrices and intermediate sums.
  fields <- setdiff(ls(reference), c("VAR", "var_real", "trace"))
  for (field in fields) {
    if (!identical(get(field, reference), revised$objects[[field]]))
      stop(label, ": unequal original object ", field)
  }
  stopifnot(identical(reference$trace, revised$trace),
            identical(reference_rng, revised_rng),
            nrow(reference$resi_ols_real) == 158L,
            isFALSE(reference$VAR_fit_real$cnst),
            identical(revised$result$RW_LB_p_value,
                      as.numeric(reference$BWB_LB_P_value)))
  cat(sprintf("PASS %s: %d original objects, 199 traces and RNG states\n",
              label, length(fields)))
  print(revised$result, row.names = FALSE, digits = 10)
  invisible(revised$result)
}

x <- read_empirical_data("data")
stopifnot(identical(dim(x), c(159L, 2L)))
rows <- list()
for (distribution in c("Bernoulli", "Exponential")) for (m in c(5L, 3L))
  rows[[length(rows)+1L]] <- compare_case(x, m, distribution,
    paste("empirical", distribution, "m=", m))

# A second matrix checks preservation outside one particular empirical path.
t <- seq_len(159)
synthetic <- cbind(sin(t/3) + cos(t/7), cos(t/5) + sin(t/11))
compare_case(synthetic, 5L, "Bernoulli", "synthetic Bernoulli m=5")

values <- c((3-sqrt(5))/2, (3+sqrt(5))/2)
probs <- c((1+sqrt(5))/(2*sqrt(5)), (sqrt(5)-1)/(2*sqrt(5)))
stopifnot(all(values > 0), abs(sum(probs*values)-1) < 1e-14,
          abs(sum(probs*(values-1)^2)-1) < 1e-14)
# A different sample length must never be silently accepted.
stopifnot(inherits(try(rw_lb(rbind(x, x[1,]), 5L), silent=TRUE), "try-error"))
cat("PASS positive weight moments and fixed-sample rejection\n")
cat("Environment:", R.version.string, "; MTS", as.character(packageVersion("MTS")), "\n")
cat("RNG:", paste(RNGkind(), collapse=", "), "\n")
