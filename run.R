# Run from the repository root in a fresh R session.
# Easy settings: m_values <- c(3L, 5L); distributions <- c("Bernoulli", "Exponential")
# Defaults match the original active calculation: m=5 and positive Bernoulli.
m_values <- 5L
distributions <- "Bernoulli"

# Optional CLI: Rscript --vanilla run.R 3,5 Both
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 2L) stop("Usage: Rscript run.R [3|5|3,5] [Bernoulli|Exponential|Both]")
if (length(args) >= 1L) m_values <- as.integer(strsplit(args[1], ",", fixed=TRUE)[[1]])
if (length(args) >= 2L) distributions <- if (args[2] == "Both")
  c("Bernoulli", "Exponential") else args[2]
if (anyNA(m_values) || !length(m_values) || any(!m_values %in% c(3L, 5L)))
  stop("Choose m=3, m=5, or 3,5.")
if (any(!distributions %in% c("Bernoulli", "Exponential")))
  stop("Choose Bernoulli, Exponential, or Both.")

source("R/rw_lb.R", encoding = "UTF-8")
var_real <- read_empirical_data("data")
rows <- list()
for (distribution in distributions) for (m in m_values)
  rows[[length(rows)+1L]] <- rw_lb(var_real, m, distribution)$result
results <- do.call(rbind, rows)
rownames(results) <- NULL
print(results, row.names = FALSE, digits = 7)
# No plots, files, fixed seed, or automatic package installation are produced.
