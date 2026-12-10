# Install the original imports once; installation is separate from the analysis.
packages <- c("vars", "tsDyn", "MTS", "TSA", "mvtnorm", "matrixcalc", "fastmatrix", "MASS", "dplyr", "portes", "urca", "rugarch", "readxl", "ggplot2", "fBasics", "fUnitRoots", "timeSeries", "svars")
missing <- setdiff(packages, rownames(installed.packages()))
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")
