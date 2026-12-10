# PRIMARY CALCULATION FUNCTIONS
# Run from the repository root; see README.md for packages and execution.
# Existing calculation names, formulas, sample and RNG order are preserved.
#
#=================================================================================================|
#
# Random weighting Ljung-Box test for VAR model with time-varying variance of unknown form
#
#=================================================================================================|
# Function guide and calculation order
# 1. read_empirical_data(): read the two exact snapshots, convert/sort dates,
#    difference numeric columns and remove NA rows, as in the supplied script.
#    Verify aligned dates and the fixed sample: 160 levels -> 159 differences.
# 2. rw_lb(): fit MTS::VAR without an intercept; obtain 158 OLS residuals.
#    Calculate OLS residual autocovariances and the conventional LB statistic.
# 3. draw_weight(): draw one positive Bernoulli-type or Exp(1) weight at a time.
#    Retain the original full-block loop AND the unused extra-block draw.
# 4. In each of 199 replications: weighted OLS without an intercept -> residuals
#    -> weighted autocovariances -> centered differences from OLS covariances
#    -> LB statistic using the bootstrap lag-zero covariance inverse.
# 5. Return a clearly labelled p-value row. run.R prints only the result table.
#
# Fixed conventions: number=159, T_=158, VAR(1), d=2, block_size=1,
# df=4*(m-1), T_^2 scaling, strict bootstrap > observed, denominator B=199.
# No RNG seed is set here. Use set.seed() externally if you want repeatable draws.
#
# Namespace detail: the original library order lets MTS::VAR mask vars::VAR.
# MTS::VAR supports include.mean=FALSE; vars::VAR rejects that argument.
# Explicit MTS::VAR below preserves the effective original no-intercept fit.

#------------------------------------------------------------#
# 1. Load and prepare the empirical data
#------------------------------------------------------------#
read_empirical_data <- function(data_dir = "data") {
  read_one <- function(filename, series) {
    dat <- read.table(file.path(data_dir, filename), header = TRUE,
                      stringsAsFactors = FALSE, check.names = FALSE)
    if (!identical(names(dat), c("date", series)))
      stop("Expected exactly the columns date and ", series, " in ", filename)
    # The original appends '-01'. R also accepts the supplied YYYY-MM-DD
    # snapshots here, ignoring the appended trailing text. Preserve this step.
    if (any(!grepl("^[0-9]{4}-[0-9]{2}(-[0-9]{2})?$", dat$date)))
      stop("Dates must be YYYY-MM or YYYY-MM-DD: ", filename)
    dat$date <- as.Date(paste(dat$date, "-01", sep = ""), format = "%Y-%m-%d")
    if (nrow(dat) != 160L || anyNA(dat) || anyDuplicated(dat$date) ||
        !is.numeric(dat[[series]]) || any(!is.finite(dat[[series]])))
      stop("The fixed analysis requires 160 complete, unique level observations.")
    dat <- dat[order(dat$date), , drop = FALSE]
    for (nm in names(dat)[vapply(dat, is.numeric, logical(1))])
      dat[[nm]] <- c(NA, diff(dat[[nm]]))
    stats::na.omit(dat)
  }
  bopbm_diff <- read_one("bopbm_rawdata.txt", "BOPBM")
  bopbsv_diff <- read_one("bopbsv_rawdata.txt", "BOPBSV")
  if (!identical(bopbm_diff$date, bopbsv_diff$date))
    stop("The independently sorted series must have identical dates.")
  # The original computes a merge but constructs var_real positionally.
  # Enforcing alignment prevents that positional construction becoming ambiguous.
  a <- data.frame(bopbm_diff$BOPBM, bopbsv_diff$BOPBSV)
  as.matrix(a)
}

#------------------------------------------------------------#
# 2. Define the positive random-weight distribution
#------------------------------------------------------------#
# Exponential is the Std.Exp (Exp(1)) option in README.md.
draw_weight <- function(distribution) {
  if (distribution == "Bernoulli") {
    # Positive two-point distribution: E[w]=1 and Var(w)=1.
    sample(c((3-sqrt(5))/2, (3+sqrt(5))/2), 1,
           prob = c((1+sqrt(5))/(2*sqrt(5)), (sqrt(5)-1)/(2*sqrt(5))))
  } else {
    rexp(1, rate = 1)
  }
}

#------------------------------------------------------------#
# 3. Set parameters and calculate the LB and RW-LB results
#------------------------------------------------------------#
rw_lb <- function(var_real, m = 5L, distribution = "Bernoulli", audit = FALSE) {
  if (!requireNamespace("MTS", quietly = TRUE))
    stop("Install MTS first: Rscript --vanilla install_packages.R")
  if (length(m) != 1L || !m %in% c(3L, 5L)) stop("m must be 3 or 5.")
  distribution <- match.arg(distribution, c("Bernoulli", "Exponential"))
  if (!is.matrix(var_real) || !identical(dim(var_real), c(159L, 2L)) ||
      any(!is.finite(var_real)))
    stop("var_real must be a finite 159 x 2 first-difference matrix.")
  # Audit records are optional and do not consume random numbers.
  trace <- list()
  mean_resid    <- c(0, 0)
  number        <- 159
  block_size    <- floor((number)^(0))
  p             <- 1
  lag_max <- m
  df            <- 2^2 * (lag_max-p)
  cv            <- qchisq(0.95, df)
  rep_BWB_199   <- 199

  Q_LB_BWB_real_199  <- matrix(0, nrow = rep_BWB_199, ncol = 1)

  #------------------------------------------------------------#
  # 4. Calculate OLS residuals and residual autocovariances
  #------------------------------------------------------------#
  VAR_fit_real     <- MTS::VAR(var_real,p,include.mean=FALSE,output=FALSE)

  resi_ols_real    <- stats::residuals(VAR_fit_real)

  Gam_ols_real <- list()

  T_ <- number-1

  for (h in 0:lag_max) {
    S_real <- matrix(0, nrow = ncol(resi_ols_real), ncol = ncol(resi_ols_real))
    for (t in (h + 1):T_) {
      ut_real     <- matrix(resi_ols_real[t, ], ncol = 1)
      ut_lag_real <- matrix(resi_ols_real[t - h, ], ncol = 1)
      S_real <- S_real + ut_real %*% t(ut_lag_real)
    }
    Gam_ols_real[[h + 1]] <- S_real / T_
  }


  # Conventional statistic, preserving T_^2 (not T_*(T_+2)).
  Q_LB_real <- 0

  for (h in 1:lag_max) {

    R_h_real <- (T_- h)^(-1) %*% sum(diag((t(Gam_ols_real[[h+1]]))
                                         %*% solve(Gam_ols_real[[1]])
                                         %*% (Gam_ols_real[[h+1]])
                                         %*% solve(Gam_ols_real[[1]])))
    Q_LB_real <- Q_LB_real + R_h_real
  }

  Q_LB_real <- T_ * (T_) * Q_LB_real
  var_real_LB <- 1-pchisq(Q_LB_real, df)

  #------------------------------------------------------------#
  # 5. Calculate the random weighting statistics (B = 199)
  #------------------------------------------------------------#
  # Preserve scalar draw order, including the unused extra-block draw.
  for (k in 1:rep_BWB_199){

    block_w        <- matrix(0, nrow = nrow(resi_ols_real), ncol = 1)
    block_number   <- floor(nrow(resi_ols_real)/block_size)

    for (i in 1:block_number) {
      start_index  <- (i - 1) * (block_size) + 1
      end_index    <- i * block_size

      random_sign   <- draw_weight(distribution)

      block_w[start_index:end_index, ] <- random_sign
    }

    # Always draw once more, even when the extra block is empty.
    random_sign   <- draw_weight(distribution)
    block_w[-c(1:c(block_number*block_size)),] <- random_sign

    X_real_199 <- var_real[2:number, ]
    X_tilde_real_199 <- var_real[1:(number - 1), ]
    T_ <- number - 1
    Sigma_Xt_real_199       <- matrix(0, nrow = 2, ncol = 2)
    Sigma_Xt_tilde_real_199 <- matrix(0, nrow = 2, ncol = 2)

    for (t in 1:T_) {
      xt_tilde_real_199        <- matrix(X_tilde_real_199[t, ], ncol = 1)
      xt_real_199              <- matrix(X_real_199[t, ], ncol = 1)
      Sigma_Xt_real_199        <- Sigma_Xt_real_199 + block_w[t] * (xt_real_199 %*% t(xt_tilde_real_199))
      Sigma_Xt_tilde_real_199  <- Sigma_Xt_tilde_real_199 + block_w[t] * (xt_tilde_real_199 %*% t(xt_tilde_real_199))

    }

    Sigma_Xt_real_199        <- Sigma_Xt_real_199 / T_
    Sigma_Xt_tilde_real_199  <- Sigma_Xt_tilde_real_199 / T_

    BWB_theta_real_199 <- Sigma_Xt_real_199 %*% solve(Sigma_Xt_tilde_real_199)

    X_hat_real_199 <- X_tilde_real_199 %*% t(BWB_theta_real_199)

    resi_BWB_real_199 <- X_real_199 - X_hat_real_199

    Gam_BWB_real_199 <- list()

    for (h in 0:lag_max) {
      S_real_199 <- matrix(0, nrow = ncol(resi_BWB_real_199), ncol = ncol(resi_BWB_real_199))

      for (t in (h + 1):T_) {

        ut_real_199     <- matrix(resi_BWB_real_199[t, ], ncol = 1)
        ut_lag_real_199 <- matrix(resi_BWB_real_199[t - h, ], ncol = 1)
        S_real_199 <- S_real_199 + block_w[t] * (ut_real_199 %*% t(ut_lag_real_199))

      }
      Gam_BWB_real_199[[h + 1]] <- S_real_199 / T_
    }

    LB_BWB_real_199 <- 0

    for (h in 1:lag_max) {

      R_h_real_199 <- (T_- h)^(-1) %*% sum(diag((t(Gam_BWB_real_199[[h+1]])-t(Gam_ols_real[[h+1]]))
                                               %*% solve(Gam_BWB_real_199[[1]])
                                               %*% (Gam_BWB_real_199[[h+1]]-Gam_ols_real[[h+1]])
                                               %*% solve(Gam_BWB_real_199[[1]])))
      LB_BWB_real_199 <- LB_BWB_real_199 + R_h_real_199

    }

    LB_BWB_real_199 <- T_ * (T_) * LB_BWB_real_199
    Q_LB_BWB_real_199[k] <- ifelse(LB_BWB_real_199 > Q_LB_real, 1 , 0)
    if (audit) trace[[k]] <- list(weights = block_w,
      theta = BWB_theta_real_199, residuals = resi_BWB_real_199,
      gamma = Gam_BWB_real_199, statistic = LB_BWB_real_199,
      rng = get(".Random.seed", envir = .GlobalEnv))

  }


  BWB_LB_P_value <- sum(Q_LB_BWB_real_199)/rep_BWB_199


  #------------------------------------------------------------#
  # 6. Return labelled p-values and optional verification records
  #------------------------------------------------------------#
  objects <- if (audit) as.list(environment()) else NULL
  result <- data.frame(
    m = lag_max, distribution = distribution,
    conventional_LB_p_value = as.numeric(var_real_LB),
    RW_LB_p_value = as.numeric(BWB_LB_P_value),
    check.names = FALSE)
  list(result = result, objects = objects, trace = trace)
}
