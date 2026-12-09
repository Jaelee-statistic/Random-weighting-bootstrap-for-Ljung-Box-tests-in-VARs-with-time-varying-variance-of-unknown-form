# Calculation-only reference extracted from the author's supplied LB script.
# Original arithmetic, constants, loops, and active Bernoulli draws are retained.
# Before sourcing, provide var_real and bind VAR to MTS::VAR.
# Private paths, plotting, IRF/ACF, unused imports and Korean comments are omitted.
# This file does not set a seed. It is for preservation tests, not the entry point.
mean_resid    <- c(0, 0)
number        <- 159
block_size    <- floor((number)^(0))
p             <- 1
lag_max       <- 5
df            <- 2^2 * (lag_max-p)
cv            <- qchisq(0.95, df)
rep_BWB_199   <- 199

Q_LB_BWB_real_199  <- matrix(0, nrow = rep_BWB_199, ncol = 1)

VAR_fit_real     <- VAR(var_real,p,include.mean=FALSE)

resi_ols_real    <- residuals(VAR_fit_real)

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

VAR_fit_real$coef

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

for (k in 1:rep_BWB_199){

  block_w        <- matrix(0, nrow = nrow(resi_ols_real), ncol = 1)
  block_number   <- floor(nrow(resi_ols_real)/block_size)

  for (i in 1:block_number) {
    start_index  <- (i - 1) * (block_size) + 1
    end_index    <- i * block_size

    random_sign   <- sample(c((3-sqrt(5))/2, (3+sqrt(5))/2), 1, prob = c((1+sqrt(5))/(2*sqrt(5)), (sqrt(5)-1)/(2*sqrt(5))))

    block_w[start_index:end_index, ] <- random_sign
  }

  random_sign   <- sample(c((3-sqrt(5))/2, (3+sqrt(5))/2), 1, prob = c((1+sqrt(5))/(2*sqrt(5)), (sqrt(5)-1)/(2*sqrt(5))))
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

}

BWB_theta_real_199

BWB_LB_P_value <- sum(Q_LB_BWB_real_199)/rep_BWB_199
var_real_LB
BWB_LB_P_value
