# PRIMARY REPRODUCTION SCRIPT
# The author's full script is retained with English comments and relative paths.
# Run from the repository root in a fresh R session; this script clears the workspace.
# Bootstrap identifiers are renamed from BWB to RW; imports, formulas, plots and RNG order remain.

#=================================================================================================|
#
# Random weighting bootstrap based Ljung-Box test for VAR model with time-varying variance (real data)
#
#=================================================================================================|

rm(list=ls()) # reset


# Retain all 18 original imports in their original order.
# [library] ======================================================================================|
library(vars)
library(tsDyn)
library(MTS)
library(TSA)
library(mvtnorm)
library(matrixcalc)
library(fastmatrix)
library(MASS)
library(dplyr)
library(portes)
library(urca)
library(rugarch)
library(readxl)
library(ggplot2)
library(fBasics)
library(fUnitRoots)
library(timeSeries)
library(svars)
#=================================================================================================|


#------------------------------------------------------------#
# 1. Load the empirical data
#------------------------------------------------------------#


# Read the raw data from the supplied text file.
# bopbm_rawdata <- read.table("data/bopbm_rawdata.txt",header=T)
bopbm_rawdata <- read.table("data/bopbm_rawdata.txt",header=T)
bopbm_rawdata$date <- as.Date(paste(bopbm_rawdata$date, "-01", sep = ""), format = "%Y-%m-%d")

# Create a time-series plot.
png("plot_1.png", width=6000, height=4000, res=500, type="cairo")
ggplot(bopbm_rawdata, aes(x = date, y = BOPBM)) +
  geom_line() + # Draw the time-series line.
  labs(x = "Date", y = "BOPBM") + # Set the x-axis and y-axis labels.
  scale_x_date(date_breaks = "5 year", date_labels = "%Y-%m") + # Set the date format on the x-axis.
  theme_test() # Apply the original theme.


# Calculate first differences.
bopbm_diff <- bopbm_rawdata %>%
  arrange(date) %>%
  mutate(across(where(is.numeric), ~ c(NA, diff(.)))) %>%
  na.omit()  # Remove NA rows introduced by differencing.


# Create a time-series plot.
png("plot_2.png", width=6000, height=4000, res=500, type="cairo")
ggplot(bopbm_diff, aes(x = date, y = BOPBM)) +
  geom_line() + # Draw the time-series line.
  labs(x = "Date", y = "BOPBM") + # Set the x-axis and y-axis labels.
  scale_x_date(date_breaks =  "5 year", date_labels = "%Y-%m") + # Set the date format on the x-axis.
  theme_test() # Apply the original theme.


# Read the raw data from the supplied text file.
# bopbsv_rawdata <- read.table("data/bopbsv_rawdata.txt",header=T)
bopbsv_rawdata <- read.table("data/bopbsv_rawdata.txt",header=T)
bopbsv_rawdata$date <- as.Date(paste(bopbsv_rawdata$date, "-01", sep = ""), format = "%Y-%m-%d")

# Create a time-series plot.
png("plot_3.png", width=6000, height=4000, res=500, type="cairo")
ggplot(bopbsv_rawdata, aes(x = date, y = BOPBSV)) +
  geom_line() + # Draw the time-series line.
  labs(x = "Date", y = "BOPBSV") + # Set the x-axis and y-axis labels.
  scale_x_date(date_breaks ="5 year", date_labels = "%Y-%m") + # Set the date format on the x-axis.
  theme_test() # Apply the original theme.


# Calculate first differences.
bopbsv_diff <- bopbsv_rawdata %>%
  arrange(date) %>%
  mutate(across(where(is.numeric), ~ c(NA, diff(.)))) %>%
  na.omit()  # Remove NA rows introduced by differencing.

# Create a time-series plot.
png("plot_4.png", width=6000, height=4000, res=500, type="cairo")
ggplot(bopbsv_diff, aes(x = date, y = BOPBSV)) +
  geom_line() + # Draw the time-series line.
  labs(x = "Date", y = "BOPBSV") + # Set the x-axis and y-axis labels.
  scale_x_date(date_breaks ="5 year", date_labels = "%Y-%m") + # Set the date format on the x-axis.
  theme_test() # Apply the original theme.


# Construct the empirical dataset.
real_data <- merge(bopbm_diff, bopbsv_diff, by = "date")
a <- data.frame(bopbm_diff$BOPBM, bopbsv_diff$BOPBSV)
var_real <- as.matrix(a)


#----------------------------------------------------------------------------------------------#
#  Parameter definition
#----------------------------------------------------------------------------------------------#


mean_resid    <- c(0, 0)
number        <- 159                                      # 159 first differences from the 160 supplied level observations.
block_size    <- floor((number)^(0))                      # block size
p             <- 1                                        # Model order: VAR(p).
lag_max       <- 5                                        # Maximum residual lag m; the supplied default is 5. Set this to 3 for m=3.
df            <- 2^2 * (lag_max-p)                        # Degrees of freedom: d^2 * (m-p).
cv            <- qchisq(0.95, df)                         # critical value
rep_RW_199   <- 199                                      # B=199
 
Q_LB_RW_real_199  <- matrix(0, nrow = rep_RW_199, ncol = 1)      # Store the exceedance indicator for each of the 199 bootstrap replications.

#------------------------------------------------------------#
# 2. Calculate OLS estimates, residuals and residual autocovariances
#------------------------------------------------------------#

# OLS estimate
VAR_fit_real     <- VAR(var_real,p,include.mean=FALSE) # Original no-intercept VAR(1) fit; MTS::VAR is selected by the retained import order.

# OLS residual
resi_ols_real    <- residuals(VAR_fit_real)   # Construct the (number-1)-by-d residual matrix: 158 by 2.

# Calculate OLS residual autocovariances through lag_max.
Gam_ols_real <- list() # OLS residual autocovariance

T_ <- number-1

# Accumulate residual autocovariances for lags 0 through lag_max.
for (h in 0:lag_max) {
  S_real <- matrix(0, nrow = ncol(resi_ols_real), ncol = ncol(resi_ols_real))  # Initialize a 2-by-2 matrix.
  for (t in (h + 1):T_) {
    ut_real     <- matrix(resi_ols_real[t, ], ncol = 1)       # Construct the 2-by-1 residual vector at time t.
    ut_lag_real <- matrix(resi_ols_real[t - h, ], ncol = 1)   # Construct the 2-by-1 residual vector at time t-h.
    S_real <- S_real + ut_real %*% t(ut_lag_real)             # Accumulate the OLS residual outer products for Gamma(h).
  }
  Gam_ols_real[[h + 1]] <- S_real / T_  # R indexing starts at 1, so lag h is stored at h+1.
}

# Display the original OLS coefficient estimate.
VAR_fit_real$coef

#------------------------------------------------------------#
# 2-1. Calculate the LB statistic from the OLS residuals
#------------------------------------------------------------#

# Initialize the LB statistic.
Q_LB_real <- 0

# Sum over residual lags 1 through lag_max.
for (h in 1:lag_max) {
  
  R_h_real <- (T_- h)^(-1) %*% sum(diag((t(Gam_ols_real[[h+1]])) 
                                       %*% solve(Gam_ols_real[[1]]) 
                                       %*% (Gam_ols_real[[h+1]])
                                       %*% solve(Gam_ols_real[[1]]))) # Preserve the original matrix multiplication and indexing order.
  Q_LB_real <- Q_LB_real + R_h_real
}

# Final LB statistic; retain the original T_^2 scaling.
Q_LB_real <- T_ * (T_) * Q_LB_real
var_real_LB <- 1-pchisq(Q_LB_real, df)



#------------------------------------------------------------#
# 2-2. Calculate the random-weighting LB statistics
#------------------------------------------------------------#

# Calculate the empirical RW-LB p-value using B=199 replications.
for (k in 1:rep_RW_199){
  
  #------------------------------------------------------------#
  # 3. Generate the original block weights (block_size is 1 here)
  #------------------------------------------------------------#
  
  block_w        <- matrix(0, nrow = nrow(resi_ols_real), ncol = 1)  # Initialize the random weights w_t.
  block_number   <- floor(nrow(resi_ols_real)/block_size)            # Number of complete blocks, before the original extra-block step.
  
  # Generate one weight for each complete block.
  for (i in 1:block_number) {
    start_index  <- (i - 1) * (block_size) + 1
    end_index    <- i * block_size
    
    # Bernoulli-type distribution random variables
    # Default: positive two-point weights with mean 1 and variance 1. 
    random_sign   <- sample(c((3-sqrt(5))/2, (3+sqrt(5))/2), 1, prob = c((1+sqrt(5))/(2*sqrt(5)), (sqrt(5)-1)/(2*sqrt(5))))
    
    
    # # standard exponential distribution random variables
    # Std.Exp alternative: replace BOTH active sample() calls with rexp(1, rate=1),
    # including the extra-block draw below. Do not add draws or change their order.
    # random_sign <- rexp(1, rate = 1)
    
    
    # Assign the generated weight to its original block.
    block_w[start_index:end_index, ] <- random_sign
  }
  
  # Draw the original extra-block weight, even when no entries remain.
  random_sign   <- sample(c((3-sqrt(5))/2, (3+sqrt(5))/2), 1, prob = c((1+sqrt(5))/(2*sqrt(5)), (sqrt(5)-1)/(2*sqrt(5))))
  block_w[-c(1:c(block_number*block_size)),] <- random_sign
  
  #------------------------------------------------------------#
  # 4. Calculate bootstrap estimates, residuals and residual autocovariances
  #------------------------------------------------------------#
  
  # Calculate the weighted bootstrap estimate.
  # real data
  X_real_199 <- var_real[2:number, ]                        # Construct the 158-by-2 response matrix, omitting the first observation.
  X_tilde_real_199 <- var_real[1:(number - 1), ]            # Construct the 158-by-2 lag matrix, omitting the last observation.
  T_ <- number - 1                                          # Effective number of residual observations.
  Sigma_Xt_real_199       <- matrix(0, nrow = 2, ncol = 2)  # Initialize a 2-by-2 matrix.
  Sigma_Xt_tilde_real_199 <- matrix(0, nrow = 2, ncol = 2)  # Initialize a 2-by-2 matrix.
  
  # Accumulate the original weighted response-lag and lag-lag outer products.
  for (t in 1:T_) {
    xt_tilde_real_199        <- matrix(X_tilde_real_199[t, ], ncol = 1)           # 2x1
    xt_real_199              <- matrix(X_real_199[t, ], ncol = 1)                 # 2x1
    Sigma_Xt_real_199        <- Sigma_Xt_real_199 + block_w[t] * (xt_real_199 %*% t(xt_tilde_real_199))              # 2x2
    Sigma_Xt_tilde_real_199  <- Sigma_Xt_tilde_real_199 + block_w[t] * (xt_tilde_real_199 %*% t(xt_tilde_real_199))  # 2x2
   
  }
  #real data
  Sigma_Xt_real_199        <- Sigma_Xt_real_199 / T_
  Sigma_Xt_tilde_real_199  <- Sigma_Xt_tilde_real_199 / T_

  # Calculate the original weighted coefficient estimate.
  RW_theta_real_199 <- Sigma_Xt_real_199 %*% solve(Sigma_Xt_tilde_real_199)  # 2x2 RW estimate

  # Calculate the bootstrap fitted values and residuals.
  X_hat_real_199 <- X_tilde_real_199 %*% t(RW_theta_real_199)   # Construct the 158-by-2 fitted-value matrix using the original transpose.

  resi_RW_real_199 <- X_real_199 - X_hat_real_199               # Construct the 158-by-2 bootstrap residual matrix.

  # Accumulate w_t times the residual outer product at each lag.
  Gam_RW_real_199 <- list()

  for (h in 0:lag_max) {
    S_real_199 <- matrix(0, nrow = ncol(resi_RW_real_199), ncol = ncol(resi_RW_real_199))  # Initialize a 2-by-2 matrix.

    for (t in (h + 1):T_) {
      
      ut_real_199     <- matrix(resi_RW_real_199[t, ], ncol = 1)          # Construct the 2-by-1 bootstrap residual vector at time t.
      ut_lag_real_199 <- matrix(resi_RW_real_199[t - h, ], ncol = 1)      # Construct the 2-by-1 bootstrap residual vector at time t-h.
      S_real_199 <- S_real_199 + block_w[t] * (ut_real_199 %*% t(ut_lag_real_199))   # Accumulate the weighted residual outer products for Gamma(h).

    }
    Gam_RW_real_199[[h + 1]] <- S_real_199 / T_  # R indexing starts at 1, so lag h is stored at h+1.
  }
  
  #------------------------------------------------------------#
  # 5. Calculate the centered random-weighting LB statistic
  #------------------------------------------------------------#
  
  # Initialize the bootstrap LB statistic.
  LB_RW_real_199 <- 0

  # Sum over residual lags 1 through lag_max.
  for (h in 1:lag_max) {
    #iid
    R_h_real_199 <- (T_- h)^(-1) %*% sum(diag((t(Gam_RW_real_199[[h+1]])-t(Gam_ols_real[[h+1]])) 
                                             %*% solve(Gam_RW_real_199[[1]]) 
                                             %*% (Gam_RW_real_199[[h+1]]-Gam_ols_real[[h+1]])
                                             %*% solve(Gam_RW_real_199[[1]]))) # Preserve the original centering, matrix inverses and multiplication order.
    LB_RW_real_199 <- LB_RW_real_199 + R_h_real_199
    
  }
  
  # Final bootstrap LB statistic.
  LB_RW_real_199 <- T_ * (T_) * LB_RW_real_199
  Q_LB_RW_real_199[k] <- ifelse(LB_RW_real_199 > Q_LB_real, 1 , 0) 


}

RW_theta_real_199

# Conventional LB p-value: var_real_LB. Random-weighting LB p-value: RW_LB_P_value.
RW_LB_P_value <- sum(Q_LB_RW_real_199)/rep_RW_199   # 199 replications; retain strict exceedances and division by 199.
var_real_LB
RW_LB_P_value



#------------------------------------------------------------#
# 5. Original impulse-response calculations and plots
#------------------------------------------------------------#

VAR_1_realdata      <- vars::VAR(var_real, p = 1)
VAR_2_realdata      <- vars::VAR(var_real, p = 2)



VAR_2_realdata_irf_90 <- irf(VAR_2_realdata, impulse = "bopbm_diff.BOPBM", response = "bopbsv_diff.BOPBSV",
                             n.ahead = 8, ortho = FALSE, ci = 0.90, runs = 1000)
VAR_1_realdata_irf_90 <- irf(VAR_1_realdata, impulse = "bopbm_diff.BOPBM", response = "bopbsv_diff.BOPBSV",
                             n.ahead = 8, ortho = FALSE, ci = 0.90, runs = 1000)

VAR_2_rawdata_irf <- print(VAR_2_realdata_irf_90$irf$bopbm_diff.BOPBM)
# The original Upper/Lower arrays below remain zero placeholders.
# They are not replaced with the IRF confidence limits in this reproduction.
VAR_2_irf_CI_95 <- matrix(0, nrow = 9, ncol = 1)
VAR_2_irf_CI_05 <- matrix(0, nrow = 9, ncol = 1)
VAR_1_rawdata_irf <- print(VAR_1_realdata_irf_90$irf$bopbm_diff.BOPBM)
VAR_1_irf_CI_95 <- matrix(0, nrow = 9, ncol = 1)
VAR_1_irf_CI_05 <- matrix(0, nrow = 9, ncol = 1)


VAR_2_irf_CI_90 <- cbind(VAR_2_rawdata_irf, VAR_2_irf_CI_95,VAR_2_irf_CI_05)
VAR_1_irf_CI_90 <- cbind(VAR_1_rawdata_irf, VAR_1_irf_CI_95,VAR_1_irf_CI_05)
colnames(VAR_2_irf_CI_90) <- c("rawdata", "Upper", "lower")
colnames(VAR_1_irf_CI_90) <- c("rawdata", "Upper", "lower")


data_VAR_2_90 <- data.frame(
  Time = 1:9,
  RawData = VAR_2_irf_CI_90[, 1],
  Upper = VAR_2_irf_CI_90[, 2],
  Lower = VAR_2_irf_CI_90[, 3]
)

data_VAR_1_90 <- data.frame(
  Time = 1:9,
  RawData = VAR_1_irf_CI_90[, 1],
  Upper = VAR_1_irf_CI_90[, 2],
  Lower = VAR_1_irf_CI_90[, 3]
)


# Create a time-series plot.
# png("plot1_EL_re.png", width=6000, height=4000, res=500, type="cairo")
png("plot1_EL_re.png", width=6000, height=4000, res=500, type="cairo")

ggplot(bopbm_diff, aes(x = date, y = BOPBM)) +
  geom_line(linewidth=0.8) + # Draw the time-series line.
  labs(x = "Date", y = "Differences of the balances on merchandise trade") + # Set the x-axis and y-axis labels.
  scale_x_date(date_breaks = "5 year", date_labels = "%Y-%m") + # Set the date format on the x-axis.
  theme_test() + # Apply the original theme.
  theme(
    axis.title.x = element_text(size = 12), # Set the x-axis title font size.
    axis.title.y = element_text(size = 12), # Set the y-axis title font size.
    axis.text.x = element_text(size = 12),  # Set the x-axis tick-label font size.
    axis.text.y = element_text(size = 12)   # Set the y-axis tick-label font size.
  )

# Create a time-series plot.
# png("plot2_EL_re.png", width=6000, height=4000, res=500, type="cairo")
png("plot2_EL_re.png", width=6000, height=4000, res=500, type="cairo")
ggplot(bopbsv_diff, aes(x = date, y = BOPBSV)) +
  geom_line(linewidth=0.8) + # Draw the time-series line.
  labs(x = "Date", y = "Differences of the balance on services") + # Set the x-axis and y-axis labels.
  scale_x_date(date_breaks ="5 year", date_labels = "%Y-%m") + # Set the date format on the x-axis.
  theme_test() + # Apply the original theme.
  theme(
    axis.title.x = element_text(size = 12), # Set the x-axis title font size.
    axis.title.y = element_text(size = 12), # Set the y-axis title font size.
    axis.text.x = element_text(size = 12),  # Set the x-axis tick-label font size.
    axis.text.y = element_text(size = 12)   # Set the y-axis tick-label font size.
  )




# Create the original response plot.
# png("plot3_EL_re.png", width=6000, height=4000, res=500, type="cairo")
png("plot3_EL_re.png", width=6000, height=4000, res=500, type="cairo")
ggplot(data_VAR_2_90, aes(x = Time)) +
  geom_line(aes(y = RawData), linewidth=0.8, color = "black") +  # Draw the response as a solid black line.
  geom_hline(yintercept = 0, linetype = "solid", color = "black") +  # Add the original solid black reference line at zero.
  scale_x_continuous(breaks = c(2, 4, 6, 8)) +  # Set the x-axis tick positions.
  scale_y_continuous(
    limits = c(-0.025, 0.05),  # Set the original y-axis limits.
    breaks = seq(-0.02, 0.04, by = 0.02)  # Set the y-axis tick positions.
  ) +
  labs(x = "Time",
       y = "Response") +
  theme_test() + # Apply the original theme.
  theme(
    axis.title.x = element_text(size = 12), # Set the x-axis title font size.
    axis.title.y = element_text(size = 12), # Set the y-axis title font size.
    axis.text.x = element_text(size = 12),  # Set the x-axis tick-label font size.
    axis.text.y = element_text(size = 12)   # Set the y-axis tick-label font size.
  )


# png("plot4_EL_re.png", width=6000, height=4000, res=500, type="cairo")
png("plot4_EL_re.png", width=6000, height=4000, res=500, type="cairo")
ggplot(data_VAR_1_90, aes(x = Time)) +
  geom_line(aes(y = RawData), linewidth=0.8,color = "black") +  # Draw the response as a solid black line.
  geom_hline(yintercept = 0, linetype = "solid", color = "black") +  # Add the original solid black reference line at zero.
  scale_x_continuous(breaks = c(2, 4, 6, 8)) +  # Set the x-axis tick positions.
  scale_y_continuous(
    limits = c(-0.025, 0.05),  # Set the original y-axis limits.
    breaks = seq(-0.02, 0.04, by = 0.02)  # Set the y-axis tick positions.
  ) +
  labs(x = "Time",
       y = "Response") +
  theme_test()+ # Apply the original theme.
  theme(
    axis.title.x = element_text(size = 12), # Set the x-axis title font size.
    axis.title.y = element_text(size = 12), # Set the y-axis title font size.
    axis.text.x = element_text(size = 12),  # Set the x-axis tick-label font size.
    axis.text.y = element_text(size = 12)   # Set the y-axis tick-label font size.
  )




# Plot the ACFs of residuals and squared residuals.

png("plot_acf_residuals_m=5.png", width = 6000, height = 4000, res = 500, type = "cairo")
par(mfrow = c(2, 2))

acf(resi_ols_real[, 1], main = "ACF of residuals: BOPBM")
acf(resi_ols_real[, 2], main = "ACF of residuals: BOPBSV")
acf(resi_ols_real[, 1]^2, main = "ACF of squared residuals: BOPBM^2")
acf(resi_ols_real[, 2]^2, main = "ACF of squared residuals: BOPBSV^2")

dev.off()
par(mfrow = c(1, 1))


var_real_LB
RW_LB_P_value


# Display the original OLS coefficient estimate.
VAR_fit_real$coef
RW_theta_real_199

