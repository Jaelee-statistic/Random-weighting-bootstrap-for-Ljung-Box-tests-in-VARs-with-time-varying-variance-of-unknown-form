# Random Weighting Bootstrap Ljung-Box test

R code for the empirical LB and random-weighting bootstrap LB (RW-LB) tests in a VAR model with time-varying variance.

`original_analysis.R` contains the author's full supplied script, including its original plots, IRF and ACF calculations. The script's layout, 18 package imports and calculation order are retained. Changes are limited to English comments, relative file paths and consistent BWB-to-RW identifier names.

## Related paper

Younjae Lee and Taewook Lee (2026). **[On the correction of Ljung–Box test for VAR with time-varying variance of unknown form based on wild bootstrap](https://doi.org/10.1080/13504851.2026.2617991)**. *Applied Economics Letters*, 1–7. Published online 21 January 2026.

The official paper title uses “wild bootstrap”; RW-LB describes the block-size-one implementation here. Bootstrap identifiers are renamed from `BWB` to `RW` to match RW-Wald.

## Run

From the repository root, in a fresh R session:

```sh
Rscript --vanilla install_packages.R
Rscript --vanilla run.R
```

Or in R: `source("original_analysis.R", echo = TRUE, encoding = "UTF-8")`.

The original script clears the workspace and creates PNG plots. Defaults are **m=5, Bernoulli weights, B=199**. Set the existing `lag_max` assignment to `3` for m=3. For **Std.Exp(1)** weights, replace both existing `sample(...)` draws—full-block and extra-block—with `rexp(1, rate=1)`, following the comments. No distribution-selection functions or command-line options are added.

## Results and data

- `var_real_LB`: conventional LB p-value.
- `RW_LB_P_value`: RW-LB p-value for the selected m and weights.
- No seed is fixed; bootstrap results vary across runs.

The unchanged `data/bopbm_rawdata.txt` and `data/bopbsv_rawdata.txt` contain 160 quarterly levels (1970 Q1–2009 Q4), giving 159 differences and 158 VAR(1) residuals. Checksums are in `data/SHA256SUMS`.

See `VERIFICATION.md` for preservation checks. Existing `R/`, `reference/` and `tests/` files concern the previous function-based implementation and are not used to run or verify this restored original script.
