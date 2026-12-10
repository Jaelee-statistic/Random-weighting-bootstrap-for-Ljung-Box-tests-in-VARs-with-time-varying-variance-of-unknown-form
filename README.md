# Random Weighting Bootstrap Ljung-Box test

R code for the author's empirical Ljung-Box (LB) analysis of a bivariate VAR with time-varying variance of unknown form. It reports the conventional chi-square LB p-value and the random-weighting bootstrap LB (RW-LB) p-value in one labelled table.

`run.R` is the primary reproduction entry point. `original_analysis.R` provides an equivalent entry point following the RW-Wald filename convention; both use the existing functions in `R/rw_lb.R`. Existing paths and commands remain available. The calculation order, preprocessing, OLS residuals, covariance formulas, draw order and p-values are preserved, and no analysis seed is set.

## Related paper

Younjae Lee and Taewook Lee (2026). **[On the correction of Ljung–Box test for VAR with time-varying variance of unknown form based on wild bootstrap](https://www.tandfonline.com/doi/full/10.1080/13504851.2026.2617991)**. *Applied Economics Letters*, 1–7. Published online **21 January 2026**. DOI: [10.1080/13504851.2026.2617991](https://doi.org/10.1080/13504851.2026.2617991).

The title, author order, journal, pages and online date were checked against the publisher's indexed article page and [publisher-deposited Crossref metadata](https://api.crossref.org/works/10.1080%2F13504851.2026.2617991) on 10 December 2026. No volume or issue is supplied in that metadata, so neither is invented here. The official title says **wild bootstrap**, not “Block wild bootstrap” or “Random-weighting bootstrap”. It is cited exactly above.

The supplied script uses block-oriented code with `block_size = floor(159^0) = 1`. This repository presents that **block-size-one random-weighting special case**, with one positive weight per residual observation. It does not implement or claim to reproduce results for larger block sizes. The supplied LB script is the sole source of the calculations; the [related RW-Wald repository](https://github.com/Jaelee-statistic/Random-weighting-bootstrap-for-Granger-causality-in-VARs-with-time-varying-variance-of-unknown-form) was used only as a guide for organization and explanations.

## Run

Install R and open a fresh R session with this repository as the working directory. The only direct analysis dependency is **MTS**; its dependencies are installed automatically. Installation is separate from the analysis and may require internet access and, depending on platform/package availability, build tools. The current preservation checks use R 4.6.0 and MTS 1.2.1. The 19 RW-Wald imports are not required by this LB implementation.

```sh
Rscript --vanilla install_packages.R
Rscript --vanilla run.R
```

The default is **m = 5, positive Bernoulli-type weights, B = 199**, matching the original active code. To run both lags and both distributions:

```sh
Rscript --vanilla run.R 3,5 Both
Rscript --vanilla run.R 3 Exponential
```

Alternatively, in R from the repository root:

```r
source("original_analysis.R", encoding = "UTF-8")
```

This equivalent entry point accepts the same command-line arguments. To change interactive settings, edit `m_values` and `distributions` at the top of `run.R`, then in R:

```r
source("run.R", encoding = "UTF-8")
```

No script fixes the analysis seed. To repeat a run, call `set.seed()` with a seed of your choice before `source("run.R")` in the same R session. A combined run consumes the RNG stream sequentially in distribution-then-lag order; it need not equal separate fresh runs.

## Preserved behavior

- `number=159`, `T_=158`, VAR order `p=1`, dimension `d=2`, `m=3` or `5`, degrees of freedom `d^2*(m-p)=4*(m-1)`, and **199** replications.
- OLS residual autocovariance at lag h: sum of `u[t] %*% t(u[t-h])` over `t=(h+1):158`, divided by **158**, with no added residual centering.
- Weighted OLS numerator and denominator, their original accumulation order and division by `T_`, followed by the original matrix inverse and fitted-value transpose.
- Weighted residual autocovariance uses **w[t]** on the whole outer product (not a product of two weights), again divided by `T_`.
- Bootstrap lag-h differences are centered by the original OLS autocovariances. The statistic uses the **bootstrap lag-zero inverse** twice, the original multiplication order, factor `1/(T_-h)` and final **T_^2** scaling.
- Strict **`bootstrap_statistic > observed_statistic`**, with the sum divided by **B=199**; no `>=`, plus-one correction or alternative chi-square calculation is substituted.
- The original extra-block draw occurs even when block size is one and no entries remain. That unused draw is retained in every replication, preserving the RNG stream.

The positive Bernoulli-type weights take values `(3-sqrt(5))/2` and `(3+sqrt(5))/2` with probabilities `(1+sqrt(5))/(2*sqrt(5))` and `(sqrt(5)-1)/(2*sqrt(5))`. Both values are positive; **mean=1 and variance=1**. They are not 0/1 Bernoulli or ±1 Rademacher weights. Std.Exp is labelled `Exponential` in the existing commands and output. Standard exponential uses `rexp(1, rate=1)`, also with mean and variance one. Selecting Exponential changes **every** weight draw, including the unused extra draw.

## Main results and supplementary reference results

| Column | Meaning |
| --- | --- |
| `m` | Maximum residual autocovariance lag: 3 or 5 |
| `distribution` | `Bernoulli` (positive two-point weights) or `Exponential` (Std.Exp, standard Exp(1)) |
| `conventional_LB_p_value` | `1 - pchisq(Q_LB, 4*(m-1))` |
| `RW_LB_p_value` | Fraction of 199 centered bootstrap statistics strictly greater than the observed statistic |

Each row is a separate analysis setting. A small p-value provides evidence against the fitted model's residual lack-of-autocorrelation null under that test's calibration. The paper studies the bootstrap correction because time-varying variance can distort the ordinary chi-square calibration. The conventional p-value is unchanged by the weight distribution. RW p-values vary with the random draws, are multiples of `1/199`, and can be zero because the original uses no plus-one correction. The default output contains only this table; plots, IRFs, ACFs and PNG files are excluded. The reference extract is for preservation tests, not a separate fitted model or a supplementary inferential result.

## Data

The exact LB snapshots already included in this repository are retained. They are byte-for-byte copies, with no value, date, delimiter or line-ending edits:

| File | Columns | Levels | Supplied date range |
| --- | --- | --- | --- |
| `data/bopbm_rawdata.txt` | `date`, `BOPBM` | 160 | 1970-01-01 to 2009-10-01 |
| `data/bopbsv_rawdata.txt` | `date`, `BOPBSV` | 160 | 1970-01-01 to 2009-10-01 |

These are quarterly series. The publisher identifies them as U.S. BEA / FRED **Balance on Merchandise Trade (BOPBM)** and **Balance on Services (BOPBSV)**, accessed 16 September 2025. The data snapshots, rather than a fresh download of potentially revised series, are used here. Checksums are in `data/SHA256SUMS`. As in RW-Wald, `.gitattributes` prevents text conversion of these input files on checkout.

The script originally appends `-01` to a presumed `YYYY-MM` string. The files actually found have `YYYY-MM-DD` dates. R's `as.Date(..., format="%Y-%m-%d")` accepts the valid prefix and ignores the appended trailing text; this was verified for all 320 dates. The same conversion, date sorting, numeric-column first differencing and NA removal are retained. The loader accepts `YYYY-MM` or `YYYY-MM-DD`, requires two matching, complete, unique series with 160 levels, and constructs `var_real` positionally as in the source. It does not silently align a different sample.

There are **159 first differences** (`number=159`) and **158 VAR(1) residuals** (`T_=158`), with variable order BOPBM then BOPBSV. OLS uses the complete 159-row matrix; bootstrap regression uses `var_real[2:159, ]` and `var_real[1:158, ]`. These samples coincide for the included inputs. The fixed sample is intentional: files with another length stop with an error. The 176-row `*_rawdata_2.txt` files in RW-Wald have a different sample and are not substituted. The existing LB filenames remain unchanged.

## Model and namespace conventions

The original loads `vars`, then `tsDyn`, then `MTS`, followed by other packages. `MTS` masks `vars::VAR`, and the later packages do not export another `VAR` (including `svars`, which imports but does not re-export it). Thus the effective fit is **`MTS::VAR(var_real, p=1, include.mean=FALSE)`**, with no intercept. The manual weighted bootstrap regression also has no intercept.

This matters: `vars::VAR` has a `type` argument and **does not accept `include.mean`**; the literal namespaced call with that argument errors. Simply deleting that argument would invoke its default constant and change the model. This implementation explicitly calls **MTS::VAR**, with `output=FALSE` solely to suppress coefficient printing. It does not silently add/remove an intercept or switch estimators. See `VERIFICATION.md` for the namespace audit and numerical scope.

## Files

```text
.
|-- .gitattributes
|-- .gitignore
|-- README.md
|-- VERIFICATION.md
|-- install_packages.R
|-- original_analysis.R
|-- run.R
|-- R/
|   `-- rw_lb.R
|-- data/
|   |-- SHA256SUMS
|   |-- bopbm_rawdata.txt
|   `-- bopbsv_rawdata.txt
|-- reference/
|   `-- original_calculations.R
`-- tests/
    |-- compare_with_reference.R
    `-- verify_preservation.R
```

| Path | Role |
| --- | --- |
| `run.R` | Primary entry point: settings, optional CLI arguments and p-value table |
| `original_analysis.R` | Equivalent entry point using the same settings and RNG |
| `R/rw_lb.R` | English function guide, data preparation and preserved calculation loops |
| `install_packages.R` | One-time installation of MTS |
| `data/` | Exact 160-row LB snapshots and SHA-256 checksums |
| `reference/original_calculations.R` | Calculation-only extract of the supplied active Bernoulli code |
| `tests/compare_with_reference.R` | Shared-seed preservation comparison against that extract |
| `tests/verify_preservation.R` | Exact comparison with a pre-edit main checkout |
| `.gitattributes` | Preserve raw-data bytes on checkout |
| `VERIFICATION.md` | Test results, namespace/data checks and reproducibility limits |

The reference extract omits private paths, plotting/IRF/ACF, unused imports and incidental output. The full private source is not published. Only presentation and distribution selection were added to the calculation path; no seed or statistical correction was introduced.

## Verification

```sh
Rscript --vanilla tests/compare_with_reference.R
Rscript --vanilla tests/verify_preservation.R /path/to/pre_edit_lb_checkout
```

Use original Git bytes without checkout line-ending conversion for the baseline (for example, clone and check out with `core.autocrlf=false`). The second command requires a checkout of baseline commit `db17447bab7b7f42fc87047929b7c428455f1e85`. It checks complete parse trees and non-comment tokens for every existing R file, exact data bytes, and all four m/distribution cases under the same initial RNG state, including calculation objects, 199 iteration traces per case and final RNG states.

Tests use fixed seeds **only inside the tests**. They compare the default Bernoulli/m=5 calculation with the supplied active formulas and check m=3 plus consistent exponential selection, including all weights and per-replication/final RNG states. See `VERIFICATION.md` for the executed results. This is computational preservation of the supplied script in the tested environment, not an independent validation of the statistical method or a match to a published table. No published-table reproduction is claimed. Different R, package or RNG versions may affect results; record `sessionInfo()` and `RNGkind()` for your own runs. With B=199, Monte Carlo precision is limited.

## Citation

```bibtex
@article{LeeLee2026LjungBox,
  author = {Lee, Younjae and Lee, Taewook},
  title = {On the correction of Ljung–Box test for VAR with time-varying variance of unknown form based on wild bootstrap},
  journal = {Applied Economics Letters},
  year = {2026},
  pages = {1--7},
  doi = {10.1080/13504851.2026.2617991},
  url = {https://doi.org/10.1080/13504851.2026.2617991}
}
```
