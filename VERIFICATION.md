# Verification record

## Repository alignment — 10 December 2026

The pre-edit main baseline is commit `db17447bab7b7f42fc87047929b7c428455f1e85`. All 11 baseline files were retrieved and checked against their Git blob IDs. The RW-Wald reference was read at commit `ba9291929f5bb3e6f7d276f62e3ddda67a787505` (21 files, including its archive). RW-Wald was not modified.

The README title and common section names/order follow RW-Wald: Related paper, Run, Preserved behavior, Main results and supplementary reference results, Data and Verification. LB-specific model/namespace information and its citation remain. The file tree and the Std.Exp/Exponential label mapping are explicit. Existing file paths remain, and `original_analysis.R` adds an equivalent entry point without duplicating formulas. English calculation comments use the same section dividers as RW-Wald. `.gitattributes` disables text conversion for the raw data and checksum manifest.

### Data-byte check

The two input files and `data/SHA256SUMS` are byte-identical to baseline Git blobs. Before and after SHA-256 values:

| File | Before = after SHA-256 |
| --- | --- |
| `data/bopbm_rawdata.txt` | `3295f28acb6612bd8e5e30f2550ea7c6e3b40d0f1ad55066a3260de6d9b98d6b` |
| `data/bopbsv_rawdata.txt` | `6c652f68c2d5935233d2fa4e3ccf3615544817b63a79a2707f4cd891135d9d9c` |

No Wald data, revised series or resampled observations were substituted.

### Executable-program check

`tests/verify_preservation.R` passed exact `identical()` comparisons of `parse(..., keep.source=FALSE)` and all terminal non-comment tokens for every existing R program: `R/rw_lb.R`, `run.R`, `install_packages.R`, `reference/original_calculations.R` and `tests/compare_with_reference.R`. Only comments changed in the calculation file; the other four existing R files remain unchanged.

The added entry point only sources `run.R`; the new verification test is separate from analysis. The baseline comparison requires original Git bytes without checkout line-ending conversion; create a baseline clone with `git -c core.autocrlf=false clone` and check out the baseline commit with the same setting.

### Numerical and RNG check

Executed with R 4.6.0 (Windows UCRT), MTS 1.2.1 and RNG kinds `Mersenne-Twister`, `Inversion`, `Rejection`. Each case was started independently from the same test-only seed 20261209.

For each of the four cases, all 49 objects captured by the existing audit mode matched with `identical()`: inputs/settings, fit, residuals, covariance matrices, intermediate calculations, exceedance vector and p-values. All 199 iteration traces (weights, coefficients, residuals, autocovariances, statistic and iteration-end RNG state) and the complete-run final RNG state also matched exactly, without tolerance or rounding.

| m | Distribution | LB p-value, before = after | RW-LB p-value, before = after |
| --- | --- | ---: | ---: |
| 3 | Bernoulli | 0.00157504343051 | 0.402010050251 |
| 5 | Bernoulli | 1.30846541158e-07 | 0.236180904523 |
| 3 | Exponential (Std.Exp) | 0.00157504343051 | 0.336683417085 |
| 5 | Exponential (Std.Exp) | 1.30846541158e-07 | 0.216080402010 |

The existing `tests/compare_with_reference.R` was also executed successfully: four empirical cases and one synthetic case, each comparing 44 original calculation objects and 199 traces/RNG states against the retained formula extract. Default execution through baseline `run.R`, revised `run.R` and new `original_analysis.R` produced identical result tables, console text and final RNG states under the same initial seed.

The analysis retains `B=199`, m=3/5, the two distributions, 160 levels / 159 differences / 158 residuals, no-intercept MTS OLS, all covariance and LB formulas, strict `>`, and the unused extra-block draw. No calculation correction was made. The date append convention and `T_^2` scaling are documented existing conventions and were not changed. These checks establish preservation relative to current main, not independent mathematical validation or reproduction of a published table. Startup locale warnings and a warning that the MTS binary was built under R 4.6.2 did not prevent execution.

### Publication and metadata check

The publisher's indexed DOI page and the publisher-deposited Crossref record were checked on 10 December 2026. The exact article title, author order, journal, online date, pages and DOI remain as cited in README. Crossref currently supplies no volume or issue. The formal wild-bootstrap article title is distinguished from the RW-LB implementation name.

The GitHub description follows the RW-Wald sentence pattern, with Ljung-Box goodness of fit as the subject. Topics use the common `random-weighting-bootstrap`, `time-varying-variance`, `var-models` and LB-specific `ljung-box-test`, `goodness-of-fit`.

## Historical verification — 9 December 2026

Verified on 9 December 2026 using R 4.6.0 (Windows UCRT), MTS 1.2.1, and RNG kinds `Mersenne-Twister`, `Inversion`, `Rejection`. CRAN Windows binaries reported that some packages were built under R 4.6.2; the checks below nevertheless completed successfully. No seed is set in `run.R` or `R/rw_lb.R`.

## Calculation preservation

`tests/compare_with_reference.R` passed five comparisons: empirical Bernoulli with m=5 and m=3, empirical standard exponential with m=5 and m=3, and a second deterministic synthetic input with Bernoulli/m=5.

For **each** comparison, `identical()` passed for all **44 original calculation objects**, all **199 iteration traces** (weights, weighted coefficients, residuals, autocovariances and statistics), the RNG state after every iteration, and the final RNG state. There was no numerical tolerance or rounding in those comparisons. The original unused extra-block draw is necessary for this RNG identity.

The reference is a calculation-only extract of the sole supplied LB source, SHA-256 `44c82eb5d2ba04e6d842362bf1231f9d54dfa59306cf4debc3efa53b6bef50cb`. Its arithmetic and active Bernoulli draws were retained. Private paths, graphics/IRF/ACF, unused library calls, comments and incidental printing were omitted. Test instrumentation records intermediate objects without changing calculations or drawing random numbers. For exponential comparisons only, both original active `sample()` expressions are replaced consistently by `rexp(1, rate=1)` in memory. Thus the default comparison is directly against the original active Bernoulli calculation; exponential checks validate the requested distribution extension.

All empirical comparison cases start independently at seed **20261209 inside the tests only**:

| m | Distribution | Conventional LB p-value | RW-LB p-value |
| --- | --- | ---: | ---: |
| 5 | Bernoulli | 1.308465412e-07 | 0.2361809045 |
| 3 | Bernoulli | 0.001575043431 | 0.4020100503 |
| 5 | Exponential | 1.308465412e-07 | 0.2160804020 |
| 3 | Exponential | 0.001575043431 | 0.3366834171 |

These are preservation-test results, not fixed production outputs or values asserted to equal a published table. The combined `run.R 3,5 Both` command consumes draws sequentially and is not the same RNG experiment as independent shared-seed tests.

The positive two-point weight mean and variance were checked to equal one within 1e-14. A wrong sample length was confirmed to stop rather than be silently truncated or rescaled.

## Data and preprocessing

The two LB files actually named by the supplied source were present. Each contains 160 complete, aligned quarterly levels from 1970-01-01 through 2009-10-01. Their bytes were copied without rewriting; SHA-256 checksums are in `data/SHA256SUMS`:

- BOPBM: `3295f28acb6612bd8e5e30f2550ea7c6e3b40d0f1ad55066a3260de6d9b98d6b`
- BOPBSV: `6c652f68c2d5935233d2fa4e3ccf3615544817b63a79a2707f4cd891135d9d9c`

The original preprocessing assignments were executed with dplyr 1.2.1, redirecting only the input paths and omitting graphics. Their `var_real` matrix was **identical, including attributes and names**, to the public loader's 159 x 2 matrix. All 320 dates remained valid under the original append-`-01` conversion even though these snapshots contain YYYY-MM-DD dates. OLS residuals have 158 rows. Original and bootstrap regressions use the same 158 current/lagged pairs for these inputs. No Wald/OIRF data were used.

## Intercept and package namespace

An actual `library(vars); library(MTS)` check showed `find("VAR")` returning `package:MTS` before `package:vars`. `MTS::VAR` has an `include.mean` argument, and the tested fit's `cnst` is `FALSE`. The bootstrap regression has no constant column.

An actual call to `vars::VAR(var_real, 1, include.mean=FALSE)` failed with **unused argument (include.mean = FALSE)**. `vars::VAR` 1.6-1 uses `type=c("const","trend","both","none")`, not `include.mean`. The public implementation uses explicit MTS calls to retain the effective original fit and suppresses only its console output.

The NAMESPACE files of the original remaining packages were inspected: tsDyn 11.0.6, TSA 1.3.1, mvtnorm 1.5-0, matrixcalc 1.0-6, fastmatrix 0.6-6, dplyr 1.2.1, portes 6.0, urca 1.3-4, rugarch 1.5-6, readxl 1.6.0, ggplot2 4.0.5, fBasics 4052.98, fUnitRoots 4052.82, timeSeries 4052.112 and svars 1.3.12. None of the packages loaded after MTS exports another `VAR`; matrixcalc's broad export pattern was additionally checked through `getNamespaceExports()`, and `svars` only imports `vars::VAR`. Base recommended MASS also does not replace that binding. The entire 18-package original import stack was not installed and loaded together: the numerical reference tests bind the namespace established by this audit explicitly to MTS. Historical author package versions were not supplied and are not asserted to match the current versions.

## Publication metadata

The publisher's indexed article page and publisher-deposited Crossref record agree on the full title, authors, journal and online date stated in README.md. Crossref lists pages 1–7 and no volume or issue. The official title is based on **wild bootstrap**; the source code header's “Block wild bootstrap” wording does not replace the publication title. The public analysis is specifically the block-size-one random-weighting case.

## Scope

These checks establish preservation of the supplied computation in the tested environment. They are not an independent mathematical validation or an exact published-table replication. No original RNG state or seed was supplied. Updated data, package versions, RNG versions, model intercept choices or sample sizes can change results. B=199 gives limited Monte Carlo precision. Production scripts deliberately retain the original strict comparison, B denominator, T_^2 scaling and other conventions.

The default and combined command-line entry points were executed successfully. Public files were scanned for personal absolute paths before upload. Only this new repository is intended to be published; the existing RW-Wald repository is unchanged.
