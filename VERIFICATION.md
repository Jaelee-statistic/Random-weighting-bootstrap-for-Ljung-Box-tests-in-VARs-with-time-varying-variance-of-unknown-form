# Original-script preservation

The primary script is restored from the author's attachment, SHA-256 `44c82eb5d2ba04e6d842362bf1231f9d54dfa59306cf4debc3efa53b6bef50cb`. Only English comments, portable data/PNG paths and consistent `BWB -> RW` identifier names change. No functions, formulas, selection interface, result table or seed are added to the analysis.

## Structural check

The complete script's 96 top-level expressions and 2,337 non-comment terminal tokens match the attachment exactly after those path and identifier mappings. All 18 imports, original loops, plots, IRF/ACF code and expression order remain.

## Numerical check

Verified on 10 December 2026 using R 4.6.0 (Windows UCRT), MTS 1.2.1 and all 18 original imports. A verification-only seed of 20261209 initializes each comparison; the published analysis does not set a seed.

The default complete script, including both original 1,000-run IRF calculations and plots, completed for both sources. Of 65 resulting objects, 63 matched directly with `identical()` after name mapping. The two `vars::VAR` fits matched exactly after excluding only eight formula-environment reference attributes from separate R sessions; every numerical value and other model field was identical. All 199 iteration traces, including the unused extra weight draws, LB-end RNG and full-run final RNG states matched without tolerance or rounding.

All four LB comparisons passed for m=3/5 and Bernoulli/Std.Exp: all 51 calculation objects, 199 traces and both RNG checkpoints matched exactly. These settings are substituted only in verification memory: `lag_max` is changed to 3 or 5, and both existing weight draws are consistently replaced by the original commented `rexp(1, rate=1)` alternative for Std.Exp.

| m | Weights | LB p-value | RW-LB p-value |
| --- | --- | ---: | ---: |
| 3 | Bernoulli | 0.001575043430511 | 0.4020100502513 |
| 5 | Bernoulli | 1.308465411576e-07 | 0.2361809045226 |
| 3 | Std.Exp | 0.001575043430511 | 0.3366834170854 |
| 5 | Std.Exp | 1.308465411576e-07 | 0.2160804020101 |

These values use the verification seed, not a fixed production seed.

## Data and scope

Both input files and `data/SHA256SUMS` retain their exact bytes:
- BOPBM: `3295f28acb6612bd8e5e30f2550ea7c6e3b40d0f1ad55066a3260de6d9b98d6b`
- BOPBSV: `6c652f68c2d5935233d2fa4e3ccf3615544817b63a79a2707f4cd891135d9d9c`

The original `T_^2` scaling, strict `>`, denominator 199, 160 levels / 159 differences / 158 residuals, no-intercept LB fit and unused extra-block draw remain. The original multiple PNG devices and zero-filled IRF Upper/Lower placeholders are retained, not corrected or presented as verified confidence bounds.

These checks establish preservation of the supplied code, not independent validation of the method or a match to a published table. Package-version/locale warnings did not prevent execution. Existing `R/`, `reference/` and `tests/` files concern the previous implementation; they are not the verification program for this restored script. Local comparison instrumentation is not added to the production code.
