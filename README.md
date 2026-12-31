# wsspas

Web-Based Sample Size and Power Analysis Software.

`wsspas` is the calculation engine of the [WSSPAS web application](https://biostatapps.inonu.edu.tr/WSSPAS/). Every result in the web application comes from this package, so a calculation made in the browser can be repeated in R with the same numbers. The "Reproduce in R" section of the web application gives the R code for each result.

The package depends only on base R packages (`stats`, `graphics`, `grDevices`) and contains no compiled code.

## Installation

```r
install.packages("remotes")
remotes::install_github("akarslan/wsspas@v0.1.0")
```

`@v0.1.0` installs that release. Leave it out to install the latest version.

## Coverage

One `ss_` function for each of 43 tests. Each function computes the sample size (give `power`) or the power (give `n`).

| Area | Functions |
|---|---|
| Means | `ss_one_mean`, `ss_paired_means`, `ss_two_means`, `ss_mann_whitney`, `ss_wilcoxon_signed_rank` |
| Analysis of variance | `ss_anova_oneway`, `ss_anova_rm`, `ss_ancova`, `ss_anova_factorial`, `ss_manova` |
| Proportions | `ss_one_prop`, `ss_two_props`, `ss_chisq`, `ss_mcnemar`, `ss_k_props`, `ss_cochran_q` |
| Diagnostic accuracy | `ss_auc`, `ss_two_aucs`, `ss_sensitivity`, `ss_specificity` |
| Correlation | `ss_one_cor`, `ss_two_cors`, `ss_two_dep_cors`, `ss_point_biserial` |
| Interrater agreement | `ss_kappa`, `ss_weighted_kappa`, `ss_icc`, `ss_bland_altman` |
| Scale development | `ss_cronbach`, `ss_cfa` |
| Regression | `ss_linreg`, `ss_linreg_r2change`, `ss_logistic`, `ss_poisson`, `ss_ordinal`, `ss_negbin` |
| Survival | `ss_logrank`, `ss_cox` |
| Prediction models | `ss_pred_dev_binary`, `ss_pred_dev_continuous`, `ss_pred_dev_survival`, `ss_pred_val_binary`, `ss_pred_val_continuous` |

Thirteen functions also support superiority, non-inferiority and equivalence designs (`hypothesis`, `margin`): `ss_one_mean`, `ss_paired_means`, `ss_two_means`, `ss_ancova`, `ss_one_prop`, `ss_two_props`, `ss_mcnemar`, `ss_two_aucs`, `ss_sensitivity`, `ss_specificity`, `ss_negbin`, `ss_logrank` and `ss_cox`.

Functions that work on a result:

| Function | Purpose |
|---|---|
| `compromise_power()` | Compromise power analysis: alpha and power for a fixed sample size, with beta / alpha = q |
| `sensitivity_analysis()` | Sample size or power for effects and alpha levels around the entered values |
| `power_curve()` | Power as a function of the sample size, or the sample size as a function of power |
| `dist_data()` | Distribution of the test statistic under H0 and H1 |
| `mcc_adjust()` | Sample size with a Bonferroni or FDR correction |
| `budget()` | Sample size inflated for dropout, and total cost |
| `print()`, `plot()` | Short summary, and plot of the H0 and H1 distributions |

## Examples

Sample size of an independent two-sample t-test:

```r
library(wsspas)
x = ss_two_means(d = 0.5, power = 0.8)
x
#> Independent two-sample t-test
#>   hypothesis: equality, alternative: two.sided, alpha = 0.05
#>   computed: n
#>   n = 64
#>   n_total = 128
#>   power = 0.801
```

Power for a given sample size. Here `n` is the size of group 1. What `n` means in each function is given on its help page.

```r
ss_two_means(d = 0.5, n = 50)
```

Non-inferiority of two proportions. For superiority and non-inferiority designs alpha defaults to 0.025, tested one-sided:

```r
ss_two_props(hypothesis = "noninferiority", p1 = 0.85, p2 = 0.85,
             margin = 0.10, power = 0.8)
```

Log-rank test:

```r
ss_logrank(hr = 0.7, p_event_trt = 0.4, p_event_ctrl = 0.5, power = 0.8)
```

Minimum sample size for developing a prediction model with a binary outcome (Riley et al. criteria):

```r
ss_pred_dev_binary(parameters = 10, prevalence = 0.2, cstatistic = 0.8)
```

Working with a result:

```r
budget(x, dropout = 10)      # 128 inflated to 143 for 10% dropout
mcc_adjust(x, m = 3)         # Bonferroni correction for 3 comparisons
sensitivity_analysis(x)
plot(x)
compromise_power(ss_two_means(d = 0.2, n = 50), q = 1.5)
```

Each function's help page gives its formulas and references, for example `?ss_two_means`. The full list: `help(package = "wsspas")`.

## Citation

```r
citation("wsspas")
```

## Authors

- Ahmet Kadir Arslan ([ORCID 0000-0001-8626-9542](https://orcid.org/0000-0001-8626-9542)), maintainer
- Cemil Çolak ([ORCID 0000-0001-5406-098X](https://orcid.org/0000-0001-5406-098X))

## License

GPL-3 (`LICENSE.md`).

Bug reports and questions: [GitHub issues](https://github.com/akarslan/wsspas/issues).
