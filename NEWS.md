# wsspas 0.1.0

* First version of the package: the calculation engine of the WSSPAS web
  application (version 4.x) as an R package. All calculations of the
  application, including the effect size calculators, come from the package.
* English interface: one `ss_` function for each of 43 tests, plus
  `power_curve()`, `dist_data()`, `sensitivity_analysis()`, `mcc_adjust()`,
  `budget()`, and `print()` and `plot()` methods.
* Interrater agreement: `ss_kappa()` (kappa coefficient, 2 to 6 raters and 2 to
  5 unordered categories), `ss_weighted_kappa()` (two raters, 3 to 5 ordered
  categories, quadratic or linear weights), `ss_icc()` (intraclass correlation
  coefficient, one-way and two-way consistency models, exact F test) and
  `ss_bland_altman()` (Bland-Altman limits of agreement).
* Scale development: `ss_cronbach()` (Cronbach's alpha, F test) and `ss_cfa()`
  (confirmatory factor analysis, RMSEA-based tests of close, not-close and
  exact fit). The result of `ss_cfa()` includes a `message` on what the
  sample size covers.
* `compromise_power()`: compromise power analysis (Erdfelder, 1984). For a
  fixed sample size, finds alpha, beta, power and the critical value with
  beta / alpha = q. Equality hypothesis only.
* Licensed under GPL-3.
* English error messages that name the argument to fix (for example
  "Give the effect size 'd'." or "'hr' must not be 1 (its value under H0).").
