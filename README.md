# drfsplit

Separating criterion DIF, differential rater functioning (DRF), and rater-writer
match effects in many-facet ratings, and checking before rating whether a
rating design can separate them.

```r
# install.packages("remotes")
remotes::install_github("drfsplit/drfsplit")
library(drfsplit)

f <- drf_fit(drf_example, match = "match")     # DIF + DRF + match + halo
f
drf_decompose(f)$criterion                      # criterion DIF with Wald tests
head(drf_decompose(f)$rater)                    # rater DRF, BH-adjusted flags
drf_test(f, drf_example)                        # LRT for DRF, Wald for DIF, match

# design planning: no ratings needed
a <- assignment_from_data(drf_example, match = "match")
design_check(a, n_criteria = 6, K = 4, sigma = 1, tau = 0.4, omega = 0.3)
```

Model: for writer n, rater r, criterion c, category k,
`logit = theta_n - delta_r + f_n (D_c + u_r) + gamma m_nr + v_nr - b_ck`,
with `theta ~ N(mu f, sigma^2)`, DRF `u ~ N(0, tau^2)`, halo `v ~ N(0, omega^2)`,
estimated by marginal maximum likelihood with the Laplace approximation (TMB).

Real-data illustration: ICNALE Global Rating Archives (not redistributed;
see `inst/scripts/README.md`).
