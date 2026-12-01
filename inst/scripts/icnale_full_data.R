# Full-data analysis of the ICNALE GRA essay ratings (see README.md here).
library(drfsplit)
d <- readRDS("gra_long.rds")                 # from read_icnale_gra()
f    <- drf_fit(d, match = "match")                               # DIF + DRF + match + halo
fm   <- drf_fit(d, match = "match", drf = FALSE, start = f)       # null for the DRF test
fnh  <- drf_fit(d, match = "match", halo = FALSE, start = f)      # same model without halo
fnh0 <- drf_fit(d, match = "match", halo = FALSE, drf = FALSE, start = f)
print(f); print(drf_test(f, null_fit = fm)); print(drf_decompose(f)$criterion)
print(fnh); print(drf_test(fnh, null_fit = fnh0)); cat("flagged without halo:", sum(drf_decompose(fnh)$rater$flag), "\n")
print(design_check(assignment_from_data(d, match = "match"), fit = f))
saveRDS(f, "fit_full.rds")
