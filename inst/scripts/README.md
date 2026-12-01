# Reproduction scripts

The ICNALE Global Rating Archives may not be redistributed. Register at
https://language.sakura.ne.jp/icnale/download.html, download `ICNALE_GRA_2.1.zip`,
extract `ICNALE GRA 2_1.xlsx`, and run:

```r
library(drfsplit)
d <- read_icnale_gra("path/to/ICNALE GRA 2_1.xlsx")   # 111,994 essay ratings
saveRDS(d, "gra_long.rds")
```

then `icnale_full_data.R` (full-data fits), `plasmode.R <design> <reps> <seed>`
with designs `k2`, `k4`, `k6`, `conf` and seeds 2000, 4000, 6000, 1000
(20 replications each), and `plasmode_summary.R`.
