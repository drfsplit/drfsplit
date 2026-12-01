library(drfsplit)
ff <- readRDS("fit_full.rds"); dfull <- drf_decompose(ff)
ref_dif <- dfull$criterion$dif; ref_gamma <- summary(ff$sdr, "report")["gamma", 1]
ref_u <- setNames(dfull$rater$drf, dfull$rater$rater)
lab <- c(k2 = "Random, 2 raters/essay", k4 = "Random, 4 raters/essay", k6 = "Random, 6 raters/essay",
         conf = "Confounded, 2 raters/essay")
rows <- list(); pts <- list()
for (dz in c("k2", "k4", "k6", "conf")) {
  fn <- sprintf("plasmode_%s.rds", dz); if (!file.exists(fn)) next
  r <- Filter(Negate(is.null), readRDS(fn))
  dcs <- lapply(r, function(x) tryCatch(design_check(x$assign, fit = ff), error = function(e) NULL))
  ok <- !vapply(dcs, is.null, TRUE); cat(dz, "connected designs:", sum(ok), "of", length(r), "\n")
  r <- r[ok]; dcs <- dcs[ok]
  D <- t(sapply(r, `[[`, "dif")); Dse <- t(sapply(r, `[[`, "dif_se"))
  pD <- t(sapply(dcs, function(z) z$criterion$se_dif))
  g <- sapply(r, `[[`, "gamma"); gse <- sapply(r, `[[`, "gamma_se")
  pg <- sapply(dcs, function(z) z$global$se[z$global$quantity == "gamma"])
  cu <- sapply(seq_along(r), function(i) { u <- r[[i]]$u; id <- dcs[[i]]$rater$identified
    nm <- dcs[[i]]$rater$rater[id]; if (length(nm) < 5 || all(u == 0)) NA else stats::cor(u[nm], ref_u[nm]) })
  rows[[dz]] <- data.frame(design = lab[dz], reps = length(r), conv = mean(sapply(r, `[[`, "conv") == 0),
    secs = mean(sapply(r, `[[`, "secs")),
    ident = mean(sapply(dcs, function(z) z$summary["prop_raters_identified"])),
    rel = mean(sapply(dcs, function(z) z$summary["median_drf_reliability"])),
    mde_id = mean(sapply(dcs, function(z) z$summary["median_mde"])),
    vif = mean(sapply(dcs, function(z) z$summary["mean_vif_dif"])),
    vif_g = mean(sapply(dcs, function(z) z$global$vif_drf[z$global$quantity == "gamma"])),
    corr_gu = mean(sapply(dcs, function(z) z$summary["max_abs_corr_gamma_u"])),
    D_bias = mean(abs(colMeans(D) - ref_dif)), D_empsd = mean(apply(D, 2, sd)),
    D_se = mean(Dse, na.rm = TRUE), D_pred = mean(pD),
    g_mean = mean(g), g_empsd = sd(g), g_se = mean(gse, na.rm = TRUE), g_pred = mean(pg),
    tau = mean(sapply(r, `[[`, "tau")), tau_zero = mean(sapply(r, `[[`, "tau")) < 1e-3,
    n_boundary = sum(sapply(r, function(x) x$tau < 1e-3)),
    cor_u = mean(cu, na.rm = TRUE),
    n_unident = mean(sapply(dcs, function(z) sum(!z$rater$identified))),
    D_cover = mean(abs(t(t(D) - ref_dif)) <= 1.96 * Dse, na.rm = TRUE),
    g_cover = mean(abs(g - ref_gamma) <= 1.96 * gse, na.rm = TRUE))
  pts[[dz]] <- data.frame(design = dz, what = c(rep("DIF", ncol(D)), "gamma"),
    emp = c(apply(D, 2, sd), sd(g)), pred = c(colMeans(pD), mean(pg)), model = c(colMeans(Dse, na.rm = TRUE), mean(gse, na.rm = TRUE)))
}
tab <- do.call(rbind, rows); pts <- do.call(rbind, pts)
saveRDS(list(tab = tab, pts = pts, ref_dif = ref_dif, ref_gamma = ref_gamma), "plasmode_summary.rds")
print(tab, digits = 3); print(pts, digits = 3)
