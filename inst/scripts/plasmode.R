args <- commandArgs(TRUE); design <- args[1]; reps <- as.integer(args[2]); seed0 <- as.integer(args[3])
library(drfsplit)
d <- readRDS("gra_long.rds")
essays <- unique(d$writer); raters <- unique(d$rater)
reg <- tapply(d$region, d$writer, `[`, 1)[essays]
l1 <- tapply(d$rater_l1, d$rater, `[`, 1)[raters]
make_assign <- function(design) {
  if (design %in% c("k2", "k4", "k6")) {
    k <- as.integer(sub("k", "", design))
    perm <- sample(raters); ord <- sample(essays)
    do.call(rbind, lapply(seq_along(ord), function(i)
      data.frame(writer = ord[i], rater = perm[((i - 1) + 0:(k - 1)) %% length(raters) + 1])))
  } else if (design == "conf") {
    idr <- raters[l1 == "Indonesian"]; oth <- raters[l1 != "Indonesian"]
    do.call(rbind, lapply(essays, function(e)
      data.frame(writer = e, rater = if (reg[e] == "IDN") c(sample(idr, 1), sample(oth, 1)) else sample(oth, 2))))
  }
}
res <- vector("list", reps)
for (i in seq_len(reps)) {
  set.seed(seed0 + i)
  a <- make_assign(design)
  key <- paste(d$writer, d$rater); s <- d[key %in% paste(a$writer, a$rater), ]
  t0 <- Sys.time()
  f <- tryCatch(suppressWarnings(drf_fit(s, match = "match")), error = function(e) NULL)
  if (is.null(f)) next
  dd <- drf_decompose(f); fx <- summary(f$sdr, "report"); rp <- summary(f$sdr, "report")
  res[[i]] <- list(design = design, rep = i, conv = f$opt$convergence, secs = as.numeric(Sys.time() - t0, units = "secs"),
    dif = dd$criterion$dif, dif_se = dd$criterion$se, gamma = fx["gamma", 1], gamma_se = fx["gamma", 2],
    tau = rp["tau", 1], mu = fx["mu", 1], u = setNames(dd$rater$drf, dd$rater$rater), u_se = setNames(dd$rater$se, dd$rater$rater),
    assign = assignment_from_data(s, match = "match"))
  saveRDS(res, sprintf("plasmode_%s.rds", design))
  cat(design, i, round(res[[i]]$secs, 1), "\n")
}
