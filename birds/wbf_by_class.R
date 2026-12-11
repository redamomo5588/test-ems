# Per-class statistics of the wingbeat-related features and RCS in the Giuntini 2024 BirdScan data (Zenodo 10899141).
suppressMessages(library(jsonlite))
f <- c("feature17.rcs", "feature3.speed", "ACMaxPeakFreq", "ACSineRegrFreq", "ACFirstPeakAboveZeroFreq", "StftFreqOfHighestPeak", "spec_mod_freq", "spec_mea_freq", "fundFreqValHz", "feature19.durationOfEcho", "feature1.altitude_AGL", "feature15.polRatio")
q <- c(.01, .05, .25, .5, .75, .95, .99)
res <- list()
for (p in Sys.glob("/tmp/birds/zenodo_10899141/*.rds")) {
  x <- readRDS(p); e <- x$echoData; out <- list(rows = nrow(e), echoFiltersApplied = x$echoFiltersApplied, availableClasses = x$availableClasses,
                                             rfFeatures_head = head(x$rfFeatures, 200))
  for (thr in c(0, 0.5, 0.8)) {
    s <- e[!is.na(e$class_probability) & e$class_probability >= thr, ]
    tab <- list()
    for (cl in sort(unique(as.character(s$class)))) {
      w <- s[as.character(s$class) == cl, ]
      tab[[cl]] <- c(list(n = nrow(w)), lapply(setNames(f, f), function(cn) { v <- w[[cn]]; v <- v[is.finite(v)]; if (length(v)) list(n = length(v), q = unname(quantile(v, q)), mean = mean(v)) else NULL }))
    }
    out[[paste0("p_ge_", thr)]] <- tab
  }
  res[[basename(p)]] <- out
}
write(toJSON(res, auto_unbox = TRUE, digits = 8, null = "null", na = "null", pretty = TRUE), "birds/out/giuntini_by_class.json")
cat("written\n")
