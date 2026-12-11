# Joint RCS x wingbeat per class, same echoes (Giuntini 2024 BirdScan, Zenodo 10899141, 9.4 GHz).
# Wingbeat estimators carried by the dataset: autocorrelation max peak (ACMaxPeakFreq + height), harmonic product spectrum
# (HPSfundFreHz1, loHPSfundFreHz_1), STFT highest peak. "Consistent" subset = AC and HPS estimators agree within 1 or 2 Hz.
suppressMessages(library(jsonlite))
qv <- c(.01, .05, .25, .5, .75, .95, .99)
Q <- function(v) { v <- v[is.finite(v)]; if (length(v)) list(n = length(v), q = unname(quantile(v, qv)), mean = mean(v)) else NULL }
H2 <- function(a, b, ab, bb) { ok <- is.finite(a) & is.finite(b); if (sum(ok) < 20) return(NULL)
  t <- table(cut(a[ok], ab, include.lowest = TRUE), cut(b[ok], bb, include.lowest = TRUE)); list(rcs_dbsm_breaks = ab, wbf_hz_breaks = bb, counts = matrix(as.integer(t), nrow = nrow(t))) }
est <- c("ACMaxPeakFreq", "HPSfundFreHz1", "loHPSfundFreHz_1", "StftFreqOfHighestPeak", "ACSineRegrFreq")
rb <- seq(-60, 0, by = 2); wb <- seq(0, 60, by = 1)
res <- list()
for (p in Sys.glob("/tmp/birds/zenodo_10899141/*.rds")) {
  e <- readRDS(p)$echoData
  e$rcs_dbsm <- 10 * log10(e$feature17.rcs)
  out <- list(rows = nrow(e), estimators_present = est[est %in% names(e)])
  for (thr in c(0, 0.5, 0.8)) {
    s <- e[!is.na(e$class_probability) & e$class_probability >= thr, ]
    tab <- list()
    for (cl in sort(unique(as.character(s$class)))) {
      w <- s[as.character(s$class) == cl, ]
      r <- list(n = nrow(w), rcs_dbsm = Q(w$rcs_dbsm), speed = Q(w$feature3.speed))
      for (k in est[est %in% names(w)]) r[[k]] <- Q(w[[k]])
      for (tol in c(1, 2)) {
        ok <- is.finite(w$ACMaxPeakFreq) & is.finite(w$HPSfundFreHz1) & abs(w$ACMaxPeakFreq - w$HPSfundFreHz1) <= tol & w$ACMaxPeakFreq > 2.5
        c2 <- w[ok, ]
        r[[paste0("consistent_tol", tol, "Hz")]] <- list(n = nrow(c2), share = nrow(c2) / max(1, nrow(w)), wbf_hz = Q((c2$ACMaxPeakFreq + c2$HPSfundFreHz1) / 2),
                                                          rcs_dbsm = Q(c2$rcs_dbsm), speed = Q(c2$feature3.speed),
                                                          cor_rcs_wbf = if (nrow(c2) > 20) cor(c2$rcs_dbsm, (c2$ACMaxPeakFreq + c2$HPSfundFreHz1) / 2, use = "complete.obs", method = "spearman") else NULL,
                                                          hist2d = H2(c2$rcs_dbsm, (c2$ACMaxPeakFreq + c2$HPSfundFreHz1) / 2, rb, wb))
      }
      tab[[cl]] <- r
    }
    out[[paste0("p_ge_", thr)]] <- tab
  }
  res[[basename(p)]] <- out
}
j <- toJSON(res, auto_unbox = TRUE, digits = 7, null = "null", na = "null", pretty = TRUE)
cat("json chars:", nchar(j), "\n")
writeLines(as.character(j), "birds/out/giuntini_joint.json")
cat("written bytes:", file.size("birds/out/giuntini_joint.json"), "\n")
if (file.size("birds/out/giuntini_joint.json") < 100) quit(status = 1)
