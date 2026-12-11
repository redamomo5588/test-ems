# Read the Giuntini 2024 BirdScan .rds files (Zenodo 10899141, CC BY 4.0), write column statistics to JSON.
suppressMessages(library(jsonlite))
qs <- c(0, .01, .05, .25, .5, .75, .95, .99, 1)
key <- "rcs|cross|wing|wbf|flap|beat|freq|speed|vel|class|species|alt|height|size|diam|sigma|dbsm|amp|band|mass|feat"
desc <- function(x, name, depth = 0) {
  if (is.data.frame(x)) {
    cols <- lapply(names(x), function(cn) {
      v <- x[[cn]]; e <- list(name = cn, class = paste(class(v), collapse = "/"), n_na = sum(is.na(v)))
      if (is.numeric(v)) {
        w <- v[is.finite(v)]
        if (length(w)) {
          e$n <- length(w); e$mean <- mean(w); e$sd <- sd(w); e$q <- unname(quantile(w, qs))
          if (grepl(key, cn, ignore.case = TRUE) && length(w) > 20) { h <- hist(w, breaks = 50, plot = FALSE); e$hist <- list(counts = h$counts, breaks = h$breaks) }
        }
      } else {
        t <- sort(table(as.character(v)), decreasing = TRUE); e$n_unique <- length(t); e$top <- head(as.list(t), 25)
      }
      e
    })
    out <- list(name = name, kind = "data.frame", rows = nrow(x), columns = cols)
    cat_cols <- names(x)[sapply(x, function(v) (is.character(v) || is.factor(v)) && length(unique(v)) <= 40)]
    cat_cols <- cat_cols[grepl("class|species|type|label|group", cat_cols, ignore.case = TRUE)]
    num_cols <- names(x)[sapply(x, is.numeric)]; num_cols <- num_cols[grepl(key, num_cols, ignore.case = TRUE)]
    g <- list()
    for (cc in head(cat_cols, 3)) for (nc in head(num_cols, 15)) {
      s <- tapply(x[[nc]], x[[cc]], function(w) { w <- w[is.finite(w)]; if (length(w)) c(n = length(w), quantile(w, c(.05, .25, .5, .75, .95))) else NULL })
      g[[length(g) + 1]] <- list(by = cc, col = nc, table = s)
    }
    out$grouped <- g
    return(out)
  }
  if (is.list(x) && depth < 3) return(list(name = name, kind = "list", items = lapply(seq_along(x), function(i) desc(x[[i]], paste0(name, "$", ifelse(is.null(names(x)[i]) || names(x)[i] == "", i, names(x)[i])), depth + 1))))
  list(name = name, kind = paste(class(x), collapse = "/"), length = length(x), str = paste(capture.output(str(x, max.level = 1, list.len = 20)), collapse = "\n"))
}
res <- list()
for (f in Sys.glob("/tmp/birds/zenodo_10899141/*.rds")) {
  x <- readRDS(f); res[[basename(f)]] <- list(str = paste(capture.output(str(x, max.level = 2, list.len = 60)), collapse = "\n"), desc = desc(x, basename(f)))
}
dir.create("birds/out", showWarnings = FALSE)
write(toJSON(res, auto_unbox = TRUE, digits = 8, null = "null", na = "null", pretty = TRUE), "birds/out/giuntini_rds.json")
cat("written\n")
