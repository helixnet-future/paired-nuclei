source("R/load.R")
source("tests/reference.R")
fixture <- simulate_panel()
bytes <- local({
  path <- tempfile(fileext = ".rds")
  saveRDS(fixture, path, compress = "gzip", version = 3)
  size <- file.size(path)
  unlink(path)
  size
})
stopifnot(bytes < 5e6)
elapsed <- system.time(fit <- analyse_panel(fixture$counts,fixture$metadata))[["elapsed"]]
obs <- fit$results
ref <- dense_truth(fixture)
stopifnot(identical(obs[c("arm","segment","gene","pairs")],ref[c("arm","segment","gene","pairs")]),
          all(obs$status=="OK"), all(is.finite(obs$detection_p)), all(obs$pairs==12),
          fit$qc["excluded"]==2L)
err <- max(abs(obs$detection-ref$detection),abs(obs$expression-ref$expression))
signals <- with(obs, (segment=="PT" & gene=="G001") | (segment=="TAL" & gene=="G002"))
direction <- with(obs[signals,], mean(sign(detection)==ifelse(segment=="PT",1,-1)))
stopifnot(sum(signals)==4L, direction==1, err <= 1e-10)
metrics <- c(seed=fixture$seed, genes=nrow(fixture$counts), donors=length(unique(fixture$metadata$donor)),
             cells=ncol(fixture$counts), excluded_zero=unname(fit$qc["excluded"]), contrasts=nrow(obs),
             planted_contrasts=sum(signals), sign_accuracy=direction, tolerance=1e-10,
             max_abs_error=err, gzip_bytes=bytes, analysis_seconds=round(elapsed,6))
for (k in names(metrics)) cat(k, sprintf("%.16g",metrics[k]),"\n")
