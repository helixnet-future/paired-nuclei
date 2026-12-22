source("R/load.R")
panel <- simulate_panel()
dest <- "data/synthetic/panel.rds"
saveRDS(panel, dest, compress = "gzip", version = 3)
stopifnot(file.size(dest) < 5e6)
cat("Wrote", dest, file.size(dest), "bytes\n")
