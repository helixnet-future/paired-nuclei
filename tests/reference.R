# Brute-force oracle for small fixtures only. Never used in the sparse implementation.
dense_truth <- function(panel) {
  x <- as.matrix(panel$counts)
  m <- panel$metadata
  x <- x[, m$cell_id, drop = FALSE]
  all_depth <- apply(x, 2L, sum)
  rows <- list()
  for (a in sort(unique(m$arm))) for (s in sort(unique(m$segment))) for (g in c("G001","G002")) {
    deltas <- list()
    for (d in unique(m$donor[m$arm == a])) {
      ok <- all_depth > 0 & m$donor == d & m$segment == s
      b <- which(ok & m$state == "baseline")
      t <- which(ok & m$state %in% c("adaptive","degenerative"))
      if (min(length(b), length(t)) < 20) next
      calc <- function(idx) c(sum(x[g,idx] > 0)/length(idx),
                              mean(log1p(x[g,idx]/all_depth[idx] * 1e6)))
      deltas[[d]] <- calc(t) - calc(b)
    }
    z <- do.call(rbind, deltas)
    stopifnot(nrow(z) >= 3L)
    rows[[length(rows)+1L]] <- data.frame(arm=a, segment=s, gene=g, pairs=nrow(z),
                                           detection=median(z[,1]), expression=median(z[,2]))
  }
  do.call(rbind,rows)
}
