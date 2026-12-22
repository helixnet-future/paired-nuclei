valid_key <- function(v) {
  length(v) > 0L && !anyNA(v) && all(nzchar(trimws(v))) && !anyDuplicated(v)
}

align_cells <- function(counts, metadata, targets) {
  if (!inherits(counts, "dgCMatrix")) stop("SPARSE_REQUIRED")
  if (!is.data.frame(metadata) || !all(c("cell_id", "donor", "arm", "segment", "state") %in% names(metadata)))
    stop("MISSING_FIELD")
  if (!valid_key(rownames(counts)) || !valid_key(targets) || !all(targets %in% rownames(counts)))
    stop("GENE_KEY")
  if (any(!is.finite(counts@x) | counts@x < 0 | counts@x != trunc(counts@x))) stop("INVALID_COUNT")
  if (!valid_key(colnames(counts)) || !valid_key(metadata$cell_id)) stop("BARCODE_KEY")
  if (!setequal(colnames(counts), metadata$cell_id)) stop("BARCODE_MISMATCH")
  md <- as.data.frame(metadata)[match(colnames(counts), metadata$cell_id), , drop = FALSE]
  for (key in c("donor", "arm", "segment", "state")) {
    md[[key]] <- trimws(as.character(md[[key]]))
    if (anyNA(md[[key]]) || any(!nzchar(md[[key]]))) stop("INVALID_LABEL")
  }
  if (anyDuplicated(unique(md[c("donor","arm")])$donor)) stop("DONOR_ARM_CONFLICT")
  if (!all(md$state %in% c("baseline", "adaptive", "degenerative"))) stop("UNKNOWN_STATE")
  depth <- Matrix::colSums(counts)
  use <- depth > 0
  if (!any(use)) stop("NO_POSITIVE_LIBRARY")
  list(metadata = md[use, , drop = FALSE], counts = counts[targets, use, drop = FALSE],
       depth = unname(depth[use]), removed = sum(!use))
}

rank_summary <- function(delta) {
  if (all(delta == 0)) return(list(p = 1, method = "all_zero"))
  exact <- !any(delta == 0) && !anyDuplicated(abs(delta)) && length(delta) < 50L
  p <- stats::wilcox.test(delta, mu = 0, exact = exact, correct = !exact)$p.value
  list(p = p, method = if (exact) "exact" else "approximation")
}

analyse_panel <- function(counts, metadata, targets = c("G001","G002"),
                          min_cells = 20L, min_pairs = 3L) {
  stopifnot(min_cells >= 1L, min_pairs >= 1L)
  x <- align_cells(counts, metadata, targets)
  md <- x$metadata
  strata <- unique(md[c("arm","segment")])
  # Collapse before aggregation, so the combined estimate is cell-weighted within donor.
  md$side <- ifelse(md$state == "baseline", "baseline", "altered")
  summary <- do.call(rbind, lapply(targets, function(g) {
    y <- as.numeric(x$counts[g, ])
    z <- data.table::data.table(donor = md$donor, arm = md$arm, segment = md$segment,
                                side = md$side, present = y > 0, value = log1p(y * 1e6 / x$depth))
    z[, .(n = .N, detection = mean(present), expression = mean(value)),
      by = .(arm, segment, donor, side)][, gene := g][]
  }))
  summary <- as.data.frame(summary)
  keys <- c("arm","segment","donor","gene")
  eligible <- summary[summary$n >= min_cells, ]
  pairs <- merge(eligible[eligible$side == "baseline", ], eligible[eligible$side == "altered", ],
                 by = keys, suffixes = c("_b","_a"))
  grid <- merge(strata, data.frame(gene = targets), by = NULL)
  results <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
    k <- grid[i, ]
    p <- pairs[pairs$gene == k$gene & pairs$arm == k$arm & pairs$segment == k$segment, ]
    good <- nrow(p) >= min_pairs
    dd <- p$detection_a - p$detection_b
    dx <- p$expression_a - p$expression_b
    rank <- if (good) rank_summary(dd) else list(p = NA_real_, method = "skipped")
    data.frame(k, pairs = nrow(p), status = if (good) "OK" else "TOO_FEW_DONORS",
               detection = if (good) median(dd) else NA_real_,
               expression = if (good) median(dx) else NA_real_,
               detection_p = rank$p, method = rank$method, row.names = NULL)
  }))
  results <- results[order(results$arm, results$segment, results$gene), ]
  rownames(results) <- NULL
  list(results = results, summary = summary,
       qc = c(total = ncol(counts), excluded = x$removed, analyzed = length(x$depth)))
}
