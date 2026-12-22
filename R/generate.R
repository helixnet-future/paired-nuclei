# An independent fixture. Every label, count and effect is generated here.
simulate_panel <- function(seed = 117L, subjects = 24L) {
  stopifnot(subjects >= 6L, subjects %% 2L == 0L)
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  donors <- sprintf("D%03d", seq_len(subjects))
  design <- expand.grid(donor = donors, segment = c("PT", "TAL"),
                        state = c("baseline", "adaptive", "degenerative"),
                        stringsAsFactors = FALSE)
  design$arm <- ifelse(match(design$donor, donors) %% 2L == 1L, "A", "B")
  # Unequal coverage and donor-specific depth shared across states.
  sizes <- ifelse(design$state == "baseline", sample(22:37, nrow(design), TRUE),
                  sample(11:20, nrow(design), TRUE))
  meta <- design[rep(seq_len(nrow(design)), sizes), ]
  rownames(meta) <- NULL
  n <- nrow(meta)
  meta$cell_id <- sprintf("C%05d", seq_len(n))
  n_gene <- 128L
  depth <- rlnorm(n, 0, 0.44) * rlnorm(subjects, 0, 0.25)[match(meta$donor, donors)]
  base_mean <- exp(seq(log(0.025), log(1.8), length.out = n_gene))
  rates <- outer(base_mean, depth)
  # Opposite planted shifts, plus two within-segment null contrasts.
  for (j in 1:2) {
    focal <- meta$segment == c("PT", "TAL")[j]
    delta <- c(1.45, -1.45)[j] * (meta$state != "baseline") * focal
    subj <- rnorm(subjects, 0, .28)[match(meta$donor, donors)]
    rates[j, ] <- depth * exp(c(-1.25, 0.35)[j] + subj + delta + 0.14*(meta$arm == "B"))
  }
  counts <- matrix(rnbinom(length(rates), size = 1.8, mu = rates), nrow = n_gene,
                   dimnames = list(sprintf("G%03d", seq_len(n_gene)), meta$cell_id))
  counts[128L, ] <- counts[128L, ] + 1L
  zero <- c(1L, n)
  counts[, zero] <- 0L
  list(counts = Matrix::Matrix(counts, sparse = TRUE),
       metadata = meta[sample.int(n), ], seed = seed)
}
