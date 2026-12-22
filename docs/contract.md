# Verification contract

An input is a named sparse count matrix (genes by cells, dgCMatrix) and a table keyed by cell_id. The table supplies donor, arm, segment and state. Barcode sets must match exactly. Negative, fractional and nonfinite counts are invalid. One donor belongs to one arm.

The fixture uses a fixed R seed of 117. Each donor contributes two simulated renal segments, PT and TAL. A donor effect and a cell-specific depth multiplier modulate negative-binomial counts. Metadata order is shuffled. G001 increases in altered PT and G002 decreases in altered TAL in both arms. All IDs and parameters are artificial. No source observations are resampled.

Count each zero-depth column and remove it. Compute each remaining depth across **all genes**. Per donor, arm, segment, side and marker, calculate the fraction of positive counts and mean log1p of counts per million. Pool adaptive and degenerative cells on the altered side before computing means. Apply a minimum of 20 eligible cells to each side separately. Subtract baseline from altered within donor and report medians across donors. A stratum with fewer than three pairs reports TOO_FEW_DONORS and missing estimates.

The signed-rank check applies to detection differences. All-zero differences return 1 by convention. Use an exact calculation only with fewer than 50 pairs, no zeros and no tied absolute differences. Otherwise use a continuity-corrected approximation. P-values are descriptive and unadjusted.

The dense verifier orders columns by metadata, explicitly iterates over donors and compares cell-level summaries after pairing. It checks keys, pair counts and both median changes on the default panel, with maximum absolute error bounded by 1e-10. The rank-test branch has separate unit tests. The dense implementation is deliberately limited to small fixtures.

The wrapper measures wall time from process launch through exit. Peak memory is the R child high-water mark from getrusage, including library loading, generation, serialization and verification. It excludes the Python parent. Hardware and dependency changes affect time, memory and compressed size. No fixed resource value serves as an accuracy score.
