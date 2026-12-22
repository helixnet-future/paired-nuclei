# Paired Nuclei

[![Check benchmark](https://github.com/helixnet-future/paired-nuclei/actions/workflows/ci.yml/badge.svg)](https://github.com/helixnet-future/paired-nuclei/actions/workflows/ci.yml)

A compact benchmark for donor-paired single-nucleus analysis. An apparently small change to a barcode join, a normalization denominator or an eligibility filter can change the donor population behind a contrast. This project makes those changes observable with synthetic inputs and a separate dense calculation.

```mermaid
flowchart LR
    A[Seeded counts and shuffled metadata] --> B[Barcode and depth checks]
    B --> C[Sparse donor summaries]
    C --> D[Within-donor differences]
    A --> E[Dense reference loop]
    D --> F[Compare keys, counts and estimates]
    E --> F
    F --> G[JSON metrics]
```

## Run locally

Use R 4.3 or later with compatible Matrix and data.table releases, plus Python 3.9 or later on Linux or macOS. The tested environment uses R 4.6.0. Run from the repository root.

```sh
Rscript --vanilla -e 'install.packages(c("Matrix","data.table"), repos="https://cloud.r-project.org")'
Rscript --vanilla data/synthetic/generate.R
Rscript --vanilla tests/run.R
python3 benchmarks/run_benchmark.py
```

The generator writes a local, ignored RDS file. The benchmark regenerates the same fixture in memory on each run. It exits unsuccessfully if eligibility, the expected directions, size, numerical tolerance or time limit fail. Only dependency installation needs network access.

## Measured baseline

Three fresh processes on Apple silicon, macOS, R 4.6.0, Matrix 1.7-5 and data.table 1.18.4. [Raw runs](docs/baseline.json) include the dense reference check. Resource figures vary by platform.

| Metric | Observed |
| --- | ---: |
| Synthetic donors / cells / genes | 24 / 2,844 / 128 |
| Excluded zero-depth cells | 2 |
| Compressed fixture | 162,900 bytes |
| Verified contrasts / planted directions recovered | 8 / 4 of 4 |
| Maximum absolute error / tolerance | 1.78e-15 / 1e-10 |
| Wall time, median | 0.814 s |
| Peak worker RSS, median | 267.45 MiB |
| Local checks | 25 passed |

The four directions are deliberately built into the simulation. Recovery measures a software property. The other four contrasts have no planted state effect. Sampling variation is expected. These results support no inference about patients or biomarkers.

## Open engineering challenges

1. **Partitioned aggregation.** Read sparse columns in batches without changing all-gene depth or applying the 20-cell rule before combining batches. Compare every partition against the dense oracle, including donors split at a batch boundary.
2. **Rank ties and conditioning.** Preserve tie, zero and low-pair decisions across R versions. Expand the singleton examples in the tests into an exhaustive small-sample check of absolute ranks and reported methods.
3. **Large panels.** Replace per-marker intermediate tables with bounded-memory reductions. Preserve eight result keys and the numerical bounds on the small fixture before increasing the gene count. Measure the high-water mark separately from the dense reference.

See [the contract](docs/contract.md) for definitions and limits. Released under the [MIT license](LICENSE).
