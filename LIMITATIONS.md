# Limitations

Read this before interpreting or publishing results.

## Biology and statistics
- H1 bars are cycles in a distance matrix. They are not validated chromatin loops.
- The package does not report where on the genome a cycle lies.
- There is no null model, p-value, confidence interval or replicate handling.
- Sequencing depth is not equalized. Downsample to similar depth before comparing samples.

## Distances
- Inverse distances need not satisfy the triangle inequality. They are not 3D distances.
- Genomic distance decay is not removed. A cycle can reflect it rather than specific contacts.
- Inverse distance is strongly affected by genomic separation and is noisy at low counts.
- Linear mode clips at the 99th percentile, so the strongest contacts tie at distance 0.

## Persistence
- The noise cutoffs (log ratio 0.2; fraction 0.02) are heuristics and are not calibrated.
- H1 and H2 use log(death/birth) in inverse mode. H0 and linear mode use absolute length.
- Max distance is a quantile of each window, so delta grids differ between samples. Do not compare
  `surface` arrays element by element across samples.
- Bars still alive at the max distance are cut off there.
- `h1_mean` and `h2_mean` depend on the delta grid (log-spaced in inverse mode).

## Two parameters
- Only the Hilbert function (feature counts) is computed, at 10 keep levels by default. It has no
  rank invariant or signed barcodes, and features are not tracked from one level to the next.
- Degree-Rips here is one diagonal slice at fixed k, not the full Degree-Rips bifiltration.
- Removing sparse bins can itself open gaps and create cycles.

## Input and size
- .hic files only (no .cool or .mcool), one chromosome at a time, 10 to 1500 bins per window.
- H2 is skipped above 300 bins by default.
- The chosen normalization must exist in the file.
- Bins without usable contacts are dropped.
