# Changelog

## Obligato 0.0.0.9006 (development)

- Bug fix:
  [`compose()`](https://mao-lab-org.github.io/obligato/reference/compose.md)
  no longer stops with “the leading minor of order 1 is not positive”
  when a type has exactly two high-confidence singlets (or two types
  have one each). Such a pair’s simulated doublets are all identical, so
  its covariance is singular. The model is now skipped with a warning
  that names it. Runs that succeeded before give identical results.
- New vignette “Getting started with Obligato” and a complete case study
  on the 10x Genomics 10k PBMC dataset (package website).
- Example data in `inst/extdata`: 2,000 cells of the 10k PBMC dataset
  with scDblFinder calls, and an eight-type subset of the Azimuth PBMC
  reference.
- The README is now a short overview; the option details moved to the
  vignette and the version history to this file.

## Obligato 0.0.0.9005 (2026-12-08)

No result changes.

- Fixed scoring uses only exported PhiSpace functions (`codeY()`,
  `mvr()`); the scores are identical to those of earlier versions.
- Under `ranking = "score"`,
  [`compose()`](https://mao-lab-org.github.io/obligato/reference/compose.md)
  warns when droplets receive no composition call and counts them in
  `info$n_no_call`. The default `ranking = "gene"` calls a pair for
  every droplet.

## Obligato 0.0.0.9004 (2026-12-07)

- New default detection threshold (`threshold_sims = "natural"`). The
  ECDF crossover is now calibrated on doublets simulated from random
  pairs of high-confidence singlets, so same-type and related-type pairs
  appear in their natural share. This threshold flags more droplets and
  misses fewer doublets.
- The earlier threshold, calibrated on the detector’s own heterotypic
  training doublets, is still reported: `info$threshold_training` and
  `info$flag_rate_training`. `threshold_sims = "training"` restores the
  0.0.0.9003 calls.

## Obligato 0.0.0.9003 (2026-10-19)

New defaults; all change results.

- Fixed scoring (`scoring = "fixed"`): one size constant and one score
  normalisation, both taken from the high-confidence singlets, for every
  droplet. A droplet’s score no longer depends on the other droplets in
  the matrix.
- Gene-level detection features (`gene_features = TRUE`): a multinomial
  model over each type’s 50 most enriched genes compares the best
  two-type explanation of a droplet’s counts with the best one-type
  explanation.
- Gene-weighted composition ranking (`ranking = "gene"`), with the gene
  weight chosen per run on simulated droplets (`gene_tau = "select"`;
  the grid includes 0).
- Shared covariance for the composition models (`shared_cov = 0.25`).
- The settings of 0.0.0.9002 are reproduced exactly by
  `compose(..., scoring = "per_matrix", gene_features = FALSE, ranking = "score", shared_cov = 0)`.

## Obligato 0.0.0.9002 (2026-09-29)

- Same-type compositions (`same_type = TRUE`) and a frequency prior over
  pairs (`pair_prior = "frequency"`), both on by default. Detection is
  unchanged.

## Obligato 0.0.0.9001 (2026-09-09 to 2026-09-23)

- Stricter input checks in the user-facing functions.
- Empirical-Bayes shrinkage of the pair covariances (`eb`, `eb_lambda`),
  applied to the detection features only; compositions are identical
  with and without it.
- [`compose()`](https://mao-lab-org.github.io/obligato/reference/compose.md)
  fails with an error when pair models and scores use different
  cell-type vocabularies.
- Per-droplet detection features are kept in the result
  (`detection_features`).

## Obligato 0.0.0.9000 (2026-08-20 to 2026-09-09)

- First version:
  [`compose()`](https://mao-lab-org.github.io/obligato/reference/compose.md),
  [`compose_reffree()`](https://mao-lab-org.github.io/obligato/reference/compose_reffree.md)
  and the evaluation functions.
- Conformal prediction sets (`output = "conformal"`).
- Library-size detection features (total counts, detected genes, total
  counts relative to the cell’s type) and several annotation levels.
