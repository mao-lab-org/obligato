# Empirical-Bayes shrinkage of fitted pair models

Blends each pair covariance toward a target predicted from the two
constituents' singlet models. Singlet models are returned unchanged.

## Usage

``` r
apply_eb_pairs(
  models,
  S_sing,
  sing_labels,
  S_dbl,
  dbl_pair,
  lib_sing,
  lambda = "cv",
  grid = c(0, 0.25, 0.5, 0.75),
  R = 2000L,
  nfold = 5L,
  seed = 1L,
  min_pair = 30L
)
```

## Arguments

- models:

  Output of `fit_doublet_models()`.

- S_sing, sing_labels:

  Training singlet scores and their type labels.

- S_dbl, dbl_pair:

  Simulated training doublet scores and their pair labels.

- lib_sing:

  Library sizes of the training singlets, for the depth-share
  distribution.

- lambda:

  `"cv"` to select by cross-validation, or a number in `[0, 1]`.

- grid:

  Candidate values when `lambda = "cv"`. Must contain 0.

- R:

  Monte-Carlo draws per target.

- nfold:

  Cross-validation folds.

- seed:

  Seed for folds and Monte-Carlo draws.

## Value

A list with the updated `models`, the chosen `lambda`, and the `cv`
curve (`NULL` when lambda was supplied).
