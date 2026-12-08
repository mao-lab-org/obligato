# Reference-free iterative doublet detection and composition

Repeatedly clusters the currently unflagged cells, simulates
cross-cluster doublets, detects doublets, and removes them before the
next clustering round. Cluster pairs are proxies for cell-type pairs.
This mode currently uses PhiSpace score features only; the
reference-based library-size detector is not silently substituted
because it has not been validated for iterative clusters.

## Usage

``` r
compose_reffree(
  query,
  hc_singlets = NULL,
  target_rate,
  n_rounds = 4L,
  resolution = 1,
  npcs = 30L,
  min_pair = 6L,
  sing_min = 15L,
  seed = 1L,
  same_type = TRUE,
  pair_prior = c("frequency", "none"),
  cluster_fn = cluster_seurat,
  score_fn = score_phispace,
  norm_fn = function(sce) PhiSpace::scranTransf(sce)
)
```

## Arguments

- query:

  A genes-by-cells matrix-like object of raw non-negative counts.

- hc_singlets:

  Optional initial non-missing logical singlet calls.

- target_rate:

  Expected doublet fraction, strictly between zero and one.

- n_rounds:

  Number of removal/reclustering updates after round zero.

- resolution, npcs:

  Clustering parameters passed to `cluster_fn`.

- min_pair:

  Minimum simulated cells required for a cluster-pair model.

- sing_min:

  Minimum cells required for a cluster singlet model.

- seed:

  Non-negative integer controlling clustering-time scoring, simulation,
  and detector training.

- same_type:

  Also consider a same-cluster composition (default `TRUE`): each cell's
  top-scoring cluster paired with itself is added as one extra
  candidate, scored against a model fitted to simulated doublets of two
  distinct cells of that final-round cluster. Detection is unaffected.

- pair_prior:

  `"frequency"` (default) adds the log prior \\\log \pi\\, with
  \\\pi(\\a,b\\) = 2 p_a p_b\\ and \\\pi(\\a,a\\) = p_a^2\\ over
  final-round cluster frequencies, to each candidate before ranking;
  `"none"` ranks by likelihood alone.

- cluster_fn:

  Function returning one cluster label per supplied cell.

- score_fn:

  Advanced scoring function with the same interface as
  `score_phispace()`.

- norm_fn:

  Function that normalizes the temporary reference object.

## Value

An `obligato_reffree` object with per-cell composition, scores, flags,
final cluster membership, round diagnostics, and provenance.
