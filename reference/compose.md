# Identify doublet composition with an optional detector

Scores a count matrix against one or more labelled references, learns
logit-normal models for synthetic heterotypic and (by default) same-type
doublets, and assigns candidate cell-type pairs. The built-in detector
combines PhiSpace score features with library-size features and
gene-level likelihood features. Composition ranks pairs by their score
likelihood plus, by default, a gene-level likelihood. Composition is
calculated for every query cell; use `flag` to select calls made by the
chosen detector.

## Usage

``` r
compose(
  query,
  reference,
  phenotypes,
  hc_singlets,
  hc_labels = NULL,
  detector = "builtin",
  detector_threshold = NULL,
  threshold_sims = c("natural", "training"),
  n_threshold_sims = 20000L,
  n_per_pair = 200L,
  candidates = c("all5", "flex2", "fix1"),
  same_type = TRUE,
  pair_prior = c("frequency", "none"),
  scoring = c("fixed", "per_matrix"),
  gene_features = TRUE,
  ranking = c("gene", "score"),
  gene_tau = "select",
  gene_tau_grid = .GENE_TAU_GRID,
  n_validation = 6000L,
  shared_cov = 0.25,
  output = c("top1", "topk", "conformal"),
  k = 3L,
  alpha = 0.1,
  seed = 1L,
  eb = TRUE,
  eb_lambda = 0.75,
  eb_grid = seq(0, 1, by = 0.1),
  eb_R = 2000L,
  eb_nfold = 5L,
  store_features = TRUE,
  score_fn = score_phispace,
  raw_score_fn = phispace_raw_scorer
)
```

## Arguments

- query:

  A genes-by-cells matrix-like object containing raw non-negative
  counts.

- reference:

  A labelled `SingleCellExperiment`; for multiple annotation levels, a
  list with one reference per element of `phenotypes`.

- phenotypes:

  Character vector naming the label column in each reference. The first
  level defines composition; later levels add detection features.

- hc_singlets:

  Non-missing logical vector identifying high-confidence singlets.

- hc_labels:

  Optional labels for the high-confidence singlets. Supply either one
  value per query cell or one value per `TRUE` in `hc_singlets`.

- detector:

  `"builtin"`, `"none"`, a logical call vector, or a numeric score
  vector. Numeric scores require `detector_threshold`.

- detector_threshold:

  Threshold for a numeric external detector score.

- threshold_sims:

  Simulated doublets the built-in detector's ecdf-crossover threshold is
  calibrated on. `"natural"` (default): `n_threshold_sims` doublets,
  each the sum of two distinct high-confidence singlets drawn at random,
  so same-type and within-lineage pairs occur in their natural share;
  the detector never trains on them. `"training"`: the detector's own
  heterotypic training doublets (the rule up to version 0.0.0.9003),
  which gives a higher threshold: fewer droplets flagged, more doublets
  missed. `"natural"` needs `scoring = "fixed"`; with
  `scoring = "per_matrix"` the default falls back to `"training"`. Both
  thresholds and both flag rates are reported (see Detection threshold).

- n_threshold_sims:

  Number of natural-mix doublets for `threshold_sims = "natural"`.

- n_per_pair:

  Number of synthetic doublets generated per heterotypic pair.

- candidates:

  Candidate-pair strategy.

- same_type:

  Also consider a same-type composition (default `TRUE`): the
  top-scoring type paired with itself is added as one extra candidate
  per droplet, scored against a model fitted to simulated doublets of
  two cells of that type. `FALSE` restores the heterotypic-only
  composition exactly. Affects composition only; see "Same-type
  compositions and the pair prior".

- pair_prior:

  `"frequency"` (default) weights each candidate pair by how often two
  randomly drawn high-confidence singlets would form it, \\\pi(\\a,b\\)
  = 2 p_a p_b\\ and \\\pi(\\a,a\\) = p_a^2\\; `"none"` ranks by
  likelihood alone. Affects composition only.

- scoring:

  `"fixed"` (default) makes each droplet's scores depend only on its own
  counts; `"per_matrix"` uses `score_fn`, which normalises within each
  scored matrix (the behaviour before version 0.0.0.9003). See
  "Scoring".

- gene_features:

  Add the gene-level detection features `gene_lr` and `gene_lr_pu`
  (default `TRUE`). See "Gene-level evidence".

- ranking:

  `"gene"` (default) ranks composition candidates with the gene term;
  `"score"` uses the score likelihood and the candidate rule alone. See
  "Composition ranking".

- gene_tau:

  Weight of the gene log-likelihood in the ranking: `"select"` (default)
  chooses it on simulated validation droplets, or give a number `>= 0`.
  `"select"` needs `scoring = "fixed"`.

- gene_tau_grid:

  Candidate weights for `gene_tau = "select"`.

- n_validation:

  Number of simulated validation droplets used to select `gene_tau`.

- shared_cov:

  Weight in `[0, 1)` that blends every composition model's covariance
  toward the mean heterotypic pair covariance (default `0.25`).
  Composition only; `0` turns it off.

- output:

  One top pair, the top `k` pairs, or a conformal set.

- k:

  Number of pairs returned when `output = "topk"`.

- alpha:

  Miscoverage level for conformal sets.

- seed:

  Non-negative integer controlling simulation, scoring, and training.

- eb:

  Shrink the doublet-pair covariances toward a target predicted from the
  constituents' singlet models (default `TRUE`). `FALSE` restores the
  previous Ledoit-Wolf-only behaviour exactly.

- eb_lambda:

  A number in `[0, 1]` fixing the shrinkage weight (default `0.75`), or
  `"cv"` to choose it by cross-validated detection AUPRC on the
  simulated doublets. Cross-validation needs no ground truth and can
  return 0, declining to shrink; see the caution below on what it can
  resolve.

- eb_grid:

  Candidate weights for `eb_lambda = "cv"`; must contain 0.

- eb_R:

  Monte-Carlo draws used to build each target.

- eb_nfold:

  Cross-validation folds for `eb_lambda = "cv"`.

- store_features:

  Keep the per-droplet detection features in the result (default
  `TRUE`). The features are computed either way when the built-in
  detector is used; storing them costs roughly
  `(7 * levels + 5) * ncol(query) * 8` bytes, about 1.5 MB for 10,000
  droplets at two annotation levels and 150 MB at one million. Set
  `FALSE` for very large queries. With a supplied `detector` the
  features are not otherwise needed, so `TRUE` adds one pair-likelihood
  pass.

- score_fn:

  Advanced scoring function with the same interface as
  `score_phispace()`; used only with `scoring = "per_matrix"`.

- raw_score_fn:

  Advanced: a factory `function(reference, phenotypes, genes)` returning
  `function(counts, size_constant)`, which gives raw (un-normalised)
  scores, droplets by types, that depend on each droplet's own counts
  only. Used only with `scoring = "fixed"`.

## Value

An `obligato_composition` object containing composition calls, detection
scores and flags, the per-droplet detection features, fitted composition
models, parameters, and provenance. `info$n_no_call` counts the droplets
without a composition call; under `ranking = "score"` this happens when
none of a droplet's candidate pairs has a fitted model, and `compose()`
warns. The default `ranking = "gene"` calls a pair for every droplet.

## Scoring

With `scoring = "fixed"` every droplet is scored the same way, whatever
else is in the matrix: counts are log-normalised with size factor \\s =
\mathrm{total}/C\\, where \\C\\ is the mean total of the high-confidence
singlets; PhiSpace's projection is centred on the reference; and each
score column is shifted by the singlets' median and divided by their
maximum absolute deviation. The query, the singlets, the simulated
doublets and the validation droplets therefore sit on one scale. Under
`"per_matrix"` they are normalised separately, and on data where the
simulated doublets greatly outnumber the singlets (as when there are
many types) the query and the training doublets sit on different scales.
`info$score_clip_share` records the share of query scores outside \\(-1,
1)\\, which the logit transform clips.

## Gene-level evidence

A small second cell barely moves the normalised scores but adds counts
of its own marker genes. The gene model takes, per type, the 50 genes
most enriched in that type's high-confidence singlets plus one "rest"
category. A singlet of type \\t\\ is multinomial with probabilities
\\0.98\\p_t + 0.02\\\bar p\\; a pair \\\\a, b\\\\ with \\0.98\\(w p_a +
(1-w) p_b) + 0.02\\\bar p\\, the mixing weight \\w\\ maximised over a
grid from 0.02 to 0.98. For detection, `gene_lr` is the best pair
log-likelihood minus the best singlet log-likelihood and `gene_lr_pu`
the same per count. They are cross-fitted: the singlets are split into
two folds by type, and no droplet is scored with a profile built from
itself or its constituents. The markers are in
`detection_model$gene_markers`.

## Composition ranking

With `ranking = "gene"` the candidate rule of `candidates`, `same_type`
and `pair_prior` first gives a control call. A same-type control call is
kept. Otherwise the call is the heterotypic pair, over all fitted pairs,
that maximises score log-likelihood + \\\tau\\ gene log-likelihood + log
prior. `gene_tau = "select"` chooses \\\tau\\ from `gene_tau_grid` by
exact-pair accuracy on `n_validation` simulated droplets, each the sum
of two distinct high-confidence singlets drawn at random (ties go to the
smaller value; the grid contains 0, so the gene term can be declined).
The chosen value and the validation curve are in `info$gene_tau`. With
`output = "topk"`, rank 1 is this call and later ranks are heterotypic
pairs in the same order; the table adds `gene_ll` (missing for a
same-type call). Conformal output ignores the ranking options.

Measured on four benchmark datasets (lung nuclei, two tonsil batches,
PBMC), fixed scoring with this ranking and `shared_cov = 0.25` raised
pooled exact-pair accuracy on experimentally captured two-cell doublets
from 47.2 / 62.5 / 60.3 / 64.1% to 56.7 / 65.1 / 62.9 / 69.0%, with
same-type accuracy within 4.1 points of the previous default.

**Restoring the previous defaults:**
`scoring = "per_matrix", gene_features = FALSE, ranking = "score", shared_cov = 0`
reproduces version 0.0.0.9002 exactly; `threshold_sims = "training"`
alone reproduces version 0.0.0.9003.

## Detection threshold

The built-in detector flags a droplet when its score exceeds the ecdf
crossover: the threshold at which the miss rate on simulated doublets
equals the flag rate on the query. From version 0.0.0.9004 the simulated
doublets are a natural mix that includes same-type pairs
(`threshold_sims = "natural"`). Calibrating on the detector's own
heterotypic training doublets, as before, set the threshold against the
doublets it finds easiest. On three benchmark datasets (two tonsil
batches, PBMC) the natural-mix threshold about halved the missed
doublets (472 / 678 / 363 to 240 / 300 / 185) while the false-positive
rate on singlets rose from 0.3-1.2% to 2.2-4.8%; on a standard PBMC run
most of the extra flags were within-lineage pairs. Both calls are
returned: `info$threshold` and `flag` use the chosen rule;
`info$threshold_training` and `info$flag_rate_training` give the
training-doublet threshold and the share of droplets it flags, and
`detection_score > info$threshold_training` reproduces its calls.
Printing the result shows both flag rates.

## Per-droplet detection features

`detection_features` holds one row per query droplet, row-named by
droplet, in query column order. Alongside the score summaries and the
three library-size features it carries `sing_LL`, `dbl_LL` and their
difference `ll_diff`: how much better the best two-type model explains a
droplet than the best one-type model. That quantity answers a question
the library-size statistic cannot, namely whether a droplet of entirely
ordinary size is doublet-like at all, and it is the basis for judging
whether a group of calls is supported.

`ll_diff` compares the best pair over all pairs against the best
singlet. To assess the pair that was actually reported instead, subtract
`sing_LL` from the `ll` of that droplet's row in `composition`; the two
differ whenever the reported pair is not the global maximum, which the
candidate rule does not guarantee.

With a supplied `detector`, only the primary annotation level
contributes. The per-level models exist solely inside the built-in
detector's path, and the composition models are keyed on the primary
level's types, so a second level's scores cannot be evaluated against
them.

## Same-type compositions and the pair prior

A doublet can contain two cells of the same type. With
`same_type = TRUE` each droplet's candidates are the heterotypic pairs
among its five highest-scoring types plus one same-type candidate, the
top type paired with itself. Its model is fitted to simulated doublets
built from two distinct high-confidence singlets of that type. On
experimentally captured doublets this names about 55-64% of real
same-type doublets correctly, at a cost of about 3 percentage points on
heterotypic doublets, almost all between closely related subtypes.

The same-type training doublets are scored in their own pool with the
high-confidence singlets, separately from the heterotypic training pool,
so the detector, its features and its scores are identical whether or
not `same_type` is used.

In score space a same-type doublet closely resembles a singlet of that
type, so a same-type call means "only this type is evident"; whether the
droplet holds one cell or two is the detector's question, not
composition's.

`pair_prior = "frequency"` adds the log prior to each candidate's
log-likelihood before ranking. When the scores cannot separate two
candidates, the pair made of more common types wins. This raises
accuracy on the realistic mix of doublets and lowers it when every pair
is weighted equally (balanced accuracy), because rarer-type pairs are
pulled toward common explanations. The frequencies come from the
high-confidence singlets. Conformal output (`output = "conformal"`)
ignores both options.

## Shrinkage of the doublet-pair covariances

Each pair model needs a covariance over the cell-type score vector, and
a reference with `T` types has `T(T-1)/2` pairs to estimate, each from
the simulated doublets of that pair alone. When the score dimension is
large relative to those samples the estimates are noisy, and the noise
is worst exactly where the data are thinnest.

With `eb = TRUE` (the default) each pair covariance is blended toward a
target predicted from the two constituents' *singlet* models,
\$\$\Sigma\_{eb} = (1-\lambda)\\\Sigma\_{lw} + \lambda\\\Sigma_0,\$\$
where \\\Sigma_0\\ follows from the fact that a doublet's counts are the
sum of its constituents', so its score vector is approximately a
depth-weighted mixture of theirs. Because every type appears in many
pairs, its singlet model is estimated from far more cells than any
single pair model, which is where the strength being borrowed comes
from. Singlet models are never shrunk.

**The shrunk models are used for the detection features only.**
Composition is computed from the unshrunk models, so `compose()` returns
identical composition calls with and without `eb`. That split is
empirical: across the three benchmark datasets shrinkage improves
detection at every weight tested (+0.5 to +1.3 percentage points of
AUPRC) and does not improve deconvolution (-0.31, -0.03 and 0.00 points,
none significant). The mechanism is that shrinking a pair toward a
target built from its own constituents stabilises the *level* of the
pair likelihood, which detection consumes as scalar features, while
making different pairs more alike — which is precisely what the arg-max
across pairs has to separate.

The default weight is fixed at `0.75` rather than cross-validated. The
detection response is flat between about 0.7 and 0.9, so a fixed value
costs little against per-dataset tuning, and 0.75 keeps a margin from
\\\lambda = 1\\, where the pair's own simulated doublets stop
contributing altogether and within-lineage detection degrades sharply
(up to -8 points of AUPRC on one benchmark dataset).

`eb_lambda = "cv"` selects the weight by cross-validated **detection
AUPRC**, matching the task the shrinkage is used for. Be aware of its
resolution: it detects reliably that shrinkage helps — the deficit at
\\\lambda = 0\\ is around four times the fold-to-fold standard deviation
— but across \\\lambda \ge 0.5\\ the spread is about the size of that
standard deviation, so the selected value in that region is close to
arbitrary and can land on the endpoint. It is offered as an option, not
as the default, and it costs a detector refit per fold per grid point.

`eb_grid` must contain 0, since that is what lets the procedure decline
to shrink. `eb = FALSE` restores the previous Ledoit-Wolf-only behaviour
exactly.

The chosen weight and the cross-validation curve are recorded in
`info$eb`.

## Examples

``` r
# 2,000 cells of the 10x Genomics 10k PBMC dataset and an eight-type reference
query <- readRDS(system.file("extdata", "pbmc_query.rds", package = "Obligato"))
reference <- readRDS(system.file("extdata", "pbmc_reference.rds", package = "Obligato"))
hc <- query$scDblFinder.class == "singlet"
# \donttest{
# about one minute
res <- compose(SingleCellExperiment::counts(query), reference,
               phenotypes = "celltype.l1", hc_singlets = hc)
res
#> <obligato_composition>
#>   cells:       2000
#>   composition: top1 (all5 + same-type, frequency prior)
#>   scoring:     fixed; ranking: gene (gene weight 0.01)
#>   detector:    builtin
#>   flagged:     230 (11.5%) at the natural-mix threshold
#>                5.6% at the training-doublet threshold (fewer flags, more doublets missed)
flagged <- res$composition[res$flag[res$composition$cell], ]
head(sort(table(paste(flagged$c1, "+", flagged$c2)), decreasing = TRUE))
#> 
#>   CD4 T + CD8 T     Mono + Mono CD8 T + other T    CD4 T + Mono    CD8 T + Mono 
#>              35              28              18              17              17 
#>        B + Mono 
#>              13 
# }
```
