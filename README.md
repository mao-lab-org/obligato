# Obligato

**Doublet composition identification from continuous cell-type scores.**

`Obligato` identifies which two cell types contribute to a doublet in single-cell
RNA-seq data. It fits per-pair logit-normal models over
[PhiSpace](https://github.com/jiadongm/PhiSpace) scores. Composition can be used
with Obligato's built-in detector, calls from another detector, or no detector.

The name is the anglicised variant of the musical *obbligato*: a part that cannot
be omitted. Detection says that a droplet is likely to be a doublet; composition
provides the information needed to decide what to do with it.

> Early development (`0.0.0.9005`). The API may change before the first tagged release.

## Installation

```r
# install.packages("BiocManager")
BiocManager::install(c("remotes", "mao-lab-org/obligato"))
```

This installs Obligato together with its CRAN, Bioconductor, and GitHub
dependencies, including PhiSpace.

## Inputs

The primary function, `compose()`, expects:

- `query`: a genes-by-cells raw count matrix;
- `reference`: a labelled `SingleCellExperiment` with a `logcounts` assay;
- `phenotypes`: the reference column containing cell-type labels; and
- `hc_singlets`: one logical value per query cell identifying trusted singlets
  used to learn the models.

Optional `hc_labels` may contain one label per query cell or one label per
high-confidence singlet. If omitted, labels are obtained from each singlet's
highest PhiSpace score.

## Reference-based analysis

```r
library(Obligato)

res <- compose(
  query,
  reference,
  phenotypes = "celltype",
  hc_singlets = hc_flag
)

res$composition       # one candidate pair per query cell
res$detection_score   # built-in detector score
res$flag              # calls at the fitted ECDF crossover threshold
res                   # prints both flag rates (see Detection threshold)

# Analyse compositions among called doublets.
called_composition <- res$composition[res$flag[res$composition$cell], ]
```

The built-in detector combines PhiSpace score features, three library-size
features (total counts, detected genes, and total counts relative to the cell's
type) and two gene-level likelihood features. Composition ranks candidate pairs by
their PhiSpace score likelihood plus a weighted gene-level likelihood.

### Scoring and gene-level evidence (defaults since 0.0.0.9003)

- **Fixed scoring** (`scoring = "fixed"`). Every droplet is scored the same way,
  whatever else is in the matrix: counts are log-normalised with one size constant
  (the mean total of the high-confidence singlets), and each score column is
  centred and scaled with constants taken from those singlets. The query, the
  singlets and the simulated doublets therefore sit on one scale.
- **Gene-level detection features** (`gene_features = TRUE`). A multinomial model
  over each type's 50 most enriched genes compares the best two-type explanation of
  a droplet's counts with the best one-type explanation. A small second cell barely
  moves the normalised scores but adds counts of its own marker genes. The
  features are cross-fitted, so no droplet is scored with a profile built from
  itself.
- **Gene-weighted ranking** (`ranking = "gene"`). A same-type call from the
  candidate rule below is kept. Otherwise the call is the heterotypic pair, over
  all pairs, that maximises score log-likelihood + τ × gene log-likelihood + log
  prior. τ is chosen per run on simulated droplets with known pairs
  (`gene_tau = "select"`; the grid includes 0, so the gene term can be declined)
  and is recorded in `res$info$gene_tau`.
- **Shared covariance** (`shared_cov = 0.25`). Each composition model's
  covariance is blended toward the mean pair covariance. Detection is unaffected.

### Detection threshold (default since 0.0.0.9004)

A droplet is flagged when its detector score exceeds the ECDF crossover: the
threshold at which the miss rate on simulated doublets equals the flag rate on the
query. The simulated doublets are a natural mix of two random high-confidence
singlets, so same-type and within-lineage pairs appear in their natural share
(`threshold_sims = "natural"`). Up to 0.0.0.9003 the threshold was calibrated on the
detector's own heterotypic training doublets, which it finds easiest; that
threshold flags fewer droplets and misses more doublets. Both are reported:

```r
res$info$threshold            # natural-mix threshold; res$flag uses it
res$info$threshold_training   # training-doublet threshold
res$info$flag_rate_training   # share of droplets it flags
res$detection_score > res$info$threshold_training   # its calls
```

`threshold_sims = "training"` restores the 0.0.0.9003 calls.

The settings of version 0.0.0.9002 are reproduced exactly by

```r
res <- compose(query, reference, "celltype", hc_flag,
               scoring = "per_matrix", gene_features = FALSE,
               ranking = "score", shared_cov = 0)
```

### Bring your own detector

Logical calls are accepted directly:

```r
res <- compose(
  query, reference, "celltype", hc_flag,
  detector = my_doublet_calls
)
```

Numeric detector scores require an explicit threshold:

```r
res <- compose(
  query, reference, "celltype", hc_flag,
  detector = my_doublet_scores,
  detector_threshold = 0.35
)
```

Use `detector = "none"` to perform composition without making doublet calls.

### Multiple annotation levels

The first annotation level defines the reported composition. Additional levels
contribute detection features:

```r
res <- compose(
  query,
  reference = list(reference_l1, reference_l2),
  phenotypes = c("celltype_l1", "celltype_l2"),
  hc_singlets = hc_flag
)
```

### Same-type compositions and the pair prior

A doublet can hold two cells of the same type. By default the candidate rule
gives each droplet one same-type candidate — its top-scoring type paired with itself —
and candidates are ranked with a prior from the cell-type frequencies among the
high-confidence singlets, $\pi(\{a,b\}) = 2 p_a p_b$ and $\pi(\{a,a\}) = p_a^2$:

```r
res <- compose(query, reference, "celltype", hc_flag)                 # defaults

res <- compose(query, reference, "celltype", hc_flag,
               same_type = FALSE, pair_prior = "none")                # heterotypic only, no prior
```

Both options affect composition only; detection is identical either way. In score
space a same-type doublet looks like a singlet of that type, so a same-type call
means "only this type is evident" — whether the droplet holds one cell or two is
the detector's question. The prior raises accuracy on the realistic mix of
doublets and lowers it when every pair is weighted equally, because rarer-type
pairs are pulled toward common explanations. `compose_reffree()` has the same two
options, over clusters.

### Alternative composition outputs

```r
top3 <- compose(
  query, reference, "celltype", hc_flag,
  detector = "none", output = "topk", k = 3
)

sets <- compose(
  query, reference, "celltype", hc_flag,
  detector = "none", output = "conformal", alpha = 0.10
)
```

Conformal sets are calibrated using independent synthetic doublets. Their nominal
coverage relies on calibration and target doublets being exchangeable; users
should verify empirical coverage when ground truth is available. Conformal sets
are heterotypic-only and ignore `same_type` and `pair_prior`.

### Shrinkage of the pair covariances

Each cell-type pair needs its own covariance, estimated from the simulated
doublets of that pair alone, so with many reference types the estimates get
noisy. By default `compose()` blends each one toward a target predicted from the
two constituents' singlet models — which are estimated from many more cells,
since every type appears in many pairs — with a fixed weight of 0.75. The shrunk
models feed the **detection features only**, so composition calls are identical
with and without this shrinkage. (Composition has its own, separate blend:
`shared_cov`, above.)

```r
res <- compose(query, reference, "celltype", hc_flag)            # on, weight 0.75

res <- compose(query, reference, "celltype", hc_flag, eb = FALSE) # no shrinkage

res <- compose(query, reference, "celltype", hc_flag,
               eb_lambda = "cv")                                  # cross-validate
```

`eb_lambda = "cv"` chooses the weight by cross-validated detection AUPRC on the
simulated doublets; it needs no ground truth and can select zero. The chosen
weight and any cross-validation curve are recorded in `res$info$eb`.

Selection costs around two minutes for a reference of twenty types and grows
with the number of pairs; fixing `eb_lambda` to a number skips it. `eb_grid`
should not be raised above its default ceiling without re-deriving the shrinkage
path: the criterion often selects the largest weight offered, and past this range
composition accuracy falls away, so the ceiling acts as a guard.

## Reference-free analysis

`compose_reffree()` iteratively clusters unflagged cells and reports cluster-pair
composition when no labelled reference is available:

```r
res_rf <- compose_reffree(query, target_rate = 0.10)
```

This mode currently uses PhiSpace score features for detection. It does not yet
use the library-size feature block, fixed scoring or the gene-level evidence
validated for the reference-based mode.

## Evaluation

```r
acc <- composition_accuracy(
  pred_A, pred_B, true_A, true_B, lineage = lineage
)

decode <- majority_decode(singlet_group, singlet_type)
ceiling <- max_achievable_accuracy(
  true_A, true_B, decode, definition = "vocabulary"
)

pr <- compute_auprc(is_doublet, detection_score)
```

Missing composition predictions count as incorrect. `composition_accuracy()`
returns both overall accuracy and accuracy balanced equally across observed true
pairs.

Use `help(package = "Obligato")` or `?compose` for the installed documentation.

## License

GNU Affero General Public License v3 (AGPL-3) © Jiadong Mao
