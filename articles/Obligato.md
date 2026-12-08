# Getting started with Obligato

Obligato does two things for every droplet in a single-cell RNA-seq
experiment:

1.  **Detection.** It gives a doublet score and a doublet call (`flag`).
2.  **Composition.** It names the two cell types that most likely make
    up the droplet, for example `CD14 Mono + CD4 T`.

A flag says only that a droplet looks abnormal. The composition tells
you what the droplet probably contains, so you can decide whether to
remove it, keep it or look at it more closely. Obligato does not make
that decision.

This vignette runs the whole workflow on a small example dataset, which
takes about a minute. The [complete PBMC case
study](https://mao-lab-org.github.io/obligato/articles/pbmc10k.html)
starts from the raw 10x Genomics files and covers clustering, choosing
the trusted singlets and interpreting the results.

## The example data

The package includes two small objects:

- `pbmc_query.rds`: raw counts of 2,000 cells sampled from the 10x
  Genomics “10k PBMCs from a Healthy Donor” dataset (v3 chemistry). The
  cell metadata holds the scDblFinder call and score, computed on all
  10,637 cells that passed quality control.
- `pbmc_reference.rds`: log-normalised expression of 150 cells for each
  of the eight level-1 types of the Azimuth human PBMC reference (Hao et
  al., 2021).

Both datasets are CC BY 4.0. The script that made them is
`data-raw/make_example_data.R` in the package source.

``` r

library(Obligato)
library(SingleCellExperiment)

query <- readRDS(system.file("extdata", "pbmc_query.rds", package = "Obligato"))
reference <- readRDS(system.file("extdata", "pbmc_reference.rds", package = "Obligato"))

query
#> class: SingleCellExperiment 
#> dim: 13684 2000 
#> metadata(0):
#> assays(1): counts
#> rownames(13684): AL627309.1 AL669831.5 ... AL354822.1 AC240274.1
#> rowData names(0):
#> colnames(2000): AAACCCAGTGGCTACC-1 AAACGCTCAGTCTTCC-1 ...
#>   TTTGTTGGTGCGTCGT-1 TTTGTTGGTTTGAACC-1
#> colData names(2): scDblFinder.class scDblFinder.score
#> reducedDimNames(0):
#> mainExpName: NULL
#> altExpNames(0):
table(reference$celltype.l1)
#> 
#>       B   CD4 T   CD8 T      DC    Mono      NK   other other T 
#>     150     150     150     150     150     150     150     150
```

## The four inputs

[`compose()`](https://mao-lab-org.github.io/obligato/reference/compose.md)
needs four inputs:

1.  `query`: a genes-by-cells matrix of **raw counts**. Obligato
    normalises the counts itself, because library size is one of its
    detection features.
2.  `reference`: a `SingleCellExperiment` with a `logcounts` assay and
    one column of cell-type labels. Gene names must use the same
    identifiers as the query.
3.  `phenotypes`: the name of the label column in `reference`.
4.  `hc_singlets`: one `TRUE`/`FALSE` value per query cell. `TRUE` marks
    high-confidence singlets: cells you trust to be single cells.

### Choosing the high-confidence singlets

Obligato learns everything from the high-confidence singlets. It sums
pairs of them to simulate doublets, fits a model for each cell type and
each pair of cell types, and trains its detector on singlets against
simulated doublets. Two rules follow:

- **Clean matters more than complete.** A real doublet among the trusted
  singlets turns its simulated doublets into triplets and blurs the pair
  models. Leaving out some true singlets costs little.
- **A type with no trusted singlets cannot be called.** Obligato reports
  only the types that occur among the high-confidence singlets.

In practice, run another doublet detector first and take the cells it
calls singlets. Here we use scDblFinder’s calls, which were made on the
full dataset:

``` r

hc <- query$scDblFinder.class == "singlet"
table(hc)
#> hc
#> FALSE  TRUE 
#>   161  1839
```

The [complete case
study](https://mao-lab-org.github.io/obligato/articles/pbmc10k.html)
shows the scDblFinder step itself.

## Run Obligato

``` r

res <- compose(
  counts(query),
  reference,
  phenotypes = "celltype.l1",
  hc_singlets = hc
)
res
#> <obligato_composition>
#>   cells:       2000
#>   composition: top1 (all5 + same-type, frequency prior)
#>   scoring:     fixed; ranking: gene (gene weight 0.01)
#>   detector:    builtin
#>   flagged:     230 (11.5%) at the natural-mix threshold
#>                5.6% at the training-doublet threshold (fewer flags, more doublets missed)
```

[`?compose`](https://mao-lab-org.github.io/obligato/reference/compose.md)
documents every option.

## Read the output

### Detection

`res$detection_score` holds one score per droplet; `res$flag` holds the
calls.

``` r

summary(res$detection_score)
#>      Min.   1st Qu.    Median      Mean   3rd Qu.      Max. 
#> 8.995e-05 1.560e-03 4.966e-03 8.051e-02 2.234e-02 9.999e-01
mean(res$flag)
#> [1] 0.115
```

A droplet is flagged when its score exceeds a threshold that Obligato
sets from the data. Obligato simulates doublets from random pairs of
high-confidence singlets, so pairs of the same type and of related types
occur in their natural proportions. The threshold is the value at which
the share of these simulated doublets that would be missed equals the
share of query droplets that would be flagged.

The print-out also gives the flag rate at a second threshold, calibrated
only on the easier doublets of two different types. That threshold flags
fewer droplets and misses more doublets. Both thresholds are stored in
`res$info`:

``` r

res$info$threshold            # used for res$flag
#> [1] 0.08689468
res$info$threshold_training   # the stricter alternative
#> [1] 0.9311723
res$info$flag_rate_training
#> [1] 0.056
```

To set your own threshold, compare `res$detection_score` with any value.

### Composition

`res$composition` has one row per droplet: `cell` is the column index in
the query, and `c1` and `c2` are the two cell types.

``` r

head(res$composition)
#>   cell      c1      c2
#> 1    1   CD4 T   CD8 T
#> 2    2   CD4 T   CD8 T
#> 3    3   CD4 T   CD4 T
#> 4    4    Mono    Mono
#> 5    5   CD4 T   CD4 T
#> 6    6 other T other T
```

**Every droplet receives a composition, including droplets that are not
flagged.** For a singlet the composition is the best two-type
explanation of a cell that is not a doublet, so read compositions only
for droplets you consider doublets:

``` r

flagged <- res$composition[res$flag[res$composition$cell], ]
pair <- ifelse(flagged$c1 == flagged$c2,
               paste(flagged$c1, "(same type)"),
               paste(flagged$c1, "+", flagged$c2))
head(sort(table(pair), decreasing = TRUE), 10)
#> pair
#>       CD4 T + CD8 T    Mono (same type)     CD8 T + other T        CD4 T + Mono 
#>                  35                  28                  18                  17 
#>        CD8 T + Mono            B + Mono      Mono + other T           B + CD4 T 
#>                  17                  13                  11                  10 
#>   CD8 T (same type) other T (same type) 
#>                   8                   8
```

A same-type call (`c1 == c2`) means that only one type is evident in the
droplet. Whether the droplet holds one cell or two cells of that type is
the detector’s question, answered by the flag. Composition cannot
distinguish the two.

### Compare with another detector

Obligato and scDblFinder need not agree. Neither call is ground truth,
but the cross-table shows where to look:

``` r

table(Obligato = res$flag, scDblFinder = query$scDblFinder.class)
#>         scDblFinder
#> Obligato doublet singlet
#>    FALSE      20    1750
#>    TRUE      141      89
```

All of scDblFinder’s doublets were excluded from the high-confidence
singlets, so this table is not an independent test of either detector.

## Use your own detector

Obligato’s composition works downstream of any detector. Give logical
calls directly:

``` r

res_sdf <- compose(
  counts(query), reference, "celltype.l1", hc,
  detector = query$scDblFinder.class == "doublet"
)
mean(res_sdf$flag)
#> [1] 0.0805
```

`res_sdf$composition` now names the cell types of scDblFinder’s
doublets. A numeric score needs a threshold:

``` r

compose(counts(query), reference, "celltype.l1", hc,
        detector = query$scDblFinder.score, detector_threshold = 0.5)
```

`detector = "none"` computes compositions without any doublet calls.

## Several candidate pairs per droplet

The top pair is not always right, particularly between related types
such as CD4 and CD8 T cells. `output = "topk"` returns the `k` most
likely pairs per droplet, ranked:

``` r

res_k <- compose(counts(query), reference, "celltype.l1", hc,
                 output = "topk", k = 3)
head(res_k$composition, 6)
#>   cell rank    c1      c2        ll    gene_ll log_prior
#> 1    1    1 CD4 T   CD8 T  5.691560  -8410.410 -2.830786
#> 2    1    2 CD8 T other T -2.871171  -8411.795 -3.480809
#> 3    1    3 CD8 T   other -2.271770  -8431.867 -5.426719
#> 4    2    1 CD4 T   CD8 T  7.317796 -13471.553 -2.830786
#> 5    2    2 CD4 T other T -1.959535 -13487.437 -3.616879
#> 6    2    3 CD8 T   other -1.131406 -13529.661 -5.426719
```

## Several annotation levels

A finer annotation can sharpen detection, but a type split into many
neighbouring subtypes can also create false pairs. Obligato accepts
several levels: the first level gives the composition, and the other
levels add detection features.

``` r

res_2 <- compose(
  counts(query),
  reference = list(reference, reference),
  phenotypes = c("celltype.l1", "celltype.l2"),
  hc_singlets = hc
)
res_2
#> <obligato_composition>
#>   cells:       2000
#>   composition: top1 (all5 + same-type, frequency prior)
#>   scoring:     fixed; ranking: gene (gene weight 0.01)
#>   detector:    builtin
#>   flagged:     241 (12.0%) at the natural-mix threshold
#>                5.5% at the training-doublet threshold (fewer flags, more doublets missed)
```

The example reference was sampled evenly by level-1 type, so some
level-2 types are represented by only a few cells. Use a reference
sampled at the finer level for real analyses.

## Options you may want to change

| Argument | Default | Effect |
|----|----|----|
| `same_type` | `TRUE` | Allow same-type compositions such as `Mono + Mono`. |
| `pair_prior` | `"frequency"` | Weight pairs by the type frequencies among the high-confidence singlets. `"none"` weights all pairs equally. |
| `threshold_sims` | `"natural"` | Threshold calibration, described above. `"training"` uses the stricter threshold. |
| `n_per_pair` | `200` | Simulated doublets per pair of types. |
| `seed` | `1` | Random seed. The same inputs, seed and package versions give the same result. |
| `output` | `"top1"` | `"topk"` for ranked candidates, `"conformal"` for prediction sets. |

The conformal sets are calibrated on simulated doublets. Their stated
coverage holds only if the real doublets resemble the simulated ones;
check the coverage when ground truth is available.

## Without a reference

[`compose_reffree()`](https://mao-lab-org.github.io/obligato/reference/compose_reffree.md)
clusters the query itself and reports compositions as pairs of clusters.
It is useful when no suitable labelled reference exists. It does not yet
use the library-size and gene-level features of the reference-based
mode, and has been tested less.

``` r

res_rf <- compose_reffree(counts(query), target_rate = 0.10)
```

## Things to check in your own data

- **Reference coverage.** A query type absent from the reference cannot
  be named. Its cells will be described with the nearest reference
  types.
- **Reference granularity.** Many closely related reference types can
  make single cells look like mixtures of neighbouring types. If many
  flagged droplets pair neighbouring subtypes, try a coarser level.
- **The trusted singlets.** Check that every type you expect occurs
  among them: `res$info$types` lists the types Obligato could call.

## Session information

``` r

sessionInfo()
#> R version 4.6.2 (2026-10-29)
#> Platform: x86_64-pc-linux-gnu
#> Running under: Ubuntu 26.04.1 LTS
#> 
#> Matrix products: default
#> BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
#> LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0
#> 
#> locale:
#>  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
#>  [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
#>  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
#> [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   
#> 
#> time zone: UTC
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats4    stats     graphics  grDevices utils     datasets  methods  
#> [8] base     
#> 
#> other attached packages:
#>  [1] SingleCellExperiment_1.34.0 SummarizedExperiment_1.42.0
#>  [3] Biobase_2.72.0              GenomicRanges_1.64.0       
#>  [5] Seqinfo_1.2.0               IRanges_2.46.0             
#>  [7] S4Vectors_0.50.3            BiocGenerics_0.58.1        
#>  [9] generics_0.1.4              MatrixGenerics_1.24.0      
#> [11] matrixStats_1.5.0           Obligato_0.0.0.9006        
#> 
#> loaded via a namespace (and not attached):
#>  [1] tidyselect_1.2.1         dplyr_1.2.1              farver_2.1.2            
#>  [4] S7_1.0.1                 fastmap_1.2.0            TSP_1.3.0               
#>  [7] digest_0.6.39            lifecycle_1.0.5          cluster_2.1.8.3         
#> [10] magrittr_2.0.5           compiler_4.6.2           rlang_1.3.0             
#> [13] sass_0.5.0               tools_4.6.2              yaml_2.3.12             
#> [16] data.table_1.18.6.1      knitr_1.52               S4Arrays_1.12.1         
#> [19] htmlwidgets_1.6.4        xgboost_3.2.1.1          DelayedArray_0.38.2     
#> [22] RColorBrewer_1.1-3       abind_1.4-8              registry_0.5-1          
#> [25] ca_0.72                  purrr_1.2.2              desc_1.4.3              
#> [28] grid_4.6.2               colorspace_2.1-4         PhiSpace_1.1.0.9000     
#> [31] ggplot2_4.0.5            scales_1.4.0             iterators_1.0.14        
#> [34] cli_3.6.6                rmarkdown_2.32           crayon_1.5.3            
#> [37] ragg_1.5.2               otel_0.3.0               rjson_0.2.23            
#> [40] cachem_1.1.0             parallel_4.6.2           XVector_0.52.0          
#> [43] vctrs_0.7.3              Matrix_1.7-6             jsonlite_2.0.0          
#> [46] seriation_1.6.0          GetoptLong_1.1.1         clue_0.3-68             
#> [49] systemfonts_1.3.5        vizOmics_0.1.0           magick_2.9.1            
#> [52] foreach_1.5.2            jquerylib_0.1.4          tidyr_1.3.2             
#> [55] glue_1.8.1               pkgdown_2.2.1            codetools_0.2-20        
#> [58] gtable_0.3.6             shape_1.4.6.1            ComplexHeatmap_2.28.0   
#> [61] tibble_3.3.1             pillar_1.11.1            htmltools_0.5.9         
#> [64] circlize_0.4.18          R6_2.6.1                 textshaping_1.1.0       
#> [67] doParallel_1.0.17        evaluate_1.0.5           lattice_0.23-1          
#> [70] png_0.1-9                SpatialExperiment_1.22.0 corpcor_1.6.10          
#> [73] bslib_0.12.0             Rcpp_1.1.2               SparseArray_1.12.3      
#> [76] xfun_0.63                fs_2.1.0                 pkgconfig_2.0.3         
#> [79] GlobalOptions_0.1.4
```
