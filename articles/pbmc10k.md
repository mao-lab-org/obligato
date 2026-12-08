# Complete case study: 10k PBMCs

This article runs Obligato on a standard single-cell RNA-seq dataset
from raw files to an interpretation of the doublets. The data are the
10x Genomics “10k PBMCs from a Healthy Donor” dataset (v3 chemistry),
and the reference is the Azimuth human PBMC reference (Hao et al., 2021,
*Cell* 184:3573). Both are CC BY 4.0.

The steps are:

1.  Download the data.
2.  Run a standard Seurat workflow: quality control, clustering, UMAP.
3.  Choose the high-confidence singlets with scDblFinder.
4.  Build the reference.
5.  Run Obligato.
6.  Read the detection results.
7.  Read the compositions, overall and by cluster.
8.  Add compositions to another detector’s calls.

The whole run takes about 10 minutes after the downloads and needs about
30 GB of memory. For a one-minute introduction, see [Getting
started](https://mao-lab-org.github.io/obligato/articles/Obligato.md).

``` r

library(Obligato)
library(Seurat)
library(SingleCellExperiment)
library(scDblFinder)
library(Matrix)
library(hdf5r)
library(ggplot2)
```

## 1. Download the data

``` r

data_dir <- Sys.getenv("OBLIGATO_DATA", "obligato_pbmc10k")
dir.create(data_dir, showWarnings = FALSE)
query_h5 <- file.path(data_dir, "pbmc_10k_v3_filtered_feature_bc_matrix.h5")
ref_h5 <- file.path(data_dir, "pbmc_multimodal.h5seurat")
options(timeout = 3600)
if (!file.exists(query_h5)) {
  download.file(paste0("https://cf.10xgenomics.com/samples/cell-exp/3.0.0/pbmc_10k_v3/",
                       "pbmc_10k_v3_filtered_feature_bc_matrix.h5"), query_h5, mode = "wb")
}
if (!file.exists(ref_h5)) {   # 2.2 GB
  download.file("https://atlas.fredhutch.org/data/nygc/multimodal/pbmc_multimodal.h5seurat",
                ref_h5, mode = "wb")
}
```

## 2. Standard Seurat workflow

Obligato needs nothing from this step except the raw counts and, for
scDblFinder, the clusters. The clusters and the UMAP also help to read
the results later.

``` r

set.seed(1)
counts <- Read10X_h5(query_h5)
if (is.list(counts)) counts <- counts[["Gene Expression"]]
seu <- CreateSeuratObject(counts, min.cells = 3, min.features = 200)
seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")
seu <- subset(seu, nFeature_RNA > 200 & nFeature_RNA < 5000 & percent.mt < 15)
seu <- NormalizeData(seu, verbose = FALSE)
seu <- FindVariableFeatures(seu, nfeatures = 2000, verbose = FALSE)
seu <- ScaleData(seu, verbose = FALSE)
seu <- RunPCA(seu, npcs = 30, verbose = FALSE)
seu <- FindNeighbors(seu, dims = 1:30, verbose = FALSE)
seu <- FindClusters(seu, resolution = 0.8, verbose = FALSE)
seu <- RunUMAP(seu, dims = 1:30, verbose = FALSE)
seu
#> An object of class Seurat 
#> 20292 features across 10637 samples within 1 assay 
#> Active assay: RNA (20292 features, 2000 variable features)
#>  3 layers present: counts, data, scale.data
#>  2 dimensional reductions calculated: pca, umap
```

## 3. Choose the high-confidence singlets

Obligato learns its models from cells you trust to be single cells: the
high-confidence singlets. It sums pairs of them to simulate doublets, so
a real doublet among them corrupts the simulation. Any detector can
supply them; here we take the cells that scDblFinder calls singlets.

``` r

set.seed(1)
sce <- scDblFinder(as.SingleCellExperiment(seu), clusters = seu$seurat_clusters)
#> 22 clusters
#> Creating ~8510 artificial doublets...
#> Dimensional reduction
#> Evaluating kNN...
#> Training model...
#> iter=0, 818 cells excluded from training.
#> iter=1, 811 cells excluded from training.
#> iter=2, 823 cells excluded from training.
#> Threshold found:0.347
#> 854 (8%) doublets called
seu$scDblFinder.class <- sce$scDblFinder.class
seu$scDblFinder.score <- sce$scDblFinder.score
rm(sce)
hc <- seu$scDblFinder.class == "singlet"
table(hc)
#> hc
#> FALSE  TRUE 
#>   854  9783
```

## 4. Build the reference

We read the log-normalised (SCT) values of up to 1,000 cells per level-2
type, keep types with at least 50 cells, and drop the reference’s own
`Doublet` class: it is not a cell type, and left in it produces calls
such as `CD14 Mono + Doublet`.

``` r

read_azimuth_reference <- function(h5, per_type = 1000L, min_cells = 50L, drop = "Doublet") {
  f <- H5File$new(h5, "r")
  on.exit(f$close_all())
  read_factor <- function(name) {
    d <- f[[paste0("meta.data/", name)]]
    v <- d$read()
    if (d$attr_exists("levels")) v <- d$attr_open("levels")$read()[v]
    as.character(v)
  }
  l1 <- read_factor("celltype.l1")
  l2 <- read_factor("celltype.l2")
  genes <- f[["assays/SCT/features"]]$read()
  cells <- f[["cell.names"]]$read()
  n <- table(l2[!l2 %in% drop])
  keep <- names(n)[n >= min_cells]
  sel <- sort(unlist(lapply(keep, function(t) {
    i <- which(l2 == t)
    if (length(i) > per_type) sample(i, per_type) else i
  })))
  # the SCT data are stored as a compressed sparse column matrix
  p <- f[["assays/SCT/data/indptr"]]$read()
  x <- f[["assays/SCT/data/data"]]
  idx <- f[["assays/SCT/data/indices"]]
  cols <- lapply(sel, function(j) {
    if (p[j + 1L] == p[j]) return(list(i = integer(), x = numeric()))
    r <- (p[j] + 1):p[j + 1L]
    list(i = idx$read(args = list(r)) + 1L, x = x$read(args = list(r)))
  })
  len <- vapply(cols, function(cl) length(cl$i), 1L)
  m <- sparseMatrix(i = unlist(lapply(cols, `[[`, "i")), p = c(0L, cumsum(len)),
                    x = unlist(lapply(cols, `[[`, "x")),
                    dims = c(length(genes), length(sel)), dimnames = list(genes, cells[sel]))
  SingleCellExperiment(assays = list(logcounts = m),
                       colData = DataFrame(celltype.l1 = l1[sel], celltype.l2 = l2[sel]))
}
```

``` r

set.seed(42987)
reference <- read_azimuth_reference(ref_h5)
reference
#> class: SingleCellExperiment 
#> dim: 20729 22044 
#> metadata(0):
#> assays(1): logcounts
#> rownames(20729): AL627309.1 AL669831.5 ... AP001468.1 AP001469.2
#> rowData names(0):
#> colnames(22044): L1_AAACCCACATGGATCT L1_AAACGAACAAGAGTAT ...
#>   E2L8_TTTGGTTCATAATGCC E2L8_TTTGTTGGTTGGCTAT
#> colData names(2): celltype.l1 celltype.l2
#> reducedDimNames(0):
#> mainExpName: NULL
#> altExpNames(0):
length(unique(reference$celltype.l2))
#> [1] 30
```

## 5. Run Obligato

We give two annotation levels. The first level (level 2, 30 types)
defines the compositions; the second (level 1, 8 types) adds detection
features.

``` r

t0 <- Sys.time()
res <- compose(
  query = LayerData(seu, assay = "RNA", layer = "counts"),
  reference = list(reference, reference),
  phenotypes = c("celltype.l2", "celltype.l1"),
  hc_singlets = hc
)
#> Warning: Skipped 1 doublet model(s) whose simulated doublets do not vary,
#> because their types have too few high-confidence singlets: HSPC + HSPC. These
#> pairs cannot be called.
Sys.time() - t0
#> Time difference of 10.84063 mins
res
#> <obligato_composition>
#>   cells:       10637
#>   composition: top1 (all5 + same-type, frequency prior)
#>   scoring:     fixed; ranking: gene (gene weight 0.05)
#>   detector:    builtin
#>   flagged:     1057 (9.9%) at the natural-mix threshold
#>                6.4% at the training-doublet threshold (fewer flags, more doublets missed)
```

The warning concerns one model. The trusted singlets include only 2 HSPC
cells, so every simulated `HSPC + HSPC` doublet is the same pair of
cells and has no spread to model. Obligato skips that model, so no
droplet in this run can be called `HSPC + HSPC`. All other pairs are
available.

## 6. Detection

``` r

seu$obligato_flag <- res$flag
seu$obligato_score <- res$detection_score
both <- sum(res$flag & seu$scDblFinder.class == "doublet")
either <- sum(res$flag | seu$scDblFinder.class == "doublet")
table(Obligato = res$flag, scDblFinder = seu$scDblFinder.class)
#>         scDblFinder
#> Obligato singlet doublet
#>    FALSE    9485      95
#>    TRUE      298     759
both / either   # Jaccard index of the two sets of calls
#> [1] 0.6588542
```

Obligato flags 9.9% of the droplets and scDblFinder 8.0%. The
scDblFinder doublets were excluded from Obligato’s high-confidence
singlets, so the agreement between the two is not an independent test of
either. With the stricter threshold, calibrated only on doublets of two
different types, Obligato would flag 6.4%.

``` r

DimPlot(seu, group.by = "obligato_flag", cols = c("grey85", "firebrick"),
        pt.size = 0.3, order = TRUE) + ggtitle("Obligato doublet calls")
```

![plot of chunk umap-flag](pbmc10k-umap-flag-1.png)

plot of chunk umap-flag

## 7. Composition

### Overall

Every droplet receives a composition, so we read it only for the flagged
ones. We also classify each call by lineage: a pair is **cross-lineage**
when its two level-2 types belong to different level-1 types,
**within-lineage** when they belong to the same level-1 type, and
**same-type** when both types are the same.

``` r

lineage <- setNames(reference$celltype.l1, reference$celltype.l2)
comp <- res$composition
comp$flag <- res$flag[comp$cell]
comp$cluster <- seu$seurat_clusters[comp$cell]
comp$pair <- ifelse(comp$c1 == comp$c2, paste(comp$c1, "(same type)"),
                    paste(comp$c1, "+", comp$c2))
comp$kind <- ifelse(comp$c1 == comp$c2, "same-type",
                    ifelse(lineage[comp$c1] == lineage[comp$c2],
                           "within-lineage", "cross-lineage"))
flagged <- comp[comp$flag, ]
round(100 * prop.table(table(flagged$kind)), 1)
#> 
#>  cross-lineage      same-type within-lineage 
#>           71.5           13.5           14.9
head(sort(table(flagged$pair), decreasing = TRUE), 15)
#> 
#> CD14 Mono + CD4 Naive   B naive + CD14 Mono   CD14 Mono + CD4 TCM 
#>                    54                    50                    49 
#>   CD4 Naive + CD4 TCM        CD14 Mono + NK CD14 Mono (same type) 
#>                    30                    22                    20 
#> CD14 Mono + CD16 Mono      CD14 Mono + MAIT   CD14 Mono + CD4 TEM 
#>                    20                    20                    17 
#>   CD14 Mono + CD8 TEM  CD14 Mono + Platelet   B naive + CD4 Naive 
#>                    16                    16                    14 
#>    NK + NK_CD56bright      CD14 Mono + cDC2       gdT (same type) 
#>                    14                    13                    13
```

### By cluster

A cluster with a much higher flag rate than the dataset as a whole may
consist largely of doublets. Its compositions show which cell types they
contain.

``` r

overall <- mean(res$flag)
by_cluster <- do.call(rbind, lapply(split(comp, comp$cluster), function(d) {
  f <- d[d$flag, ]
  top <- if (nrow(f)) names(sort(table(f$pair), decreasing = TRUE))[1] else NA
  data.frame(cluster = d$cluster[1], cells = nrow(d), flagged = nrow(f),
             flag_rate = round(100 * mean(d$flag), 1),
             ratio_to_overall = round(mean(d$flag) / overall, 2),
             top_pair = top,
             top_pair_share = if (nrow(f)) round(100 * max(table(f$pair)) / nrow(f), 1) else NA)
}))
by_cluster <- by_cluster[order(-by_cluster$ratio_to_overall), ]
rownames(by_cluster) <- NULL
by_cluster
#>    cluster cells flagged flag_rate ratio_to_overall              top_pair
#> 1       16    93      93     100.0            10.06   B naive + CD4 Naive
#> 2       18    58      58     100.0            10.06   B naive + CD14 Mono
#> 3       21    20      20     100.0            10.06  CD14 Mono + Platelet
#> 4       11   204     202      99.0             9.96 CD14 Mono + CD4 Naive
#> 5       20    23      20      87.0             8.75          Eryth + HSPC
#> 6       12   191      45      23.6             2.37      Treg (same type)
#> 7       13   175      40      22.9             2.30      cDC2 (same type)
#> 8       17    82      16      19.5             1.96         B naive + pDC
#> 9        7   561      78      13.9             1.40       gdT (same type)
#> 10       6   571      77      13.5             1.36    NK + NK_CD56bright
#> 11       9   366      48      13.1             1.32 CD14 Mono + CD16 Mono
#> 12      14   166      20      12.0             1.21  CD4 Naive + Platelet
#> 13       8   492      49      10.0             1.00  B memory + CD4 Naive
#> 14       5   576      54       9.4             0.94      CD4 Naive + MAIT
#> 15      15   131      10       7.6             0.77   CD14 Mono + CD4 TCM
#> 16       0  1654     115       7.0             0.70   CD4 Naive + CD4 TCM
#> 17      10   364      17       4.7             0.47 CD4 Naive + CD8 Naive
#> 18       2  1236      49       4.0             0.40 CD14 Mono (same type)
#> 19      19    54       1       1.9             0.19     Eryth (same type)
#> 20       3  1052      17       1.6             0.16 CD4 Naive (same type)
#> 21       1  1631      19       1.2             0.12 CD14 Mono (same type)
#> 22       4   937       9       1.0             0.10   B naive (same type)
#>    top_pair_share
#> 1            14.0
#> 2            75.9
#> 3            75.0
#> 4            23.8
#> 5            30.0
#> 6            17.8
#> 7            17.5
#> 8            18.8
#> 9            16.7
#> 10           18.2
#> 11           25.0
#> 12           20.0
#> 13           10.2
#> 14           14.8
#> 15           40.0
#> 16           24.3
#> 17           29.4
#> 18           30.6
#> 19          100.0
#> 20           58.8
#> 21           26.3
#> 22           33.3
```

``` r

ggplot(by_cluster, aes(reorder(cluster, -flag_rate), flag_rate)) +
  geom_col(fill = "grey40") +
  geom_hline(yintercept = 100 * overall, linetype = 2, colour = "firebrick") +
  labs(x = "Seurat cluster", y = "Flagged droplets (%)",
       title = "Flag rate per cluster; dashed line = whole dataset") +
  theme_classic()
```

![plot of chunk cluster-bar](pbmc10k-cluster-bar-1.png)

plot of chunk cluster-bar

``` r

DimPlot(seu, label = TRUE, pt.size = 0.3) + NoLegend() + ggtitle("Seurat clusters")
```

![plot of chunk umap-clusters](pbmc10k-umap-clusters-1.png)

plot of chunk umap-clusters

### The most-flagged clusters

Here we look at the clusters flagged at three or more times the overall
rate. A level-2 pair such as `B naive + CD14 Mono` is specific, but a
cluster of doublets spreads over many level-2 pairs with the same two
lineages. So we also summarise each call at level 1.

``` r

top_clusters <- as.character(by_cluster$cluster[by_cluster$ratio_to_overall >= 3])
f <- flagged[flagged$cluster %in% top_clusters, ]
l1a <- lineage[f$c1]
l1b <- lineage[f$c2]
f$l1_pair <- ifelse(l1a <= l1b, paste(l1a, "+", l1b), paste(l1b, "+", l1a))
for (cl in top_clusters) {
  x <- f$l1_pair[f$cluster == cl]
  cat(sprintf("cluster %s (%d flagged):\n", cl, length(x)))
  print(round(100 * head(sort(prop.table(table(x)), decreasing = TRUE), 3), 1))
}
#> cluster 16 (93 flagged):
#> x
#>   B + CD4 T   B + CD8 T B + other T 
#>        50.5        19.4        17.2 
#> cluster 18 (58 flagged):
#> B + Mono 
#>      100 
#> cluster 21 (20 flagged):
#> x
#> Mono + other   DC + other 
#>           90           10 
#> cluster 11 (202 flagged):
#> x
#> CD4 T + Mono CD8 T + Mono    Mono + NK 
#>         57.9         15.3         12.4 
#> cluster 20 (20 flagged):
#> x
#>   other + other other + other T       B + other 
#>              35              25              15
```

Four clusters stand out. Obligato flags 99–100% of their droplets, and
in each one pair of lineages dominates the calls:

- Cluster 16 (93 droplets): B cells with T cells; 87% of the calls pair
  a B-cell type with a T-cell type.
- Cluster 18 (58 droplets): B cells with monocytes; 100% of the calls.
- Cluster 11 (204 droplets): monocytes with T or NK cells; 86% of the
  calls.
- Cluster 21 (20 droplets): monocytes with platelets; 90% of the calls
  pair a monocyte with a type from Azimuth’s “other” group, and 75% are
  `CD14 Mono + Platelet`.

Clusters 16, 18 and 11 have the pattern expected of heterotypic
doublets: each holds droplets of one consistent pair of common types.
Cluster 21 needs more thought. Monocytes and platelets bind each other
in blood, so these droplets may hold monocyte–platelet complexes rather
than two cells captured together by chance. Obligato cannot tell the two
apart. It identifies the cells involved; what to do with them is the
investigator’s decision.

Cluster 20 (23 droplets, 87% flagged) is different. Its calls spread
over many pairs of rare types, such as `Eryth + HSPC`. These types are
poorly represented among the trusted singlets (HSPC by two cells), so
their models are weak, and the flags may reflect a poor fit rather than
doublets. Check the marker genes of a cluster like this before deciding
anything.

Below these five clusters, flag rates are at most 2.4 times the overall
rate, and the most common call is often same-type. A same-type call
means that only one type is evident, so the composition adds little
there.

## 8. Compositions for another detector’s calls

The composition step works with any detector. Here Obligato names the
cell types of the droplets that scDblFinder calls doublets.

``` r

res_sdf <- compose(
  query = LayerData(seu, assay = "RNA", layer = "counts"),
  reference = list(reference, reference),
  phenotypes = c("celltype.l2", "celltype.l1"),
  hc_singlets = hc,
  detector = seu$scDblFinder.class == "doublet"
)
#> Warning: Skipped 1 doublet model(s) whose simulated doublets do not vary,
#> because their types have too few high-confidence singlets: HSPC + HSPC. These
#> pairs cannot be called.
```

``` r

c2 <- res_sdf$composition[res_sdf$flag[res_sdf$composition$cell], ]
pair2 <- ifelse(c2$c1 == c2$c2, paste(c2$c1, "(same type)"), paste(c2$c1, "+", c2$c2))
head(sort(table(pair2), decreasing = TRUE), 10)
#> pair2
#> CD14 Mono + CD4 Naive   B naive + CD14 Mono   CD14 Mono + CD4 TCM 
#>                    53                    50                    49 
#> CD14 Mono (same type)   CD4 Naive + CD4 TCM        CD14 Mono + NK 
#>                    48                    25                    22 
#>      CD14 Mono + MAIT CD14 Mono + CD16 Mono   CD14 Mono + CD4 TEM 
#>                    20                    17                    17 
#>   CD14 Mono + CD8 TEM 
#>                    16
```

## Session information

``` r

sessionInfo()
#> R version 4.6.1 (2026-06-24)
#> Platform: x86_64-pc-linux-gnu
#> Running under: Red Hat Enterprise Linux 9.8 (Plow)
#> 
#> Matrix products: default
#> BLAS/LAPACK: FlexiBLAS OPENBLAS;  LAPACK version 3.12.0
#> 
#> locale:
#>  [1] LC_CTYPE=en_AU.UTF-8       LC_NUMERIC=C              
#>  [3] LC_TIME=en_AU.UTF-8        LC_COLLATE=en_AU.UTF-8    
#>  [5] LC_MONETARY=en_AU.UTF-8    LC_MESSAGES=en_AU.UTF-8   
#>  [7] LC_PAPER=en_AU.UTF-8       LC_NAME=C                 
#>  [9] LC_ADDRESS=C               LC_TELEPHONE=C            
#> [11] LC_MEASUREMENT=en_AU.UTF-8 LC_IDENTIFICATION=C       
#> 
#> time zone: Australia/Melbourne
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats4    stats     graphics  grDevices utils     datasets  methods  
#> [8] base     
#> 
#> other attached packages:
#>  [1] ggplot2_4.0.3               hdf5r_1.3.12               
#>  [3] Matrix_1.7-5                scDblFinder_1.26.9         
#>  [5] SingleCellExperiment_1.34.0 SummarizedExperiment_1.42.0
#>  [7] Biobase_2.72.0              GenomicRanges_1.64.0       
#>  [9] Seqinfo_1.2.0               IRanges_2.46.0             
#> [11] S4Vectors_0.50.3            BiocGenerics_0.58.1        
#> [13] generics_0.1.4              MatrixGenerics_1.24.0      
#> [15] matrixStats_1.5.0           Seurat_5.6.0               
#> [17] SeuratObject_5.4.0          sp_2.2-1                   
#> [19] Obligato_0.0.0.9006        
#> 
#> loaded via a namespace (and not attached):
#>   [1] spatstat.sparse_3.2-0    bitops_1.0-9             httr_1.4.8              
#>   [4] RColorBrewer_1.1-3       doParallel_1.0.17        tools_4.6.1             
#>   [7] sctransform_0.4.3        R6_2.6.1                 lazyeval_0.2.3          
#>  [10] uwot_0.2.5               GetoptLong_1.1.1         withr_3.0.3             
#>  [13] gridExtra_2.3.1          progressr_0.19.0         cli_3.6.6               
#>  [16] PhiSpace_1.1.0.9000      spatstat.explore_3.8-1   fastDummies_1.7.6       
#>  [19] TSP_1.2.7                labeling_0.4.3           S7_0.2.2                
#>  [22] spatstat.data_3.1-9      ggridges_0.5.7           pbapply_1.7-4           
#>  [25] Rsamtools_2.28.0         dichromat_2.0-0.1        scater_1.40.2           
#>  [28] parallelly_1.48.0        limma_3.68.5             shape_1.4.6.1           
#>  [31] BiocIO_1.22.0            ica_1.0-3                spatstat.random_3.5-0   
#>  [34] dplyr_1.2.1              scrapper_1.6.3           ggbeeswarm_0.7.3        
#>  [37] abind_1.4-8              lifecycle_1.0.5          yaml_2.3.12             
#>  [40] edgeR_4.10.7             SparseArray_1.12.3       Rtsne_0.17              
#>  [43] grid_4.6.1               promises_1.5.0           dqrng_0.4.1             
#>  [46] crayon_1.5.3             miniUI_0.1.2             lattice_0.22-9          
#>  [49] beachmat_2.28.0          cowplot_1.2.0            cigarillo_1.2.1         
#>  [52] magick_2.9.1             pillar_1.11.1            knitr_1.51              
#>  [55] ComplexHeatmap_2.28.0    metapod_1.20.0           rjson_0.2.23            
#>  [58] xgboost_3.2.1.1          corpcor_1.6.10           future.apply_1.20.2     
#>  [61] codetools_0.2-20         glue_1.8.1               spatstat.univar_3.2-0   
#>  [64] data.table_1.18.4        vctrs_0.7.3              png_0.1-9               
#>  [67] spam_2.11-4              gtable_0.3.6             xfun_0.62               
#>  [70] S4Arrays_1.12.1          mime_0.13                survival_3.8-6          
#>  [73] seriation_1.6.0          iterators_1.0.14         statmod_1.5.2           
#>  [76] bluster_1.22.0           fitdistrplus_1.2-6       ROCR_1.0-12             
#>  [79] nlme_3.1-169             bit64_4.8.2              RcppAnnoy_0.0.23        
#>  [82] GenomeInfoDb_1.48.0      irlba_2.3.7              vipor_0.4.7             
#>  [85] KernSmooth_2.23-26       otel_0.2.0               colorspace_2.1-2        
#>  [88] tidyselect_1.2.1         bit_4.6.0                compiler_4.6.1          
#>  [91] curl_7.1.0               BiocNeighbors_2.6.0      DelayedArray_0.38.2     
#>  [94] plotly_4.12.0            rtracklayer_1.72.0       scales_1.4.0            
#>  [97] lmtest_0.9-40            stringr_1.6.0            SpatialExperiment_1.22.0
#> [100] digest_0.6.39            goftest_1.2-3            spatstat.utils_3.2-3    
#> [103] ca_0.72                  XVector_0.52.0           htmltools_0.5.9         
#> [106] pkgconfig_2.0.3          fastmap_1.2.0            rlang_1.2.0             
#> [109] GlobalOptions_0.1.4      htmlwidgets_1.6.4        UCSC.utils_1.8.0        
#> [112] shiny_1.14.0             farver_2.1.2             zoo_1.8-15              
#> [115] jsonlite_2.0.0           BiocParallel_1.46.0      BiocSingular_1.28.1     
#> [118] RCurl_1.98-1.19          magrittr_2.0.5           scuttle_1.22.0          
#> [121] dotCall64_1.2            patchwork_1.3.2          Rcpp_1.1.1-1.1          
#> [124] viridis_0.6.5            reticulate_1.46.0        stringi_1.8.7           
#> [127] MASS_7.3-65              plyr_1.8.9               parallel_4.6.1          
#> [130] listenv_1.0.0            ggrepel_0.9.8            deldir_2.0-4            
#> [133] Biostrings_2.80.2        splines_4.6.1            tensor_1.5.1            
#> [136] circlize_0.4.18          locfit_1.5-9.12          igraph_2.3.3            
#> [139] spatstat.geom_3.8-1      vizOmics_0.1.0           RcppHNSW_0.7.0          
#> [142] reshape2_1.4.5           ScaledMatrix_1.20.0      XML_3.99-0.23           
#> [145] evaluate_1.0.5           scran_1.40.0             foreach_1.5.2           
#> [148] httpuv_1.6.17            RANN_2.6.2               tidyr_1.3.2             
#> [151] purrr_1.2.2              polyclip_1.10-7          future_1.70.0           
#> [154] clue_0.3-68              scattermore_1.2          rsvd_1.0.6              
#> [157] xtable_1.8-8             restfulr_0.0.17          RSpectra_0.16-2         
#> [160] later_1.4.8              viridisLite_0.4.3        tibble_3.3.1            
#> [163] beeswarm_0.4.0           registry_0.5-1           GenomicAlignments_1.48.0
#> [166] cluster_2.1.8.2          globals_0.19.1
```
