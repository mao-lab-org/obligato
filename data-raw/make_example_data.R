#!/usr/bin/env Rscript
# Builds the example data in inst/extdata/ (used by the README and the vignette).
#
# pbmc_query.rds      SingleCellExperiment, raw counts of 2,000 cells sampled at
#                     random from the 10x Genomics "10k PBMCs from a Healthy Donor
#                     (v3 chemistry)" dataset (CC BY 4.0), after standard QC
#                     (200-5000 detected genes, < 15% mitochondrial counts).
#                     Genes detected in at least 10 of the 2,000 cells are kept.
#                     colData: scDblFinder class and score, computed on all 10,637
#                     cells that passed QC (scDblFinder 1.26.9, default settings with
#                     clusters = Seurat clusters at resolution 0.8).
# pbmc_reference.rds  SingleCellExperiment, logcounts of 150 cells per level-1 type
#                     sampled from the Azimuth human PBMC reference (Hao et al. 2021,
#                     Cell 184:3573; CC BY 4.0, Zenodo 10.5281/zenodo.4546839), SCT
#                     log-normalised values, genes shared with the query.
#                     colData: celltype.l1, celltype.l2.
#
# Run from the project root that holds the Vehicle F results:
#   Rscript Obligato/data-raw/make_example_data.R <package dir>
suppressPackageStartupMessages({ library(SingleCellExperiment); library(Matrix) })
args <- commandArgs(trailingOnly = TRUE)
PKG <- if (length(args)) args[[1]] else "Obligato"
R <- "CaseStudies/vehicleF/results"

seu <- readRDS(file.path(R, "seurat_pbmc10k.rds"))
q <- SeuratObject::LayerData(seu, assay = "RNA", layer = "counts"); rm(seu)
pc <- read.csv(file.path(R, "phase1_percell_pbmc10k_multi_azimuth_m2htopk.csv"),
               stringsAsFactors = FALSE)
stopifnot(identical(colnames(q), pc$cell_id))

set.seed(1)
i <- sort(sample(ncol(q), 2000L))
q <- q[, i]
q <- q[Matrix::rowSums(q > 0) >= 10L, ]
query <- SingleCellExperiment(
  assays = list(counts = q),
  colData = S4Vectors::DataFrame(scDblFinder.class = pc$scDblFinder_class[i],
                                 scDblFinder.score = pc$scDblFinder_score[i],
                                 row.names = colnames(q)))

ref <- readRDS("data/PBMC/azimuth_ref/azimuth_pbmc_ref_sce.rds")
set.seed(2)
j <- unlist(lapply(split(seq_len(ncol(ref)), ref$celltype.l1),
                   function(x) sort(sample(x, min(150L, length(x))))), use.names = FALSE)
g <- intersect(rownames(ref), rownames(query))
reference <- SingleCellExperiment(
  assays = list(logcounts = logcounts(ref)[g, j]),
  colData = S4Vectors::DataFrame(celltype.l1 = as.character(ref$celltype.l1[j]),
                                 celltype.l2 = as.character(ref$celltype.l2[j]),
                                 row.names = colnames(ref)[j]))

out <- file.path(PKG, "inst", "extdata")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
saveRDS(query, file.path(out, "pbmc_query.rds"), compress = "xz")
saveRDS(reference, file.path(out, "pbmc_reference.rds"), compress = "xz")
cat(sprintf("query %d genes x %d cells; reference %d genes x %d cells\n",
            nrow(query), ncol(query), nrow(reference), ncol(reference)))
print(table(query$scDblFinder.class)); print(table(reference$celltype.l1))
cat(sprintf("files: %.1f MB, %.1f MB\n",
            file.size(file.path(out, "pbmc_query.rds")) / 1e6,
            file.size(file.path(out, "pbmc_reference.rds")) / 1e6))
