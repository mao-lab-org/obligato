# Obligato

**Which cell types are in a doublet?**

Obligato flags likely doublets in single-cell RNA-seq data and names the
two cell types each one most likely contains, for example
`CD14 Mono + CD4 T`. A flag alone says a droplet looks abnormal; the
composition tells you what it probably holds, so you can decide whether
to remove it, keep it or look closer. Composition also works downstream
of any other doublet detector.

Obligato uses [PhiSpace](https://github.com/jiadongm/PhiSpace) cell-type
scores against a labelled reference. A reference-free mode clusters the
query instead.

> Early development (`0.0.0.9006`). The interface may change before the
> first release. Changes between versions are listed in
> [NEWS.md](https://mao-lab-org.github.io/obligato/NEWS.md).

## Installation

``` r

# install.packages("BiocManager")
BiocManager::install(c("remotes", "mao-lab-org/obligato"))
```

## Quick start

The package includes a small example: 2,000 cells from the 10x Genomics
10k PBMC dataset and a reference of eight PBMC cell types. This runs in
about a minute.

``` r

library(Obligato)
library(SingleCellExperiment)

query <- readRDS(system.file("extdata", "pbmc_query.rds", package = "Obligato"))
reference <- readRDS(system.file("extdata", "pbmc_reference.rds", package = "Obligato"))

# Cells another detector (here scDblFinder) calls singlets: Obligato learns from them.
hc <- query$scDblFinder.class == "singlet"

res <- compose(counts(query), reference, phenotypes = "celltype.l1", hc_singlets = hc)
res

# Compositions of the flagged droplets
flagged <- res$composition[res$flag[res$composition$cell], ]
head(sort(table(paste(flagged$c1, "+", flagged$c2)), decreasing = TRUE))
```

## Documentation

- [Getting
  started](https://mao-lab-org.github.io/obligato/articles/Obligato.html):
  the inputs, how to choose the trusted singlets, how to read the
  output, and the main options (also
  [`vignette("Obligato")`](https://mao-lab-org.github.io/obligato/articles/Obligato.md)).
- [Complete case study: 10k
  PBMCs](https://mao-lab-org.github.io/obligato/articles/pbmc10k.html):
  from the raw 10x files to an interpretation of the doublets, cluster
  by cluster.
- [Function
  reference](https://mao-lab-org.github.io/obligato/reference/), or
  [`?compose`](https://mao-lab-org.github.io/obligato/reference/compose.md)
  in R.

## License

GNU Affero General Public License v3 (AGPL-3) © Jiadong Mao
