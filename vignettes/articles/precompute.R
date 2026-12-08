# Knits the pre-computed article pbmc10k.Rmd from pbmc10k.Rmd.orig.
# Run from vignettes/articles with the package installed:
#   OBLIGATO_DATA=<folder for the downloads> Rscript precompute.R
# pkgdown then renders pbmc10k.Rmd without running any code.
knitr::knit("pbmc10k.Rmd.orig", output = "pbmc10k.Rmd")
