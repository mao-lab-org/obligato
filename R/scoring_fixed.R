# Internal fixed ("matrix-independent") PhiSpace scoring.
#
# The shipped scorer (`score_phispace()`) normalises within the matrix it is
# given: scran pooled size factors, then a per-column median and max-|.| over
# that matrix. A cell's score therefore depends on the other cells it is scored
# with, and the query, the high-confidence singlets and the simulated doublets
# sit on different scales. The fixed scorer removes both dependencies:
#   1. log2(count / s + 1) with s = total / C, C = mean high-confidence singlet
#      total (one constant for every matrix);
#   2. the PhiSpace PLS projection centred on the REFERENCE's gene means;
#   3. per column, subtract the median and divide by the max |.| of the
#      high-confidence singlets' raw scores, applied unchanged to every cell.
# Up to step 3 this is the shipped projection; with per-matrix constants in
# step 3 it reproduces `PhiSpace::normPhiScores()`.

# Factory: fits the PhiSpace atlas once per reference and returns a function of
# (counts, size_constant) giving raw (un-normalised) scores, cells x types.
phispace_raw_scorer <- function(reference, phenotypes, genes) {
  feat <- intersect(rownames(reference), genes)
  if (length(feat) < 2L) {
    stop("The query and the reference share fewer than two genes; check that both ",
         "use the same gene identifiers.", call. = FALSE)
  }
  YY <- PhiSpace:::codeY(reference, phenotypes)
  r <- reference[feat, ]
  atlas <- PhiSpace:::SuperPC(reference = r, YY = YY, ncomp = ncol(YY),
                              selectedFeat = rownames(r), assayName = "logcounts",
                              regMethod = "PLS", center = TRUE, scale = FALSE,
                              DRinfo = FALSE)
  # Scored in column chunks: each droplet's score depends only on its own counts,
  # so chunking changes no value and bounds the dense copy PhiSpace makes.
  function(counts, size_constant) {
    out <- lapply(.chunks(ncol(counts), .SCORE_CHUNK), function(i) {
      L <- .lib_logcounts(counts[, i, drop = FALSE], size_constant, feat)
      as.matrix(PhiSpace:::phenotype(Matrix::t(L), atlas, "logcounts",
                                     scaleMethod = "byRef"))
    })
    do.call(rbind, out)
  }
}

.SCORE_CHUNK <- 20000L

# log2(x / s + 1) on the rows `rows`, s = column total (over ALL genes) / C.
.lib_logcounts <- function(counts, size_constant, rows) {
  tot <- Matrix::colSums(counts)
  if (any(tot <= 0)) stop("Every droplet must have at least one count.", call. = FALSE)
  sf <- tot / size_constant
  x <- counts[rows, , drop = FALSE]
  if (inherits(x, "sparseMatrix")) {
    x <- methods::as(x, "CsparseMatrix")
    x <- x %*% Matrix::Diagonal(x = 1 / sf)
    x@x <- log2(x@x + 1)
    x
  } else {
    log2(sweep(as.matrix(x), 2L, sf, "/") + 1)
  }
}

# Normalisation constants from the high-confidence singlets' raw scores.
.fit_score_affine <- function(R_ref) {
  ce <- apply(R_ref, 2L, stats::median)
  sc <- apply(abs(sweep(R_ref, 2L, ce)), 2L, max)
  if (any(!is.finite(sc)) || any(sc <= 0)) {
    stop("A score column is constant across the high-confidence singlets; the fixed ",
         "score normalisation is undefined.", call. = FALSE)
  }
  list(center = ce, scale = sc)
}

.apply_score_affine <- function(R, af) sweep(sweep(R, 2L, af$center), 2L, af$scale, "/")

# One annotation level under fixed scoring: raw scorer + normalisation fitted on
# the singlet rows `hc_idx` of the query. Returns the normalised query scores and
# a function that scores any further count matrix (simulated doublets, validation
# droplets) on the same scale.
.fixed_level <- function(raw_score_fn, reference, phenotypes, counts, hc_idx,
                         size_constant, label) {
  raw <- raw_score_fn(reference, phenotypes, rownames(counts))
  R_all <- raw(counts, size_constant)
  R_all <- .validate_scores(R_all, ncol(counts), sprintf("Raw query scores%s", label))
  af <- .fit_score_affine(R_all[hc_idx, , drop = FALSE])
  S_all <- .apply_score_affine(R_all, af)
  list(S_all = S_all, affine = af,
       score = function(m, what) {
         S <- .apply_score_affine(raw(m, size_constant), af)
         .validate_scores(S, ncol(m), what, expected = colnames(S_all))
       })
}
