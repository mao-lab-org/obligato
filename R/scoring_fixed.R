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
#
# Uses only exported PhiSpace functions (codeY, mvr). The fit is the PLS
# regression PhiSpace's SuperPC() runs; the projection is the "byRef" branch of
# PhiSpace's phenotype(), written out here because PhiSpace exports no
# reference-centred projection (predict() centres on the query's own gene
# means, which would make a droplet's score depend on the other droplets).
# Same operations in the same order as PhiSpace 1.1.0.9000, so the scores are
# identical to the earlier PhiSpace:::SuperPC / PhiSpace:::phenotype calls.
phispace_raw_scorer <- function(reference, phenotypes, genes) {
  feat <- intersect(rownames(reference), genes)
  if (length(feat) < 2L) {
    stop("The query and the reference share fewer than two genes; check that both ",
         "use the same gene identifiers.", call. = FALSE)
  }
  YY <- PhiSpace::codeY(reference, phenotypes)
  X <- Matrix::t(SingleCellExperiment::logcounts(reference)[feat, , drop = FALSE])
  fit <- PhiSpace::mvr(X, YY, ncomp = ncol(YY), method = "PLS", center = TRUE,
                       scale = FALSE, DRinfo = FALSE, keepComps = ncol(YY))
  rm(X)
  proj <- .ref_projection(fit, ncol(YY), feat)
  # Scored in column chunks: each droplet's score depends only on its own counts,
  # so chunking changes no value and bounds the dense copy of the scores.
  function(counts, size_constant) {
    out <- lapply(.chunks(ncol(counts), .SCORE_CHUNK), function(i) {
      L <- .lib_logcounts(counts[, i, drop = FALSE], size_constant, feat)
      .project_ref(Matrix::t(L), proj)
    })
    do.call(rbind, out)
  }
}

# Coefficients and offset of the reference-centred projection, from the value of
# PhiSpace::mvr(). Fails with a clear message if that value changes shape.
.ref_projection <- function(fit, ncomp, feat) {
  B <- fit$coefficients
  if (is.null(B)) {
    stop("PhiSpace::mvr() returned no `coefficients`; this Obligato version needs ",
         "a PhiSpace version whose mvr() returns them.", call. = FALSE)
  }
  if (length(dim(B)) == 3L) {
    k <- match(paste(ncomp, "comps"), dimnames(B)[[3L]])
    if (is.na(k)) {
      if (!is.null(dimnames(B)[[3L]]) || dim(B)[3L] < ncomp) {
        stop("PhiSpace::mvr() did not store the coefficients for ", ncomp,
             " components.", call. = FALSE)
      }
      k <- ncomp
    }
    B <- matrix(B[, , k], dim(B)[1L], dim(B)[2L], dimnames = dimnames(B)[1:2])
  } else {
    B <- as.matrix(B)
  }
  if (nrow(B) != length(feat) || (!is.null(rownames(B)) && !identical(rownames(B), feat))) {
    stop("PhiSpace::mvr() returned coefficients for different genes than it was ",
         "given.", call. = FALSE)
  }
  Xmeans <- if (is.null(fit$Xmeans)) rep(0, nrow(B)) else fit$Xmeans
  offset <- as.numeric(crossprod(Xmeans, B))
  if (!is.null(fit$Ymeans)) offset <- offset - fit$Ymeans
  list(B = B, offset = offset)
}

# Raw scores of droplets (cells x genes, genes in the projection's order).
.project_ref <- function(X, proj) {
  if (inherits(X, "sparseMatrix")) {
    X <- methods::as(methods::as(methods::as(X, "dMatrix"), "generalMatrix"),
                     "CsparseMatrix")
  } else {
    X <- as.matrix(X)
  }
  sweep(as.matrix(X %*% proj$B), 2L, proj$offset)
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
