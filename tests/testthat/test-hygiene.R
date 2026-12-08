################################################################################
# Package hygiene (2026-12-08):
#   * the fixed scorer uses only exported PhiSpace functions and gives the same
#     scores as the earlier PhiSpace:::SuperPC / PhiSpace:::phenotype path;
#   * a droplet left without a composition call is reported, not silent.
################################################################################

.hyg_reference <- function() {
  set.seed(11)
  types <- c("A", "B", "C")
  G <- 30L; per <- 25L
  mu <- matrix(rgamma(G * 3, 2, 1), G, 3)
  for (j in 1:3) mu[seq(j, G, by = 3), j] <- mu[seq(j, G, by = 3), j] * 5
  lab <- rep(types, each = per)
  x <- matrix(rpois(G * length(lab), mu[, match(lab, types)] * 4), G,
              dimnames = list(paste0("g", seq_len(G)), paste0("r", seq_along(lab))))
  lc <- log2(sweep(x, 2, colSums(x) / mean(colSums(x)), "/") + 1)
  SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = x, logcounts = Matrix::Matrix(lc, sparse = TRUE)),
    colData = S4Vectors::DataFrame(celltype = lab))
}

test_that("the fixed scorer matches PhiSpace's SuperPC + phenotype(byRef) exactly", {
  ns <- asNamespace("PhiSpace")
  skip_if_not(exists("SuperPC", ns) && exists("phenotype", ns),
              "PhiSpace no longer has SuperPC / phenotype to compare against")
  ref <- .hyg_reference()
  set.seed(12)
  q <- Matrix::Matrix(matrix(rpois(30 * 40, 3), 30,
                             dimnames = list(paste0("g", 1:30), paste0("q", 1:40))),
                      sparse = TRUE)
  q <- q[c(5:30, 1:4), ]                     # query genes in another order
  C <- mean(Matrix::colSums(q))
  new <- Obligato:::phispace_raw_scorer(ref, "celltype", rownames(q))(q, C)

  feat <- intersect(rownames(ref), rownames(q))
  YY <- PhiSpace::codeY(ref, "celltype")
  r <- ref[feat, ]
  atlas <- ns$SuperPC(reference = r, YY = YY, ncomp = ncol(YY), selectedFeat = rownames(r),
                      assayName = "logcounts", regMethod = "PLS", center = TRUE,
                      scale = FALSE, DRinfo = FALSE)
  L <- Obligato:::.lib_logcounts(q, C, feat)
  old <- as.matrix(ns$phenotype(Matrix::t(L), atlas, "logcounts", scaleMethod = "byRef"))
  expect_identical(new, old)
})

test_that("a droplet's raw score does not depend on the other droplets", {
  ref <- .hyg_reference()
  set.seed(13)
  q <- matrix(rpois(30 * 20, 3), 30, dimnames = list(paste0("g", 1:30), paste0("q", 1:20)))
  f <- Obligato:::phispace_raw_scorer(ref, "celltype", rownames(q))
  all <- f(q, 100)
  expect_equal(f(q[, 1:5], 100), all[1:5, ], tolerance = 1e-12)
  expect_equal(dim(all), c(20L, 3L))
  expect_identical(colnames(all), c("A", "B", "C"))
})

test_that("the scorer stops clearly when mvr() returns no coefficients", {
  expect_error(Obligato:::.ref_projection(list(), 3L, c("g1", "g2")),
               "returned no `coefficients`")
})

# Seven score columns; the high-confidence singlets are labelled A or B only, so
# A + B is the only heterotypic pair model. Odd-numbered droplets score A and B
# lowest, so their five top types (and their top-1 same-type candidate) have no
# model: under ranking = "score" they get no call.
.hyg_scorer <- function(counts, reference, phenotypes, label = "") {
  types <- LETTERS[1:7]
  n <- ncol(counts)
  M <- outer(seq_len(n), seq_along(types),
             function(i, j) 0.5 + 0.3 * sin(0.3 * i + 0.7 * j))
  odd <- seq_len(n) %% 2L == 1L
  M[odd, 1:2] <- -0.8 + 0.1 * M[odd, 1:2]      # varies by droplet: no constant column
  M[!odd, 1:2] <- 0.85 + 0.1 * M[!odd, 1:2]
  colnames(M) <- types
  M
}

test_that("droplets without a composition call are counted and warned about", {
  set.seed(14)
  n <- 120L
  query <- matrix(rpois(40 * n, 3), 40, n,
                  dimnames = list(paste0("g", 1:40), paste0("c", 1:n)))
  hc <- rep(FALSE, n); hc[seq(2L, 80L, by = 2L)] <- TRUE   # even rows: A/B-like
  labs <- rep(c("A", "B"), length.out = sum(hc))
  run <- function(output) compose(query, list(celltype = rep(LETTERS[1:7], 10)),
                                  "celltype", hc, labs, n_per_pair = 30,
                                  score_fn = .hyg_scorer, scoring = "per_matrix",
                                  gene_features = FALSE, ranking = "score",
                                  shared_cov = 0, detector = "none", output = output)
  expect_warning(r1 <- run("top1"), "60 of 120 droplets .* have no composition call")
  expect_identical(r1$info$n_no_call, 60L)
  expect_true(all(is.na(r1$composition$c1[seq(1L, n, by = 2L)])))
  expect_false(anyNA(r1$composition$c1[seq(2L, n, by = 2L)]))
  expect_output(print(r1), "no call for 60 droplet")

  expect_warning(rk <- run("topk"), "types without singlets: C, D, E, F, G")
  expect_identical(rk$info$n_no_call, 60L)
  expect_false(any(seq(1L, n, by = 2L) %in% rk$composition$cell))
})

test_that("a pair model whose simulated doublets do not vary is skipped with a warning", {
  set.seed(15)
  S_sing <- matrix(runif(40 * 3, -0.9, 0.9), 40, 3, dimnames = list(NULL, c("A", "B", "C")))
  hc_types <- rep(c("A", "B"), each = 20)
  S_dbl <- matrix(runif(60 * 3, -0.9, 0.9), 60, 3, dimnames = list(NULL, c("A", "B", "C")))
  S_dbl[31:60, ] <- matrix(c(0.2, -0.1, 0.4), 30, 3, byrow = TRUE)   # identical rows
  pl <- rep(c("A + B", "C + C"), each = 30)
  expect_warning(m <- Obligato:::fit_doublet_models(S_sing, hc_types, S_dbl, pl),
                 "Skipped 1 doublet model.*C \\+ C")
  expect_identical(names(m$pair_models), "A + B")
  expect_identical(sort(names(m$sing_models)), c("A", "B"))
})
