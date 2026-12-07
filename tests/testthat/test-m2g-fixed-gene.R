################################################################################
# M2g (2026-10-19): fixed scoring, gene-level detection features, and the
# G-kept + shared-covariance composition ranking. Design: package_plan.md M2g.
# The contract tested here:
#   * fixed scores of a droplet do not depend on the other droplets scored;
#   * the gene model's chunked sums equal the direct formulas;
#   * cross-fitting scores a pool singlet with the OTHER fold's profiles;
#   * shared_cov = 0 leaves the models unchanged;
#   * the ranking keeps a same-type control call and otherwise searches every
#     heterotypic pair; tau selection breaks ties toward the smaller tau;
#   * compose() runs end to end on the defaults and records its choices.
################################################################################

# Per-droplet raw scorer: type j's score is the mean log2 normalised count of
# genes j, j + K, j + 2K, ... -- a function of the droplet's own counts only.
.m2g_raw <- function(reference, phenotypes, genes) {
  types <- sort(unique(as.character(reference[[phenotypes]])))
  K <- length(types)
  function(counts, size_constant) {
    L <- log2(sweep(as.matrix(counts), 2, Matrix::colSums(counts) / size_constant, "/") + 1)
    M <- vapply(seq_len(K), function(j)
      colMeans(L[seq(j, nrow(L), by = K), , drop = FALSE]), numeric(ncol(L)))
    M <- matrix(M, ncol = K); colnames(M) <- types; M
  }
}

# Query with type-specific marker genes so that types are separable.
.m2g_setup <- function(n_types = 4L, per_type = 40L, n_other = 60L) {
  set.seed(5)
  types <- LETTERS[seq_len(n_types)]
  G <- 48L
  base <- matrix(rgamma(G * n_types, 2, 1), G, n_types)
  for (j in seq_len(n_types)) base[seq(j, G, by = n_types), j] <- base[seq(j, G, by = n_types), j] * 6
  lab <- rep(types, each = per_type)
  depth <- rpois(length(lab) + n_other, 400) + 50
  prof <- cbind(base[, match(lab, types)],
                base[, sample(n_types, n_other, TRUE)] + base[, sample(n_types, n_other, TRUE)])
  prof <- sweep(prof, 2, colSums(prof), "/")
  q <- matrix(rpois(length(prof), sweep(prof, 2, depth, "*")), G,
              dimnames = list(paste0("g", seq_len(G)), paste0("c", seq_along(depth))))
  list(query = q, reference = list(celltype = rep(types, 30)),
       hc = c(rep(TRUE, length(lab)), rep(FALSE, n_other)), labels = lab, types = types)
}

.m2g_args <- function(s, ...) list(query = s$query, reference = s$reference,
  phenotypes = "celltype", hc_singlets = s$hc, hc_labels = s$labels, n_per_pair = 30,
  raw_score_fn = .m2g_raw, n_validation = 300, ...)

test_that("library-size log counts match the dense formula, sparse or dense", {
  set.seed(1)
  m <- matrix(rpois(30 * 7, 3), 30, 7); m[, 3] <- m[, 3] + 1
  ref <- log2(sweep(m, 2, colSums(m) / 100, "/") + 1)[5:12, ]
  expect_equal(Obligato:::.lib_logcounts(m, 100, 5:12), ref)
  sp <- as.matrix(Obligato:::.lib_logcounts(Matrix::Matrix(m, sparse = TRUE), 100, 5:12))
  expect_equal(unname(sp), unname(ref))
  m[, 2] <- 0
  expect_error(Obligato:::.lib_logcounts(m, 100, 1:3), "at least one count")
})

test_that("fixed scores do not depend on the other droplets scored", {
  s <- .m2g_setup()
  fl <- Obligato:::.fixed_level(.m2g_raw, s$reference, "celltype", s$query,
                                which(s$hc), 300, "")
  sub <- c(3, 150, 170, 199)
  expect_equal(fl$score(s$query[, sub], "subset"), fl$S_all[sub, ])
  # normalisation is fitted on the singlets: their per-column median is 0, max |.| 1
  Ss <- fl$S_all[s$hc, ]
  expect_equal(unname(apply(Ss, 2, stats::median)), rep(0, ncol(Ss)))
  expect_equal(unname(apply(abs(Ss), 2, max)), rep(1, ncol(Ss)))
})

test_that("gene profiles and pair log-likelihoods match the direct formulas", {
  s <- .m2g_setup()
  pool <- s$query[, s$hc]; lab <- s$labels
  genes <- Obligato:::gene_select(pool, lab)
  pr <- Obligato:::gene_profiles(pool, genes, lab, s$types)
  Y <- Obligato:::gene_counts(pool, genes)
  P <- sapply(s$types, function(t) { z <- colSums(Y[lab == t, ]) + 0.5; z / sum(z) })
  expect_equal(unname(pr$P), unname(P))
  expect_equal(unname(pr$pbar), unname((colSums(Y) + 0.5) / sum(colSums(Y) + 0.5)))

  lm <- Obligato:::gene_logmats(pr)
  q <- s$query[, 161:170]; Yq <- Obligato:::gene_counts(q, genes)
  brute <- sapply(seq_along(lm$pair), function(k) {
    ab <- strsplit(lm$pair[k], " + ", fixed = TRUE)[[1]]
    apply(sapply(Obligato:::.GENE_W, function(w)
      Yq %*% log(0.98 * (w * P[, ab[1]] + (1 - w) * P[, ab[2]]) + 0.02 * pr$pbar)), 1, max)
  })
  got <- Obligato:::gene_pair_ll(q, genes, lm)
  expect_equal(unname(got), unname(brute))
  f <- Obligato:::gene_feats(q, genes, lm)
  expect_equal(f$gene_lr, unname(apply(brute, 1, max) - apply(Yq %*% lm$Ls, 1, max)))
  expect_equal(f$gene_lr_pu, unname(f$gene_lr / colSums(q)))
})

test_that("cross-fitting scores a pool singlet with the other fold, reproducibly", {
  s <- .m2g_setup()
  hc_idx <- which(s$hc)
  sim <- Obligato:::simulate_training_doublets(s$query, hc_idx, s$labels, s$types, 20, 1)
  a <- Obligato:::.gene_detection(s$query, hc_idx, s$labels, s$types, sim, 3)
  b <- Obligato:::.gene_detection(s$query, hc_idx, s$labels, s$types, NULL, 3)
  expect_equal(a$query[hc_idx, ], a$sing, ignore_attr = TRUE)
  expect_identical(a$query, b$query)
  expect_null(b$dbl)
  expect_equal(nrow(a$dbl), ncol(sim$counts))
  expect_true(all(is.finite(as.matrix(a$dbl))))
})

test_that("shared covariance blends toward the mean pair covariance", {
  set.seed(3)
  mk <- function() Obligato:::fit_ln_shrink(matrix(rnorm(200), 50, 4))
  pm <- list(`A + B` = mk(), `A + C` = mk()); sm <- list(`A + A` = mk())
  expect_identical(Obligato:::shared_cov_models(pm, sm, 0), list(pair = pm, same = sm))
  sh <- Obligato:::shared_cov_models(pm, sm, 0.25)
  cv <- function(m) chol2inv(chol(m$Sigma_inv))
  Sbar <- (cv(pm[[1]]) + cv(pm[[2]])) / 2
  expect_equal(cv(sh$same[[1]]), 0.75 * cv(sm[[1]]) + 0.25 * Sbar)
  expect_equal(sh$pair[[2]]$mu, pm[[2]]$mu)
  expect_equal(sh$pair[[1]]$log_det, as.numeric(determinant(cv(sh$pair[[1]]))$modulus))
})

test_that("the ranking keeps same-type control calls and searches every pair", {
  cx <- list(het = c("A + B", "A + C", "B + C"),
             SLL = rbind(c(-5, -1, -9), c(-2, -3, -4), c(-9, -9, -1)),
             GLL = rbind(c(0, 0, 0), c(0, 10, 0), c(0, 0, 0)), lp = c(0, 0, 0),
             ctrl = data.frame(cell = 1:3, c1 = c("A", "A", "B"), c2 = c("B", "A", "B")),
             same = c(FALSE, TRUE, TRUE))
  expect_identical(Obligato:::gene_rank_top1(cx, 0), c("A + C", "A + A", "B + B"))
  cx$same <- c(FALSE, FALSE, FALSE)
  expect_identical(Obligato:::gene_rank_top1(cx, 0), c("A + C", "A + B", "B + C"))
  expect_identical(Obligato:::gene_rank_top1(cx, 1), c("A + C", "A + C", "B + C"))
  sel <- Obligato:::select_gene_tau(cx, c("A + C", "A + C", "B + C"), c(2, 1, 0.5))
  expect_identical(sel$tau, 0.5)          # 0.5, 1 and 2 all reach 3/3
  sel0 <- Obligato:::select_gene_tau(cx, c("A + C", "A + B", "B + C"), c(1, 0))
  expect_identical(sel0$tau, 0)
})

test_that("compose() runs on the defaults and records its choices", {
  skip_if_not_installed("xgboost")
  s <- .m2g_setup()
  res <- do.call(compose, .m2g_args(s))
  expect_s3_class(res, "obligato_composition")
  expect_equal(nrow(res$composition), ncol(s$query))
  expect_true(all(c("gene_lr", "gene_lr_pu") %in% names(res$detection_features)))
  expect_identical(res$info$scoring, "fixed")
  expect_identical(res$info$ranking, "gene")
  expect_true(res$info$gene_tau$tau %in% Obligato:::.GENE_TAU_GRID)
  expect_equal(nrow(res$info$gene_tau$curve), length(Obligato:::.GENE_TAU_GRID))
  expect_equal(res$info$size_constant, mean(colSums(s$query[, s$hc])))
  expect_identical(res$info$shared_cov, 0.25)
  expect_false(is.null(res$models$gene$markers))
  calls <- paste(res$composition$c1, "+", res$composition$c2)
  # pure singlets of well-separated types: mostly same-type calls of their own type
  own <- paste(s$labels, "+", s$labels)
  expect_gt(mean(calls[s$hc] == own), 0.5)
  again <- do.call(compose, .m2g_args(s))
  expect_identical(res$composition, again$composition)
  expect_identical(res$detection_score, again$detection_score)
})

test_that("a numeric tau skips validation; topk rank 1 equals top1", {
  skip_if_not_installed("xgboost")
  s <- .m2g_args(.m2g_setup(), detector = "none")
  top1 <- do.call(compose, c(s, list(gene_tau = 0.1)))
  topk <- do.call(compose, c(s, list(gene_tau = 0.1, output = "topk", k = 3)))
  expect_null(top1$info$gene_tau$curve)
  r1 <- topk$composition[topk$composition$rank == 1, ]
  expect_identical(r1$c1, top1$composition$c1)
  expect_identical(r1$c2, top1$composition$c2)
  expect_true(all(c("ll", "gene_ll", "log_prior") %in% names(topk$composition)))
  expect_true(all(is.na(r1$gene_ll[r1$c1 == r1$c2])))
})

test_that("scoring arguments that would be silently ignored are refused", {
  s <- .m2g_setup()
  a <- .m2g_args(s, detector = "none")
  expect_error(do.call(compose, c(a, list(score_fn = function(...) NULL))), "score_fn")
  a$raw_score_fn <- NULL
  expect_error(do.call(compose, c(a, list(scoring = "per_matrix", raw_score_fn = .m2g_raw))),
               "raw_score_fn")
  expect_error(do.call(compose, c(a, list(scoring = "per_matrix"))), "gene_tau")
  expect_error(do.call(compose, c(a, list(shared_cov = 1))), "shared_cov")
  expect_error(do.call(compose, c(a, list(gene_tau = -1))), "gene_tau")
})

test_that("threshold_sims = 'natural' (default) changes only the threshold, and reports both", {
  skip_if_not_installed("xgboost")
  s <- .m2g_setup()
  a <- do.call(compose, .m2g_args(s, threshold_sims = "training"))
  b <- do.call(compose, .m2g_args(s, n_threshold_sims = 400))
  # same detector, same scores; the training threshold is reproduced
  expect_equal(b$detection_score, a$detection_score)
  expect_equal(b$detection_model$threshold_training, a$info$threshold)
  expect_identical(a$detection_model$threshold_sims, "training")
  expect_identical(b$detection_model$threshold_sims, "natural")
  expect_equal(b$info$threshold, b$detection_model$threshold)
  expect_identical(b$flag, b$detection_score > b$info$threshold)
  expect_identical(b$info$n_threshold_sims, 400L)
  expect_null(a$info$n_threshold_sims)
  expect_equal(b$info$threshold_training, a$info$threshold)
  expect_equal(b$info$flag_rate_training, mean(a$flag))
  expect_output(print(b), "training-doublet threshold")
  expect_identical(b$info$threshold_sims, "natural")
  # deterministic
  b2 <- do.call(compose, .m2g_args(s, n_threshold_sims = 400))
  expect_identical(b2$info$threshold, b$info$threshold)
})

test_that("threshold_sims = 'natural' needs fixed scoring and a valid count", {
  s <- .m2g_setup()
  a <- .m2g_args(s); a$raw_score_fn <- NULL
  expect_error(do.call(compose, c(a, list(scoring = "per_matrix", threshold_sims = "natural"))),
               "requires scoring")
  # the default falls back to the training rule under per-matrix scoring (checked in the m1b tests)
  expect_error(do.call(compose, .m2g_args(s, threshold_sims = "natural", n_threshold_sims = 10)),
               "n_threshold_sims")
})
