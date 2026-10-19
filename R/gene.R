# Internal gene-level (count) likelihoods.
#
# A small second cell barely moves the normalised PhiSpace scores but adds counts
# of its own marker genes. The gene model sees this directly. Categories are the
# selected marker genes plus one "rest" category (every other count).
#   singlet t:   multinomial with probabilities (1 - alpha) p_t + alpha pbar
#   pair {a,b}:  (1 - alpha) (w p_a + (1 - w) p_b) + alpha pbar, w profiled
# p_t is type t's profile (summed counts + 0.5, normalised), pbar the pool
# average. The multinomial coefficient is the same for every model of a droplet
# and is dropped. Detection uses the best pair against the best singlet;
# composition uses each pair's profiled log-likelihood.
#
# Functions take sparse counts and work in column chunks, so no dense
# droplets-by-markers matrix spans the whole query. Every count sum is a sum of
# integers, so chunking does not change any value.
.GENE_W <- c(0.02, 0.05, seq(0.10, 0.90, by = 0.05), 0.95, 0.98)
.GENE_ALPHA <- 0.02
.GENE_N_PER_TYPE <- 50L
.GENE_MIN_P <- 2e-4
.GENE_CHUNK <- 5000L

# Marker rows: per type, the genes with the highest log ratio of its profile to
# the mean of the other types' profiles, among genes with profile >= min_p.
gene_select <- function(counts, labels, n_per = .GENE_N_PER_TYPE, min_p = .GENE_MIN_P) {
  types <- sort(unique(labels))
  P <- vapply(types, function(t) {
    s <- Matrix::rowSums(counts[, labels == t, drop = FALSE]); s / sum(s)
  }, numeric(nrow(counts)))
  P <- matrix(P, nrow = nrow(counts))
  sel <- unique(unlist(lapply(seq_along(types), function(j) {
    lr <- log((P[, j] + 1e-6) / (rowMeans(P[, -j, drop = FALSE]) + 1e-6))
    lr[P[, j] < min_p] <- -Inf
    utils::head(order(lr, decreasing = TRUE), n_per)
  })))
  sort(sel)
}

# Category counts, droplets x (markers + rest), dense; for one column chunk.
gene_counts <- function(counts, genes) {
  Yg <- as.matrix(Matrix::t(counts[genes, , drop = FALSE]))
  cbind(Yg, rest = Matrix::colSums(counts) - rowSums(Yg))
}

.chunks <- function(n, size = .GENE_CHUNK) {
  if (!n) return(list())
  lapply(seq(1L, n, by = size), function(a) seq.int(a, min(n, a + size - 1L)))
}

# Type profiles (summed category counts + 0.5, normalised) and the average
# profile over every droplet given.
gene_profiles <- function(counts, genes, labels, types) {
  tot <- Matrix::colSums(counts)
  prof <- function(j) {
    g <- Matrix::rowSums(counts[genes, j, drop = FALSE])
    c(g, sum(tot[j]) - sum(g)) + 0.5
  }
  P <- vapply(types, function(t) { s <- prof(labels == t); s / sum(s) },
              numeric(length(genes) + 1L))
  P <- matrix(P, ncol = length(types), dimnames = list(NULL, types))
  pbar <- prof(rep(TRUE, ncol(counts)))
  list(P = P, pbar = pbar / sum(pbar))
}

# Log-probabilities: singlet (G+1) x T; pair, one (G+1) x npairs matrix per w.
gene_logmats <- function(pr) {
  P <- pr$P; types <- colnames(P); cb <- utils::combn(length(types), 2L)
  Ls <- log((1 - .GENE_ALPHA) * P + .GENE_ALPHA * pr$pbar)
  Lw <- lapply(.GENE_W, function(w)
    log((1 - .GENE_ALPHA) * (w * P[, cb[1L, ], drop = FALSE] +
                             (1 - w) * P[, cb[2L, ], drop = FALSE]) +
        .GENE_ALPHA * pr$pbar))
  list(Ls = Ls, Lw = Lw, types = types,
       pair = pair_label(types[cb[1L, ]], types[cb[2L, ]]))
}

.row_max <- function(M) M[cbind(seq_len(nrow(M)), max.col(M, ties.method = "first"))]

# Per-pair profiled log-likelihood (max over w), droplets x pairs.
gene_pair_ll <- function(counts, genes, lm) {
  out <- matrix(-Inf, ncol(counts), length(lm$pair), dimnames = list(NULL, lm$pair))
  for (i in .chunks(ncol(counts))) {
    Yi <- gene_counts(counts[, i, drop = FALSE], genes)
    acc <- Yi %*% lm$Lw[[1L]]
    for (L in lm$Lw[-1L]) acc <- pmax(acc, Yi %*% L)
    out[i, ] <- acc
  }
  out
}

# Detection features: best pair minus best singlet, and the same per count.
gene_feats <- function(counts, genes, lm) {
  ms <- mp <- n <- numeric(ncol(counts))
  for (i in .chunks(ncol(counts))) {
    Yi <- gene_counts(counts[, i, drop = FALSE], genes)
    ms[i] <- .row_max(Yi %*% lm$Ls)
    mp[i] <- .row_max(do.call(cbind, lapply(lm$Lw, function(L) Yi %*% L)))
    n[i] <- rowSums(Yi)
  }
  data.frame(gene_lr = mp - ms, gene_lr_pu = (mp - ms) / pmax(n, 1))
}

# Cross-fitted gene detection features. The pool is split into two folds
# stratified by type. A pool singlet is scored with the other fold's profiles; a
# simulated doublet with profiles that exclude both constituents (when the two
# sit in different folds, each type's profile comes from the fold that does not
# hold that constituent); any other droplet with a randomly assigned fold.
#   pool_counts / pool_labels  the high-confidence singlets
#   sim                        simulate_training_doublets() output with idx_A /
#                              idx_B given as POOL positions, or NULL
#   query_counts               droplets to score; query_pool_pos[i] is the pool
#                              position of droplet i, or NA if it is not a pool cell
gene_detect_features <- function(pool_counts, pool_labels, types, sim,
                                 query_counts, query_pool_pos, seed) {
  n_sing <- ncol(pool_counts)
  .with_seed(seed, {
    fold <- integer(n_sing)
    for (t in types) {
      i <- which(pool_labels == t)
      fold[i] <- sample(rep(1:2, length.out = length(i)))
    }
    genes <- gene_select(pool_counts, pool_labels)
    prof <- lapply(1:2, function(f)
      gene_profiles(pool_counts[, fold == f, drop = FALSE], genes,
                    pool_labels[fold == f], types))
    LM <- lapply(prof, gene_logmats)
    empty <- function(n) data.frame(gene_lr = numeric(n), gene_lr_pu = numeric(n))
    put <- function(out, i, counts, lm) {
      if (length(i)) out[i, ] <- gene_feats(counts[, i, drop = FALSE], genes, lm)
      out
    }

    g_sing <- empty(n_sing)
    for (f in 1:2) g_sing <- put(g_sing, which(fold == f), pool_counts, LM[[3L - f]])

    g_dbl <- NULL
    if (!is.null(sim)) {
      fi <- fold[sim$idx_A]; fj <- fold[sim$idx_B]
      g_dbl <- empty(ncol(sim$counts))
      for (f in 1:2) g_dbl <- put(g_dbl, which(fi == f & fj == f), sim$counts, LM[[3L - f]])
      mixed <- which(fi != fj)
      for (g in split(mixed, paste(sim$pair_label[mixed], fi[mixed], sep = "|"))) {
        f_i <- fi[g[1L]]; tb <- pool_labels[sim$idx_B[g[1L]]]
        pr <- prof[[3L - f_i]]
        pr$P[, tb] <- prof[[f_i]]$P[, tb]
        g_dbl <- put(g_dbl, g, sim$counts, gene_logmats(pr))
      }
    }

    fq <- sample(1:2, ncol(query_counts), replace = TRUE)
    in_pool <- !is.na(query_pool_pos)
    fq[in_pool] <- 3L - fold[query_pool_pos[in_pool]]
    g_query <- empty(ncol(query_counts))
    for (f in 1:2) g_query <- put(g_query, which(fq == f), query_counts, LM[[f]])
    list(sing = g_sing, dbl = g_dbl, query = g_query, genes = genes)
  })
}

# Whole-pool gene model for composition.
gene_composition_model <- function(pool_counts, pool_labels, types) {
  genes <- gene_select(pool_counts, pool_labels)
  pr <- gene_profiles(pool_counts, genes, pool_labels, types)
  list(genes = genes, profiles = pr, logmats = gene_logmats(pr))
}
