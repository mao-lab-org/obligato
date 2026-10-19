# Internal composition ranking with gene evidence ("G-kept").
#
# 1. Control call: the shipped candidate rule (compose_pairs(): pairs among the
#    top five types plus {top1, top1}, score log-likelihood + log prior).
# 2. A same-type control call is kept.
# 3. Otherwise the call is the heterotypic pair, over ALL fitted pairs, that
#    maximises score log-likelihood + tau * gene log-likelihood + log prior.
# With tau = 0 step 3 still searches every pair, so it differs from the control.

# Shared covariance for the composition models: every pair and same-type
# covariance becomes (1 - lambda) Sigma + lambda Sigma_bar, with Sigma_bar the
# mean heterotypic pair covariance. Means are unchanged.
shared_cov_models <- function(pair_models, same_models, lambda) {
  if (lambda == 0) return(list(pair = pair_models, same = same_models))
  Sig <- lapply(pair_models, function(m) chol2inv(chol(m$Sigma_inv)))
  Sbar <- Reduce(`+`, Sig) / length(Sig)
  f <- function(m) {
    S <- (1 - lambda) * chol2inv(chol(m$Sigma_inv)) + lambda * Sbar
    ch <- chol(S)
    list(mu = m$mu, Sigma_inv = chol2inv(ch), log_det = 2 * sum(log(diag(ch))))
  }
  list(pair = lapply(pair_models, f),
       same = if (is.null(same_models)) NULL else lapply(same_models, f))
}

# Score log-likelihood of every droplet under every model, droplets x models.
all_model_ll <- function(S, models) {
  Y <- to_logit(S)
  out <- matrix(-Inf, nrow(S), length(models), dimnames = list(NULL, names(models)))
  for (pl in names(models)) out[, pl] <- mvn_ll_rows(Y, models[[pl]])
  out
}

# Everything the rule needs for one set of droplets.
gene_rank_context <- function(S, pair_models, same_models, log_prior, GLL,
                              candidates) {
  SLL <- all_model_ll(S, c(pair_models, same_models))
  ctrl <- compose_pairs(S, pair_models, candidates = candidates, output = "top1",
                        same_models = same_models, log_prior = log_prior, LL = SLL)
  het <- intersect(names(pair_models), colnames(GLL))
  if (!length(het)) {
    stop("No pair model matches the gene model's type pairs.", call. = FALSE)
  }
  lp <- if (is.null(log_prior)) rep(0, length(het)) else unname(log_prior[het])
  list(SLL = SLL[, het, drop = FALSE], GLL = GLL[, het, drop = FALSE], lp = lp,
       het = het, ctrl = ctrl, SLL_all = SLL, log_prior = log_prior,
       same = !is.na(ctrl$c1) & ctrl$c1 == ctrl$c2)
}

.gene_values <- function(cx, tau) {
  cx$SLL + tau * cx$GLL + rep(cx$lp, each = nrow(cx$SLL))
}

# Top-1 calls as pair labels ("a + b"); NA where the control had no model and
# no heterotypic pair exists (cannot happen once a pair model is fitted).
gene_rank_top1 <- function(cx, tau) {
  V <- .gene_values(cx, tau)
  best <- cx$het[max.col(V, ties.method = "first")]
  ctrl_lab <- pair_label(cx$ctrl$c1, cx$ctrl$c2)
  ifelse(cx$same, ctrl_lab, best)
}

# Choose tau on validation droplets with known pairs: pooled exact-pair accuracy,
# ties to the smaller tau.
select_gene_tau <- function(cx_val, truth, grid) {
  acc <- vapply(grid, function(t) mean(gene_rank_top1(cx_val, t) == truth), numeric(1))
  o <- order(-acc, grid)[1L]
  list(tau = grid[o], curve = data.frame(tau = grid, val_accuracy = acc))
}

# Composition table in compose_pairs() layout. topk: rank 1 is the rule's call;
# later ranks are heterotypic pairs by the same value. `ll` is the score
# log-likelihood under the composition models; `gene_ll` is NA for a same-type
# call, which has no gene term.
gene_rank_output <- function(cx, tau, output, k) {
  lab <- gene_rank_top1(cx, tau)
  sp <- strsplit(lab, " + ", fixed = TRUE)
  if (output == "top1") {
    return(data.frame(cell = seq_along(lab),
                      c1 = vapply(sp, `[`, character(1), 1L),
                      c2 = vapply(sp, `[`, character(1), 2L),
                      stringsAsFactors = FALSE))
  }
  V <- .gene_values(cx, tau)
  out <- vector("list", nrow(V))
  for (i in seq_len(nrow(V))) {
    ord <- order(-V[i, ], seq_len(ncol(V)))
    labs <- cx$het[ord]
    if (cx$same[i]) labs <- c(lab[i], labs)
    labs <- labs[seq_len(min(k, length(labs)))]
    p <- strsplit(labs, " + ", fixed = TRUE)
    j <- match(labs, cx$het)
    out[[i]] <- data.frame(
      cell = i, rank = seq_along(labs),
      c1 = vapply(p, `[`, character(1), 1L), c2 = vapply(p, `[`, character(1), 2L),
      ll = unname(cx$SLL_all[i, labs]),
      gene_ll = ifelse(is.na(j), NA_real_, cx$GLL[i, pmax(j, 1L)]),
      log_prior = if (is.null(cx$log_prior)) 0 else unname(cx$log_prior[labs]),
      stringsAsFactors = FALSE)
  }
  do.call(rbind, out)
}
