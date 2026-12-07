#' Print an Obligato composition result
#' @param x An `obligato_composition` object.
#' @param ... Unused.
#' @return `x`, invisibly.
#' @export
print.obligato_composition <- function(x, ...) {
  cat("<obligato_composition>\n")
  cat("  cells:       ", x$info$n_cells, "\n", sep = "")
  cat("  composition: ", x$info$output, " (", x$info$candidates,
      if (isTRUE(x$info$same_type)) " + same-type" else "",
      if (identical(x$info$pair_prior, "frequency")) ", frequency prior" else "",
      ")\n", sep = "")
  if (isTRUE(x$info$n_no_call > 0L)) {
    cat("               no call for ", x$info$n_no_call,
        " droplet(s): no fitted model for their candidate pairs\n", sep = "")
  }
  if (!is.null(x$info$scoring)) {
    tau <- x$info$gene_tau$tau
    cat("  scoring:     ", x$info$scoring, "; ranking: ", x$info$ranking,
        if (!is.null(tau)) sprintf(" (gene weight %g)", tau) else "", "\n", sep = "")
  }
  cat("  detector:    ", x$info$detector, "\n", sep = "")
  if (!is.null(x$flag)) {
    cat("  flagged:     ", sum(x$flag), " (",
        sprintf("%.1f%%", 100 * mean(x$flag)), ")",
        if (identical(x$info$threshold_sims, "natural")) " at the natural-mix threshold" else "",
        "\n", sep = "")
    if (identical(x$info$threshold_sims, "natural") && !is.null(x$info$flag_rate_training)) {
      cat("               ", sprintf("%.1f%%", 100 * x$info$flag_rate_training),
          " at the training-doublet threshold (fewer flags, more doublets missed)\n", sep = "")
    }
  }
  invisible(x)
}

#' Print an Obligato reference-free result
#' @param x An `obligato_reffree` object.
#' @param ... Unused.
#' @return `x`, invisibly.
#' @export
print.obligato_reffree <- function(x, ...) {
  cat("<obligato_reffree>\n")
  cat("  cells:       ", x$info$n_cells, "\n", sep = "")
  cat("  rounds:      ", x$info$n_rounds + 1L, "\n", sep = "")
  cat("  clusters:    ", x$info$n_final_clusters, "\n", sep = "")
  cat("  flagged:     ", sum(x$flag), " (",
      sprintf("%.1f%%", 100 * mean(x$flag)), ")\n", sep = "")
  invisible(x)
}
