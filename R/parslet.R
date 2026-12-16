#' ParSlet: prevalence-aware feature selection
#'
#' Core scoring rule from Yang et al., "Prevalence aware feature selection
#' improves biomarker identification in microbiome studies":
#'
#'   I_adj[j] = I[j] * p[j]^alpha
#'
#' where I[j] is a Random Forest importance (MeanDecreaseGini or
#' MeanDecreaseAccuracy) for taxon j, p[j] is its prevalence (the fraction of
#' samples in which it is non-zero) and alpha is the prevalence exponent
#' (2.5 by default; 1 gives the "linear" variant used in the supplement).
#'
#' Use it from a script with `source("R/parslet.R")`, run from the repository
#' root. Only base R is needed for these functions.
#'
#' @name ParSlet
NULL


#' Prevalence of each feature
#'
#' Fraction of samples (rows) in which each feature (column) is greater than
#' zero. Compute it on the training samples only.
#'
#' @param X A samples-by-features data frame or matrix of abundances. Columns
#'   that are not numeric (for example a `status` label column) are dropped.
#' @return A named numeric vector of prevalences in `[0, 1]`, one per numeric
#'   column of `X`, named by column.
#' @examples
#' X <- data.frame(a = c(0, 1, 2, 0), b = c(1, 1, 1, 0), status = "H")
#' parslet_prevalence(X)  # a = 0.50, b = 0.75
#' @export
parslet_prevalence <- function(X) {
  if (is.data.frame(X)) {
    X <- X[, vapply(X, is.numeric, logical(1)), drop = FALSE]
  }
  colSums(X > 0) / nrow(X)
}


#' Prevalence-adjusted importance score
#'
#' Multiplies each feature's importance by its prevalence raised to `alpha`.
#' This is the single place the ParSlet scoring rule is defined; every
#' analysis script calls it instead of writing the formula inline.
#'
#' @param importance Numeric vector of feature importances (for example
#'   `importance(rf)[, "MeanDecreaseGini"]`).
#' @param prevalence Numeric vector of prevalences, the same length as and
#'   aligned with `importance`. If both vectors are named, `prevalence` is
#'   re-ordered to match `names(importance)`.
#' @param alpha Prevalence exponent. Default 2.5 (the paper's value);
#'   `alpha = 1` is the linear variant and `alpha = 0` returns `importance`.
#' @return Numeric vector of adjusted scores, the same length as `importance`
#'   (names kept).
#' @examples
#' parslet_score(c(a = 4, b = 2), c(a = 0.5, b = 1))  # a = 0.707, b = 2
#' @export
parslet_score <- function(importance, prevalence, alpha = 2.5) {
  if (length(importance) != length(prevalence)) {
    stop("`importance` and `prevalence` must have the same length")
  }
  if (!is.null(names(importance)) && !is.null(names(prevalence))) {
    prevalence <- prevalence[names(importance)]
  }
  importance * as.numeric(prevalence)^alpha
}


#' Select the top features by prevalence-adjusted importance
#'
#' Ranks features by `parslet_score()` and returns the top `top_n` of them
#' (by default the top 10%, `floor(0.1 * number of features)`).
#'
#' @param importance Numeric vector of importances. Should be named by
#'   feature, unless `features` is given.
#' @param prevalence Numeric vector of prevalences aligned with `importance`
#'   (or named; see `parslet_score()`).
#' @param alpha Prevalence exponent, default 2.5.
#' @param top_frac Fraction of features to keep when `top_n` is not given.
#' @param top_n Number of features to keep. Overrides `top_frac`.
#' @param features Feature names aligned with `importance`. Defaults to
#'   `names(importance)`.
#' @return Character vector of the selected feature names, highest score
#'   first. Ties keep their input order (as `order()` does).
#' @examples
#' library(randomForest)
#' # X: samples x taxa, y: factor of phenotypes (training samples only)
#' # rf   <- randomForest(x = X, y = y)
#' # imp  <- importance(rf)[, "MeanDecreaseGini"]
#' # prev <- parslet_prevalence(X)
#' # parslet_select(imp, prev, alpha = 2.5, top_frac = 0.1)
#' @export
parslet_select <- function(importance, prevalence, alpha = 2.5,
                           top_frac = 0.1, top_n = NULL,
                           features = names(importance)) {
  if (is.null(features)) {
    stop("give `features`, or pass a named `importance` vector")
  }
  if (length(features) != length(importance)) {
    stop("`features` and `importance` must have the same length")
  }
  if (is.null(top_n)) top_n <- floor(top_frac * length(importance))
  score <- parslet_score(importance, prevalence, alpha = alpha)
  features[order(score, decreasing = TRUE)[seq_len(top_n)]]
}


#' Record the R session for reproducibility
#'
#' Writes `sessionInfo()` (R version, platform and every attached package
#' version) to `results/sessionInfo/<name>.txt`.
#'
#' @param name Usually the script name, without extension.
#' @param dir Output folder.
#' @return The file path, invisibly.
#' @export
parslet_record_session <- function(name, dir = file.path("results", "sessionInfo")) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(dir, paste0(name, ".txt"))
  writeLines(utils::capture.output(utils::sessionInfo()), path)
  invisible(path)
}
