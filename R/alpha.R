#' Recalculate Cronbach's alpha from a correlation matrix and SD vector
#'
#' Identity: \eqn{\alpha = \frac{p}{p-1}\left(1 - \sum_j s_j^2 / V\right)} where
#' \eqn{V = \sum_j s_j^2 + 2 \sum_{j<k} r_{jk} s_j s_k} is the total variance of
#' the summed score implied by the reported item correlation matrix
#' \code{cor_mat} and SD vector \code{sd}. Rounding is propagated by
#' enumerating \eqn{2^{p(p+1)/2}} corner combinations (\eqn{p} item SDs plus
#' \eqn{p(p-1)/2} unique correlations); cost grows quickly past about
#' \eqn{p = 6} items.
#'
#' Mismatch with the reported alpha is a forensic signal: \code{cor_mat} and
#' \code{sd} were not computed from the same data, or \code{alpha} was
#' computed from a different covariance / scoring rule (e.g. with imputed
#' items).
#'
#' @param cor_mat Numeric. \eqn{p \times p} item correlation matrix.
#' @param sd Numeric. Length-\eqn{p} vector of item SDs.
#' @param alpha Numeric. Reported Cronbach's alpha (optional).
#' @param cor_mat_digits,sd_digits,alpha_digits Integer. Number of
#'   decimal places each value was reported to. No defaults: the caller must
#'   specify the precision of every value they supply. \code{alpha_digits} is
#'   required only when \code{alpha} is provided.
#'   \code{sd_digits} takes one number for all items, or one per item, and
#'   \code{cor_mat_digits} one number, or a matrix with one per correlation.
#' @return One-row tibble. A warning is given when the correlations cannot all
#'   occur in one sample, which happens when a value is wrong, but also when
#'   each correlation was computed from the cases available for that pair.
#' @examples
#' R <- matrix(c(1.00, 0.50, 0.40,
#'               0.50, 1.00, 0.60,
#'               0.40, 0.60, 1.00), 3, 3)
#' recalc_alpha_from_cor_sd(cor_mat = R, sd = c(1.20, 1.10, 0.90),
#'                          alpha = 0.78,
#'                          cor_mat_digits = 2, sd_digits = 2,
#'                          alpha_digits = 2)
#' @family reliability
#' @export
#' @param rounding See \code{\link{recalc_rounding}} for the accepted values.
recalc_alpha_from_cor_sd <- function(
  cor_mat,
  sd,
  alpha = NULL,
  cor_mat_digits = NULL,
  sd_digits = NULL,
  alpha_digits = NULL,
  rounding = NULL
) {
  if (is.null(rounding)) return(.or_truncated("recalc_alpha_from_cor_sd"))
  .validate_inputs(vector_ok = c("cor_mat", "sd"))
  require_digits(
    cor_mat_digits = cor_mat_digits,
    sd_digits = sd_digits
  )
  if (!is.null(alpha)) {
    require_digits(alpha_digits = alpha_digits)
  }

  if (!is.matrix(cor_mat) || nrow(cor_mat) != ncol(cor_mat)) {
    stop("`cor_mat` must be a square matrix.", call. = FALSE)
  }
  if (length(sd) != nrow(cor_mat)) {
    stop("`sd` must have one value per row of `cor_mat`.", call. = FALSE)
  }
  cor_mat_digits <- .cor_mat_digits(cor_mat_digits, cor_mat)
  .check_cor_mat(cor_mat, cor_mat_digits, rounding, impossible = "warning")
  p <- length(sd)
  if (p < 2L) {
    stop("alpha requires at least 2 items")
  }

  s_names <- paste0("s", seq_len(p))
  idx <- which(upper.tri(cor_mat), arr.ind = TRUE)
  r_int <- vapply(
    .intervals(
      cor_mat[idx], cor_mat_digits[idx], lo = -1, hi = 1, rounding = rounding
    ),
    identity,
    numeric(2)
  )

  # Alpha rises with every correlation, so its extremes have all correlations
  # at the same end of their intervals: one input, `r_pos`, moves them together.
  inputs <- c(
    setNames(
      .intervals(sd, sd_digits, lo = 0, rounding = rounding),
      s_names
    ),
    list(r_pos = c(0, 1))
  )

  fn <- function(...) {
    args <- list(...)
    ss <- unlist(args[s_names])
    rr <- r_int[1, ] + args$r_pos * (r_int[2, ] - r_int[1, ])
    sum_ss <- sum(ss^2)
    V <- sum_ss + 2 * sum(rr * ss[idx[, 1]] * ss[idx[, 2]])
    # no real set of items has a total score with a variance of 0 or less
    if (is.na(V) || V <= 0) {
      return(NA_real_)
    }
    (p / (p - 1)) * (1 - sum_ss / V)
  }
  recomp <- .propagate(fn, inputs, na.rm = TRUE)
  # Alpha is highest where the items contribute equally, which can be between
  # the ends of the SD intervals, so its range always needs the search.
  if (!anyNA(recomp)) {
    recomp[] <- .search_box(recomp, c(1, 1), fn, inputs)
  }
  recalc_result(
    "D1: alpha = (p/(p-1))(1 - sum s_j^2 / V)",
    alpha,
    reported_interval(alpha, alpha_digits, rounding = rounding),
    recomp
  )
}

# Internal: one number of decimals per correlation, as a matrix. The diagonal is
# not used.
.cor_mat_digits <- function(digits, R) {
  if (length(digits) == 1L) {
    return(matrix(digits, nrow(R), ncol(R), dimnames = dimnames(R)))
  }
  if (!is.matrix(digits) || !identical(dim(digits), dim(R)) ||
        !identical(digits[upper.tri(digits)], t(digits)[upper.tri(digits)]) ||
        anyNA(digits[upper.tri(digits)])) {
    stop(
      "`cor_mat_digits` must be one number, or a symmetric matrix of the size ",
      "of `cor_mat`.",
      call. = FALSE
    )
  }
  dimnames(digits) <- dimnames(R)
  digits
}

# Internal: stop if a correlation matrix is not symmetric or has a diagonal
# other than 1, and stop or warn if its correlations cannot all occur in one
# sample (it has a negative eigenvalue), whatever they were rounded from.
.check_cor_mat <- function(R, digits, rounding,
                           impossible = c("error", "warning")) {
  impossible <- match.arg(impossible)
  if (anyNA(R)) {
    return(invisible(NULL))
  }
  if (any(abs(R - t(R)) > 1e-8)) {
    stop(
      "`cor_mat` is not symmetric: some correlations differ above and below ",
      "the diagonal. For a table that shows only one half, see ",
      "triangle_to_cor_matrix().",
      call. = FALSE
    )
  }
  if (any(abs(diag(R) - 1) > 1e-8)) {
    stop("The diagonal of `cor_mat` must be 1.", call. = FALSE)
  }
  # Rounding moves no entry by more than `move`, and so no eigenvalue by more
  # than `move` times the number of other variables.
  above <- upper.tri(R)
  ranges <- .intervals(R[above], digits[above], rounding = rounding)
  move <- max(abs(unlist(ranges) - rep(R[above], each = 2)))
  lowest <- min(eigen(unname(R), symmetric = TRUE, only.values = TRUE)$values)
  if (lowest + move * (nrow(R) - 1) < -1e-9) {
    text <- paste(
      "The correlations in `cor_mat` cannot all occur in one sample, however",
      "they were rounded. Check the values entered. In a paper this can be an",
      "error, or come from correlations that use different cases (pairwise",
      "deletion)."
    )
    if (impossible == "error") stop(text, call. = FALSE)
    warning(text, call. = FALSE)
  }
  invisible(NULL)
}
