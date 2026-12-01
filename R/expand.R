# Feature expansion of the conditioning blocks Z for the linear learners ----------------
# PLS, SO-PLS and ROSA are linear in their inputs. To let them follow nonlinear effects
# of the conditioning blocks, powers (up to `degree`) and pairwise interactions of the
# conditioning columns are added to the blocks. Used by cci_test_gen() (and so by
# Block.CCI.test(), cci_null_dist() and Block.CCI.fast()) and by Block.resid.test().
# Only the REGRESSION sees the expanded blocks: the resampling of X, the conditional
# permutation and the wGCM weights use the original Z.

# Above this many columns (all expanded blocks together) the expansion is cut down
.max_expanded <- 1000

.check_expansion <- function(degree, interactions) {
  if (!is.numeric(degree) || length(degree) != 1 || !isTRUE(degree >= 1 && degree == round(degree)))
    stop("`degree` must be a whole number, 1 or larger")
  if (!isTRUE(interactions) && !isFALSE(interactions))
    stop("`interactions` must be TRUE or FALSE")
}

# The expansion that is used for `p` conditioning columns: as asked for, unless that
# gives more than `max_cols` columns. Then the interactions are left out and, if that
# is not enough, the powers too. .expand_blocks() warns about this.
.expansion_plan <- function(p, degree, interactions, max_cols = .max_expanded) {
  size <- function(d, int) p * d + if (int) p * (p - 1) / 2 else 0
  if (interactions && size(degree, TRUE) > max_cols) interactions <- FALSE
  if (degree > 1 && size(degree, interactions) > max_cols) degree <- 1
  list(degree = degree, interactions = interactions)
}

# Warnings about the expansion have the class "z_expansion_warning"
.warn_expansion <- function(text)
  warning(structure(class = c("z_expansion_warning", "warning", "condition"),
                    list(message = text, call = NULL)))

# Evaluate `expr`, which fits many models, and give the first expansion warning of
# those fits once, at the end, instead of one for every fit.
.warn_expansion_once <- function(expr) {
  first <- NULL
  out <- withCallingHandlers(expr, z_expansion_warning = function(w) {
    if (is.null(first)) first <<- w
    invokeRestart("muffleWarning")
  })
  if (!is.null(first)) warning(first)
  out
}

# Add to every block of `Vl` the powers 2, ..., degree of its columns and (with
# `interactions`) the products of its columns with each other and with the columns of
# the EARLIER blocks. Every pair therefore occurs once, the number of blocks does not
# change, and the first block holds functions of its own columns only (the order of the
# blocks matters for SO-PLS).
# The original columns are kept as they are. Powers and products are made from columns
# standardised with the means and sds of the rows `rows` (the training rows), which
# keeps z, z^2 and z^3 from being nearly collinear. A power d is added only for columns
# with more than d distinct values on `rows` (a 0/1 column gets none), and new columns
# that are constant on `rows` are dropped.
.expand_blocks <- function(Vl, rows, degree = 3, interactions = TRUE,
                           max_cols = .max_expanded) {
  if (is.null(Vl)) return(Vl)
  sizes <- vapply(Vl, ncol, 1L)
  p <- sum(sizes)
  plan <- .expansion_plan(p, degree, interactions, max_cols)
  dropped <- c(if (interactions && !plan$interactions) "the pairwise interactions",
               if (degree > 1 && plan$degree == 1) "the powers")
  cut <- if (length(dropped)) sprintf(
    "%s left out, since they would give more than %d columns",
    paste(dropped, collapse = " and "), max_cols)
  if (plan$degree == 1 && !plan$interactions) {
    if (!is.null(cut))
      .warn_expansion(sprintf("high-dimensional Z (%d columns): %s. Consider `reduce`.", p, cut))
    return(Vl)
  }
  Z <- do.call(cbind, Vl)
  Ztr <- Z[rows, , drop = FALSE]
  mu <- colMeans(Ztr)
  sdv <- apply(Ztr, 2, stats::sd); sdv[!is.finite(sdv) | sdv == 0] <- 1
  Zs <- unname(sweep(sweep(Z, 2, mu), 2, sdv, "/"))
  values <- apply(Ztr, 2, function(z) length(unique(z)))
  block <- rep(seq_along(Vl), sizes)
  out <- lapply(seq_along(Vl), function(b) {
    own <- which(block == b)
    powers <- lapply(seq_len(plan$degree - 1) + 1, function(d)
      Zs[, own[values[own] > d], drop = FALSE]^d)
    products <- if (plan$interactions)
      lapply(own[own > 1], function(j) Zs[, seq_len(j - 1), drop = FALSE] * Zs[, j])
    new <- do.call(cbind, c(powers, products))
    if (is.null(new) || ncol(new) == 0) return(Vl[[b]])
    varies <- apply(new[rows, , drop = FALSE], 2, function(z) isTRUE(stats::sd(z) > 1e-8))
    cbind(unname(Vl[[b]]), new[, varies, drop = FALSE])
  })
  # warn when the expanded Z is high-dimensional (or had to be cut down)
  total <- sum(vapply(out, ncol, 1L))
  high <- total > p && total >= length(rows)
  if (high || !is.null(cut))
    .warn_expansion(sprintf(
      "high-dimensional Z: the expansion turns %d columns into %d, fitted on %d rows%s. Consider `reduce`, or turn it off with degree = 1, interactions = FALSE.",
      p, total, length(rows), if (is.null(cut)) "" else paste0(" (", cut, ")")))
  out
}

# The expansion a test actually used, for the stored settings: none for a nonlinear
# learner or without V. With `reduce` the few scores are expanded, as asked for.
.applied_expansion <- function(formula, data, linear, reduce, degree, interactions) {
  v <- .parse_cci_formula(formula)$v
  if (!linear || length(v) == 0) return(list(degree = 1, interactions = FALSE))
  if (reduce != "none") return(list(degree = degree, interactions = interactions))
  .expansion_plan(ncol(.get_block(v, data)), degree, interactions)
}

# Short text for printed output; NULL if nothing is added
.expansion_label <- function(plan) {
  parts <- c(if (plan$degree > 1) paste("powers to degree", plan$degree),
             if (plan$interactions) "pairwise interactions")
  if (length(parts)) paste(parts, collapse = " and ")
}
