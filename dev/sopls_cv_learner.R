# Prototype: SO-PLS with the same selection rule as PLS (total 1..10 components,
# 5-fold CV on the training rows, M0 and M1 chosen separately)
sopls_cv_learner <- function(Ys, X, Vl, train, test, opts) {
  k <- length(Vl); vn <- paste0("V", seq_len(k))
  blocks <- c(stats::setNames(Vl, vn), list(X = X))
  maxc <- pmin(vapply(blocks, ncol, 1L), 10L)
  dtr <- c(list(Y = Ys[train, , drop = FALSE]), lapply(blocks, function(m) m[train, , drop = FALSE]))
  dte <- c(list(Y = Ys[test, , drop = FALSE]), lapply(blocks, function(m) m[test, , drop = FALSE]))
  fml <- stats::as.formula(paste("Y ~", paste(names(blocks), collapse = " + ")))
  fit <- multiblock::sopls(fml, ncomp = maxc, max_comps = min(10L, sum(maxc)), data = dtr,
                           scale = TRUE, progress = FALSE, validation = "CV", segments = 5)
  cvr <- fit$validation$RMSECV
  ab <- do.call(rbind, lapply(strsplit(names(cvr), ","), as.integer))
  best <- function(rows) ab[rows[which.min(cvr[rows])], ]
  m0 <- best(which(ab[, k + 1] == 0 & rowSums(ab) >= 1))
  m1 <- best(which(rowSums(ab) >= 1))
  pred <- function(nc) {
    pr <- predict(fit, newdata = dte, ncomp = nc)
    matrix(pr[, , which(dimnames(pr)[[3]] == paste(nc, collapse = ","))], length(test))
  }
  list(yh0 = pred(m0), yh1 = pred(m1), a = sum(m0), b = sum(m1))
}
