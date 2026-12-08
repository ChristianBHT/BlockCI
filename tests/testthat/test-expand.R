test_that(".expand_blocks adds powers and every pairwise product once, block by block", {
  set.seed(1)
  Vl <- list(matrix(rnorm(100), 50, 2), matrix(rnorm(150), 50, 3))
  E <- .expand_blocks(Vl, 1:50)
  expect_length(E, 2)
  # block 1: 2 columns, 2 * 2 powers, 1 product; block 2: 3, 2 * 3, 2 * 3 + 3 products
  expect_equal(vapply(E, ncol, 1L), c(7L, 18L))
  expect_equal(E[[1]][, 1:2], Vl[[1]])                  # original columns unchanged
  Z <- scale(do.call(cbind, Vl))
  has <- function(M, v) any(apply(M, 2, function(m) isTRUE(all.equal(m, as.vector(v)))))
  expect_true(has(E[[1]], Z[, 1]^3))
  expect_true(has(E[[1]], Z[, 1] * Z[, 2]))
  expect_true(has(E[[2]], Z[, 1] * Z[, 4]))             # across blocks: in the later block
  expect_false(has(E[[1]], Z[, 1] * Z[, 4]))
  expect_equal(ncol(.expand_blocks(Vl, 1:50, degree = 2, interactions = FALSE)[[2]]), 6)
  expect_identical(.expand_blocks(Vl, 1:50, degree = 1, interactions = FALSE), Vl)
  expect_null(.expand_blocks(NULL, 1:50))
})

test_that(".expand_blocks uses the training rows only and skips useless columns", {
  set.seed(2)
  V <- cbind(rnorm(60), rbinom(60, 1, 0.5))
  E <- .expand_blocks(list(V), 1:30)[[1]]
  expect_equal(ncol(E), 5)                             # 2 + z1^2, z1^3, z1 * z2
  V2 <- V; V2[31:60, 1] <- V2[31:60, 1] * 10           # change the test rows only
  expect_equal(.expand_blocks(list(V2), 1:30)[[1]][1:30, ], E[1:30, ])
  expect_true(all(is.finite(.expand_blocks(list(cbind(V, 1)), 1:30)[[1]])))
})

test_that("a large expansion is cut down, and high-dimensional Z gives a warning", {
  expect_equal(.expansion_plan(8, 3, TRUE), list(degree = 3, interactions = TRUE))
  expect_equal(.expansion_plan(200, 3, TRUE), list(degree = 3, interactions = FALSE))
  expect_equal(.expansion_plan(400, 3, TRUE), list(degree = 1, interactions = FALSE))
  set.seed(1)
  Vl <- list(matrix(rnorm(100 * 8), 100, 8))            # 8 + 16 + 28 = 52 columns
  expect_no_warning(.expand_blocks(Vl, 1:100))
  expect_warning(.expand_blocks(Vl, 1:50), "8 columns into 52, fitted on 50 rows")
  expect_warning(.expand_blocks(Vl, 1:100, max_cols = 40), "interactions left out")
  expect_warning(.expand_blocks(Vl, 1:100, max_cols = 10),
                 "interactions and the powers left out")
  # off, or nothing added: no warning
  expect_no_warning(.expand_blocks(Vl, 1:5, degree = 1, interactions = FALSE))
})

test_that("each test gives the high-dimensional warning once per call", {
  set.seed(2)
  d <- sim_1(n = 80, p = 4)                              # 8 Z columns, 40 training rows
  count <- function(expr) {
    k <- 0
    withCallingHandlers(expr, z_expansion_warning = function(w) {
      k <<- k + 1; invokeRestart("muffleWarning") })
    k
  }
  cci <- function(f, ...)
    count(f(Y ~ X | Z1 + Z2, d, ..., degree = 3, interactions = TRUE))
  expect_equal(cci(Block.CCI.test, nperm = 5, progress = FALSE), 1)
  expect_equal(cci(Block.CCI.test, nperm = 5, progress = FALSE, crossfit = TRUE), 1)
  expect_equal(cci(Block.CCI.fast, method = "PLS", nsplit = 3, progress = FALSE), 1)
  expect_equal(cci(cci_null_dist, nperm = 5), 1)
  expect_equal(cci(cci_test_gen), 1)
  expect_equal(cci(Block.CCI.test, nperm = 5, progress = FALSE, method = "KNN"), 0)
  expect_equal(count(cci_test_gen(Y ~ X | Z1 + Z2, d)), 0)          # off by default
  small <- sim_1(n = 40, p = 4)                          # resid test fits on all 40 rows
  on <- function(data, ...)
    count(Block.resid.test(Y ~ X | Z1 + Z2, data, B = 19, ..., degree = 3, interactions = TRUE))
  expect_equal(on(small, nfolds = 5), 1)
  expect_equal(on(d), 0)
  # off by default in the residual test: nothing to warn about
  expect_equal(count(Block.resid.test(Y ~ X | Z1 + Z2, small, B = 19, nfolds = 5)), 0)
})

test_that("the linear CCI learners see the expansion and the other learners do not", {
  set.seed(3)
  n <- 300
  Z <- matrix(rnorm(2 * n), n, 2)
  f <- cbind(Z[, 1]^2, Z[, 1] * Z[, 2])
  d <- list(Z = Z, X = matrix(rnorm(2 * n), n, 2), Y = f + 0.3 * matrix(rnorm(2 * n), n, 2))
  stat <- function(method, ...) {
    set.seed(9)                          # same CV segments in every call
    cci_test_gen(Y ~ X | Z, d, method = method, split = 1:150, ...)
  }
  on <- function(method, ...) stat(method, ..., degree = 3, interactions = TRUE)
  for (m in c("PLS", "SOPLS", "ROSA"))                    # off by default
    expect_equal(stat(m), stat(m, degree = 1, interactions = FALSE))
  for (m in c("PLS", "ROSA"))
    expect_lt(on(m)[["M0"]], stat(m)[["M0"]])             # Y ~ Z is nonlinear
  # SO-PLS uses the new columns, but with its default of ONE component per V block it
  # gains little or nothing from them: it needs more V components
  expect_false(isTRUE(all.equal(on("SOPLS"), stat("SOPLS"))))
  expect_lt(on("SOPLS", ncomp = c(6, 1))[["M0"]], stat("SOPLS", ncomp = c(2, 1))[["M0"]])
  expect_lt(on("PLS")[["M0"]], 0.6 * stat("PLS")[["M0"]])
  expect_equal(on("KNN"), stat("KNN"))
  seen <- NULL
  spy <- function(Ys, X, Vl, train, test, opts) {
    seen <<- vapply(Vl, ncol, 1L)
    list(yh0 = 0 * Ys[test, ], yh1 = 0 * Ys[test, ], a = 0, b = 0)
  }
  cci_test_gen(Y ~ X | Z, d, method = spy)
  expect_equal(seen, 2L)
  expect_error(stat("PLS", degree = 0), "degree")
  expect_error(stat("PLS", interactions = 1), "interactions")
})

test_that("Block.CCI.test and Block.resid.test report and pass on the expansion", {
  set.seed(4)
  d <- sim_1(n = 150, p = 2)
  r <- Block.CCI.test(Y ~ X | Z1 + Z2, d, nperm = 5, progress = FALSE, seed = 1,
                      degree = 3, interactions = TRUE)
  expect_equal(c(r$degree, r$interactions), c(3, 1))
  expect_output(print(r), "V expanded with powers to degree 3")
  r0 <- Block.CCI.test(Y ~ X | Z1 + Z2, d, nperm = 5, progress = FALSE, seed = 1)  # default
  expect_equal(c(r0$degree, r0$interactions), c(1, 0))
  expect_false(identical(r$null.distribution, r0$null.distribution))
  expect_false(any(grepl("expanded", utils::capture.output(print(r0)))))
  k <- Block.CCI.test(Y ~ X | Z1 + Z2, d, nperm = 5, method = "KNN", progress = FALSE, seed = 1,
                      degree = 3, interactions = TRUE)                     # ignored
  expect_equal(c(k$degree, k$interactions), c(1, 0))
  f <- Block.CCI.fast(Y ~ X | Z1 + Z2, d, method = "PLS", nsplit = 3, progress = FALSE, seed = 1,
                      degree = 3, interactions = TRUE)
  f0 <- Block.CCI.fast(Y ~ X | Z1 + Z2, d, method = "PLS", nsplit = 3, progress = FALSE,
                       seed = 1)
  expect_false(identical(f$delta, f0$delta))
  for (m in c("PLS", "ROSA")) {
    a <- Block.resid.test(Y ~ X | Z1 + Z2, d, method = m, B = 19, seed = 1,
                          degree = 3, interactions = TRUE)
    b <- Block.resid.test(Y ~ X | Z1 + Z2, d, method = m, B = 19, seed = 1)   # default: off
    expect_equal(c(a$degree, a$interactions), c(3, 1))
    expect_equal(c(b$degree, b$interactions), c(1, 0))
    expect_match(a$method, "pairwise interactions of Z")
    expect_false(grepl("interactions", b$method))
    expect_false(identical(a$statistic, b$statistic))
  }
  w <- Block.resid.test(Y ~ X | Z1 + Z2, d, stat = "wgcm", B = 19, seed = 1)
  expect_equal(w$n_stats, 2 * 2 * (7 * 4 + 1))          # wGCM weights from Z as it is
  k <- Block.resid.test(Y ~ X | Z1 + Z2, d, method = "KNN", B = 19, nfolds = 5, seed = 1,
                        degree = 3, interactions = TRUE)                     # ignored
  expect_equal(c(k$degree, k$interactions), c(1, 0))
})
