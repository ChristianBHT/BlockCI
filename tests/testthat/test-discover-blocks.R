# A test that knows the true DAG (d-separation), to check the algorithm itself
oracle <- function(edges, nodes) {
  g <- methods::new("graphNEL", nodes = nodes, edgemode = "directed")
  for (e in edges) g <- graph::addEdge(e[1], e[2], g)
  function(blocks, i, j, S) if (pcalg::dsep(i, j, S, g)) 1 else 0
}
named <- function(nm) stats::setNames(lapply(nm, function(.) matrix(stats::rnorm(20), 10)), nm)
arrows <- function(fit) {
  D <- fit$adjacency; nm <- rownames(D)
  d <- which(D == 1 & t(D) == 0, arr.ind = TRUE)
  u <- which(upper.tri(D) & D == 1 & t(D) == 1, arr.ind = TRUE)
  sort(c(sprintf("%s>%s", nm[d[, 1]], nm[d[, 2]]), sprintf("%s-%s", nm[u[, 1]], nm[u[, 2]])))
}

test_that("discover_blocks finds the CPDAG with a perfect test", {
  skip_if_not_installed("pcalg")
  b <- named(c("A", "B", "C"))
  chain <- discover_blocks(b, test = oracle(list(c("A", "B"), c("B", "C")), names(b)))
  expect_equal(arrows(chain), c("A-B", "B-C"))
  expect_equal(chain$sepsets[["A - C"]], "B")
  collider <- discover_blocks(b, test = oracle(list(c("A", "C"), c("B", "C")), names(b)))
  expect_equal(arrows(collider), c("A>C", "B>C"))
  expect_equal(collider$sepsets[["A - B"]], character(0))
  d <- named(c("A", "B", "C", "D"))
  diamond <- discover_blocks(d, test = oracle(list(c("A", "B"), c("A", "C"), c("B", "D"),
                                                   c("C", "D")), names(d)))
  expect_equal(arrows(diamond), c("A-B", "A-C", "B>D", "C>D"))
  expect_output(print(diamond), "B -> D")
})

test_that("tiers orient edges and Meek's rules follow", {
  skip_if_not_installed("pcalg")
  b <- named(c("A", "B", "C"))
  orc <- oracle(list(c("A", "B"), c("B", "C")), names(b))
  fit <- discover_blocks(b, test = orc, tiers = c(A = 1, B = 2, C = 3))
  expect_equal(arrows(fit), c("A>B", "B>C"))
  # only A is known to come first: B -> C follows from A -> B
  expect_equal(arrows(discover_blocks(b, test = orc, tiers = c(1, 2, 2))), c("A>B", "B>C"))
  # the tiers may be named in any order, and a later block is never conditioned on
  rev_fit <- discover_blocks(b, test = orc, tiers = c(C = 1, B = 2, A = 3))
  expect_equal(arrows(rev_fit), c("B>A", "C>B"))
  expect_false(any(rev_fit$tests$i == "B" & rev_fit$tests$j == "C" & rev_fit$tests$S == "A"))
})

test_that("each test is run once", {
  skip_if_not_installed("pcalg")
  d <- named(c("A", "B", "C", "D"))
  seen <- character(0)
  orc <- oracle(list(c("A", "B"), c("A", "C"), c("B", "D"), c("C", "D")), names(d))
  counting <- function(blocks, i, j, S) {
    seen <<- c(seen, paste(i, j, paste(S, collapse = ",")))
    orc(blocks, i, j, S)
  }
  fit <- discover_blocks(d, test = counting)
  expect_false(anyDuplicated(seen) > 0)
  expect_equal(length(seen), nrow(fit$tests))
})

chain_data <- function(n = 200) {
  A <- matrix(stats::rnorm(2 * n), n)
  B <- A %*% matrix(c(1, 0.5, -0.5, 1), 2) + matrix(stats::rnorm(2 * n), n)
  C <- B %*% matrix(c(1, -0.5, 0.5, 1), 2) + matrix(stats::rnorm(2 * n), n)
  list(A = A, B = B, C = C)
}

test_that("block_ci gives a symmetric p-value, with and without conditioning blocks", {
  set.seed(1)
  d <- chain_data()
  for (a in list(list(method = "PLS", stat = "rv", B = 199), list(method = "PLS", B = 199))) {
    expect_lt(block_ci(d, "A", "C", args = a), 0.05)               # dependent
    expect_gt(block_ci(d, "A", "C", "B", args = a), 0.05)          # independent given B
    set.seed(2); p1 <- block_ci(d, "A", "B", "C", args = a)
    set.seed(2); p2 <- block_ci(d, 2, 1, 3, args = a)
    expect_equal(p1, p2)
  }
  expect_lt(block_ci(d, "A", "B", test = "cci", args = list(nperm = 99)), 0.05)
  expect_gt(block_ci(d, "A", "C", "B", test = "cci", args = list(nperm = 99)), 0.05)
  expect_error(block_ci(d, "A", "A"), "different")
  expect_error(block_ci(d, "A", "B", "B"), "different")
})

test_that("with no conditioning block the residual test detects nonlinear dependence", {
  set.seed(1)
  n <- 200
  A <- matrix(stats::rnorm(2 * n), n)
  B <- A^2 + matrix(stats::rnorm(2 * n), n)
  C <- matrix(stats::rnorm(2 * n), n)
  d <- list(A = A, B = B, C = C)
  expect_lt(block_ci(d, "A", "B", args = list(B = 199)), 0.05)
  expect_gt(block_ci(d, "A", "C", args = list(B = 199)), 0.05)
  expect_gt(block_ci(d, "A", "B", args = list(B = 199, stat0 = "wgcm")), 0.05)  # linear only
  expect_error(block_ci(d, "A", "B", args = list(stat0 = "abc")))
})

test_that("discover_blocks recovers a chain from data", {
  skip_if_not_installed("pcalg")
  set.seed(1)
  fit <- discover_blocks(chain_data(), args = list(method = "PLS", B = 199),
                         tiers = c(1, 2, 3))
  expect_equal(arrows(fit), c("A>B", "B>C"))
  expect_error(discover_blocks(chain_data(), test = "cci", args = list(nperm = 19)), "nperm")
  expect_error(discover_blocks(chain_data(), tiers = 1:2), "tiers")
})
