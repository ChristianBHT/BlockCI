# Examples: causal discovery between blocks with the PC algorithm
# =============================================================================
# discover_blocks() treats every block as one node. It removes the edge between two
# blocks when block_ci() finds them (conditionally) independent, and then directs the
# edges that the independences determine. The result is a CPDAG:
#   A -> B : directed
#   A -- B : there is an edge, but the data cannot tell the direction
# Adjacency matrices: [i, j] = 1 and [j, i] = 0 means i -> j; both 1 means i -- j.
#
# How to use: open BlockCI.Rproj, run section 0, then any other section line by line
# (Ctrl+Enter). Sections 1-8 take a few minutes; slow parts need run_slow = TRUE.
# Needs pcalg, graph and grf.

# ---- 0. Setup (run this first) ----------------------------------------------

devtools::load_all()          # the current source code; no reinstall needed

run_slow <- FALSE             # TRUE: also run the repeated experiment (section 10)

# Blocks with effects between the OBSERVED blocks (linear, Gaussian):
#   block = sum over its parents of (parent block %*% weights) * effect + noise
# `edges` is a list of c(from, to); `nodes` must be in causal order.
sim_dag <- function(edges, nodes, n = 500, p = 4, effect = 1, seed = 1) {
  set.seed(seed)
  weights <- function() matrix(runif(p * p, 0.3, 0.8) * sample(c(-1, 1), p * p, TRUE), p)
  blocks <- list()
  for (node in nodes) {
    X <- matrix(rnorm(n * p), n, p)
    for (e in edges) if (e[2] == node) X <- X + effect * blocks[[e[1]]] %*% weights()
    blocks[[node]] <- X
  }
  blocks
}

# The true DAG as an adjacency matrix
dag <- function(edges, nodes) {
  A <- matrix(0, length(nodes), length(nodes), dimnames = list(nodes, nodes))
  for (e in edges) A[e[1], e[2]] <- 1
  A
}

# A "perfect test" that reads the answer from the true DAG (d-separation). It shows
# what the PC algorithm can find at best.
oracle <- function(edges, nodes) {
  g <- methods::new("graphNEL", nodes = nodes, edgemode = "directed")
  for (e in edges) g <- graph::addEdge(e[1], e[2], g)
  function(blocks, i, j, S) if (pcalg::dsep(i, j, S, g)) 1 else 0
}

# The true CPDAG: the target that an estimate should be compared with
cpdag <- function(edges, nodes) {
  empty <- setNames(lapply(nodes, function(.) matrix(0, 10, 1)), nodes)
  discover_blocks(empty, test = oracle(edges, nodes))$adjacency
}

# The four structures used below
chain    <- list(nodes = c("A", "B", "C"), edges = list(c("A", "B"), c("B", "C")))
fork     <- list(nodes = c("A", "B", "C"), edges = list(c("A", "B"), c("A", "C")))
collider <- list(nodes = c("A", "B", "C"), edges = list(c("A", "C"), c("B", "C")))
diamond  <- list(nodes = c("A", "B", "C", "D"),
                 edges = list(c("A", "B"), c("A", "C"), c("B", "D"), c("C", "D")))


# ---- 1. One conditional independence test between blocks ---------------------
# block_ci() is the test that the PC algorithm calls. It returns one p-value.

d <- sim_dag(chain$edges, chain$nodes)       # A -> B -> C

set.seed(1)
block_ci(d, "A", "C")                        # dependent: small p-value
block_ci(d, "A", "C", S = "B")               # independent given B: large p-value
block_ci(d, "A", "B", S = "C")               # still dependent: small p-value


# ---- 2. Chain: A -> B -> C ---------------------------------------------------

fit <- discover_blocks(d, seed = 1, verbose = TRUE)
fit                                          # A -- B -- C (no direction determined)
fit$adjacency
fit$tests                                    # every test that was run
fit$sepsets                                  # why an edge was removed: A - C given B


# ---- 3. Fork and collider ----------------------------------------------------
# A fork (B <- A -> C) has the same independences as a chain, so it also comes out
# without directions. A collider (A -> C <- B) can be directed.

d_fork <- sim_dag(fork$edges, fork$nodes)
discover_blocks(d_fork, seed = 1)            # B -- A -- C

d_col <- sim_dag(collider$edges, collider$nodes)
fit_col <- discover_blocks(d_col, seed = 1)
fit_col                                      # A -> C <- B
fit_col$sepsets                              # A - B were separated by the empty set


# ---- 4. Diamond: A -> B -> D <- C <- A ---------------------------------------

d_dia <- sim_dag(diamond$edges, diamond$nodes)
fit_dia <- discover_blocks(d_dia, seed = 1)
fit_dia                                      # B -> D <- C, A -- B, A -- C
cpdag(diamond$edges, diamond$nodes)          # the best possible answer
evaluate_graph(fit_dia$adjacency, cpdag(diamond$edges, diamond$nodes))


# ---- 5. Known order of the blocks (tiers) ------------------------------------
# A block cannot cause a block with a lower tier, e.g. when the blocks are measured
# at different times. This directs edges that the data alone cannot.

discover_blocks(d, tiers = c(A = 1, B = 2, C = 3), seed = 1)          # A -> B -> C

# Only partly known: A comes first, nothing is said about B and C. B -> C still
# follows, because C -> B would have made a v-structure that the data rule out.
discover_blocks(d, tiers = c(A = 1, B = 2, C = 2), seed = 1)

discover_blocks(d_dia, tiers = c(A = 1, B = 2, C = 2, D = 3), seed = 1)


# ---- 6. Choosing the test ----------------------------------------------------

# CCI test (is Y predicted better with X?), run in both directions
fit_cci <- discover_blocks(d, test = "cci", seed = 1)                 # method = "PLS"
fit_cci
fit_cci$tests

# Settings are passed on with `args`. A linear residual test is much faster than
# the default (random forest) and is enough for these linear data.
fast <- list(method = "PLS", stat = "wgcm", B = 999)
discover_blocks(d_dia, args = fast, seed = 1)

# Your own test: any function(blocks, i, j, S) that returns a p-value. i, j and S
# are block names. Here: only the first principal component of each block, with a
# partial correlation test.
pc1_test <- function(blocks, i, j, S) {
  s <- block_scores(blocks[c(i, j, S)])
  if (length(S)) {
    Z <- s[, S, drop = FALSE]
    r <- cor(resid(lm(s[, i] ~ Z)), resid(lm(s[, j] ~ Z)))
  } else r <- cor(s[, i], s[, j])
  2 * pnorm(-abs(sqrt(nrow(s) - length(S) - 3) * atanh(r)))
}
discover_blocks(d, test = pc1_test)
# It finds the chain here, but one component per block need not hold all that B
# carries from A to C, and then an extra edge A -- C remains.


# ---- 7. Weak effects and the significance level ------------------------------
# Few samples or weak effects: edges are lost. A larger alpha keeps more edges.

d_weak <- sim_dag(diamond$edges, diamond$nodes, n = 100, effect = 0.2)
discover_blocks(d_weak, args = fast, alpha = 0.01, seed = 1)
discover_blocks(d_weak, args = fast, alpha = 0.10, seed = 1)


# ---- 8. When the assumption does not hold: latent variables ------------------
# sim_multiview() lets the effects go between latent factors, and the blocks are
# noisy measurements of them. Then conditioning on the observed block B does not
# close the path from A to C, and an extra edge A -- C is expected. Whether the test
# detects it depends on the sample size, the noise and the number of columns (more
# columns measure the latent factor better).

set.seed(1)
mv <- sim_multiview(n = 2000, p = c(2, 2, 2), A = dag(chain$edges, chain$nodes),
                    noise_sd = 0.1)          # B measures its factor almost exactly
discover_blocks(mv$blocks, args = fast, seed = 1)

set.seed(1)
mv_noisy <- sim_multiview(n = 2000, p = c(2, 2, 2), A = dag(chain$edges, chain$nodes),
                          noise_sd = 1)      # noisy measurements: extra edge
discover_blocks(mv_noisy$blocks, args = fast, seed = 1)


# ---- 9. Compare with the first-PC baseline -----------------------------------
# discover_multiview() keeps only the first principal component of each block. It
# also directs all edges with a non-Gaussianity score, which has no information
# here (the noise is Gaussian), so look at skeleton_errors.

base <- discover_multiview(d_dia, alpha = 0.05)
base
rbind(block_pc = evaluate_graph(fit_dia$adjacency, cpdag(diamond$edges, diamond$nodes)),
      baseline = evaluate_graph(base, dag(diamond$edges, diamond$nodes)))


# ---- 10. Repeat on many datasets (slow) --------------------------------------
# One data set says little. How often is the whole CPDAG correct, and how many
# edges are wrong on average?

if (run_slow) {
  structures <- list(chain = chain, fork = fork, collider = collider, diamond = diamond)
  summary_table <- do.call(rbind, lapply(names(structures), function(name) {
    s <- structures[[name]]
    target <- cpdag(s$edges, s$nodes)
    res <- sapply(1:50, function(r) {
      d <- sim_dag(s$edges, s$nodes, n = 300, effect = 0.5, seed = r)
      est <- discover_blocks(d, args = fast, seed = r)$adjacency
      c(correct = all(est == target),
        evaluate_graph(est, target)[c("skeleton_errors", "shd")])
    })
    data.frame(structure = name, t(round(rowMeans(res), 2)))
  }))
  print(summary_table)
}
