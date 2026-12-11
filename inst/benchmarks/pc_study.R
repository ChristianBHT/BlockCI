# Simulation study: the block PC algorithm
# ----------------------------------------------------------------------------------------
# How often does discover_blocks() recover the true CPDAG, and how does that depend on
# the conditional independence test?
#
#   structures : chain, fork, collider, diamond (effects between the OBSERVED blocks,
#                no unobserved common causes)
#   n          : 200, 500
#   relation   : "linear"  : a child depends linearly on a parent signal s
#                "mixed"   : half of the signal variance from s, half from s^2
#                "squared" : only s^2. s is symmetric around 0, so parent and child are
#                            then uncorrelated
#   methods    : "resid_rf"  residual test, PLS + random forest (the default)
#                "resid_pls" residual test, PLS
#                "cci_pls"   CCI test, PLS, both directions
#                "pc1"       discover_multiview(): first principal component per block
#
# All methods get the same data sets.
#
# Note on "squared": with an empty conditioning set the residual tests use the distance
# correlation, which detects the dependence. With a non-empty set the weighted GCM only
# measures products of residuals, and their mean is zero given Z for such a relation, also
# with random forest regressions. "cci_pls" and "pc1" are linear throughout. All four are
# therefore expected to lose edges in this setting.
#
# Measures (one row per data set and method):
#   missing, extra     edges of the true skeleton not found / found edges that are not there
#   v_true, v_found    v-structures in the true CPDAG / of these, the number found
#   v_false            v-structures in the estimate that are not in the truth
#   correct            1 if the whole CPDAG is correct
#   shd                number of entries of the adjacency matrix that differ from the CPDAG
#   seconds            time of the run
# "pc1" directs every edge, so only missing and extra are recorded for it.
#
# Usage: install the package (devtools::install()), then either, from the project folder,
#
#   Rscript inst/benchmarks/pc_study.R 20          # 20 data sets per setting
#
# or in R:
#
#   source("inst/benchmarks/pc_study.R")
#   pc_study(n_rep = 20, methods = c("resid_pls", "pc1"))
#   summarise_pc_study()
#
# Results are written to simulation_results/pc_study/ (ignored by Git), one file per
# setting and method. A new call only runs the data sets that are missing, so the study
# can be stopped and resumed, or extended from 20 to 100 data sets. Delete the folder
# after changing the data generator or a method.

library(CausalBlocks)

# ---- structures and their true CPDAGs ----------------------------------------------------

# `edges` is the DAG (nodes in causal order); `undirected` are the edges of the DAG whose
# direction the independences do not determine
pc_structures <- list(
  chain    = list(nodes = c("A", "B", "C"),
                  edges = list(c("A", "B"), c("B", "C")),
                  undirected = list(c("A", "B"), c("B", "C"))),
  fork     = list(nodes = c("A", "B", "C"),
                  edges = list(c("A", "B"), c("A", "C")),
                  undirected = list(c("A", "B"), c("A", "C"))),
  collider = list(nodes = c("A", "B", "C"),
                  edges = list(c("A", "C"), c("B", "C")),
                  undirected = list()),
  diamond  = list(nodes = c("A", "B", "C", "D"),
                  edges = list(c("A", "B"), c("A", "C"), c("B", "D"), c("C", "D")),
                  undirected = list(c("A", "B"), c("A", "C")))
)

true_cpdag <- function(s) {
  D <- matrix(0, length(s$nodes), length(s$nodes), dimnames = list(s$nodes, s$nodes))
  for (e in s$edges) D[e[1], e[2]] <- 1
  for (e in s$undirected) D[e[2], e[1]] <- 1
  D
}

# ---- data --------------------------------------------------------------------------------

pc_relations <- c("linear", "mixed", "squared")

# Every block has p columns with N(0, 1) noise. For every parent, a signal s = parent %*% W
# (random W) is transformed, standardised and added with standard deviation `strength`,
# so that the three relations have the same signal variance.
sim_pc_data <- function(structure, n, relation, p = 4, strength = 0.6) {
  s <- pc_structures[[structure]]
  std <- function(m) scale(m)
  blocks <- list()
  for (node in s$nodes) {
    X <- matrix(rnorm(n * p), n, p)
    for (e in s$edges) if (e[2] == node) {
      sig <- std(blocks[[e[1]]] %*% matrix(rnorm(p * p), p))
      f <- switch(relation,
                  linear  = sig,
                  mixed   = (sig + std(sig^2)) / sqrt(2),
                  squared = std(sig^2),
                  stop("unknown relation ", relation))
      X <- X + strength * std(f)
    }
    blocks[[node]] <- X
  }
  blocks
}

# ---- methods -----------------------------------------------------------------------------

# each returns an adjacency matrix ([i, j] = 1 and [j, i] = 0: i -> j; both 1: i -- j)
pc_methods <- list(
  resid_pls = function(d, alpha, seed)
    discover_blocks(d, alpha = alpha, args = list(method = "PLS"), seed = seed)$adjacency,
  pc1       = function(d, alpha, seed) {
    set.seed(seed)
    discover_multiview(d, alpha = alpha)
  },
  cci_pls   = function(d, alpha, seed)
    discover_blocks(d, test = "cci", alpha = alpha, seed = seed)$adjacency,
  # one thread per forest: the data sets run in parallel
  resid_rf  = function(d, alpha, seed)
    discover_blocks(d, alpha = alpha, seed = seed,
                    args = list(method_args = list(num.trees = 500, num.threads = 1)))$adjacency
)

# ---- measures ----------------------------------------------------------------------------

# v-structures a -> c <- b (a, b not adjacent) as strings "a>c<b"
v_structures <- function(D) {
  nm <- rownames(D)
  out <- character(0)
  for (k in seq_along(nm)) {
    pa <- which(D[, k] == 1 & D[k, ] == 0)
    for (i in pa) for (j in pa)
      if (i < j && D[i, j] == 0 && D[j, i] == 0) out <- c(out, paste0(nm[i], ">", nm[k], "<", nm[j]))
  }
  out
}

pc_measures <- function(est, truth, directions = TRUE) {
  skel <- function(M) (M + t(M) > 0)[upper.tri(M)]
  e <- skel(est); t0 <- skel(truth)
  v_true <- v_structures(truth); v_est <- v_structures(est)
  out <- c(missing = sum(t0 & !e), extra = sum(e & !t0),
           v_true = length(v_true), v_found = sum(v_true %in% v_est),
           v_false = sum(!v_est %in% v_true),
           correct = all(est == truth), shd = sum(est != truth))
  if (!directions) out[c("v_true", "v_found", "v_false", "correct", "shd")] <- NA
  out
}

# ---- one data set, one method ------------------------------------------------------------

one_pc_run <- function(rep, structure, n, relation, method, p, strength, alpha) {
  # the data depend on the setting and the data set number only, not on the method
  seed <- 100000000L * match(structure, names(pc_structures)) +
          10000000L * match(relation, pc_relations) + 10000L * as.integer(n) + as.integer(rep)
  set.seed(seed)
  d <- sim_pc_data(structure, n, relation, p, strength)
  truth <- true_cpdag(pc_structures[[structure]])
  err <- NA_character_
  time <- system.time(
    est <- tryCatch(pc_methods[[method]](d, alpha, seed),
                    error = function(e) { err <<- conditionMessage(e); NULL })
  )[["elapsed"]]
  m <- if (is.null(est)) c(missing = NA, extra = NA, v_true = NA, v_found = NA, v_false = NA,
                           correct = NA, shd = NA)
       else pc_measures(est, truth, directions = method != "pc1")
  data.frame(structure = structure, n = n, relation = relation, method = method, rep = rep,
             t(m), seconds = time, error = err)
}

# ---- the study ---------------------------------------------------------------------------

pc_study <- function(n_rep = 100, structures = names(pc_structures), n = c(200, 500),
                     relations = pc_relations, methods = names(pc_methods),
                     p = 4, strength = 0.6, alpha = 0.05,
                     cores = max(1, parallel::detectCores() - 2),
                     out_dir = file.path("simulation_results", "pc_study")) {
  stopifnot(all(structures %in% names(pc_structures)), all(relations %in% pc_relations),
            all(methods %in% names(pc_methods)))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  cl <- parallel::makeCluster(cores)
  on.exit(parallel::stopCluster(cl))
  parallel::clusterEvalQ(cl, library(CausalBlocks))
  parallel::clusterExport(cl, c("pc_structures", "pc_relations", "pc_methods", "true_cpdag",
                                "sim_pc_data", "v_structures", "pc_measures", "one_pc_run"),
                          envir = environment(pc_study))

  # one method at a time, the fast ones first
  cells <- expand.grid(structure = structures, n = n, relation = relations,
                       method = names(pc_methods)[names(pc_methods) %in% methods],
                       stringsAsFactors = FALSE)
  start <- proc.time()[["elapsed"]]
  for (i in seq_len(nrow(cells))) {
    g <- cells[i, ]
    file <- file.path(out_dir, sprintf("%s_n%d_%s_%s_p%d_s%g_a%g.csv", g$structure, g$n,
                                       g$relation, g$method, p, strength, alpha))
    old <- if (file.exists(file)) utils::read.csv(file) else NULL
    todo <- setdiff(seq_len(n_rep), old$rep[is.na(old$error)])      # failed runs are repeated
    if (length(todo)) {
      new <- do.call(rbind, parallel::parLapplyLB(cl, todo, one_pc_run, structure = g$structure,
                                                  n = g$n, relation = g$relation,
                                                  method = g$method, p = p, strength = strength,
                                                  alpha = alpha))
      all_runs <- rbind(old[!old$rep %in% todo, ], new)
      utils::write.csv(all_runs[order(all_runs$rep), ], file, row.names = FALSE)
      if (any(!is.na(new$error)))
        message("  ", sum(!is.na(new$error)), " failed: ", new$error[!is.na(new$error)][1])
    }
    cat(sprintf("[%d/%d] %-9s %-8s n = %-4d %-8s %3d new  (%.1f min)\n", i, nrow(cells),
                g$method, g$structure, g$n, g$relation, length(todo),
                (proc.time()[["elapsed"]] - start) / 60))
  }
  invisible(summarise_pc_study(out_dir))
}

# One row per setting and method: means over the data sets. v_share is the share of the
# true v-structures that were found (NA for structures without any).
summarise_pc_study <- function(out_dir = file.path("simulation_results", "pc_study")) {
  files <- list.files(out_dir, pattern = "\\.csv$", full.names = TRUE)
  if (!length(files)) stop("no results in ", out_dir)
  runs <- do.call(rbind, lapply(files[basename(files) != "summary.csv"], utils::read.csv))
  groups <- split(runs, list(runs$structure, runs$n, runs$relation, runs$method), drop = TRUE)
  out <- do.call(rbind, lapply(groups, function(g) {
    ok <- g[is.na(g$error), ]
    avg <- function(x) if (all(is.na(x))) NA else round(mean(x, na.rm = TRUE), 3)
    data.frame(structure = g$structure[1], n = g$n[1], relation = g$relation[1],
               method = g$method[1], runs = nrow(ok), failed = nrow(g) - nrow(ok),
               correct = avg(ok$correct), missing = avg(ok$missing), extra = avg(ok$extra),
               v_share = if (isTRUE(sum(ok$v_true) > 0)) round(sum(ok$v_found) / sum(ok$v_true), 3) else NA,
               v_false = avg(ok$v_false), shd = avg(ok$shd), seconds = avg(ok$seconds))
  }))
  out <- out[order(out$relation, out$n, out$structure, out$method), ]
  rownames(out) <- NULL
  utils::write.csv(out, file.path(out_dir, "summary.csv"), row.names = FALSE)
  out
}

# ---- run from the command line -----------------------------------------------------------

if (sys.nframe() == 0) {
  args <- commandArgs(trailingOnly = TRUE)
  result <- pc_study(n_rep = if (length(args)) as.integer(args[1]) else 100)
  print(result, row.names = FALSE)
}
