# Is the distance correlation usable on residuals, with a non-empty conditioning set?
# ----------------------------------------------------------------------------------------
# Part 1: rejection rates of single tests of Y _||_ X | Z. The residuals are computed once
# per learner and then tested with
#   wgcm     weighted GCM (the default in block_ci())
#   dcor_loc distance correlation, local permutation in Z (k_perm = 5)
#   dcor_sim distance correlation, simple permutation of the rows
# Settings (Z has q columns, X and Y have 4; s is a shared random signal of Z):
#   null_linear   X = s + e, Y = s + f
#   null_skew     the same with skewed (exponential) noise
#   null_squared  X = s^2 + e, Y = s^2 + f
#   null_hetero   as null_linear, with a noise level in X and Y that depends on Z
#   alt_linear    null_linear plus 0.3 * e added to Y
#   alt_squared   null_linear plus a signal from e^2 added to Y
#
# Part 2: discover_blocks() with stat = "wgcm" and stat = "dcor" on the data of pc_study.R.
#
# Usage (package installed, energy and grf needed), from the project folder:
#   Rscript inst/benchmarks/resid_dcor_check.R 1      # part 1
#   Rscript inst/benchmarks/resid_dcor_check.R 2      # part 2
# Results are written to simulation_results/resid_dcor_check/.

library(CausalBlocks)
source(file.path("inst", "benchmarks", "pc_study.R"), local = FALSE)

out_dir <- file.path("simulation_results", "resid_dcor_check")
cores <- max(1, parallel::detectCores() - 2)

gen_cond <- function(setting, n, q) {
  std <- function(m) scale(m)
  Z <- matrix(rnorm(n * q), n, q)
  noise <- function() matrix(if (setting == "null_skew") rexp(4 * n) - 1 else rnorm(4 * n), n, 4)
  s <- std(Z %*% matrix(rnorm(q * 4), q, 4))
  if (setting == "null_squared") s <- std(s^2)
  e <- noise(); f <- noise()
  if (setting == "null_hetero") {
    h <- sqrt(0.2 + 0.8 * as.numeric(std(Z %*% rnorm(q)))^2)
    e <- e * h; f <- f * h
  }
  X <- s + e
  Y <- s + f
  if (setting == "alt_linear") Y <- Y + 0.3 * e
  if (setting == "alt_squared") Y <- Y + 0.6 * std(std(e %*% matrix(rnorm(16), 4))^2)
  list(X = X, Y = Y, Z = Z)
}

one_cond <- function(rep, setting, n, q, B = 199) {
  set.seed(rep)
  d <- gen_cond(setting, n, q)
  set.seed(1e6 + rep)
  folds <- sample(rep_len(1:5, n))
  opts <- list(ncomp = "auto", max_ncomp = 10, scale = TRUE, resid = "cv", linear_first = TRUE,
               reduce = "none", reduce_ncomp = "auto",
               args = list(num.trees = 500, num.threads = 1))
  out <- NULL
  for (m in c("RF", "PLS")) {
    fit <- if (m == "RF") CausalBlocks:::.resid_rf else CausalBlocks:::.resid_pls
    rx <- fit(d$X, list(d$Z), folds, opts)$res
    ry <- fit(d$Y, list(d$Z), folds, opts)$res
    test <- function(stat, perm)
      CausalBlocks:::.resid_perm_test(rx, ry, d$Z, stat, perm, B, 5, k0 = 3)$p
    out <- rbind(out, data.frame(method = m, rep = rep,
                                 wgcm = test("wgcm", "simple"),
                                 dcor_loc = test("dcor", "conditional"),
                                 dcor_sim = test("dcor", "simple")))
  }
  cbind(setting = setting, n = n, q = q, out)
}

one_graph <- function(rep, structure, relation, stat, n = 500) {
  seed <- 1000 * match(structure, names(pc_structures)) + 100 * match(relation, pc_relations) + rep
  set.seed(seed)
  d <- sim_pc_data(structure, n, relation)
  args <- list(stat = stat, B = if (stat == "dcor") 199 else 999,
               method_args = list(num.trees = 500, num.threads = 1))
  time <- system.time(
    est <- discover_blocks(d, args = args, seed = seed)$adjacency)[["elapsed"]]
  data.frame(structure = structure, relation = relation, stat = stat, rep = rep,
             t(pc_measures(est, true_cpdag(pc_structures[[structure]]))), seconds = time)
}

run <- function(part, n_rep) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  cl <- parallel::makeCluster(cores)
  on.exit(parallel::stopCluster(cl))
  parallel::clusterEvalQ(cl, library(CausalBlocks))
  parallel::clusterExport(cl, c("pc_structures", "pc_relations", "true_cpdag", "sim_pc_data",
                                "v_structures", "pc_measures", "gen_cond"), envir = globalenv())
  if (part == 1) {
    nulls <- c("null_linear", "null_skew", "null_squared", "null_hetero")
    cells <- rbind(expand.grid(setting = c(nulls, "alt_linear", "alt_squared"), n = c(200, 500),
                               q = 4, stringsAsFactors = FALSE),
                   expand.grid(setting = nulls, n = c(200, 500), q = 8, stringsAsFactors = FALSE))
  } else {
    cells <- expand.grid(structure = names(pc_structures), relation = pc_relations,
                         stat = c("wgcm", "dcor"), stringsAsFactors = FALSE)
  }
  file <- file.path(out_dir, sprintf("part%d.csv", part))
  all_runs <- NULL
  start <- proc.time()[["elapsed"]]
  for (i in seq_len(nrow(cells))) {
    fun <- if (part == 1) one_cond else one_graph
    new <- do.call(rbind, do.call(parallel::parLapplyLB,
                                  c(list(cl, seq_len(n_rep), fun), as.list(cells[i, ]))))
    all_runs <- rbind(all_runs, new)
    utils::write.csv(all_runs, file, row.names = FALSE)
    cat(sprintf("[%d/%d] %s (%.1f min)\n", i, nrow(cells), paste(cells[i, ], collapse = " "),
                (proc.time()[["elapsed"]] - start) / 60))
  }
  if (part == 1) {
    res <- stats::aggregate(cbind(wgcm, dcor_loc, dcor_sim) < 0.05 ~ setting + n + q + method,
                            data = all_runs, FUN = mean)
    names(res)[5:7] <- c("wgcm", "dcor_loc", "dcor_sim")
  } else {
    res <- stats::aggregate(cbind(correct, missing, extra, shd, seconds) ~ structure + relation + stat,
                            data = all_runs, FUN = mean)
  }
  print(res, row.names = FALSE)
}

if (sys.nframe() == 0) {
  part <- as.integer(commandArgs(trailingOnly = TRUE)[1])
  run(part, n_rep = if (part == 1) 200 else 20)
}
