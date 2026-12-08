# Rerun of the main simulation study (Section 4.2 of paper/disposition.tex)
# ----------------------------------------------------------------------------------------
# The data generators, test methods and settings are those of simulation_study_noise.R
# (only its definitions are read; none of the study calls in that file are run). Every
# cell (design, noise, method, n, effect) is saved in its own file, with the seed
# n + 10 * effect. The data seeds do not depend on the method, so all methods and parts
# use the SAME datasets in a given design, noise, n and effect and can be compared pair
# by pair.
#
# RESUMABLE: a cell whose file is complete and free of errors is skipped. A job can be
# stopped at any time and started again; only the cell it was working on is lost.
# Nothing in the old result folders is touched.
#
# Run from the project folder, after installing the current package (devtools::install()).
#
#   Terminal:   Rscript inst/benchmarks/rerun_main_study.R                  # plan only
#               Rscript inst/benchmarks/rerun_main_study.R cci_linear       # run a part
#               Rscript inst/benchmarks/rerun_main_study.R all              # everything
#               Rscript inst/benchmarks/rerun_main_study.R resid_linear threads=1
#               Rscript inst/benchmarks/rerun_main_study.R cci_sopls noise=poisson,hetero
#
#   R console or RStudio job script:
#               source("inst/benchmarks/rerun_main_study.R")
#               rerun_plan()
#               run_rerun("cci_linear")
#
# BATCHES (to run the study in pieces of about 3.5 hours): the cells except cci_sopls
# (finished 1 December 2026) are split into batches, and every batch into slots, one per
# R process (6 by default; one thread per forest). The split is fixed: it does not depend
# on which cells are done, so batch numbers keep their meaning.
#
#   Terminal:   Rscript inst/benchmarks/rerun_main_study.R plan             # the batches
#               powershell -File inst/benchmarks/run_batch.ps1 -Batch 1     # run batch 1
#               Rscript inst/benchmarks/rerun_main_study.R batch=1 slot=2   # one slot only
#   R:          batch_plan(); run_rerun(batch = 1, slot = 2)
#
# The smaller plan chosen on 3 December 2026 (CCI with RF and the residual tests; see
# batch_plan()) is selected with set=rf_resid, e.g.
#               Rscript inst/benchmarks/rerun_main_study.R plan set=rf_resid
#               powershell -File inst/benchmarks/run_batch.ps1 -Batch 1 -Set rf_resid
#
# To run parts at the same time, start one R process per part and give each threads=1
# (the forests otherwise use all cores in every process). Do not start the same part
# twice, unless the processes are given different noise types (noise=...). Keep the
# computer from sleeping during long runs.
#
# Parts, in order of priority:
#   cci_linear      CCI with PLS, ROSA, RF; linear design
#   cci_nonlinear   CCI with RF; nonlinear design
#   cci_sopls       CCI with SO-PLS; linear design
#   resid_linear    residual tests (RV with PLS and RF, weighted GCM); linear design
#   resid_nonlinear residual tests; nonlinear design (RV with PLS: Gaussian noise only)
#   highdim         high-dimensional Z, linear and nonlinear
# All CCI cells use rotation. The old comparison with permutation and conditional
# permutation is not repeated: its results already favoured rotation.
# The weighted GCM is not affected by the code changes since the old runs; it is cheap
# and is rerun so that all tests share the same datasets.

library(CausalBlocks)

rerun_root <- "simulation_results/rerun_main"

# ---- definitions from the main simulation script ---------------------------------------

if (!file.exists("inst/benchmarks/simulation_study_noise.R"))
  stop("run this script from the project folder (BlockCI)")
sim <- new.env()
for (e in parse("inst/benchmarks/simulation_study_noise.R", keep.source = FALSE))
  if (is.call(e) && identical(e[[1]], as.name("<-"))) eval(e, sim)

# ---- the cells -------------------------------------------------------------------------

rerun_cells <- function() {
  noise <- c("gaussian", "t3", "laplace", "skewed", "poisson", "outlier", "hetero", "correlated")
  grid <- function(part, method, design, noise, n = c(200, 500, 1000), effect = c(0, 0.5))
    expand.grid(part = part, method = method, design = design, noise = noise, n = n,
                effect = effect, stringsAsFactors = FALSE)
  cells <- rbind(
    grid("cci_linear", c("CCI_PLS", "CCI_ROSA", "CCI_RF"), "linear", noise),
    grid("cci_nonlinear", "CCI_RF", "nonlinear", noise),
    grid("cci_sopls", "CCI_SOPLS", "linear", noise),
    grid("resid_linear", c("RES_PLS", "RES_RF", "RES_RF_wgcm"), "linear", noise),
    grid("resid_nonlinear", c("RES_RF", "RES_RF_wgcm"), "nonlinear", noise),
    grid("resid_nonlinear", "RES_PLS", "nonlinear", "gaussian"),
    grid("highdim", c("RES_PLS", "RES_PLS_pca", "CCI_PLS", "CCI_PLS_pca"), "highdim_linear",
         "gaussian", effect = c(0, 0.2, 0.5)),
    grid("highdim", c("RES_RF_pls", "RES_RF_pca", "RES_RF_pca_wgcm", "CCI_RF_pca", "CCI_RF_pls"),
         "highdim", "gaussian"))
  # within a part: small n first and type I error before power, so that complete
  # tables for the smaller sample sizes are ready early
  cells <- cells[order(match(cells$part, unique(cells$part)), cells$n, cells$effect), ]
  cells$study <- ifelse(grepl("^highdim", cells$design), paste0("highdim_", cells$noise),
                        paste0(cells$noise, "_noise"))
  rownames(cells) <- NULL
  cells
}

cell_file <- function(cell, root) {
  file.path(root, cell$part, sprintf("%s_%s_%s_n%d_effect%s.rds", cell$study, cell$design,
                                     cell$method, as.integer(cell$n), format(cell$effect)))
}

# complete = readable, the requested number of tests, no failed test
cell_done <- function(file, n_tests) {
  if (!file.exists(file)) return(FALSE)
  x <- tryCatch(readRDS(file), error = function(e) NULL)
  !is.null(x) && nrow(x$results) == n_tests && !anyNA(x$results$p)
}

.parts <- function(parts) {
  known <- unique(rerun_cells()$part)
  if (identical(parts, "all")) return(known)
  bad <- setdiff(parts, known)
  if (length(bad)) stop("unknown part: ", paste(bad, collapse = ", "),
                        "; available: all, ", paste(known, collapse = ", "))
  parts
}

# ---- batches ------------------------------------------------------------------------------

# Expected hours per cell: median time per test of the OLD runs (rough: older code, training
# fraction 0.75) times 100 tests, plus a margin for the RF tests (one thread per forest, several
# processes at the same time: about 1.3 times slower at n = 500) and for other tests (1.1).
cell_hours <- function(cells) {
  old <- old_seconds()
  key <- function(d) paste(d$design, d$method, d$n)
  sec <- old$median_sec[match(key(cells), key(old))]
  sec * 100 / 3600 * ifelse(grepl("RF", cells$method), 1.3, 1.1)
}

# The batches: the cells except cci_sopls in the order of rerun_cells(), cut so that a batch
# needs at most `hours` hours with `slots` processes; within a batch the cells go to the
# slots by longest first (every slot gets about the same). Columns added: est_hours, batch,
# slot. Does not depend on which cells are done.
# set: "all" = every cell except cci_sopls. "rf_resid" (chosen 3 December 2026) = CCI with
# RF in cci_linear and cci_nonlinear plus all residual tests in resid_linear and
# resid_nonlinear, without the cells of batch 1 of "all" (run 2 December). PLS and ROSA
# reproduced the earlier runs in batch 1, so their remaining cells are left out.
batch_plan <- function(slots = 6, hours = 3.5, set = "all") {
  set <- match.arg(set, c("all", "rf_resid"))
  cells <- rerun_cells()
  cells <- cells[cells$part != "cci_sopls", ]
  if (set == "rf_resid") {
    first <- batch_plan(slots = 6, hours = 3.5, set = "all")
    first <- first[first$batch == 1, ]
    key <- function(d) paste(d$part, d$noise, d$method, d$n, d$effect)
    keep <- (cells$part %in% c("cci_linear", "cci_nonlinear") & cells$method == "CCI_RF") |
      cells$part %in% c("resid_linear", "resid_nonlinear")
    cells <- cells[keep & !key(cells) %in% key(first), ]
  }
  cells$est_hours <- cell_hours(cells)
  if (anyNA(cells$est_hours)) stop("no old timing for some cells")
  cells$batch <- NA_integer_; cells$slot <- NA_integer_
  b <- 1L; load <- 0
  for (i in seq_len(nrow(cells))) {
    if (load + cells$est_hours[i] > slots * hours && load > 0) { b <- b + 1L; load <- 0 }
    cells$batch[i] <- b; load <- load + cells$est_hours[i]
  }
  for (b in unique(cells$batch)) {
    idx <- which(cells$batch == b)
    idx <- idx[order(-cells$est_hours[idx])]
    slot_load <- numeric(slots)
    for (i in idx) {
      k <- which.min(slot_load); cells$slot[i] <- k
      slot_load[k] <- slot_load[k] + cells$est_hours[i]
    }
  }
  rownames(cells) <- NULL
  cells
}

# One line per batch: content, process hours, expected hours with the slots, cells done.
batch_summary <- function(slots = 6, hours = 3.5, root = rerun_root, n_tests = 100, set = "all") {
  cells <- batch_plan(slots, hours, set)
  cells$done <- vapply(seq_len(nrow(cells)),
                       function(i) cell_done(cell_file(cells[i, ], root), n_tests), TRUE)
  out <- do.call(rbind, lapply(split(cells, cells$batch), function(s) {
    wall <- max(tapply(s$est_hours, s$slot, sum))
    data.frame(batch = s$batch[1], cells = nrow(s), done = sum(s$done),
               process_hours = round(sum(s$est_hours), 1), wall_hours = round(wall, 1),
               content = paste0(paste(unique(s$part), collapse = "+"), ", n = ",
                                paste(sort(unique(s$n)), collapse = "/")))
  }))
  rownames(out) <- NULL
  out
}

# ---- plan: what is left, with a rough time estimate --------------------------------------

# Median seconds per test in the OLD result files, by design, method and n (older code,
# training fraction 0.75, varying computer load: a rough guide only).
old_seconds <- function() {
  files <- list.files("simulation_results", "[.]rds$", recursive = TRUE, full.names = TRUE)
  files <- files[!grepl("/(rerun[^/]*|followup[^/]*|test|sim_noise_results|sim_summaries)/", files) &
                 grepl("_results[^/]*/", files)]
  s <- do.call(rbind, lapply(files, function(f)
    tryCatch(readRDS(f)$summary[, c("design", "method", "n", "median_sec")],
             error = function(e) NULL)))
  if (is.null(s)) return(NULL)
  stats::aggregate(median_sec ~ design + method + n, s, stats::median)
}

rerun_plan <- function(n_tests = 100, root = rerun_root) {
  cells <- rerun_cells()
  cells$done <- vapply(seq_len(nrow(cells)),
                       function(i) cell_done(cell_file(cells[i, ], root), n_tests), TRUE)
  old <- old_seconds()
  key <- function(d) paste(d$design, d$method, d$n)
  sec <- if (is.null(old)) rep(NA_real_, nrow(cells)) else old$median_sec[match(key(cells), key(old))]
  cells$hours <- sec * n_tests / 3600
  out <- do.call(rbind, lapply(split(cells, factor(cells$part, unique(cells$part))), function(s)
    data.frame(part = s$part[1], cells = nrow(s), done = sum(s$done),
               hours_left = round(sum(s$hours[!s$done]), 1))))
  rownames(out) <- NULL
  print(out, row.names = FALSE)
  cat(sprintf("total: %d cells, %d done, about %.0f hours left in one process\n",
              nrow(cells), sum(cells$done), sum(cells$hours[!cells$done])))
  cat("(hours: rough, from the median times of the old runs; NA if there are none)\n")
  invisible(out)
}

# ---- running -----------------------------------------------------------------------------

# Stop if the installed package differs from the code in R/: the tests are run with the
# installed package.
check_installed <- function() {
  src <- new.env()
  for (f in list.files("R", "[.][Rr]$", full.names = TRUE)) sys.source(f, src, keep.source = FALSE)
  inst <- asNamespace("CausalBlocks")
  code <- function(f) paste(c(deparse(formals(f), control = NULL),
                              deparse(body(f), control = NULL)), collapse = "\n")
  differs <- Filter(function(name) {
    f <- get(name, src)
    is.function(f) && (!exists(name, inst, inherits = FALSE) ||
                         !identical(code(f), code(get(name, inst))))
  }, ls(src, all.names = TRUE))
  if (length(differs))
    stop("the installed CausalBlocks differs from the code in R/ (", paste(utils::head(differs, 5), collapse = ", "),
         if (length(differs) > 5) ", ...", "). Restart R and run devtools::install().",
         call. = FALSE)
}

# the Git commit of the code ("+changes": R/ or the simulation script differ from it)
code_version <- function() {
  git <- function(...) tryCatch(suppressWarnings(system2("git", c(...), stdout = TRUE, stderr = FALSE)),
                                error = function(e) character(0))
  head <- git("rev-parse", "--short", "HEAD")
  if (!length(head)) return(NA_character_)
  paste0(head[1], if (length(git("status", "--porcelain", "--", "R",
                                 "inst/benchmarks/simulation_study_noise.R"))) "+changes")
}

# parts: names of parts, or "all". n_tests: datasets per cell. threads: threads per
# forest (NULL = all cores). root: result folder. noise: only these noise types
# (NULL = all). batch, slot: run the cells of that batch (and slot) of batch_plan(slots)
# instead of parts (threads is then 1 unless given); set: which batch plan (see batch_plan()).
run_rerun <- function(parts = "all", n_tests = 100, threads = NULL, root = rerun_root, noise = NULL,
                      batch = NULL, slot = NULL, slots = 6, set = "all") {
  parts <- .parts(parts)
  check_installed()
  cells <- rerun_cells()
  bad <- setdiff(noise, cells$noise)
  if (length(bad)) stop("unknown noise type: ", paste(bad, collapse = ", "))
  cells <- cells[cells$part %in% parts & (is.null(noise) | cells$noise %in% noise), ]
  cells <- cells[order(match(cells$part, parts)), ]           # parts in the order asked for
  if (!is.null(batch)) {
    plan <- batch_plan(slots, set = set)
    if (!batch %in% plan$batch) stop("no batch ", batch, "; batches: 1 to ", max(plan$batch))
    if (!is.null(slot) && !slot %in% seq_len(slots)) stop("slot must be from 1 to ", slots)
    cells <- plan[plan$batch == batch & (is.null(slot) | plan$slot == slot), ]
    if (is.null(threads)) threads <- 1L
    parts <- unique(cells$part)
  }
  version <- code_version()
  cat(sprintf("%d cells in %s; code %s; results in %s\n", nrow(cells),
              paste(parts, collapse = ", "), version, root))
  failed <- character(0)
  start <- Sys.time()
  for (i in seq_len(nrow(cells))) {
    cell <- cells[i, ]
    file <- cell_file(cell, root)
    if (cell_done(file, n_tests)) next
    cat(sprintf("\n[%s] cell %d of %d (%s)\n", format(Sys.time(), "%d %b %H:%M"), i,
                nrow(cells), cell$part))
    args <- list(cell$method, effect = cell$effect, n = cell$n, n_tests = n_tests,
                 seed = cell$n + 10 * cell$effect,
                 settings = if (is.null(threads)) list() else list(threads = threads))
    out <- if (grepl("^highdim", cell$design)) {
      do.call(sim$study_highdim, c(args, list(noise = cell$noise, nonlinear = cell$design == "highdim")))
    } else {
      do.call(sim[[paste0("study_", cell$noise, "_noise")]], c(args, list(design = cell$design)))
    }
    out$settings$code_version <- version
    out$settings$finished <- Sys.time()
    # write to a temporary file first: an interrupted save must not look like a result
    dir.create(dirname(file), showWarnings = FALSE, recursive = TRUE)
    tmp <- paste0(file, ".tmp")
    saveRDS(out, tmp)
    if (file.exists(file)) file.remove(file)
    if (!file.rename(tmp, file)) stop("could not save ", file)
    if (out$summary$errors > 0) {
      failed <- c(failed, basename(file))
      # every test failed: something is wrong with the setup, not with a dataset
      if (out$summary$errors == n_tests) stop("all tests failed in ", basename(file), ": ",
                                              out$results$error[1])
    }
  }
  cat(sprintf("\nfinished %s after %.1f hours\n", paste(parts, collapse = ", "),
              as.numeric(difftime(Sys.time(), start, units = "hours"))))
  if (length(failed))
    cat("cells with failed tests (they are run again next time):\n", paste(" ", failed, collapse = "\n"), "\n")
  invisible(failed)
}

# One table with the summary rows of all finished cells.
rerun_summary <- function(root = rerun_root) {
  files <- list.files(root, "[.]rds$", recursive = TRUE, full.names = TRUE)
  if (!length(files)) stop("no results in ", root)
  out <- do.call(rbind, lapply(files, function(f) {
    x <- readRDS(f)
    cbind(part = basename(dirname(f)), x$summary, code_version = x$settings$code_version)
  }))
  out <- out[order(out$part, out$study, out$design, out$method, out$effect, out$n), ]
  rownames(out) <- NULL
  out
}

# ---- command line --------------------------------------------------------------------

# runs only when THIS file is the script given to Rscript, not when it is source()d
if (any(grepl("^--file=.*rerun_main_study[.]R$", commandArgs()))) local({
  args <- commandArgs(TRUE)
  opt <- grepl("=", args)
  value <- function(name, default) {
    a <- grep(paste0("^", name, "="), args[opt], value = TRUE)
    if (length(a)) sub("^[^=]*=", "", a[1]) else default
  }
  unknown <- setdiff(sub("=.*", "", args[opt]), c("threads", "n_tests", "root", "noise", "batch", "slot", "slots", "set"))
  if (length(unknown)) stop("unknown option: ", paste(unknown, collapse = ", "))
  n_tests <- as.integer(value("n_tests", 100))
  root <- value("root", rerun_root)
  threads <- value("threads", NULL)
  noise <- value("noise", NULL)
  num <- function(x) if (is.null(x)) NULL else as.integer(x)
  if (identical(args[!opt], "plan")) {
    print(batch_summary(num(value("slots", 6)), root = root, n_tests = n_tests,
                        set = value("set", "all")), row.names = FALSE)
  } else if (!any(!opt) && is.null(value("batch", NULL))) {
    rerun_plan(n_tests, root)
    cat("Give one or more parts, or 'all', to run; or batch=<k>. 'plan' lists the batches.\n")
  } else {
    run_rerun(if (any(!opt)) args[!opt] else "all", n_tests = n_tests, root = root,
              batch = num(value("batch", NULL)), slot = num(value("slot", NULL)),
              slots = num(value("slots", 6)), set = value("set", "all"),
              noise = if (is.null(noise)) NULL else strsplit(noise, ",")[[1]],
              threads = if (is.null(threads)) NULL else as.integer(threads))
  }
})

