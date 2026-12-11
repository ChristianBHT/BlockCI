# Causal discovery between blocks with the PC algorithm and block CI tests -------

#' Conditional independence test between two blocks, for causal discovery
#'
#' Tests whether block `i` is independent of block `j` given the blocks in `S`
#' and returns one p-value. It is the test used by [discover_blocks()].
#'
#' * `test = "resid"` (default): [Block.resid.test()]. The defaults are those of the
#'   simulation study: PLS followed by a random forest (`method = "RF"`, 500 trees,
#'   needs grf), the weighted GCM (`stat = "wgcm"`, `k0 = 3`), `nfolds = 5` and
#'   `B = 999`. With an empty `S` there is nothing to remove, and `method` and `stat`
#'   are not used: the two blocks are tested with the distance correlation (Szekely,
#'   Rizzo and Bakirov 2007) of the standardised columns and `B` permutations of the
#'   rows, which also detects nonlinear dependence. The argument `stat0` in `args`
#'   chooses another statistic for this case: `"wgcm"`, `"rv"` or `"cc1"`, which
#'   only detect linear association.
#' * `test = "cci"`: [Block.CCI.test()], by default with `method = "PLS"` and
#'   `nperm = 99`. The CCI test is directed (does X improve the prediction of Y?), so
#'   it is run in both directions and the p-value is `min(1, 2 * min(p1, p2))`.
#'
#' @param blocks named list of matrices with the same rows (objects)
#' @param i,j names (or indices) of the two blocks
#' @param S names (or indices) of the conditioning blocks, possibly none
#' @param test `"resid"`, `"cci"`, or a function `function(blocks, i, j, S)` that
#'   gets the block names and returns a p-value
#' @param args named list of arguments for [Block.resid.test()] or
#'   [Block.CCI.test()], replacing the defaults above
#' @return a p-value
#' @export
block_ci <- function(blocks, i, j, S = NULL, test = "resid", args = list()) {
  nm <- names(blocks)
  pick <- function(x) if (is.numeric(x)) nm[x] else as.character(x)
  i <- pick(i); j <- pick(j); S <- if (length(S)) pick(S) else character(0)
  if (!all(c(i, j, S) %in% nm)) stop("unknown block name or index")
  if (length(i) != 1 || length(j) != 1 || i == j || any(c(i, j) %in% S))
    stop("`i` and `j` must be two different blocks that are not in `S`")
  # the same order whichever way round the pair or the set is given
  pair <- c(i, j)[order(match(c(i, j), nm))]
  S <- S[order(match(S, nm))]
  if (is.function(test)) return(test(blocks, pair[1], pair[2], S))
  test <- match.arg(test, c("resid", "cci"))

  Z <- stats::setNames(lapply(S, function(s) as.matrix(blocks[[s]])), sprintf("Z%d", seq_along(S)))
  dat <- c(list(Y = as.matrix(blocks[[pair[1]]]), X = as.matrix(blocks[[pair[2]]])), Z)
  rhs <- if (length(S)) paste("X |", paste(names(Z), collapse = " + ")) else "X"

  if (test == "cci") {
    a <- utils::modifyList(list(method = "PLS", nperm = 99, progress = FALSE), args)
    one <- function(f) do.call(Block.CCI.test, c(list(stats::as.formula(f), dat), a))$p.value
    p1 <- one(paste("Y ~", rhs))
    p2 <- one(paste("X ~", sub("^X", "Y", rhs)))
    return(min(1, 2 * min(p1, p2)))
  }

  a <- .resid_ci_args(args)
  if (length(S))
    return(do.call(Block.resid.test, c(list(stats::as.formula(paste("Y ~", rhs)), dat),
                                       a[names(a) != "stat0"]))$p.value)
  n <- nrow(dat$Y)
  if (a$stat0 == "dcor") return(.dcor_perm_test(dat$X, dat$Y, a$B))
  .resid_perm_test(dat$X, dat$Y, matrix(0, n, 0), a$stat0, "simple", a$B, k0 = a$k0)$p
}

# Defaults of the residual test in block_ci(), replaced by `args`
.resid_ci_args <- function(args) {
  a <- utils::modifyList(list(method = "RF", stat = "wgcm", k0 = 3, nfolds = 5, B = 999,
                              stat0 = "dcor"), args)
  a$stat0 <- match.arg(a$stat0, c("dcor", "wgcm", "rv", "cc1"))
  if (identical(toupper(a$method), "RF") && is.null(a$method_args))
    a$method_args <- list(num.trees = 500)
  a
}

#' Causal discovery between blocks with the PC algorithm
#'
#' The nodes of the graph are blocks. The skeleton and the v-structures are found
#' with [pcalg::pc()] (order-independent "stable" skeleton) using [block_ci()] as
#' the conditional independence test; every test is run once and stored. Needs the
#' pcalg package.
#'
#' The result is a CPDAG: some edges are directed, others have no direction because
#' the independences do not determine it. It assumes that there are no unobserved
#' common causes of the blocks, and that the effects go between the observed blocks.
#' If the blocks are noisy measurements of latent variables that cause each other,
#' conditioning on a block does not close a path, and extra edges are expected.
#'
#' **Known order (`tiers`).** A number per block; a block cannot cause a block with a
#' lower number. Edges between tiers are directed from the lower to the higher, and
#' two blocks are never conditioned on a block from a later tier than both of them.
#'
#' @param blocks named list of matrices with the same rows. Rows with a missing
#'   value in any block are dropped, so that all tests use the same rows.
#' @inheritParams block_ci
#' @param alpha significance level: an edge is removed when a test gives `p >= alpha`
#' @param tiers optional numbers, one per block (named, or in the order of `blocks`)
#' @param v_rule how v-structures are decided: `"majority"` (default),
#'   `"conservative"` or `"standard"`, see [pcalg::pc()]
#' @param max_cond largest number of conditioning blocks
#' @param seed optional random seed
#' @param verbose print every test
#' @return object of class `"BlockPC"`: `adjacency` (`[i, j] = 1` and `[j, i] = 0`
#'   means i -> j; both 1 means an edge without direction), `tests` (data frame with
#'   every test that was run), `sepsets` (for every removed edge the conditioning set
#'   with the largest p-value), `alpha`, `test`, `tiers` and `n`.
#' @examples
#' \dontrun{
#' n <- 300
#' A <- matrix(rnorm(3 * n), n)
#' B <- A %*% matrix(rnorm(9), 3) + matrix(rnorm(3 * n), n)
#' C <- B %*% matrix(rnorm(9), 3) + matrix(rnorm(3 * n), n)
#' discover_blocks(list(A = A, B = B, C = C), tiers = c(1, 2, 3))
#' }
#' @export
discover_blocks <- function(blocks, test = "resid", alpha = 0.05, tiers = NULL,
                            args = list(), v_rule = c("majority", "conservative", "standard"),
                            max_cond = Inf, seed = NA, verbose = FALSE) {
  if (!requireNamespace("pcalg", quietly = TRUE))
    stop("discover_blocks() needs the 'pcalg' package")
  v_rule <- match.arg(v_rule)
  nm <- names(blocks)
  if (length(blocks) < 2 || is.null(nm) || any(!nzchar(nm)) || anyDuplicated(nm))
    stop("`blocks` must be a list of at least two matrices with different names")
  blocks <- lapply(blocks, as.matrix)
  if (length(unique(vapply(blocks, nrow, 1L))) != 1) stop("all blocks need the same number of rows")
  keep <- stats::complete.cases(do.call(cbind, blocks))
  blocks <- lapply(blocks, function(m) m[keep, , drop = FALSE])
  if (!is.null(tiers)) {
    if (length(tiers) != length(nm) || !is.numeric(tiers) || anyNA(tiers))
      stop("`tiers` needs one number per block")
    if (!is.null(names(tiers))) {
      if (!setequal(names(tiers), nm)) stop("the names of `tiers` must be the block names")
      tiers <- tiers[nm]
    }
    tiers <- stats::setNames(as.numeric(tiers), nm)
  }
  if (!is.function(test)) {
    test <- match.arg(test, c("resid", "cci"))
    # an edge can only be removed or kept if the test can give p < alpha
    smallest <- if (test == "cci") 2 / ((args$nperm %||% 99) + 1) else 1 / ((args$B %||% 999) + 1)
    if (smallest >= alpha)
      stop("with these settings the test cannot give p < alpha: increase ",
           if (test == "cci") "`nperm`" else "`B`")
  }
  if (!is.na(seed)) set.seed(seed)

  cache <- new.env()
  log <- list()
  indep <- function(x, y, S, suffStat) {
    pair <- sort(c(x, y)); S <- sort(S)
    # a set with a block from a later tier than both cannot separate them
    if (!is.null(tiers) && length(S) && max(tiers[S]) > max(tiers[pair])) return(0)
    key <- paste(paste(pair, collapse = ","), paste(S, collapse = ","), sep = "|")
    if (is.null(cache[[key]])) {
      p <- block_ci(blocks, pair[1], pair[2], S, test = test, args = args)
      if (length(p) != 1 || !is.finite(p)) stop("the test did not return a p-value for ", key)
      cache[[key]] <- p
      log[[key]] <<- data.frame(i = nm[pair[1]], j = nm[pair[2]],
                                S = paste(nm[S], collapse = ", "), size = length(S), p = p)
      if (verbose) message(sprintf("%s _||_ %s | {%s}: p = %.3f", nm[pair[1]], nm[pair[2]],
                                   paste(nm[S], collapse = ", "), p))
    }
    cache[[key]]
  }
  fit <- pcalg::pc(suffStat = list(), indepTest = indep, alpha = alpha, labels = nm,
                   skel.method = "stable", maj.rule = v_rule == "majority",
                   conservative = v_rule == "conservative", m.max = max_cond,
                   NAdelete = FALSE)
  D <- methods::as(fit@graph, "matrix")[nm, nm, drop = FALSE]
  D <- (D != 0) * 1
  if (!is.null(tiers)) D <- .apply_tiers(D, tiers)

  tests <- do.call(rbind, log)
  rownames(tests) <- NULL
  sepsets <- list()
  removed <- which(upper.tri(D) & D == 0 & t(D) == 0, arr.ind = TRUE)
  for (r in seq_len(nrow(removed))) {
    a <- nm[removed[r, 1]]; b <- nm[removed[r, 2]]
    t_ab <- tests[tests$i == a & tests$j == b & tests$p >= alpha, ]
    if (nrow(t_ab)) {
      best <- t_ab$S[which.max(t_ab$p)]
      sepsets[[paste(a, b, sep = " - ")]] <- if (nzchar(best)) strsplit(best, ", ")[[1]] else character(0)
    }
  }
  structure(list(adjacency = D, tests = tests, sepsets = sepsets, alpha = alpha,
                 test = if (is.function(test)) "custom" else test, tiers = tiers,
                 n = sum(keep)),
            class = "BlockPC")
}

# Orient a CPDAG (`[i, j] = 1`: i -> j) with a known order. The tiers come first, then
# the v-structures of the PC result that agree with them, then Meek's rules.
.apply_tiers <- function(D, tiers) {
  K <- nrow(D)
  skel <- ((D + t(D)) > 0) * 1
  out <- skel
  later <- outer(tiers, tiers, ">")          # later[i, j]: i is in a later tier than j
  out[skel == 1 & later] <- 0                # no arrow from a later to an earlier block
  into <- D == 1 & t(D) == 0                 # directed edges of the PC result
  for (k in seq_len(K)) {
    pa <- which(into[, k])
    for (a in pa) for (b in pa) if (a < b && !skel[a, b]) {      # unshielded collider
      for (v in c(a, b)) if (out[v, k] == 1) out[k, v] <- 0
    }
  }
  # pcalg codes the arrows the other way round
  res <- t(pcalg::addBgKnowledge(t(out), checkInput = FALSE))
  dimnames(res) <- dimnames(D)
  res
}

#' @param x a `BlockPC` object
#' @param ... unused
#' @rdname discover_blocks
#' @export
print.BlockPC <- function(x, ...) {
  D <- x$adjacency
  nm <- rownames(D)
  cat("Block PC | test:", x$test, "| alpha =", x$alpha, "| n =", x$n, "|",
      nrow(x$tests), "tests\n")
  if (!is.null(x$tiers)) cat("Tiers:", paste(nm, x$tiers, sep = " = ", collapse = ", "), "\n")
  directed <- which(D == 1 & t(D) == 0, arr.ind = TRUE)
  undirected <- which(upper.tri(D) & D == 1 & t(D) == 1, arr.ind = TRUE)
  if (!nrow(directed) && !nrow(undirected)) cat("No edges.\n")
  for (r in seq_len(nrow(directed))) cat(" ", nm[directed[r, 1]], "->", nm[directed[r, 2]], "\n")
  for (r in seq_len(nrow(undirected))) cat(" ", nm[undirected[r, 1]], "--", nm[undirected[r, 2]], "\n")
  invisible(x)
}
