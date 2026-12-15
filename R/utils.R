# turns a list clustering of q cluster labels for N elements into a matrix of
# dimensions (p, q) with a one-hot encoding of the clustering
#
# @param clustering a list of labels
as_indicator <- function(clustering) {
  q <- max(clustering)
  p <- length(clustering)
  Z <- matrix(0, p, q)
  Z[cbind(seq.int(p), clustering)] <- 1
  Z
}

# Validates a known clustering: a p x q indicator matrix without empty
# column (the matrix case of check_blocks(), for the constructors)
check_known_clustering <- function(C, p) {
  if (!is.matrix(C)) stop_arg("C", "a p x q indicator matrix", C)
  check_blocks(C, p, "C")
}

# keeps variational probabilities (tau) away from the {0, 1} boundaries, NaN
# set to `zero` (mirrors clip_probabilities() in src/utils_arma.h)
clip_probabilities <- function(x, zero = .Machine$double.eps) {
  x[is.nan(x)] <- zero
  x[x >= 1 - zero] <- 1 - zero
  x[x < zero] <- zero
  x
}

# Projects a symmetric matrix onto the PD cone by flooring its eigenvalues.
# Used by split()/merge()'s new_Omega, hand-edited from an existing
# precision matrix with no general guarantee of staying PD.
ensure_pd <- function(M, floor = 1e-6) {
  M <- (M + t(M)) / 2
  eig <- eigen(M, symmetric = TRUE)
  tcrossprod(eig$vectors * rep(pmax(eig$values, floor), each = nrow(M)), eig$vectors)
}

# Convergence threshold of the graphical lasso in the M-step. Must match
# nb_omega::kGlassoThreshold (src/omega_estimation.h): the R reference
# recursions are compared with the C++ cores in test-cpp-*.R.
NB_GLASSO_THRESHOLD <- 1e-6

# Graphical-lasso estimate of a precision matrix from its covariance estimate
# (in-package solver, src/graphical_lasso.h), with a plain inversion as the
# fallback when the solver can't produce a finite answer. With `warm` (a
# previous solve's state, or `list()` for none), the solve is warm started
# and the result is a list with the precision matrix and the state to carry
# over (NULL after a fallback).
glasso_omega <- function(Sigma, rho, thr = 1e-4, warm = NULL, quiet = !is.null(warm)) {
  glasso_out <- graphical_lasso_fit(Sigma, rho, thr = thr, w_init = warm$w, wi_init = warm$wi)
  failed <- anyNA(glasso_out$wi)
  if (failed && !quiet)
    warning("GLasso fails, the penalty is probably too small and the system badly ",
            "conditionned \n reciprocal condition number =", rcond(Sigma),
            "\n We send back the original matrix and its inverse (unpenalized).",
            call. = FALSE)
  Omega <- if (failed) chol2inv(chol(Sigma)) else Matrix::symmpart(glasso_out$wi)
  if (is.null(warm)) return(Omega)
  list(Omega = Omega, warm = if (!failed) list(w = glasso_out$w, wi = glasso_out$wi))
}

# One or several groups of free parameters for the BIC penalty: `nu`
# parameters, informed by `N` independent observations, cost nu * log(N)
# (see the penalty_terms field of NormalBlockBase).
penalty_group <- function(group, nu, N) {
  data.frame(group = group, nu = as.integer(nu), N = as.numeric(N),
             stringsAsFactors = FALSE)
}

# computes xlogx, setting it to 0 if x = 0
xlogx <- function(x) ifelse(x < .Machine$double.eps, 0, x * log(x))

# computes xlogy, setting it to 0 if x = 0
xlogy <- function(x,y) ifelse(x < .Machine$double.eps, 0, x * log(y))

# gets cluster labels from probability matrix
get_clusters <- function(tau) {
  apply(tau, 1, which.max)
}

# Iteratively reweighted least squares fit of B under a mask of entries
# (the observed non-zeros of a zero-inflated model, or the observed entries;
# dm1 re-estimated between iterates), memoized by
# NormalBlockData$masked_fit(). Each
# column of B is solved independently (the mask varies by row and column);
# ginv() rather than solve() since a design level can be all-zero for some
# variable, making XtWX singular. ssq is floored away from 0 to keep dm1
# finite when a variable has very few non-zero observations.
zi_weighted_fit <- function(data, mask = data$zeros_bar) {
  ssq <- function(B) pmax(colSums(mask * (data$Y - data$X %*% B)^2), .Machine$double.eps)
  nY  <- colSums(mask)

  B   <- data$XtXm1 %*% data$XtY
  dm1 <- nY / ssq(B)
  for (i in 1:3) { # a couple of iterates is enough
    DM1 <- matrix(dm1, data$n, data$p, byrow = TRUE) * mask
    for (j in seq_len(data$p)) {
      w <- DM1[, j]
      XtWX <- crossprod(data$X, data$X * w)
      XtWy <- crossprod(data$X, data$Y[, j] * w)
      B[, j] <- MASS::ginv(XtWX) %*% XtWy
    }
    dm1 <- nY / ssq(B)
  }
  list(B = B, dm1 = dm1, R = mask * (data$Y - data$X %*% B))
}

# Ward.D2 clustering tree of the p columns of R by pairwise correlation
# distance (1 - cor); shared by the "ward2" heuristic, its fallback for any
# heuristic that collapses to fewer than q clusters, and sbm_clustering_path().
# cor() is NA for a (near-)constant column: treated as uncorrelated (cor = 0)
# rather than letting dist()/hclust() fail on NA input.
ward2_tree <- function(R) {
  cor_R <- suppressWarnings(stats::cor(R))
  cor_R[is.na(cor_R)] <- 0
  stats::hclust(stats::dist(1 - cor_R), method = "ward.D2")
}

# Clusters R into every q in q_list from a single sbm::estimateSimpleSBM
# exploration over [min(q_list), max(q_list)] rather than one per q. The
# exploration is adaptive and may stop before exploreMax, or
# return an empty block for some q; either falls back to a shared ward2
# clustering for that q. Returns a list of membership vectors, named by q.
sbm_clustering_path <- function(R, q_list) {
  options <- list(verbosity = 0, exploreMin = min(q_list), exploreMax = max(q_list),
                  plot = FALSE, nbCores = 1)
  mySBM <- sbm::estimateSimpleSBM(stats::cov(R), "gaussian", estimOptions = options)
  explored <- mySBM$storedModels$nbBlocks
  fallback_tree <- ward2_tree(R)

  stats::setNames(
    lapply(q_list, function(q) {
      if (q %in% explored) {
        mySBM$setModel(q)
        memberships <- mySBM$memberships
        if (length(unique(memberships)) == q) return(memberships)
      }
      stats::cutree(fallback_tree, q)
    }),
    q_list
  )
}

# Rewrites R (n x p) with fewer rows but the *same* Euclidean distances
# between its columns, which is all a distance-based clustering of those
# columns can see. R = U D V' with U orthonormal gives
# ||R e_j - R e_k|| = ||D V' (e_j - e_k)||, so D V' (rank(R) x p) is an exact
# stand-in. Worth it because the matrix handed to the heuristics is often a
# tall, low-rank embedding: the mean-block family clusters X %*% B, whose rank
# is d, and OLS residuals still drop from n to p rows. Correlation-based heuristics cannot use this -- cor() over
# rank(R) rows is a different quantity -- so it is applied inside the kmeans
# method rather than to every heuristic.
compress_columns <- function(R, tol = 1e-10) {
  if (nrow(R) <= 1) return(R)
  s <- svd(R, nu = 0)
  keep <- s$d > tol * max(s$d, 1)
  if (sum(keep) >= nrow(R)) return(R)
  t(s$v[, keep, drop = FALSE] %*% diag(s$d[keep], sum(keep)))
}

kmeans_columns <- function(R, q) {
  stats::kmeans(t(R), q, nstart = 30, iter.max = 50)$cluster
}

# Clusters R into every q in q_list with kmeans. Only the lossless row
# compression is shared -- Lloyd's algorithm itself depends on q throughout.
kmeans_clustering_path <- function(R, q_list) {
  Rc <- compress_columns(R)
  stats::setNames(lapply(q_list, function(q) kmeans_columns(Rc, q)), q_list)
}

# Clusters R into every q in q_list by cutting a SINGLE hierarchical tree,
# rather than rebuilding it once per q. cutree() can return fewer than q groups
# on exactly tied merge heights; that q is left to the model's own heuristic_clustering().
ward2_clustering_path <- function(R, q_list) {
  tree <- ward2_tree(R)
  stats::setNames(lapply(q_list, function(q) stats::cutree(tree, q)), q_list)
}

# cov(R)'s eigendecomposition plus its numerical rank, shared by the spectral
# heuristic's two call sites (private$clustering_methods$spectral in
# R/NormalBlockBase.R, and spectral_clustering_path() below). Eigenvectors
# past the rank are an arbitrary completion of the null space, not derived
# from the data at all, so capping at the rank rather than at whatever q was
# asked for matters: R = X %*% B for the mean-block family is routinely
# rank << q (d small, q explored well above it).
spectral_eig_rank <- function(R) {
  eig <- eigen(stats::cov(R), symmetric = TRUE)
  list(vectors = eig$vectors, rank = max(1L, sum(eig$values > 1e-8 * max(eig$values))))
}

# The eigendecomposition above is q-independent, only the number of leading
# vectors kept and the kmeans that follows are not -- computed once and
# reused across the whole q_list rather than once per q.
spectral_clustering_path <- function(R, q_list) {
  eig <- spectral_eig_rank(R)
  stats::setNames(
    lapply(q_list, function(q) {
      U <- eig$vectors[, seq_len(min(q, eig$rank)), drop = FALSE]
      U <- U / pmax(sqrt(rowSums(U^2)), 1e-10)
      stats::kmeans(U, q, nstart = 30, iter.max = 50)$cluster
    }),
    q_list
  )
}

# Precomputes, for a collection over q_list, whatever part of the requested
# clustering heuristic is shared across q, and returns one clustering per q
# (named by q). Returns NULL when nothing can be shared ("best_of_inits", an
# explicit clustering): every model then runs its own heuristic_clustering().
#
# `R` is the matrix the family hands to its clustering heuristics: the
# residuals for variance-block models, the fitted mean trajectory for
# mean-block ones. Any q whose shared computation fails to produce exactly q
# groups is dropped back to the heuristic's name, preserving the per-model
# fallback in heuristic_clustering().
clustering_path_for_collection <- function(R, q_list, method) {
  if (!is.character(method) || length(method) != 1) return(NULL)
  ## as many clusters as variables: one variable per cluster, no heuristic
  heur <- q_list[q_list < ncol(R)]
  path <- if (length(heur) == 0) list() else switch(method,
                 "sbm"      = sbm_clustering_path(R, heur),
                 "ward2"    = ward2_clustering_path(R, heur),
                 "spectral" = spectral_clustering_path(R, heur),
                 "kmeans"   = kmeans_clustering_path(R, heur),
                 NULL)
  if (is.null(path)) return(NULL)
  lapply(stats::setNames(seq_along(q_list), q_list), function(i) {
    q <- q_list[i]
    if (q >= ncol(R)) return(seq_len(ncol(R)))
    cl <- path[[match(q, heur)]]
    if (length(unique(cl)) == q) cl else method
  })
}

# Entry point for a collection: resolves the default heuristic ("kmeans") and
# hands clustering_path_for_collection() the matrix the family clusters, the
# residuals (var) or the fitted mean trajectories X %*% B (mean), as the
# unknown-clusters classes do.
clustering_path_for_family <- function(mydata, q_list, family = c("var", "mean"),
                                       zero_inflation = FALSE, control = NB_control()) {
  family <- match.arg(family)
  method <- control$clustering_init
  if (is.null(method)) method <- "kmeans"   # both families, see NB_control()
  if (!is.character(method) || length(method) != 1) return(NULL)
  if (!method %in% c("sbm", "ward2", "spectral", "kmeans")) return(NULL)

  masked <- mydata$is_masked(zero_inflation)
  R <- if (family == "var") {
    if (masked) mydata$masked_fit(zero_inflation)$R else mydata$ols_fit()$R
  } else {
    B <- if (masked) mydata$masked_fit(zero_inflation)$B else mydata$ols_fit()$B
    mydata$X %*% B
  }
  clustering_path_for_collection(R, q_list, method)
}

# Checks the values of q of a collection
check_q_list <- function(q_list, p) {
  stopifnot("each nb_blocks value can only be present once in nb_blocks" =
              length(q_list) == length(unique(q_list)),
            "There cannot be more blocks than there are entities to cluster." =
              max(q_list) <= p)
}

# The initial clustering of each model of a collection over q_list, in the
# order of q_list: the shared path of the requested heuristic when there is
# one, else the element of a list of explicit clusterings (one per q), else
# control$clustering_init itself (a heuristic name, or NULL), for every q.
clustering_inits <- function(mydata, q_list, family, zero_inflation, control) {
  path <- clustering_path_for_family(mydata, q_list, family, zero_inflation, control)
  lapply(seq_along(q_list), function(i) {
    if (!is.null(path)) path[[i]]
    else if (is.list(control$clustering_init)) control$clustering_init[[i]]
    else control$clustering_init
  })
}

# Whether NB_control(clustering_init = "best_of_inits") was requested (see
# best_of_inits() in NormalBlockBase.R). identical() keeps this safe when
# clustering_init is a list or an explicit clustering.
uses_best_of_inits <- function(control) identical(control$clustering_init, "best_of_inits")

## a progress line rewritten in place, for the console; "" clears it
cat_progress <- function(...) {
  cat("\r", format(paste("\t", ...), width = 60), "\r", sep = "")
  utils::flush.console()
}

## whether the convergence threshold applies to the increment of the
## objective relative to the objective itself (see NB_control())
relative_threshold <- function(control) identical(control$convergence, "relative")

## the threshold of the stopping rule: the one given, or the default of the
## rule, looser for a penalized network (see NB_control())
convergence_threshold <- function(control, penalized) {
  if (!is.null(control$threshold)) return(control$threshold)
  if (!relative_threshold(control)) return(1e-4)
  if (penalized) 1e-7 else 1e-8
}

## increments of an objective trace, relative to the objective when asked:
## the quantity compared with the threshold, as in the C++ cores
objective_increments <- function(trace, relative = FALSE) {
  inc <- abs(diff(trace))
  if (relative) inc / pmax(1, abs(trace[-length(trace)])) else inc
}

## whether the objective moved from `prev` to `cur` by less than the threshold
has_converged <- function(prev, cur, threshold, relative = FALSE)
  objective_increments(c(prev, cur), relative) < threshold

## prints text wrapped at the console width, after a label kept as is;
## continuation lines are indented
cat_wrapped <- function(text, label = "", indent = 4) {
  cat(strwrap(text, width = getOption("width"),
              initial = label, prefix = strrep(" ", indent)), sep = "\n")
}

## prints the criteria table of a model between two rules of its own width
cat_criteria_table <- function(criteria) {
  lines <- utils::capture.output(print(as.data.frame(round(criteria, digits = 3), row.names = "")))
  rule  <- strrep("=", max(nchar(lines)))
  cat(rule, lines, rule, sep = "\n")
}

# Spherical precision pooled over the non-zero cells, from the per-variable
# inverse variances dm1 of a masked fit and the numbers nY of non-zero cells
# per variable: npY / sum_j ssq_j, with ssq_j = nY_j / dm1_j
zi_pooled_precision <- function(dm1, nY) sum(nY) / sum(nY / dm1)

## the category of each observation in the design: the index of its row of X
## among the distinct rows
design_categories <- function(X) {
  rows <- do.call(paste, as.data.frame(X))
  match(rows, unique(rows))
}

## The strata of the observations, shared by the folds of normal_block_cv()
## and the subsamples of stability selection: the groups of rows sharing a
## row of the design when it is categorical (at most n / 2 distinct rows),
## so that every category is kept; a single stratum otherwise.
design_strata <- function(X) {
  design <- design_categories(X)
  if (max(design) <= nrow(X) / 2) unname(split(seq_len(nrow(X)), design))
  else list(seq_len(nrow(X)))
}

## x in a random order (sample(x) would draw from 1:x for a single number)
shuffle <- function(x) x[sample.int(length(x))]

## fold labels 1..K, balanced within each stratum
stratified_folds <- function(strata, n, K) {
  folds <- integer(n)
  for (g in strata) folds[g] <- shuffle(rep_len(sample.int(K), length(g)))
  folds
}

## about `size` rows, drawn in proportion within each stratum
stratified_subsample <- function(strata, n, size) {
  sort(unlist(lapply(strata, function(g)
    g[sample.int(length(g), max(1, round(size * length(g) / n)))])))
}

## A subsample of `size` observations for stability selection. It is
## stratified on the categories of the design when the design is
## categorical, so that every category stays, and redrawn while it leaves a
## variable constant or the covariates rank deficient, either of which makes
## the fit singular.
draw_subsample <- function(data, size, max_draws = 100) {
  strata <- design_strata(data$X)
  usable <- function(rows) {
    Y <- data$Y_original[rows, , drop = FALSE]
    all(apply(Y, 2, function(y) length(unique(y[!is.na(y)])) >= 2)) &&
      qr(data$X[rows, , drop = FALSE])$rank == ncol(data$X)
  }
  for (draw in seq_len(max_draws)) {
    rows <- stratified_subsample(strata, data$n, size)
    if (usable(rows)) return(rows)
  }
  stop("Stability selection could not draw a subsample of ", size, " observations in which ",
       "every variable varies and the covariates keep full rank. Give `subsamples` yourself.",
       call. = FALSE)
}
