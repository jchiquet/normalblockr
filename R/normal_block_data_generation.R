generate_D <- function(p, min_D = 0.5, max_D = 1.5){
  runif(p, min_D, max_D)
}

# Uniform regression coefficients (d x p). With an SNR, rescaled so that the
# variance of the entries of X B is SNR times that of the entries of Sigma.
generate_B <- function(p, X, Sigma = NULL, SNR = NULL){
  d <- ncol(X)
  B <- matrix(runif(p*d), d, p)
  if(!is.null(SNR)){
    correcting_factor <- SNR * var(as.vector(Sigma)) / (var(as.vector(X %*% B)))
    B <- sqrt(correcting_factor) * B
  }
  B
}

# p x q indicator matrix of clusters drawn with proportions alpha, redrawn
# until no cluster is empty. A uniform alpha keeps the plain uniform draw.
generate_blocks <- function(p, q, alpha = rep(1/q, q)){
  stopifnot("alpha must have one proportion per cluster" = length(alpha) == q,
            "there cannot be more clusters than variables" = q <= p)
  prob <- if (all(alpha == alpha[1])) NULL else alpha
  repeat {
    groups <- sample(1:q, size = p, replace = TRUE, prob = prob)
    if (all(tabulate(groups, q) > 0)) break
  }
  C <- matrix(0, p, q)
  C[cbind(1:p, groups)] <- 1
  C
}

# Erdos-renyi
erdos_reyni_graph <- function(q, p = 0.5){
  as_adjacency_matrix(sample_gnp(q, p))
}

# Preferential attachment
preferential_attachment_graph <- function(q){
  as_adjacency_matrix(sample_pa(q, directed = FALSE))
}

# Community structure
community_graph <- function(q, prob = c(1/2,1/4,1/4), p_in = 0.5, p_out = 0.1) {
  pref_mat <- matrix(p_out, length(prob), length(prob))
  diag(pref_mat) <- p_in
  graph_mat <- as_adjacency_matrix(sample_sbm(q,
                                              pref.matrix = pref_mat,
                                              block.sizes = c(rmultinom(1, q, prob)) ))
  graph_mat
}

generate_precision_matrix <- function(q, graph_structure = "erdos-renyi", v = 0.3, u = 0.1){
  cond <- FALSE
  while(!cond){

    if (is.matrix(graph_structure)) {
      stopifnot(isSymmetric.matrix(graph_structure))
      G <- 1 * (graph_structure != 0)
    } else {
      stopifnot(graph_structure %in% c("erdos-renyi", "preferential_attachment", "community"))
      G <- switch(graph_structure,
        "erdos-renyi" = erdos_reyni_graph(q),
        "preferential_attachment" =  preferential_attachment_graph(q),
        "community" = community_graph(q)
      )
    }

    # Ensuring that the network is not empty
    if(max(G) == 0){
      off_diag_indices <- which(row(matrix(1:q, q, q)) != col(matrix(1:q, q, q)), arr.ind = TRUE)
      selected_index <- off_diag_indices[sample(nrow(off_diag_indices), 1), ]
      G[selected_index[["row"]], selected_index[["col"]]] <- 1
      G[selected_index[["col"]], selected_index[["row"]]] <- 1
    }
    omega_tilde <- G * v
    omega <- omega_tilde + diag(abs(min(eigen(omega_tilde)$values)) + u, q, q)

    # Ensuring that the network is not full for AUC to make sense
    if(min(omega) > 0){ # Ensuring that the network has 0s for AUC to make sense
      off_diag_indices <- which(row(matrix(1:q, q, q)) != col(matrix(1:q, q, q)), arr.ind = TRUE)
      selected_index <- off_diag_indices[sample(nrow(off_diag_indices), 1), ]
      omega[selected_index[["row"]], selected_index[["col"]]] <- 0
      omega[selected_index[["col"]], selected_index[["row"]]] <- 0
    }
    cond <- all(eigen(omega)$values > 0)
  }
  as.matrix(omega)
}

# Checks the arguments shared by the two data generators
check_generator_args <- function(n, p, d, q, kappa, SNR, alpha, range_X, u_v) {
  check_count(n, "n")
  check_count(p, "p")
  check_count(d, "d")
  check_count(q, "q")
  if (q > p) stop("`q` cannot exceed the number of variables `p` (", p, ").", call. = FALSE)
  if (!(is.numeric(kappa) && length(kappa) %in% c(1, p) && !anyNA(kappa) && all(kappa >= 0 & kappa <= 1)))
    stop("`kappa` must be a probability, or one per variable.", call. = FALSE)
  if (!is.null(SNR)) check_number(SNR, "SNR", lower = 0, open = TRUE)
  if (!(is.numeric(alpha) && length(alpha) == q && all(is.finite(alpha)) && all(alpha > 0)))
    stop("`alpha` must give one positive proportion per cluster (", q, ").", call. = FALSE)
  if (!(is.numeric(range_X) && length(range_X) == 2 && all(is.finite(range_X)) &&
        range_X[1] <= range_X[2]))
    stop("`range_X` must be two finite numbers, in increasing order.", call. = FALSE)
  if (!(is.numeric(u_v) && length(u_v) == 2 && all(is.finite(u_v)) && all(u_v > 0)))
    stop("`u_v` must be two positive numbers.", call. = FALSE)
  invisible(TRUE)
}

# Generate normal block var set of model parameters
#
generate_normal_block_var_param <- function(X = matrix(rnorm(100*p), 100, p),
                                            p = 40,
                                            q = 3,
                                            kappa = 0,
                                            omega_structure="erdos-renyi",
                                            alpha = rep(1/q, q),
                                            SNR = 0.75,
                                            range_D = c(0.5, 1.5),
                                            u_v = c(0.3, 0.1)) {
  Omega <- generate_precision_matrix(q, omega_structure, v = u_v[1], u = u_v[2])
  Sigma <- chol2inv(chol(Omega))
  list(
    B = generate_B(p, X, Sigma, SNR),
    C = generate_blocks(p, q, alpha),
    D = generate_D(p, range_D[1], range_D[2]),
    Omega = Omega,
    Sigma = Sigma,
    kappa = kappa
  )
}

#' Simulate Data from a Normal-Block-Var Model
#'
#' A function to draw data from the normal block model (see details). The function returns both the generated data and the corresponding model parameters, in a list.
#'
#' @param n number of individuals. Default to 100.
#' @param p number of variables. Default to 40.
#' @param d number of covariates. Default to 1.
#' @param q number of groups. Default to 3.
#' @param kappa vector (or scalar) of variable-wise probability of zero inflation. Default to 0.
#' @param omega_structure the structure of the graph on which the precision matrix between groups is built. Can be a symmetric matrix with q rows/columns or a character picked in "erdos-renyi", "preferential_attachment", "community" in which case a graph is drawn with sensible generation parameters. See generate_precision_matrix for details.
#' @param range_X A 2-size vector defining the range of the uniform distribution used to draw values in X, the regressor matrix. Default is c(0, 10)
#' @param range_D A 2-size vector defining the range of the uniform distribution used to draw values in D, the diagonal matrix of variances of variables. Default is c(0.5, 1.5)
#' @param u_v two-size vector of positive numbers v and u controlling the generation of the precision matrix Omega: v scales the off-diagonal elements of the precision matrix (magnitude of partial correlations), and u is a positive number added to the diagonal elements to ensure positive-definiteness. The default value is c(0.3, 0.1).
#' @param alpha the q-size vector of group proportion. Default to rep(1/q, q)
#' @param SNR signal-to-noise ratio: the regression coefficients B are
#' rescaled so that the variance of the entries of X B is `SNR` times the
#' variance of the entries of the latent block covariance Sigma.
#'
#' @returns A named list with the following element
#' - Y a matrix of responses
#' - X a regressor/design matrix
#' - a list of model parameters, encompassing
#'    - B: matrix of regression coefficients
#'    - C: matrix of group membership
#'    - D: diagonal matrix of variance of the variables
#'    - Omega: precision matrix of the groups
#'    - Sigma: covariance matrix of the groups
#'    - kappa: vector of ZI inflation probabilities (one per variable)
#'
#' @examples
#' ex <- generate_normal_block_var_data(n = 50, p = 20, d = 1, q = 3)
#' dim(ex$Y)
#' colSums(ex$parameters$C) # sizes of the clusters
#' @importFrom igraph sample_pa sample_sbm sample_gnp as_adjacency_matrix
#' @importFrom stats rbinom rmultinom rnorm runif var
#' @export
generate_normal_block_var_data <-
  function(n = 100,
           p = 40,
           d = 1,
           q = 3,
           kappa = 0,
           omega_structure="erdos-renyi",
           u_v = c(0.3, 0.1),
           SNR = 0.75,
           alpha = rep(1/q, q),
           range_X = c(0, 10),
           range_D = c(0.5, 1.5)) {

  check_generator_args(n, p, d, q, kappa, SNR, alpha, range_X, u_v)
  if (!(is.numeric(range_D) && length(range_D) == 2 && all(is.finite(range_D)) &&
        range_D[1] > 0 && range_D[1] <= range_D[2]))
    stop("`range_D` must be two positive numbers, in increasing order.", call. = FALSE)
  X <- matrix(runif(n*d, min=range_X[1], max = range_X[2]), n, d)
  param <- generate_normal_block_var_param(X, p, q, kappa, omega_structure, alpha, SNR, range_D, u_v)

  W <- MASS::mvrnorm(n, mu = matrix(rep(0, q), q, 1), Sigma = param$Sigma)

  epsilon <- MASS::mvrnorm(n, mu = matrix(rep(0, p), p, 1), Sigma = diag(param$D))

  Y <- X  %*% param$B + tcrossprod(W, param$C) + epsilon

  if(any(param$kappa > 0)) {
    zero_location <- matrix(rbinom(n * p,  1, rep(param$kappa, each = n)), n, p)
    zero_location[, colSums(zero_location) == n] <- 0
    Y[zero_location == 1] <- 0
  }

  list(Y = Y, X = X, parameters = param)
}


## Generate normal block mean set of model parameters (internal helper, not exported)
generate_normal_block_mean_param <- function(X = matrix(rnorm(100*p), 100, p),
                                             p = 40,
                                             q = 3,
                                             kappa = 0,
                                             omega_structure="erdos-renyi",
                                             alpha = rep(1/q, q),
                                             SNR = 0.75,
                                             u_v = c(0.3, 0.1)) {
  n     <- nrow(X)
  Omega <- generate_precision_matrix(p, omega_structure, v = u_v[1], u = u_v[2])
  Sigma <- chol2inv(chol(Omega))
  B     <- generate_B(q, X)
  C     <- generate_blocks(p, q, alpha)

  # Signal
  signal <- tcrossprod(X %*% B, C)
  signal_norm_sq <- sum(signal^2)

  # SNR = ||signal||_F^2 / E[||noise||_F^2] with E[||noise||_F^2] = n * trace(Sigma)
  if (!is.null(SNR)) {
    target_trace  <- signal_norm_sq / (n * SNR)
    current_trace <- sum(diag(Sigma))
    scale_factor  <- target_trace / current_trace
    Sigma         <- scale_factor * Sigma
  }

  list(
    B  = B,
    C = C,
    Omega = Omega,
    Sigma = Sigma,
    kappa = kappa
  )
}

#' Simulate Data from a Normal-Block-Mean Model
#'
#' A function to draw data from the normal block model (see details). The function returns both the generated data and the corresponding model parameters, in a list.
#'
#' @param n number of individuals. Default to 100.
#' @param p number of variables. Default to 40.
#' @param d number of covariates. Default to 1.
#' @param q number of groups. Default to 3.
#' @param kappa vector (or scalar) of variable-wise probability of zero inflation. Default to 0.
#' @param omega_structure the structure of the graph on which the precision matrix between variables is built. Can be a symmetric matrix with p rows/columns or a character picked in "erdos-renyi", "preferential_attachment", "community" in which case a graph is drawn with sensible generation parameters. See generate_precision_matrix for details.
#' @param range_X A 2-size vector defining the range of the uniform distribution used to draw values in X, the regressor matrix. Default is c(0, 10)
#' @param u_v two-size vector of positive numbers v and u controlling the generation of the precision matrix Omega: v scales the off-diagonal elements of the precision matrix (magnitude of partial correlations), and u is a positive number added to the diagonal elements to ensure positive-definiteness. The default value is c(0.3, 0.1).
#' @param alpha the q-size vector of group proportion. Default to rep(1/q, q)
#' @param SNR signal-to-noise ratio: the residual covariance Sigma is
#' rescaled so that the squared norm of the signal X B C' is `SNR` times the
#' expected squared norm of the noise, n tr(Sigma).
#'
#' @returns A named list with the following element
#' - Y a matrix of responses
#' - X a regressor/design matrix
#' - a list of model parameters, encompassing
#'    - B: matrix of regression coefficients
#'    - C: matrix of group membership
#'    - Omega: precision matrix of the variables
#'    - Sigma: covariance matrix of the variables
#'    - kappa: vector of ZI inflation probabilities (one per variable)
#'
#' @examples
#' ex <- generate_normal_block_mean_data(n = 50, p = 20, d = 2, q = 3)
#' dim(ex$Y)
#' ex$parameters$B # one regression profile per cluster
#' @importFrom igraph sample_pa sample_sbm sample_gnp as_adjacency_matrix
#' @importFrom stats rbinom rmultinom rnorm runif var
#' @export
generate_normal_block_mean_data <-
  function(n = 100,
           p = 40,
           d = 1,
           q = 3,
           kappa = 0,
           omega_structure="erdos-renyi",
           u_v = c(0.3, 0.1),
           SNR = 5,
           alpha = rep(1/q, q),
           range_X = c(0, 10)) {

    check_generator_args(n, p, d, q, kappa, SNR, alpha, range_X, u_v)
    X <- matrix(runif(n*d, min=range_X[1], max = range_X[2]), n, d)
    param <- generate_normal_block_mean_param(X, p, q, kappa, omega_structure,
                                              alpha, SNR, u_v)

    Y <- tcrossprod(X %*% param$B, param$C) + MASS::mvrnorm(n, rep(0, p), param$Sigma)

    if(any(param$kappa > 0)) {
      zero_location <- matrix(rbinom(n * p,  1, rep(param$kappa, each = n)), n, p)
      zero_location[, colSums(zero_location) == n] <- 0
      Y[zero_location == 1] <- 0
    }

    list(Y = Y, X = X, parameters = param)
  }
