// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <string>
#include "normal_block_data.h"
#include "normal_block_var_types.h"
#include "normal_block_mean_types.h"
#include "zi_normal_block_data.h"
#include "zi_normal_block_var_types.h"
#include "zi_normal_block_mean_types.h"
#include "graphical_lasso.h"

namespace {

// arma::vec wraps to a NumericVector with a (n, 1) "dim" attribute; strip it
// so that R-side fields look like plain vectors (consistent with their R6
// counterparts, e.g. private$dm1).
Rcpp::NumericVector to_rvector(const arma::vec& v) {
  return Rcpp::NumericVector(v.begin(), v.end());
}

// S is a vector (one variance per block) without zero-inflation, an n x q
// matrix with it (row-dependent because of the mask).
Rcpp::RObject wrap_S(const arma::vec& S) { return to_rvector(S); }
Rcpp::RObject wrap_S(const arma::mat& S) { return Rcpp::wrap(S); }

// gamma is q x q without zero-inflation, a q x q x n array with it.
template <typename Model>
Rcpp::List known_clusters_result(const Model& model) {
  return Rcpp::List::create(
    Rcpp::Named("B")         = model.B(),
    Rcpp::Named("dm1")       = to_rvector(model.dm1()),
    Rcpp::Named("Omega")     = model.Omega(),
    Rcpp::Named("gamma")     = model.Gamma(),
    Rcpp::Named("mu")        = model.Mu(),
    Rcpp::Named("objective") = Rcpp::wrap(model.objective_trace()),
    Rcpp::Named("niter")     = model.niter()
  );
}

template <typename Model>
Rcpp::List unknown_clusters_result(const Model& model) {
  return Rcpp::List::create(
    Rcpp::Named("B")         = model.B(),
    Rcpp::Named("dm1")       = to_rvector(model.dm1()),
    Rcpp::Named("Omega")     = model.Omega(),
    Rcpp::Named("C")         = model.C(),
    Rcpp::Named("alpha")     = to_rvector(model.alpha()),
    Rcpp::Named("M")         = model.M(),
    Rcpp::Named("S")         = wrap_S(model.S()),
    Rcpp::Named("objective") = Rcpp::wrap(model.objective_trace()),
    Rcpp::Named("niter")     = model.niter()
  );
}

// Builds the variance-block model for the requested noise shape, runs its
// (V)EM and wraps the result.
template <typename Diagonal, typename Spherical, typename Result, typename... Args>
Rcpp::List fit_by_noise(const std::string& noise_covariance, bool accelerate, int niter,
                        double threshold, bool relative, Result result, Args&&... args) {
  if (noise_covariance == "diagonal") {
    Diagonal model(std::forward<Args>(args)...);
    model.set_acceleration(accelerate);
    model.run_em(niter, threshold, relative);
    return result(model);
  } else if (noise_covariance == "spherical") {
    Spherical model(std::forward<Args>(args)...);
    model.set_acceleration(accelerate);
    model.run_em(niter, threshold, relative);
    return result(model);
  }
  Rcpp::stop("noise_covariance must be either \"diagonal\" or \"spherical\"");
}

} // namespace

//' Fit a normal-block model with known clusters (Rcpp/Armadillo core)
//'
//' Equivalent of R6's NormalBlockVarKnownClusters (R/NormalBlockVarKnownClusters.R);
//' runs the EM recursion from parameters already initialized on the R side.
//' See inst/normal_block_models.qmd.
//'
//' @param Y response matrix (n x p)
//' @param X design matrix (n x d)
//' @param C fixed cluster-indicator matrix (p x q)
//' @param B0 initial regression coefficients (d x p)
//' @param dm1_0 initial inverse variance per variable (length p)
//' @param Omega0 initial precision matrix of the blocks (q x q)
//' @param sparsity sparsity penalty applied to Omega through the graphical
//' lasso (src/graphical_lasso.h); 0 means an unpenalized inversion
//' @param sparsity_weights q x q matrix of per-pair penalty weights (see
//' R/NormalBlockVarBase.R, `sparsity_weights`); only used when sparsity > 0
//' @param noise_covariance either "diagonal" or "spherical"
//' @param niter maximum number of EM iterations
//' @param threshold convergence threshold on the objective increment
//' @param relative whether the threshold applies to the increment relative to
//' the objective, rather than to its absolute value
//' @param accelerate whether to attempt the SQUAREM extrapolation on top of
//' plain EM (never attempted when sparsity > 0)
//' @return a list with the fitted parameters (B, dm1, Omega, gamma, mu), the
//' objective (log-likelihood) trace and the number of iterations performed
//' @noRd
// [[Rcpp::export]]
Rcpp::List NormalBlockVarKnownClusters_fit(const arma::mat& Y, const arma::mat& X, const arma::mat& C,
                                  arma::mat B0, arma::vec dm1_0, arma::mat Omega0,
                                  double sparsity, arma::mat sparsity_weights,
                                  std::string noise_covariance,
                                  int niter, double threshold, bool accelerate = true,
    bool relative = false) {
  NormalBlockData data(Y, X);
  return fit_by_noise<norm_block_var_cov_diag_noise_known_clusters,
                      norm_block_var_cov_spherical_noise_known_clusters>(
    noise_covariance, accelerate, niter, threshold, relative,
    [](const auto& model) { return known_clusters_result(model); },
    data, C, B0, dm1_0, Omega0, sparsity, sparsity_weights);
}

//' Fit a normal-block model with unknown clusters (Rcpp/Armadillo core, VEM)
//'
//' Equivalent of R6's NormalBlockVarUnknownClusters (R/NormalBlockVarUnknownClusters.R);
//' runs the VEM recursion from parameters already initialized on the R side.
//' See inst/normal_block_models.qmd.
//'
//' @inheritParams NormalBlockVarKnownClusters_fit
//' @param C0 initial variational membership probabilities (p x q)
//' @param alpha0 initial cluster prior probabilities (length q)
//' @param M0 initial variational mean of the cluster effects (n x q)
//' @param S0 initial variational variance of the cluster effects (length q)
//' @param fixed_tau if TRUE, the variational membership probabilities are not
//' re-estimated (useful for stability selection)
//' @return a list with the fitted parameters (B, dm1, Omega, C, alpha, M, S),
//' the ELBO trace and the number of iterations performed
//' @noRd
// [[Rcpp::export]]
Rcpp::List NormalBlockVarUnknownClusters_fit(const arma::mat& Y, const arma::mat& X,
                                    arma::mat B0, arma::vec dm1_0, arma::mat Omega0,
                                    arma::mat C0, arma::vec alpha0, arma::mat M0, arma::vec S0,
                                    double sparsity, arma::mat sparsity_weights,
                                    std::string noise_covariance, bool fixed_tau,
                                    int niter, double threshold, bool accelerate = true,
    bool relative = false) {
  NormalBlockData data(Y, X);
  return fit_by_noise<norm_block_var_cov_diag_noise_unknown_clusters,
                      norm_block_var_cov_spherical_noise_unknown_clusters>(
    noise_covariance, accelerate, niter, threshold, relative,
    [](const auto& model) { return unknown_clusters_result(model); },
    data, B0, dm1_0, Omega0, C0, alpha0, M0, S0, sparsity, sparsity_weights, fixed_tau);
}

//' Fit a zero-inflated normal-block model with known clusters (Rcpp/Armadillo core)
//'
//' Equivalent of R6's ZINormalBlockVarKnownClusters (R/ZINormalBlockVarKnownClusters.R);
//' runs the EM recursion from parameters already initialized on the R side.
//' The zero-inflation mask makes the B-update column-specific, solved one
//' column at a time (see zi_closed_form_solvers.h).
//'
//' @param Y response matrix (n x p)
//' @param X design matrix (n x d)
//' @param zeros_bar zero-inflation mask (n x p), 1 where Y != 0, 0 where Y == 0
//' @param zi_cond_mean fixed log-likelihood contribution of the (pre-estimated)
//' zero-inflation component (private$ZI_cond_mean in R/NormalBlockVarBase.R)
//' @param C fixed cluster-indicator matrix (p x q)
//' @param B0 initial regression coefficients (d x p)
//' @param dm1_0 initial inverse variance per variable (length p)
//' @param Omega0 initial precision matrix of the blocks (q x q)
//' @param sparsity sparsity penalty applied to Omega through the graphical
//' lasso (src/graphical_lasso.h); 0 means an unpenalized inversion
//' @param sparsity_weights q x q matrix of per-pair penalty weights
//' @param noise_covariance either "diagonal" or "spherical"
//' @param niter maximum number of EM iterations
//' @param threshold convergence threshold on the objective increment
//' @param accelerate whether to attempt the SQUAREM extrapolation on top of
//' plain EM (never attempted when sparsity > 0)
//' @return a list with the fitted parameters (B, dm1, Omega, gamma, mu -- gamma
//' is a q x q x n array, one posterior covariance matrix per row), the
//' log-likelihood trace and the number of iterations performed
//' @noRd
// [[Rcpp::export]]
Rcpp::List ZINormalBlockVarKnownClusters_fit(const arma::mat& Y, const arma::mat& X,
                                  const arma::mat& zeros_bar, double zi_cond_mean, const arma::mat& C,
                                  arma::mat B0, arma::vec dm1_0, arma::mat Omega0,
                                  double sparsity, arma::mat sparsity_weights,
                                  std::string noise_covariance,
                                  int niter, double threshold, bool accelerate = true,
    bool relative = false) {
  ZINormalBlockData data(Y, X, zeros_bar, zi_cond_mean);
  return fit_by_noise<zi_norm_block_var_cov_diag_noise_known_clusters,
                      zi_norm_block_var_cov_spherical_noise_known_clusters>(
    noise_covariance, accelerate, niter, threshold, relative,
    [](const auto& model) { return known_clusters_result(model); },
    data, C, B0, dm1_0, Omega0, sparsity, sparsity_weights);
}

//' Fit a zero-inflated normal-block model with unknown clusters (Rcpp/Armadillo core, VEM)
//'
//' Equivalent of R6's ZINormalBlockVarUnknownClusters (R/ZINormalBlockVarUnknownClusters.R);
//' runs the VEM recursion from parameters already initialized on the R side.
//' The zero-inflation mask makes the B-/M-updates column-/row-specific,
//' solved through direct linear systems (see zi_closed_form_solvers.h).
//'
//' @inheritParams ZINormalBlockVarKnownClusters_fit
//' @param C0 initial variational membership probabilities (p x q)
//' @param alpha0 initial cluster prior probabilities (length q)
//' @param M0 initial variational mean of the cluster effects (n x q)
//' @param S0 initial variational variance of the cluster effects (n x q,
//' row-dependent because of the zero-inflation mask)
//' @param fixed_tau if TRUE, the variational membership probabilities are not
//' re-estimated (useful for stability selection)
//' @return a list with the fitted parameters (B, dm1, Omega, C, alpha, M, S),
//' the ELBO trace and the number of iterations performed
//' @noRd
// [[Rcpp::export]]
Rcpp::List ZINormalBlockVarUnknownClusters_fit(const arma::mat& Y, const arma::mat& X,
                                    const arma::mat& zeros_bar, double zi_cond_mean,
                                    arma::mat B0, arma::vec dm1_0, arma::mat Omega0,
                                    arma::mat C0, arma::vec alpha0, arma::mat M0, arma::mat S0,
                                    double sparsity, arma::mat sparsity_weights,
                                    std::string noise_covariance, bool fixed_tau,
                                    int niter, double threshold, bool accelerate = true,
    bool relative = false) {
  ZINormalBlockData data(Y, X, zeros_bar, zi_cond_mean);
  return fit_by_noise<zi_norm_block_var_cov_diag_noise_unknown_clusters,
                      zi_norm_block_var_cov_spherical_noise_unknown_clusters>(
    noise_covariance, accelerate, niter, threshold, relative,
    [](const auto& model) { return unknown_clusters_result(model); },
    data, B0, dm1_0, Omega0, C0, alpha0, M0, S0, sparsity, sparsity_weights, fixed_tau);
}

//' Fit a mean-block model with known clusters (Rcpp/Armadillo core)
//'
//' Equivalent of R6's NormalBlockMeanKnownClusters
//' (R/NormalBlockMeanKnownClusters.R); runs the EM recursion from parameters
//' already initialized on the R side.
//'
//' @param Y response matrix (n x p)
//' @param X design matrix (n x d)
//' @param C fixed cluster-indicator matrix (p x q)
//' @param B0 initial regression coefficients (d x q)
//' @param Omega0 initial precision matrix of the variables (p x p)
//' @param sparsity sparsity penalty applied to Omega through the graphical
//' lasso (src/graphical_lasso.h); 0 means an unpenalized inversion
//' @param sparsity_weights p x p matrix of per-pair penalty weights
//' @param noise_covariance shape of Sigma: "full", "diagonal" or "spherical"
//' @param niter maximum number of EM iterations
//' @param threshold convergence threshold on the objective increment
//' @param accelerate whether to attempt the SQUAREM extrapolation on top of
//' plain EM (ignored when sparsity > 0)
//' @return a list with the fitted parameters (B, Omega), the log-likelihood
//' trace and the number of iterations performed
//' @noRd
// [[Rcpp::export]]
Rcpp::List NormalBlockMeanKnownClusters_fit(const arma::mat& Y, const arma::mat& X, const arma::mat& C,
                                            arma::mat B0, arma::mat Omega0,
                                            double sparsity, arma::mat sparsity_weights,
                                            std::string noise_covariance,
                                            int niter, double threshold, bool accelerate = true,
    bool relative = false) {
  NormalBlockData data(Y, X);
  norm_block_mean_known_clusters model(data, C, B0, Omega0, sparsity, sparsity_weights, accelerate,
                                       noise_covariance);
  model.run_em(niter, threshold, relative);
  return Rcpp::List::create(
    Rcpp::Named("B")         = model.B(),
    Rcpp::Named("Omega")     = model.Omega(),
    Rcpp::Named("objective") = Rcpp::wrap(model.objective_trace()),
    Rcpp::Named("niter")     = model.niter()
  );
}

//' Fit a mean-block model with unknown clusters (Rcpp/Armadillo core, VEM)
//'
//' Equivalent of R6's NormalBlockMeanUnknownClusters
//' (R/NormalBlockMeanUnknownClusters.R); runs the variational EM recursion
//' from parameters already initialized on the R side.
//'
//' @param Y response matrix (n x p)
//' @param X design matrix (n x d)
//' @param B0 initial regression coefficients (d x q)
//' @param Omega0 initial precision matrix of the variables (p x p)
//' @param tau0 initial variational membership probabilities (p x q)
//' @param sparsity sparsity penalty applied to Omega through the graphical
//' lasso (src/graphical_lasso.h); 0 means an unpenalized inversion
//' @param sparsity_weights p x p matrix of per-pair penalty weights
//' @param noise_covariance shape of Sigma: "full", "diagonal" or "spherical"
//' @param fixed_point_niter number of Gauss-Seidel sweeps per VE-step
//' @param fixed_tau if TRUE, the variational membership probabilities are not
//' re-estimated (useful for stability selection)
//' @param niter maximum number of VEM iterations
//' @param threshold convergence threshold on the ELBO increment
//' @param accelerate whether to attempt the SQUAREM extrapolation on top of
//' plain VEM (ignored when sparsity > 0)
//' @return a list with the fitted parameters (B, Omega, C, alpha, Psi, Phi,
//' Lambda), the ELBO trace and the number of iterations performed
//' @noRd
// [[Rcpp::export]]
Rcpp::List NormalBlockMeanUnknownClusters_fit(const arma::mat& Y, const arma::mat& X,
                                              arma::mat B0, arma::mat Omega0, arma::mat tau0,
                                              double sparsity, arma::mat sparsity_weights,
                                              std::string noise_covariance,
                                              int fixed_point_niter,
                                              int niter, double threshold, bool accelerate = true,
                                              bool fixed_tau = false,
    bool relative = false) {
  NormalBlockData data(Y, X);
  norm_block_mean_unknown_clusters model(data, B0, Omega0, tau0, sparsity, sparsity_weights,
                                         fixed_point_niter, accelerate, fixed_tau,
                                         noise_covariance);
  model.run_em(niter, threshold, relative);
  return Rcpp::List::create(
    Rcpp::Named("B")         = model.B(),
    Rcpp::Named("Omega")     = model.Omega(),
    Rcpp::Named("C")         = model.tau(),
    Rcpp::Named("alpha")     = to_rvector(model.alpha()),
    Rcpp::Named("Psi")       = model.Psi(),
    Rcpp::Named("Phi")       = model.Phi(),
    Rcpp::Named("Lambda")    = model.Lambda(),
    Rcpp::Named("objective") = Rcpp::wrap(model.objective_trace()),
    Rcpp::Named("niter")     = model.niter()
  );
}

//' Fit a zero-inflated mean-block model with known clusters (Rcpp/Armadillo core)
//'
//' Equivalent of R6's ZINormalBlockMeanKnownClusters
//' (R/ZINormalBlockMeanKnownClusters.R); runs the EM recursion from parameters
//' already initialized on the R side.
//'
//' @param Y response matrix (n x p)
//' @param X design matrix (n x d)
//' @param zeros_bar zero-inflation mask (n x p), 1 where Y is observed
//' @param zi_cond_mean fixed log-likelihood contribution of the (pre-estimated)
//' zero-inflation component (private$ZI_cond_mean in R/NormalBlockBase.R)
//' @param C fixed cluster-indicator matrix (p x q)
//' @param B0 initial regression coefficients (d x q)
//' @param Omega0 initial (diagonal) precision matrix of the variables (p x p)
//' @param noise_covariance shape of Sigma: "diagonal" or "spherical"
//' @param niter maximum number of EM iterations
//' @param threshold convergence threshold on the objective increment
//' @param accelerate whether to attempt the SQUAREM extrapolation on top of
//' plain EM
//' @return a list with the fitted parameters (B, Omega), the log-likelihood
//' trace and the number of iterations performed
//' @noRd
// [[Rcpp::export]]
Rcpp::List ZINormalBlockMeanKnownClusters_fit(const arma::mat& Y, const arma::mat& X,
                                              const arma::mat& zeros_bar, double zi_cond_mean,
                                              const arma::mat& C,
                                              arma::mat B0, arma::mat Omega0,
                                              std::string noise_covariance,
                                              int niter, double threshold,
                                              bool accelerate = true,
    bool relative = false) {
  ZINormalBlockData data(Y, X, zeros_bar, zi_cond_mean);
  zi_norm_block_mean_known_clusters model(data, C, B0, Omega0, accelerate, noise_covariance);
  model.run_em(niter, threshold, relative);
  return Rcpp::List::create(
    Rcpp::Named("B")         = model.B(),
    Rcpp::Named("Omega")     = model.Omega(),
    Rcpp::Named("objective") = Rcpp::wrap(model.objective_trace()),
    Rcpp::Named("niter")     = model.niter()
  );
}

//' Fit a zero-inflated mean-block model with unknown clusters (Rcpp/Armadillo core, VEM)
//'
//' Equivalent of R6's ZINormalBlockMeanUnknownClusters
//' (R/ZINormalBlockMeanUnknownClusters.R); runs the variational EM recursion
//' from parameters already initialized on the R side.
//'
//' @inheritParams ZINormalBlockMeanKnownClusters_fit
//' @param tau0 initial variational membership probabilities (p x q)
//' @param fixed_tau if TRUE, the variational membership probabilities are not
//' re-estimated (useful for stability selection)
//' @return a list with the fitted parameters (B, Omega, C, alpha), the ELBO
//' trace and the number of iterations performed
//' @noRd
// [[Rcpp::export]]
Rcpp::List ZINormalBlockMeanUnknownClusters_fit(const arma::mat& Y, const arma::mat& X,
                                                const arma::mat& zeros_bar, double zi_cond_mean,
                                                arma::mat B0, arma::mat Omega0, arma::mat tau0,
                                                std::string noise_covariance,
                                                int niter, double threshold,
                                                bool accelerate = true,
                                                bool fixed_tau = false,
    bool relative = false) {
  ZINormalBlockData data(Y, X, zeros_bar, zi_cond_mean);
  zi_norm_block_mean_unknown_clusters model(data, B0, Omega0, tau0, accelerate, fixed_tau,
                                            noise_covariance);
  model.run_em(niter, threshold, relative);
  return Rcpp::List::create(
    Rcpp::Named("B")         = model.B(),
    Rcpp::Named("Omega")     = model.Omega(),
    Rcpp::Named("C")         = model.tau(),
    Rcpp::Named("alpha")     = to_rvector(model.alpha()),
    Rcpp::Named("objective") = Rcpp::wrap(model.objective_trace()),
    Rcpp::Named("niter")     = model.niter()
  );
}

//' Graphical lasso (Rcpp/Armadillo core)
//'
//' In-package replacement for `glassoFast::glassoFast()`; see
//' src/graphical_lasso.h (shared verbatim with PLNmodels) for the algorithm, its
//' scaling to a unit diagonal and its departures from the Fortran it ports.
//'
//' @param S empirical covariance matrix (n x n)
//' @param rho penalty, either a scalar or an n x n matrix of per-pair weights
//' @param thr convergence threshold on the sweep-to-sweep change in W
//' @param maxIt maximum number of whole-matrix sweeps
//' @param w_init,wi_init optional warm start: a previous solve's `w`/`wi`.
//' Both must be given, and have S's dimensions, to be used.
//' @return a list with `w` (covariance estimate), `wi` (precision estimate),
//' `niter`, `converged`, `status` (how the solve ended), `delta` (best
//' convergence criterion, relative to its threshold) and `shift` (added to the
//' diagonal of `wi` to make it positive definite, 0 if it was)
//' @noRd
// [[Rcpp::export]]
Rcpp::List graphical_lasso_fit(const arma::mat& S, const Rcpp::NumericVector& rho,
                               double thr = 1e-4, int maxIt = 10000,
                               Rcpp::Nullable<Rcpp::NumericMatrix> w_init = R_NilValue,
                               Rcpp::Nullable<Rcpp::NumericMatrix> wi_init = R_NilValue) {
  arma::mat L;
  if (rho.size() == 1) {
    L.set_size(S.n_rows, S.n_cols);
    L.fill(rho[0]);
  } else {
    L = Rcpp::as<arma::mat>(Rcpp::wrap(rho));
    if (L.n_rows != S.n_rows || L.n_cols != S.n_cols)
      Rcpp::stop("`rho`, when a matrix, must have the same dimensions as `S`");
  }
  graphical_lasso::State warm;
  if (w_init.isNotNull() && wi_init.isNotNull()) {
    warm.W = Rcpp::as<arma::mat>(w_init.get());
    warm.X = Rcpp::as<arma::mat>(wi_init.get());
    warm.filled = true;
  }
  graphical_lasso::Result res = graphical_lasso::solve(S, L, thr, maxIt, warm.filled ? &warm : nullptr);
  return Rcpp::List::create(
    Rcpp::Named("w")         = res.W,
    Rcpp::Named("wi")        = res.X,
    Rcpp::Named("niter")     = res.niter,
    Rcpp::Named("converged") = res.converged,
    Rcpp::Named("status")    = graphical_lasso::status_name(res.status),
    Rcpp::Named("delta")     = res.delta,
    Rcpp::Named("shift")     = res.shift
  );
}
