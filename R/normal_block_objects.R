## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##  USER DOCUMENTATION OF THE FITTED OBJECTS ###########
## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

## The R6 classes are documented one by one in internal pages, for
## developers. These two pages describe what a user does with the objects
## returned by normal_block(), whatever their exact class.

#' Normal-Block Models
#'
#' A single model is what [normal_block()] returns when `blocks` is a
#' clustering or a single number of clusters, and `sparsity` a single
#' penalty. It is explored with the functions below, which apply to every
#' model whatever its family; `isNB()` tells whether an object is such a
#' model.
#'
#' @section Exploring a model:
#' - **Clustering:** [n_clusters()], [clustering()], [memberships()],
#'   [cluster_sizes()].
#' - **Network:** [n_edges()], [latent_network()], [plot_network()].
#' - **Fit and criteria:** [criteria()], [logLik()][model_methods],
#'   [BIC()][model_methods], [nobs()][nobs.NormalBlockBase],
#'   [heldout_loglik()].
#' - **Parameters and predictions:** [coef()][model_methods],
#'   [sigma()][model_methods], [fitted()][model_methods],
#'   [residuals()][model_methods], [predict()][model_methods].
#' - **Display:** [print()][model_methods], [summary()][model_methods],
#'   [plot()][model_methods] (the convergence of the algorithm).
#'
#' @section The two families:
#' The family is chosen by the `model` argument of [normal_block()].
#'
#' - **Variance-block models** (`model = "var"`, the default) group the
#'   variables that share a latent signal, so the clustering structures the
#'   covariance of Y. `coef()` gives one column of regression coefficients
#'   per variable (d x p), `sigma()` the q x q covariance of the latent
#'   signals, and the network links the clusters. [within_block_correlations()]
#'   checks that each block gathers positively correlated variables.
#' - **Mean-block models** (`model = "mean"`) group the variables that respond
#'   in the same way to the covariates, `mu_i = C B' X_i`. `coef()` gives one
#'   profile per cluster (d x q), `sigma()` the p x p residual covariance,
#'   and the network links the variables. The shape of that covariance is
#'   set by `noise_covariance` in [NB_control()].
#'
#' With `zero_inflation = TRUE`, both families add a probability of
#' structural zero for every entry of Y, estimated once by logistic
#' regressions on the design `X0` of [NormalBlockData]. The zero-inflated
#' mean-block models have a diagonal or spherical residual covariance, and
#' no penalty.
#'
#' @section Classes and fields:
#' A model is an R6 object. Its class is named after the family, whether the
#' clustering was given (`KnownClusters`) or inferred (`UnknownClusters`), and
#' a `ZI` prefix for zero-inflated models, e.g.
#' `ZINormalBlockVarUnknownClusters`. All of them inherit from
#' `NormalBlockBase`, and from `NormalBlockVarBase` or `NormalBlockMeanBase`.
#' Use `inherits()` to test them; the generators are not exported.
#'
#' The functions above cover the usual needs. The fields of the object remain
#' readable with `$`, among which:
#' - `model_par`: the estimated parameters, on the scale of the fit (`B`,
#'   `Omega`, plus `dm1` for the variance-block family, `alpha` when the
#'   clustering is inferred, `B0` and `kappa` when the model is zero-inflated);
#' - `var_par` (unknown clustering) or `posterior_par` (known clustering of the
#'   variance-block family): the parameters of the posterior distribution;
#' - `objective`: the objective along the iterations of the algorithm;
#' - `elements_per_cluster`: the names of the variables of each cluster;
#' - `data`: the [NormalBlockData] object the model was fitted on.
#'
#' @param object an R object.
#' @return `isNB()`: `TRUE` if `object` is a Normal-Block model, `FALSE`
#' otherwise.
#' @seealso [normal_block_collections] for the collections of models,
#' [normal_block()] to fit them.
#' @examples
#' ex   <- generate_normal_block_var_data(n = 50, p = 20, d = 1, q = 3)
#' data <- NormalBlockData$new(ex$Y, ex$X)
#' model <- normal_block(data, blocks = 3, control = NB_control(verbose = FALSE))
#' isNB(model)
#' n_clusters(model)
#' cluster_sizes(model)
#' criteria(model)
#' head(coef(model)[, 1:5])
#' ## the zero-inflation probabilities of a zero-inflated model
#' Y <- ex$Y; Y[runif(length(Y)) < 0.2] <- 0
#' zi_model <- normal_block(NormalBlockData$new(Y, ex$X), blocks = 3,
#'                          zero_inflation = TRUE, control = NB_control(verbose = FALSE))
#' range(zi_model$model_par$kappa)
#' @name normal_block_models
NULL

#' @rdname normal_block_models
#' @export
isNB <- function(object) inherits(object, "NormalBlockBase")

#' Collections of Normal-Block Models
#'
#' A collection is what [normal_block()] returns when `blocks` is a range of
#' numbers of clusters, `sparsity = TRUE`, or both. It holds one model per
#' value explored ([normal_block_models]) and their criteria. A model is then
#' selected in the collection, by a criterion or by hand.
#'
#' @section The three kinds of collections:
#' | Arguments of [normal_block()]               | Collection over                      | [pick_model()] takes |
#' |:--------------------------------------------|:-------------------------------------|:---------------------|
#' | `blocks = 2:6`                              | the number of clusters q             | `q`                  |
#' | `blocks` a clustering or a number, `sparsity = TRUE` | a path of penalties on the network | `sparsity`  |
#' | `blocks = 2:6, sparsity = TRUE`             | both: one path of penalties per q    | `q`, and `sparsity`  |
#'
#' @section Exploring a collection:
#' - **Selection:** [best_model()] by a criterion, [pick_model()] for given
#'   values; [plot()][collection_methods] draws the criteria along the
#'   collection.
#' - **One value per model:** [n_clusters()], [n_edges()], [clustering()],
#'   [criteria()], [logLik()][collection_methods], [BIC()][collection_methods].
#' - **Display:** [print()][collection_methods],
#'   [summary()][collection_methods].
#'
#' The criteria differ by kind. A collection over q is selected by ICL (the
#' default), BIC, EBIC or the deviance, and can be improved by [refine()],
#' which tries to split and merge clusters between neighbouring values of q;
#' [normal_block()] calls it by default. A path of penalties is selected by
#' BIC (the default), EBIC, ICL or StARS, the latter after
#' [stability_selection()]. A collection over both is selected by ICL (the
#' default), BIC or EBIC.
#'
#' @section Classes and fields:
#' A collection is an R6 object, of class
#' `NormalBlock{Var,Mean}Collection{Clusters,Sparsity,ClustersSparsity}`, which
#' inherits from `NormalBlockCollection`. Its fields remain readable with `$`,
#' among which `models` (the list of models, or of paths of penalties for a
#' collection over both), `q_list` and `sparsity` (the values explored),
#' `deviance_violations` (the values of q whose deviance exceeds that of the
#' previous q, a sign of a poor local optimum), and `stability` once
#' [stability_selection()] has run.
#'
#' @seealso [normal_block_cv()] to select q by cross-validation,
#' [normal_block()] to fit the collections.
#' @examples
#' ex   <- generate_normal_block_var_data(n = 50, p = 20, d = 1, q = 3)
#' data <- NormalBlockData$new(ex$Y, ex$X)
#' fits <- normal_block(data, blocks = 2:5, control = NB_control(verbose = FALSE))
#' criteria(fits)
#' n_clusters(best_model(fits, "BIC"))
#' pick_model(fits, q = 3)
#' @name normal_block_collections
NULL
