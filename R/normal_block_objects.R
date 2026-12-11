## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##  USER DOCUMENTATION OF THE FITTED OBJECTS ###########
## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

## The R6 classes have internal pages, for developers. These two pages
## describe what a user does with the objects returned by normal_block().

#' Normal-Block Models
#'
#' A single model is what [normal_block()] returns for a given clustering or
#' number of clusters, and a single penalty. `isNB()` tells whether an object
#' is such a model.
#'
#' @section Exploring a model:
#' - **Clustering:** [n_clusters()], [clustering()], [memberships()],
#'   [cluster_sizes()].
#' - **Network:** [n_edges()], [latent_network()], [plot_network()].
#' - **Fit:** [criteria()], [heldout_loglik()],
#'   [within_block_correlations()] (variance-block models), and the methods
#'   listed in [model_methods]: `coef()`, `sigma()`, `fitted()`,
#'   `residuals()`, `predict()`, `logLik()`, `BIC()`, `summary()`, `plot()`.
#'
#' For the variance-block models (`model = "var"`), the network links the
#' clusters; for the mean-block models (`model = "mean"`), it links the
#' variables.
#'
#' @section Classes and fields:
#' A model is an R6 object, whose class names the family, whether the
#' clustering was given (`KnownClusters`) or inferred (`UnknownClusters`), and
#' starts with `ZI` for the models fitted on some entries of Y only. These are
#' the zero-inflated models, and the models fitted on data with missing
#' values, which reuse the zero-inflation mechanism with
#' `zero_inflation = FALSE` (see [NormalBlockData]). Its fields remain readable with `$`, e.g. `model_par`
#' (the estimated parameters, including the zero-inflation probabilities
#' `kappa`) and `objective`.
#'
#' @param object an R object.
#' @return `isNB()`: `TRUE` if `object` is a Normal-Block model.
#' @seealso [normal_block_collections]
#' @examples
#' ex   <- generate_normal_block_var_data(n = 50, p = 20, d = 1, q = 3)
#' data <- NormalBlockData$new(ex$Y, ex$X)
#' model <- normal_block(data, blocks = 3, control = NB_control(verbose = FALSE))
#' isNB(model)
#' n_clusters(model)
#' criteria(model)
#' @name normal_block_models
NULL

#' @rdname normal_block_models
#' @export
isNB <- function(object) inherits(object, "NormalBlockBase")

#' Collections of Normal-Block Models
#'
#' A collection is what [normal_block()] returns for a range of numbers of
#' clusters (`blocks = 2:6`), a path of penalties (`sparsity = TRUE`), or
#' both. It holds one model per value explored ([normal_block_models]).
#'
#' @section Exploring a collection:
#' - **Selection:** [best_model()] by a criterion, [pick_model()] by the
#'   number of clusters or the penalty, [refine()] and
#'   [stability_selection()] (see [model_selection]).
#' - **One value per model:** [n_clusters()], [n_edges()], [clustering()],
#'   [criteria()].
#' - **Methods** listed in [collection_methods]: `logLik()`, `BIC()`,
#'   `summary()`, `plot()`.
#'
#' A collection is an R6 object, whose fields remain readable with `$`, e.g.
#' `models`, the list of its models.
#'
#' @seealso [normal_block_cv()] to select the number of clusters by
#' cross-validation.
#' @examples
#' ex   <- generate_normal_block_var_data(n = 50, p = 20, d = 1, q = 3)
#' data <- NormalBlockData$new(ex$Y, ex$X)
#' fits <- normal_block(data, blocks = 2:5, control = NB_control(verbose = FALSE))
#' criteria(fits)
#' pick_model(fits, q = 3)
#' @name normal_block_collections
NULL
