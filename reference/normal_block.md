# Fit Normal-Block Models

Fits a Normal-Block model, or a collection of them, by (variational) EM.
The arguments select the model: the family (`model`), whether the
clustering is known (`blocks`), whether the network is penalized
(`sparsity`) and whether Y is zero-inflated (`zero_inflation`).

## Usage

``` r
normal_block(
  data,
  blocks,
  sparsity = 0,
  zero_inflation = FALSE,
  control = NB_control(),
  model = c("var", "mean"),
  X = NULL
)
```

## Arguments

- data:

  the responses Y: a numeric n x p matrix (or a data frame of numeric
  columns), with the covariates in `X`; or a
  [NormalBlockData](https://jchiquet.github.io/normalblockr/reference/NormalBlockData.md)
  object, built by
  [`normal_block_data()`](https://jchiquet.github.io/normalblockr/reference/normal_block_data.md),
  holding both. Y may have missing values, handled by the zero-inflation
  mechanism, hence a zero-inflated class for the model (see the section
  "Missing values" of
  [NormalBlockData](https://jchiquet.github.io/normalblockr/reference/NormalBlockData.md)).

- blocks:

  the clustering of the variables: a p x q indicator matrix for a known
  clustering (e.g. `model.matrix(~ 0 + factor(labels))`), a single
  integer q for an unknown clustering into q clusters, or a vector of
  distinct integers for a collection over these values of q.

- sparsity:

  the graphical-lasso penalty on Omega: `0` (the default) for none, a
  positive number for a single penalty, or `TRUE` for a collection along
  a path of penalties (see
  [`NB_control()`](https://jchiquet.github.io/normalblockr/reference/NB_control.md)).

- zero_inflation:

  whether to model an excess of exact zeros in Y.

- control:

  a list of settings, built with
  [`NB_control()`](https://jchiquet.github.io/normalblockr/reference/NB_control.md).

- model:

  the model family: `"var"` (the default) clusters the variables by how
  they covary, and infers a network between clusters; `"mean"` clusters
  them by how they respond to the covariates, `mu_i = C B' X_i`, and
  infers a network between variables (see
  [normal_block_models](https://jchiquet.github.io/normalblockr/reference/normal_block_models.md)).
  Every combination of the other arguments is available for both
  families, except a penalty together with zero-inflation for the
  mean-block family, whose zero-inflated models have a diagonal or
  spherical Sigma.

- X:

  the covariates (a numeric n x d matrix) when `data` is a matrix of
  responses; `NULL` (the default) for an intercept only. Not used when
  `data` is a
  [NormalBlockData](https://jchiquet.github.io/normalblockr/reference/NormalBlockData.md)
  object.

## Value

a fitted model
([normal_block_models](https://jchiquet.github.io/normalblockr/reference/normal_block_models.md))
or a collection of fitted models
([normal_block_collections](https://jchiquet.github.io/normalblockr/reference/normal_block_collections.md)):
R6 objects, explored with the functions listed in these pages.

## Examples

``` r
## Variance-block models over a range of q
ex_data <- generate_normal_block_var_data(n = 100, p = 30, d = 1, q = 3)
my_normal_block <- normal_block(ex_data$Y, X = ex_data$X, blocks = 1:5)
#> Fitting a collection of diagonal normal-block-var models over q 
#>   refine(): improved 3 of 5 models
#> 
#> DONE
plot(my_normal_block)

best <- best_model(my_normal_block, "ICL")
plot(ex_data$Y, fitted(best)); abline(0, 1)

## the same with zero-inflation
ex_data_zi <- generate_normal_block_var_data(n = 50, p = 30, d = 1, q = 3,
                                             kappa = rep(0.5, 30))
my_zi_block <- normal_block(ex_data_zi$Y, X = ex_data_zi$X, blocks = 3,
                            zero_inflation = TRUE)
#> Fitting a zero-inflated diagonal normal-block-var model with 3 unknown clusters 
#> 
#> DONE
## a mean-block model (clustering in the mean rather than the covariance)
ex_mean <- generate_normal_block_mean_data(n = 50, p = 20, d = 1, q = 3)
## the data prepared once, for several fits
mean_data <- normal_block_data(ex_mean$Y, ex_mean$X)
my_mean_block <- normal_block(mean_data, blocks = 3, model = "mean")
#> Fitting a diagonal normal-block-mean model with 3 unknown clusters 
#> 
#> DONE
coef(my_mean_block)
#>       Cluster_1 Cluster_2 Cluster_3
#> [1,] 0.04955428 0.3071939 0.1499564
```
