# Create a Normal-Block Model Object

Creates, without fitting it, the model (or collection of models) that
[`normal_block()`](https://jchiquet.github.io/normalblockr/reference/normal_block.md)
would fit for the same arguments.

## Usage

``` r
get_model(
  data,
  blocks,
  sparsity = 0,
  zero_inflation = FALSE,
  control = NB_control(),
  model = c("var", "mean")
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

## Value

an R6 object: a model or a collection of models, not optimized yet.
