# Normal-Block Models

A single model is what
[`normal_block()`](https://jchiquet.github.io/normalblockr/reference/normal_block.md)
returns for a given clustering or number of clusters, and a single
penalty. `isNB()` tells whether an object is such a model.

## Usage

``` r
isNB(object)
```

## Arguments

- object:

  an R object.

## Value

`isNB()`: `TRUE` if `object` is a Normal-Block model.

## Exploring a model

- **Clustering:**
  [`n_clusters()`](https://jchiquet.github.io/normalblockr/reference/accessors.md),
  [`clustering()`](https://jchiquet.github.io/normalblockr/reference/accessors.md),
  [`memberships()`](https://jchiquet.github.io/normalblockr/reference/accessors.md),
  [`cluster_sizes()`](https://jchiquet.github.io/normalblockr/reference/accessors.md).

- **Network:**
  [`n_edges()`](https://jchiquet.github.io/normalblockr/reference/accessors.md),
  [`latent_network()`](https://jchiquet.github.io/normalblockr/reference/latent_network.md),
  [`plot_network()`](https://jchiquet.github.io/normalblockr/reference/latent_network.md).

- **Fit:**
  [`criteria()`](https://jchiquet.github.io/normalblockr/reference/accessors.md),
  [`heldout_loglik()`](https://jchiquet.github.io/normalblockr/reference/heldout_loglik.md),
  [`within_block_correlations()`](https://jchiquet.github.io/normalblockr/reference/within_block_correlations.md)
  (variance-block models), and the methods listed in
  [model_methods](https://jchiquet.github.io/normalblockr/reference/model_methods.md):
  [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`sigma()`](https://rdrr.io/r/stats/sigma.html),
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`residuals()`](https://rdrr.io/r/stats/residuals.html),
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`logLik()`](https://rdrr.io/r/stats/logLik.html),
  [`BIC()`](https://rdrr.io/r/stats/AIC.html),
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

For the variance-block models (`model = "var"`), the network links the
clusters; for the mean-block models (`model = "mean"`), it links the
variables.

## Classes and fields

A model is an R6 object, whose class names the family, whether the
clustering was given (`KnownClusters`) or inferred (`UnknownClusters`),
and starts with `ZI` for the models fitted on some entries of Y only.
These are the zero-inflated models, and the models fitted on data with
missing values, which reuse the zero-inflation mechanism with
`zero_inflation = FALSE` (see
[NormalBlockData](https://jchiquet.github.io/normalblockr/reference/NormalBlockData.md)).
Its fields remain readable with `$`, e.g. `model_par` (the estimated
parameters, including the zero-inflation probabilities `kappa`) and
`objective`.

## See also

[normal_block_collections](https://jchiquet.github.io/normalblockr/reference/normal_block_collections.md)

## Examples

``` r
ex   <- generate_normal_block_var_data(n = 50, p = 20, d = 1, q = 3)
data <- NormalBlockData$new(ex$Y, ex$X)
model <- normal_block(data, blocks = 3, control = NB_control(verbose = FALSE))
isNB(model)
#> [1] TRUE
n_clusters(model)
#> [1] 3
criteria(model)
#>   nb_param q n_edges sparsity    loglik deviance      BIC      ICL    EBIC
#> 1       48 3       3        0 -506.0017 1012.003 1197.948 1197.948 1204.54
#>   niter
#> 1    10
```
