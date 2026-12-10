# Accessors to Normal-Block Models and Collections

Extract the main quantities of a fitted model, of a collection of
models, of a sequential fit
([`normal_block_sequential()`](https://jchiquet.github.io/normalblockr/reference/normal_block_sequential.md))
or of a cross-validation
([`normal_block_cv()`](https://jchiquet.github.io/normalblockr/reference/normal_block_cv.md)),
without reaching into the fields of the objects.

## Usage

``` r
n_clusters(x, ...)

clustering(x, ...)

memberships(x, ...)

cluster_sizes(x, ...)

n_edges(x, ...)

criteria(x, ...)
```

## Arguments

- x:

  a model or a collection fitted by
  [`normal_block()`](https://jchiquet.github.io/normalblockr/reference/normal_block.md);
  for `n_clusters()`, `clustering()` and `cluster_sizes()`, also a
  sequential fit, and for `n_clusters()` a cross-validation.

- ...:

  not used, only here for S3 compatibility

## Value

- `n_clusters()`: the number of clusters q of a model; for a collection,
  the q of each of its models; for a sequential fit, the q of each stage
  (`mean`, `var`); for a cross-validation, the q selected by the
  one-standard-error rule.

- `clustering()`: the cluster of each variable, named after the columns
  of Y (the most probable one when the clustering is estimated); for a
  collection, a list with the clustering of each model; for a sequential
  fit, a list with that of each stage.

- `memberships()`: the p x q matrix of cluster memberships, indicators
  for a known clustering, posterior probabilities otherwise.

- `cluster_sizes()`: the number of variables in each cluster; for a
  sequential fit, a list with those of each stage.

- `n_edges()`: the number of edges of the network, between clusters
  (variance-block) or between variables (mean-block); for a collection,
  that of each model.

- `criteria()`: a data frame with one row per model: number of
  parameters, q, number of edges, penalty, log-likelihood, deviance,
  BIC, ICL, EBIC and number of iterations (plus the StARS stability
  along a sparsity path).

## See also

[`best_model()`](https://jchiquet.github.io/normalblockr/reference/model_selection.md)
and
[`pick_model()`](https://jchiquet.github.io/normalblockr/reference/model_selection.md)
to extract a model from a collection,
[`latent_network()`](https://jchiquet.github.io/normalblockr/reference/latent_network.md)
for the network itself.

## Examples

``` r
ex   <- generate_normal_block_var_data(n = 50, p = 20, d = 1, q = 3)
data <- NormalBlockData$new(ex$Y, ex$X)
fits <- normal_block(data, blocks = 2:4, control = NB_control(verbose = FALSE))
n_clusters(fits)
#> [1] 2 3 4
criteria(fits)
#>   nb_param q n_edges sparsity    loglik  deviance      BIC      ICL     EBIC
#> 1       44 2       1        0 -623.3355 1246.6709 1417.884 1417.884 1419.270
#> 2       48 3       3        0 -509.5075 1019.0151 1204.960 1204.960 1211.551
#> 3       53 4       6        0 -477.8280  955.6561 1160.244 1160.244 1176.880
#>   niter
#> 1     6
#> 2     7
#> 3    14
model <- best_model(fits, "ICL")
n_clusters(model)
#> [1] 4
clustering(model)
#>  [1] 3 4 4 2 2 3 4 1 1 1 4 2 4 3 2 1 1 4 1 4
cluster_sizes(model)
#> [1] 6 4 3 7
n_edges(model)
#> [1] 6
head(memberships(model))
#>         Cluster_1    Cluster_2    Cluster_3    Cluster_4
#> [1,] 7.383078e-10 2.220446e-16 1.000000e+00 2.220446e-16
#> [2,] 2.220446e-16 2.220446e-16 2.220446e-16 1.000000e+00
#> [3,] 1.533884e-13 2.220446e-16 2.220446e-16 1.000000e+00
#> [4,] 2.220446e-16 1.000000e+00 2.220446e-16 2.220446e-16
#> [5,] 2.220446e-16 1.000000e+00 2.220446e-16 2.220446e-16
#> [6,] 2.220446e-16 2.220446e-16 1.000000e+00 2.220446e-16
```
