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

- `criteria()`: a data frame with one row per model: log-likelihood,
  deviance, BIC, ICL, EBIC, number of parameters, q, number of edges...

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
#>   nb_param q n_edges sparsity    loglik deviance      BIC      ICL     EBIC
#> 1       44 2       1        0 -778.3893 1556.779 1727.991 1727.991 1729.378
#> 2       48 3       3        0 -626.1656 1252.331 1438.276 1438.276 1444.867
#> 3       53 4       6        0 -602.5353 1205.071 1409.659 1409.866 1426.294
#>   niter
#> 1    10
#> 2     4
#> 3    10
model <- best_model(fits, "ICL")
n_clusters(model)
#> [1] 4
clustering(model)
#>  [1] 3 2 4 4 2 1 4 2 3 3 1 3 1 3 2 2 1 2 1 4
cluster_sizes(model)
#> [1] 5 6 5 4
n_edges(model)
#> [1] 6
head(memberships(model))
#>         Cluster_1    Cluster_2    Cluster_3    Cluster_4
#> [1,] 2.220446e-16 2.220446e-16 1.000000e+00 2.220446e-16
#> [2,] 2.220446e-16 1.000000e+00 2.220446e-16 2.220446e-16
#> [3,] 6.616761e-14 2.220446e-16 2.220446e-16 1.000000e+00
#> [4,] 3.036169e-09 2.220446e-16 2.220446e-16 1.000000e+00
#> [5,] 2.220446e-16 1.000000e+00 2.220446e-16 2.220446e-16
#> [6,] 1.000000e+00 2.220446e-16 2.220446e-16 2.220446e-16
```
