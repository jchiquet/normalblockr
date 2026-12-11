# Collections of Normal-Block Models

A collection is what
[`normal_block()`](https://jchiquet.github.io/normalblockr/reference/normal_block.md)
returns for a range of numbers of clusters (`blocks = 2:6`), a path of
penalties (`sparsity = TRUE`), or both. It holds one model per value
explored
([normal_block_models](https://jchiquet.github.io/normalblockr/reference/normal_block_models.md)).

## Exploring a collection

- **Selection:**
  [`best_model()`](https://jchiquet.github.io/normalblockr/reference/model_selection.md)
  by a criterion,
  [`pick_model()`](https://jchiquet.github.io/normalblockr/reference/model_selection.md)
  by the number of clusters or the penalty,
  [`refine()`](https://jchiquet.github.io/normalblockr/reference/model_selection.md)
  and
  [`stability_selection()`](https://jchiquet.github.io/normalblockr/reference/model_selection.md)
  (see
  [model_selection](https://jchiquet.github.io/normalblockr/reference/model_selection.md)).

- **One value per model:**
  [`n_clusters()`](https://jchiquet.github.io/normalblockr/reference/accessors.md),
  [`n_edges()`](https://jchiquet.github.io/normalblockr/reference/accessors.md),
  [`clustering()`](https://jchiquet.github.io/normalblockr/reference/accessors.md),
  [`criteria()`](https://jchiquet.github.io/normalblockr/reference/accessors.md).

- **Methods** listed in
  [collection_methods](https://jchiquet.github.io/normalblockr/reference/collection_methods.md):
  [`logLik()`](https://rdrr.io/r/stats/logLik.html),
  [`BIC()`](https://rdrr.io/r/stats/AIC.html),
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

A collection is an R6 object, whose fields remain readable with `$`,
e.g. `models`, the list of its models.

## See also

[`normal_block_cv()`](https://jchiquet.github.io/normalblockr/reference/normal_block_cv.md)
to select the number of clusters by cross-validation.

## Examples

``` r
ex   <- generate_normal_block_var_data(n = 50, p = 20, d = 1, q = 3)
data <- NormalBlockData$new(ex$Y, ex$X)
fits <- normal_block(data, blocks = 2:5, control = NB_control(verbose = FALSE))
criteria(fits)
#>   nb_param q n_edges sparsity    loglik deviance      BIC      ICL     EBIC
#> 1       44 2       1        0 -758.4320 1516.864 1688.077 1688.077 1689.463
#> 2       48 3       3        0 -603.9430 1207.886 1393.830 1393.830 1400.422
#> 3       53 4       6        0 -576.9789 1153.958 1358.546 1358.562 1375.182
#> 4       59 5      10        0 -567.7183 1135.437 1362.581 1362.602 1394.770
#>   niter
#> 1     7
#> 2     5
#> 3     9
#> 4    14
pick_model(fits, q = 3)
#> A diagonal normal-block-var model with 3 unknown clusters.
#> =============================================================================
#>  nb_param q n_edges sparsity   loglik deviance     BIC     ICL     EBIC niter
#>        48 3       3        0 -603.943 1207.886 1393.83 1393.83 1400.422     5
#> =============================================================================
#> * Accessors: n_clusters(), clustering(), memberships(), cluster_sizes(),
#>     n_edges(), criteria(), latent_network(), plot_network()
#> * Methods: summary(), plot(), coef(), sigma(), fitted(), residuals(),
#>     predict(), logLik(), BIC(), nobs()
```
