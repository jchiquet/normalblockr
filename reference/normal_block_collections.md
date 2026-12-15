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
data <- normal_block_data(ex$Y, ex$X)
fits <- normal_block(data, blocks = 2:5, control = NB_control(verbose = FALSE))
criteria(fits)
#>   nb_param q n_edges sparsity    loglik  deviance      BIC      ICL     EBIC
#> 1       44 2       1        0 -587.7871 1175.5741 1346.787 1347.011 1348.173
#> 2       48 3       3        0 -495.5098  991.0195 1176.964 1176.964 1183.556
#> 3       53 4       6        0 -458.2619  916.5239 1121.112 1121.112 1137.748
#> 4       59 5      10        0 -440.8891  881.7782 1108.922 1108.923 1141.111
#>   niter
#> 1     8
#> 2     7
#> 3    31
#> 4    16
pick_model(fits, q = 3)
#> A diagonal normal-block-var model with 3 unknown clusters.
#> ==============================================================================
#>  nb_param q n_edges sparsity  loglik deviance      BIC      ICL     EBIC niter
#>        48 3       3        0 -495.51   991.02 1176.964 1176.964 1183.556     7
#> ==============================================================================
#> * Accessors: n_clusters(), clustering(), memberships(), cluster_sizes(),
#>     n_edges(), criteria(), latent_network(), plot_network()
#> * Methods: summary(), plot(), coef(), sigma(), fitted(), residuals(),
#>     predict(), logLik(), BIC(), nobs()
```
