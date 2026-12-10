# Collection of Normal-Block-Mean Models over Cluster Counts and Sparsity Levels

R6 class for a collection of mean-block models
([NormalBlockMeanBase](https://jchiquet.github.io/normalblockr/reference/NormalBlockMeanBase.md))
over both a range of cluster counts (q) and a sparsity path, i.e. one
[NormalBlockMeanCollectionSparsity](https://jchiquet.github.io/normalblockr/reference/NormalBlockMeanCollectionSparsity.md)
per q. Mirrors
[NormalBlockVarCollectionClustersSparsity](https://jchiquet.github.io/normalblockr/reference/NormalBlockVarCollectionClustersSparsity.md).

## Super classes

[`NormalBlockCollection`](https://jchiquet.github.io/normalblockr/reference/NormalBlockCollection.md)
-\>
[`NormalBlockCollectionClustersSparsity`](https://jchiquet.github.io/normalblockr/reference/NormalBlockCollectionClustersSparsity.md)
-\> `NormalBlockMeanCollectionClustersSparsity`

## Methods

### Public methods

- [`NormalBlockMeanCollectionClustersSparsity$clone()`](#method-NormalBlockMeanCollectionClustersSparsity-clone)

Inherited methods

- [`NormalBlockCollection$optimize()`](https://jchiquet.github.io/normalblockr/reference/NormalBlockCollection.html#method-optimize)
- [`NormalBlockCollection$print()`](https://jchiquet.github.io/normalblockr/reference/NormalBlockCollection.html#method-print)
- [`NormalBlockCollection$summary()`](https://jchiquet.github.io/normalblockr/reference/NormalBlockCollection.html#method-summary)
- [`NormalBlockCollectionClustersSparsity$get_best_model()`](https://jchiquet.github.io/normalblockr/reference/NormalBlockCollectionClustersSparsity.html#method-get_best_model)
- [`NormalBlockCollectionClustersSparsity$get_model()`](https://jchiquet.github.io/normalblockr/reference/NormalBlockCollectionClustersSparsity.html#method-get_model)
- [`NormalBlockCollectionClustersSparsity$initialize()`](https://jchiquet.github.io/normalblockr/reference/NormalBlockCollectionClustersSparsity.html#method-initialize)
- [`NormalBlockCollectionClustersSparsity$plot()`](https://jchiquet.github.io/normalblockr/reference/NormalBlockCollectionClustersSparsity.html#method-plot)

------------------------------------------------------------------------

### `NormalBlockMeanCollectionClustersSparsity$clone()`

The objects of this class are cloneable with this method.

#### Usage

    NormalBlockMeanCollectionClustersSparsity$clone(deep = FALSE)

#### Arguments

- `deep`:

  Whether to make a deep clone.

## Examples

``` r
ex <- generate_normal_block_mean_data(n = 60, p = 20, d = 1, q = 3)
data <- NormalBlockData$new(ex$Y, ex$X)
models <- normal_block(data, blocks = 2:4, sparsity = TRUE, model = "mean",
                       control = NB_control(n_sparsity_penalties = 4))
#> Fitting a collection of full normal-block-mean models over q and sparsity penalties 
#> 
#> DONE
plot(models, criterion = "BIC")

models$get_best_model("BIC")
#> A full normal-block-mean model with 3 unknown clusters.
#> ===========================================================================
#>  nb_param q n_edges sparsity    loglik deviance      BIC      ICL     EBIC
#>        86 3      61    0.844 -2236.571 4473.143 4832.046 4833.154 5197.526
#>  niter
#>      7
#> ===========================================================================
#> * Accessors: n_clusters(), clustering(), memberships(), cluster_sizes(),
#>     n_edges(), criteria(), latent_network(), plot_network()
#> * Methods: summary(), plot(), coef(), sigma(), fitted(), residuals(),
#>     predict(), logLik(), BIC(), nobs()
```
