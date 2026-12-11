# Zero-Inflated Normal-Block-Mean Model with Unknown Clustering

R6 class for a zero-inflated Normal-Block-Mean model with a fixed number
of clusters (but unknown clustering), inferred by variational EM. Sigma
is diagonal or spherical here. See
[NormalBlockMeanBase](https://jchiquet.github.io/normalblockr/reference/NormalBlockMeanBase.md)
for why a full one is out of reach under a mask.

## Super classes

[`NormalBlockBase`](https://jchiquet.github.io/normalblockr/reference/NormalBlockBase.md)
-\>
[`NormalBlockMeanBase`](https://jchiquet.github.io/normalblockr/reference/NormalBlockMeanBase.md)
-\> `ZINormalBlockMeanUnknownClusters`

## Active bindings

- `var_par`:

  a list with the variational parameter: tau (posterior group
  probabilities)

- `model_par`:

  the parameters of
  [NormalBlockMeanBase](https://jchiquet.github.io/normalblockr/reference/NormalBlockMeanBase.md)
  (B, Omega), plus B0 (zero-inflation coefficients), kappa
  (zero-inflation probabilities) and alpha (cluster proportions)

## Methods

### Public methods

- [`ZINormalBlockMeanUnknownClusters$new()`](#method-ZINormalBlockMeanUnknownClusters-initialize)

- [`ZINormalBlockMeanUnknownClusters$clone()`](#method-ZINormalBlockMeanUnknownClusters-clone)

Inherited methods

- [`NormalBlockBase$best_of_inits()`](https://jchiquet.github.io/normalblockr/reference/NormalBlockBase.html#method-best_of_inits)
- [`NormalBlockBase$candidates_merge()`](https://jchiquet.github.io/normalblockr/reference/NormalBlockBase.html#method-candidates_merge)
- [`NormalBlockBase$candidates_split()`](https://jchiquet.github.io/normalblockr/reference/NormalBlockBase.html#method-candidates_split)
- [`NormalBlockBase$heldout_loglik()`](https://jchiquet.github.io/normalblockr/reference/NormalBlockBase.html#method-heldout_loglik)
- [`NormalBlockBase$latent_network()`](https://jchiquet.github.io/normalblockr/reference/NormalBlockBase.html#method-latent_network)
- [`NormalBlockBase$optimize()`](https://jchiquet.github.io/normalblockr/reference/NormalBlockBase.html#method-optimize)
- [`NormalBlockBase$plot()`](https://jchiquet.github.io/normalblockr/reference/NormalBlockBase.html#method-plot)
- [`NormalBlockBase$plot_loglik()`](https://jchiquet.github.io/normalblockr/reference/NormalBlockBase.html#method-plot_loglik)
- [`NormalBlockBase$plot_network()`](https://jchiquet.github.io/normalblockr/reference/NormalBlockBase.html#method-plot_network)
- [`NormalBlockBase$print()`](https://jchiquet.github.io/normalblockr/reference/NormalBlockBase.html#method-print)
- [`NormalBlockBase$update()`](https://jchiquet.github.io/normalblockr/reference/NormalBlockBase.html#method-update)
- [`NormalBlockBase$warm_start_from()`](https://jchiquet.github.io/normalblockr/reference/NormalBlockBase.html#method-warm_start_from)
- [`NormalBlockMeanBase$merge()`](https://jchiquet.github.io/normalblockr/reference/NormalBlockMeanBase.html#method-merge)
- [`NormalBlockMeanBase$predict()`](https://jchiquet.github.io/normalblockr/reference/NormalBlockMeanBase.html#method-predict)
- [`NormalBlockMeanBase$split()`](https://jchiquet.github.io/normalblockr/reference/NormalBlockMeanBase.html#method-split)

------------------------------------------------------------------------

### `ZINormalBlockMeanUnknownClusters$new()`

Create a new `ZINormalBlockMeanUnknownClusters` object.

#### Usage

    ZINormalBlockMeanUnknownClusters$new(
      data,
      q,
      sparsity = 0,
      control = NB_control(),
      zero_inflation = TRUE
    )

#### Arguments

- `data`:

  object of NormalBlockData class, with responses and design matrix

- `q`:

  number of clusters

- `sparsity`:

  unused here, kept for signature symmetry (must be 0)

- `control`:

  structured list of more specific parameters, to generate with
  NB_control

- `zero_inflation`:

  whether the model is zero-inflated: `FALSE` fits the model without
  zero-inflation on data with missing values

#### Returns

A new `ZINormalBlockMeanUnknownClusters` object

------------------------------------------------------------------------

### `ZINormalBlockMeanUnknownClusters$clone()`

The objects of this class are cloneable with this method.

#### Usage

    ZINormalBlockMeanUnknownClusters$clone(deep = FALSE)

#### Arguments

- `deep`:

  Whether to make a deep clone.

## Examples

``` r
ex <- generate_normal_block_mean_data(n = 50, p = 20, d = 1, q = 3)
Y <- ex$Y; Y[runif(length(Y)) < 0.2] <- 0
data <- NormalBlockData$new(Y, ex$X)
model <- normal_block(data, blocks = 3, model = "mean", zero_inflation = TRUE)
#> Fitting a zero-inflated diagonal normal-block-mean model with 3 unknown clusters 
#> 
#> DONE
clustering(model)
#>  [1] 3 1 1 2 2 3 1 2 3 3 1 1 3 2 2 3 1 1 1 2
```
