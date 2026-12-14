# Methods for a Collection of Normal-Block Models

The usual methods of stats and base R for a collection of models fitted
by
[`normal_block()`](https://jchiquet.github.io/normalblockr/reference/normal_block.md)
(see
[normal_block_collections](https://jchiquet.github.io/normalblockr/reference/normal_block_collections.md)).

## Usage

``` r
# S3 method for class 'NormalBlockCollection'
logLik(object, ...)

# S3 method for class 'NormalBlockCollection'
BIC(object, ...)

# S3 method for class 'NormalBlockCollection'
plot(x, ...)

# S3 method for class 'NormalBlockCollection'
print(x, ...)

# S3 method for class 'NormalBlockCollection'
summary(object, ...)

# S3 method for class 'summary.NormalBlockCollection'
print(x, ...)

# S3 method for class 'NormalBlockCollection'
nobs(object, ...)
```

## Arguments

- object, x:

  a collection of models fitted by
  [`normal_block()`](https://jchiquet.github.io/normalblockr/reference/normal_block.md);
  for `print.summary.NormalBlockCollection()`, the output of
  [`summary()`](https://rdrr.io/r/base/summary.html).

- ...:

  for [`plot()`](https://rdrr.io/r/graphics/plot.default.html),
  `criteria` (the criteria to plot, among `"deviance"`, `"ICL"`, `"BIC"`
  and `"EBIC"`) for a collection over q or a path of penalties, plus
  `log.x` for the latter; `criterion` (a single one) and `n_intervals`
  for a collection over both. Not used by the other methods.

## Value

- [`logLik()`](https://rdrr.io/r/stats/logLik.html),
  [`BIC()`](https://rdrr.io/r/stats/AIC.html): a vector with one value
  per model.

- [`nobs()`](https://rdrr.io/r/stats/nobs.html): a number.

- [`summary()`](https://rdrr.io/r/base/summary.html): an object of class
  `summary.NormalBlockCollection`.

- [`print()`](https://rdrr.io/r/base/print.html),
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html): `x` or the
  [ggplot2::ggplot](https://ggplot2.tidyverse.org/reference/ggplot.html)
  object, invisibly.

## Details

- [`logLik()`](https://rdrr.io/r/stats/logLik.html),
  [`BIC()`](https://rdrr.io/r/stats/AIC.html): the values of every model
  of the collection.

- [`nobs()`](https://rdrr.io/r/stats/nobs.html): the number of
  observations n, shared by its models.

- [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html): the values
  explored and the table of criteria.

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html): the criteria
  against q or the penalty, with a dashed line at the model selected by
  each; a heatmap for a collection over both.

## Examples

``` r
ex   <- generate_normal_block_var_data(n = 50, p = 20, d = 1, q = 3)
data <- NormalBlockData$new(ex$Y, ex$X)
fits <- normal_block(data, blocks = 2:5, control = NB_control(verbose = FALSE))
fits
#> A collection of diagonal normal-block-var models over q 
#> ===========================================================================
#>   4 model(s) explored
#>     q ranging from 2 to 5 
#> ===========================================================================
#> * Select a model: best_model(), pick_model()
#> * Accessors: n_clusters(), n_edges(), criteria(), clustering()
#> * Methods: summary(), plot(), logLik(), BIC(), nobs()
summary(fits)
#> A collection of diagonal normal-block-var models over q 
#> ===========================================================================
#>     q ranging from 2 to 5 
#> ===========================================================================
#>  nb_param q n_edges sparsity   loglik deviance      BIC      ICL     EBIC niter
#>        44 2       1        0 -623.597 1247.194 1418.407 1418.407 1419.793    14
#>        48 3       3        0 -484.462  968.925 1154.869 1154.869 1161.461    10
#>        53 4       6        0 -451.020  902.041 1106.629 1106.629 1123.264     7
#>        59 5      10        0 -444.078  888.155 1115.299 1115.304 1147.488    16
logLik(fits)
#> [1] -623.5970 -484.4625 -451.0203 -444.0776
BIC(fits)
#> [1] 1418.407 1154.869 1106.629 1115.299
nobs(fits)
#> [1] 50
plot(fits)

plot(fits, criteria = c("BIC", "ICL"))
```
