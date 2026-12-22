# Methods for a Sequential Mean-then-Variance Fit

The usual methods for a fit of
[`normal_block_sequential()`](https://jchiquet.github.io/normalblockr/reference/normal_block_sequential.md).
Each stage, extracted by
[`stage()`](https://jchiquet.github.io/normalblockr/reference/stage.md),
is a model
([normal_block_models](https://jchiquet.github.io/normalblockr/reference/normal_block_models.md)).

## Usage

``` r
# S3 method for class 'normal_block_sequential'
nobs(object, ...)

# S3 method for class 'normal_block_sequential'
print(x, ...)

# S3 method for class 'normal_block_sequential'
fitted(object, ...)

# S3 method for class 'normal_block_sequential'
residuals(object, ...)

# S3 method for class 'normal_block_sequential'
summary(object, ...)

# S3 method for class 'summary.normal_block_sequential'
print(x, ...)

# S3 method for class 'normal_block_sequential'
plot(x, ...)
```

## Arguments

- object, x:

  a fit of
  [`normal_block_sequential()`](https://jchiquet.github.io/normalblockr/reference/normal_block_sequential.md);
  for `print.summary.normal_block_sequential()`, the output of
  [`summary()`](https://rdrr.io/r/base/summary.html).

- ...:

  not used, only here for S3 compatibility

## Value

- [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`residuals()`](https://rdrr.io/r/stats/residuals.html): an n x p
  matrix.

- [`nobs()`](https://rdrr.io/r/stats/nobs.html): a number.

- [`summary()`](https://rdrr.io/r/base/summary.html): an object of class
  `summary.normal_block_sequential`.

- [`print()`](https://rdrr.io/r/base/print.html),
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html): `x` or the
  [ggplot2::ggplot](https://ggplot2.tidyverse.org/reference/ggplot.html)
  object, invisibly.

## Details

- [`fitted()`](https://rdrr.io/r/stats/fitted.values.html): the sum of
  the fitted values of the two stages.
  [`residuals()`](https://rdrr.io/r/stats/residuals.html) returns
  `Y - fitted(object)`; those of the first stage alone are
  `residuals(stage(object, "mean"))`.

- [`nobs()`](https://rdrr.io/r/stats/nobs.html): the number of
  observations n.

- [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html): both stages and,
  when aricode is available, the adjusted Rand index between their
  partitions.

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html): the number
  of variables in each pair of a mean-block cluster and a variance-block
  cluster.

## Examples

``` r
ex   <- generate_normal_block_mean_data(n = 80, p = 20, d = 1, q = 3)
data <- normal_block_data(ex$Y, ex$X)
fit  <- normal_block_sequential(data, blocks_mean = 3, blocks_var = 2)
fit
#> A sequential mean-then-variance normal-block fit
#> ===========================================================================
#>   mean-block stage    : 3 clusters -- diagonal normal-block-mean model with 3
#>                         unknown clusters
#>   variance-block stage: 2 clusters -- diagonal normal-block-var model with 2
#>                         unknown clusters
#>   ARI between the two partitions: -0.056 
#>   (near 0 means the two structures are unrelated, as is usual)
#> ===========================================================================
#> * Each stage: stage(x, "mean"), stage(x, "var")
#> * Both stages: n_clusters(), clustering(), cluster_sizes(), summary(), plot()
#> * Whole fit: fitted(), residuals()
summary(fit)
#> Mean-block stage
#> A diagonal normal-block-mean model with 3 unknown clusters.
#> ==========================================================================
#>  nb_param q n_edges sparsity    loglik deviance      BIC      ICL     EBIC
#>        25 3       0        0 -3245.253 6490.505 6606.271 6614.706 6606.271
#>  niter
#>     27
#> ==========================================================================
#> * Cluster sizes: 6, 7, 7
#> * Network: 0 edge(s), density = 0
#> 
#> Variance-block stage, fitted on the residuals of the first one
#> A diagonal normal-block-var model with 2 unknown clusters.
#> ==========================================================================
#>  nb_param q n_edges sparsity    loglik deviance      BIC      ICL     EBIC
#>        44 2       1        0 -2181.268 4362.535 4553.958 4553.972 4555.345
#>  niter
#>     25
#> ==========================================================================
#> * Cluster sizes: 13, 7
#> * Network: 1 edge(s), density = 1
#> 
#> ARI between the two partitions: -0.056 
head(fitted(fit)[, 1:5])
#>            [,1]      [,2]      [,3]        [,4]       [,5]
#> [1,] -0.4624044 7.0116027 6.8429318  0.83785522  0.9789480
#> [2,]  1.2465846 2.1016167 1.9943171 -1.03186740 -0.9082202
#> [3,] -0.1596124 2.8739254 2.8024969  0.01314874  0.1480918
#> [4,]  2.4048337 3.5247537 3.3300562 -1.63814222 -1.5225147
#> [5,] -1.4151093 6.9278489 6.7952908  1.38436985  1.5317522
#> [6,]  1.0008244 0.4743656 0.4248992 -1.03306933 -0.9081606
head(residuals(fit)[, 1:5])
#>            [,1]       [,2]        [,3]       [,4]       [,5]
#> [1,]  1.0571982 -1.9719870 -0.05222447  0.3218253  3.1831619
#> [2,]  2.2443944  1.7198815 -1.16922988  0.6491242 -2.7968806
#> [3,]  2.5068576 -2.0031703 -2.00598274  2.3338110 -0.6033752
#> [4,]  0.1504346  1.9021473 -0.87380003  1.0094192  0.3017527
#> [5,] -1.3617890 -0.7096896  0.11302471  1.3544120  1.8116485
#> [6,] -1.1142295  0.4688720 -1.30460892 -0.6213679  1.4210044
nobs(fit)
#> [1] 80
plot(fit)
```
