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
#>   ARI between the two partitions: -0.004 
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
#>        25 3       0        0 -2075.268 4150.536 4266.301 4268.803 4266.301
#>  niter
#>      5
#> ==========================================================================
#> * Cluster sizes: 7, 4, 9
#> * Network: 0 edge(s), density = 0
#> 
#> Variance-block stage, fitted on the residuals of the first one
#> A diagonal normal-block-var model with 2 unknown clusters.
#> ==========================================================================
#>  nb_param q n_edges sparsity    loglik deviance      BIC      ICL     EBIC
#>        44 2       1        0 -2067.906 4135.812 4327.235 4327.237 4328.621
#>  niter
#>     18
#> ==========================================================================
#> * Cluster sizes: 11, 9
#> * Network: 1 edge(s), density = 1
#> 
#> ARI between the two partitions: -0.004 
head(fitted(fit)[, 1:5])
#>              [,1]      [,2]       [,3]       [,4]         [,5]
#> [1,]  0.249860367 0.5216253 0.06606148 0.04993111 0.0001535562
#> [2,]  0.656561357 3.0981180 0.59150506 0.57588123 0.5316831427
#> [3,]  0.509785195 2.3916310 0.46442618 0.44888344 0.4055787179
#> [4,] -0.007863854 1.5785520 0.56979058 0.55759731 0.5511868876
#> [5,] -1.186861054 1.9164764 1.56696089 1.56684639 1.6934839750
#> [6,]  0.439329078 2.1875213 0.44041623 0.42506133 0.3838255910
head(residuals(fit)[, 1:5])
#>             [,1]       [,2]         [,3]        [,4]        [,5]
#> [1,]  0.99426106 -0.9441742 -0.164335515 -0.27564969  1.18853636
#> [2,]  0.07635806  0.3039909 -0.987358395 -0.62273699 -0.09588864
#> [3,] -0.03677026  0.1529511  0.461335440 -0.01678776 -0.74036672
#> [4,] -0.19740367 -0.1673149 -0.001732243  0.20829625 -0.40959415
#> [5,] -1.88847530  0.9108520 -0.024931624  0.09214629  0.48629052
#> [6,] -0.13664738 -0.4694956  0.986638347 -0.48164106 -0.04877507
nobs(fit)
#> [1] 80
plot(fit)
```
