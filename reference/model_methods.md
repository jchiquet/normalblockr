# Methods for a Normal-Block Model

The usual methods of stats and base R for a model fitted by
[`normal_block()`](https://jchiquet.github.io/normalblockr/reference/normal_block.md),
of either family (see
[normal_block_models](https://jchiquet.github.io/normalblockr/reference/normal_block_models.md)).

## Usage

``` r
# S3 method for class 'NormalBlockBase'
coef(object, ...)

# S3 method for class 'NormalBlockBase'
sigma(object, ...)

# S3 method for class 'NormalBlockBase'
fitted(object, ...)

# S3 method for class 'NormalBlockBase'
residuals(object, ...)

# S3 method for class 'NormalBlockBase'
predict(object, new_X, ...)

# S3 method for class 'NormalBlockBase'
logLik(object, ...)

# S3 method for class 'NormalBlockBase'
BIC(object, ...)

# S3 method for class 'NormalBlockBase'
print(x, ...)

# S3 method for class 'NormalBlockBase'
summary(object, ...)

# S3 method for class 'summary.NormalBlockBase'
print(x, ...)

# S3 method for class 'NormalBlockBase'
plot(x, ...)

# S3 method for class 'NormalBlockBase'
nobs(object, ...)
```

## Arguments

- object, x:

  a model fitted by
  [`normal_block()`](https://jchiquet.github.io/normalblockr/reference/normal_block.md);
  for `print.summary.NormalBlockBase()`, the output of
  [`summary()`](https://rdrr.io/r/base/summary.html).

- ...:

  not used, only here for S3 compatibility

- new_X:

  a matrix of covariates for new observations, with the columns of the
  design matrix X.

## Value

- [`coef()`](https://rdrr.io/r/stats/coef.html): a d x p
  (variance-block) or d x q (mean-block) matrix.

- [`sigma()`](https://rdrr.io/r/stats/sigma.html): a q x q
  (variance-block) or p x p (mean-block) matrix.

- [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`residuals()`](https://rdrr.io/r/stats/residuals.html),
  [`predict()`](https://rdrr.io/r/stats/predict.html): a matrix with p
  columns.

- [`logLik()`](https://rdrr.io/r/stats/logLik.html): an object of class
  `"logLik"`.

- [`BIC()`](https://rdrr.io/r/stats/AIC.html),
  [`nobs()`](https://rdrr.io/r/stats/nobs.html): a number.

- [`summary()`](https://rdrr.io/r/base/summary.html): an object of class
  `summary.NormalBlockBase`.

- [`print()`](https://rdrr.io/r/base/print.html),
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html): `x` or the
  [ggplot2::ggplot](https://ggplot2.tidyverse.org/reference/ggplot.html)
  object, invisibly.

## Details

- [`coef()`](https://rdrr.io/r/stats/coef.html): the regression
  coefficients B, one column per variable for the variance-block models
  (on the original scale of Y), one column per cluster for the
  mean-block models.

- [`sigma()`](https://rdrr.io/r/stats/sigma.html): the covariance
  `Omega^-1`, between the latent block signals for the variance-block
  models (on the scale of the fit), between the variables for the
  mean-block models.

- [`fitted()`](https://rdrr.io/r/stats/fitted.values.html): the fitted
  values on the original scale of Y, `X B + E[W] C'` for the
  variance-block models, `X B C'` for the mean-block models; the
  observed zeros of zero-inflated models are set to 0.
  [`residuals()`](https://rdrr.io/r/stats/residuals.html) returns
  `Y - fitted(object)`.

- [`predict()`](https://rdrr.io/r/stats/predict.html): the mean of Y for
  new covariates, without the latent block signals of the variance-block
  models.

- [`logLik()`](https://rdrr.io/r/stats/logLik.html): the (variational)
  log-likelihood, on the scale of the fit;
  [`heldout_loglik()`](https://jchiquet.github.io/normalblockr/reference/heldout_loglik.md)
  gives it on the original scale of Y.

- [`BIC()`](https://rdrr.io/r/stats/AIC.html): the (variational) BIC,
  whose penalty charges each group of parameters the log of the number
  of observations informing it, unlike
  [`stats::BIC()`](https://rdrr.io/r/stats/AIC.html) computed from
  [`logLik()`](https://rdrr.io/r/stats/logLik.html).

- [`nobs()`](https://rdrr.io/r/stats/nobs.html): the number of
  observations n, the rows of Y.

- [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html): the model, its
  criteria, the cluster sizes and the density of the network.

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html): the
  objective along the iterations of the algorithm.

## Examples

``` r
ex   <- generate_normal_block_var_data(n = 50, p = 20, d = 1, q = 3)
data <- NormalBlockData$new(ex$Y, ex$X)
model <- normal_block(data, blocks = 3, control = NB_control(verbose = FALSE))
model
#> A diagonal normal-block-var model with 3 unknown clusters.
#> ===============================================================================
#>  nb_param q n_edges sparsity   loglik deviance      BIC      ICL     EBIC niter
#>        48 3       3        0 -624.865 1249.731 1435.675 1435.675 1442.267    15
#> ===============================================================================
#> * Accessors: n_clusters(), clustering(), memberships(), cluster_sizes(),
#>     n_edges(), criteria(), latent_network(), plot_network()
#> * Methods: summary(), plot(), coef(), sigma(), fitted(), residuals(),
#>     predict(), logLik(), BIC(), nobs()
summary(model)
#> A diagonal normal-block-var model with 3 unknown clusters.
#> ===============================================================================
#>  nb_param q n_edges sparsity   loglik deviance      BIC      ICL     EBIC niter
#>        48 3       3        0 -624.865 1249.731 1435.675 1435.675 1442.267    15
#> ===============================================================================
#> * Cluster sizes: 4, 8, 8
#> * Network: 3 edge(s), density = 1
coef(model)[, 1:5]
#> [1] 0.2526106 1.2556347 1.2206946 0.3909012 0.4428913
sigma(model)
#>            Cluster_1  Cluster_2  Cluster_3
#> Cluster_1  0.5806928 -0.4638067 -0.3015700
#> Cluster_2 -0.4638067  0.5774559  0.2062595
#> Cluster_3 -0.3015700  0.2062595  0.2873460
head(fitted(model)[, 1:5])
#>           [,1]      [,2]      [,3]     [,4]     [,5]
#> [1,] 2.9294146 12.828641 12.407312 4.099793 4.587294
#> [2,] 1.9716483  6.257454  6.123296 2.777540 3.110492
#> [3,] 1.9120327  3.427751  3.263675 1.999650 2.137726
#> [4,] 1.4442614  4.756423  4.600202 1.865108 2.063862
#> [5,] 0.5943886  9.023297  8.857077 1.935785 2.328709
#> [6,] 3.9964208 10.111375  9.811958 4.974005 5.474190
head(residuals(model)[, 1:5])
#>            [,1]       [,2]       [,3]       [,4]        [,5]
#> [1,] -0.7669876  0.3366374 -0.6792336  0.2298041  0.51446261
#> [2,] -1.0708006 -1.6079064  1.2302717  1.6173932 -0.08587606
#> [3,]  0.2720400 -0.6286777  0.2218603 -0.6303202  0.82575533
#> [4,] -2.6240261  0.7721228  0.5012301  0.9623479 -0.22394113
#> [5,]  0.8509906  3.2129539 -0.4716758 -1.0544058  1.30727041
#> [6,]  0.6596755 -0.4820220  0.3981989  0.3457023 -0.01347285
predict(model, ex$X[1:3, , drop = FALSE])[, 1:5]
#>          [,1]      [,2]      [,3]      [,4]      [,5]
#> [1,] 2.187338 10.872455 10.569911 3.3847865 3.8349651
#> [2,] 1.503303  7.472369  7.264438 2.3262799 2.6356766
#> [3,] 0.269497  1.339571  1.302295 0.4170319 0.4724974
logLik(model)
#> 'log Lik.' -624.8655 (df=48)
BIC(model)
#> [1] 1435.675
nobs(model)
#> [1] 50
plot(model)
```
