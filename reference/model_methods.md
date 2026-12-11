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

- [`BIC()`](https://rdrr.io/r/stats/AIC.html): a number.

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
#> ==============================================================================
#>  nb_param q n_edges sparsity  loglik deviance      BIC      ICL     EBIC niter
#>        48 3       3        0 -454.44   908.88 1094.824 1094.824 1101.416   108
#> ==============================================================================
#> * Accessors: n_clusters(), clustering(), memberships(), cluster_sizes(),
#>     n_edges(), criteria(), latent_network(), plot_network()
#> * Methods: summary(), plot(), coef(), sigma(), fitted(), residuals(),
#>     predict(), logLik(), BIC(), nobs()
summary(model)
#> A diagonal normal-block-var model with 3 unknown clusters.
#> ==============================================================================
#>  nb_param q n_edges sparsity  loglik deviance      BIC      ICL     EBIC niter
#>        48 3       3        0 -454.44   908.88 1094.824 1094.824 1101.416   108
#> ==============================================================================
#> * Cluster sizes: 4, 8, 8
#> * Network: 3 edge(s), density = 1
coef(model)[, 1:5]
#> [1] 1.0040827 1.0086892 1.4883831 0.6916743 0.2991995
sigma(model)
#>             Cluster_1   Cluster_2  Cluster_3
#> Cluster_1  0.29876749  0.07204813 -0.0954628
#> Cluster_2  0.07204813  0.58229840 -0.4095017
#> Cluster_3 -0.09546280 -0.40950173  0.4350933
head(fitted(model)[, 1:5])
#>          [,1]       [,2]       [,3]       [,4]       [,5]
#> [1,] 3.611705  2.7327028 14.6648174  7.6799912 0.04663543
#> [2,] 1.550101 -5.1763413  5.7738461  3.4122466 0.56308981
#> [3,] 2.674942  3.6833622  2.4646907  0.6764378 0.56899043
#> [4,] 6.074484  3.4962143  7.1642404  3.6307865 2.57839884
#> [5,] 2.753216 -0.8604597  0.5976491  0.1179390 1.40149248
#> [6,] 3.535419  6.6796424 -1.1797571 -1.5672447 1.25827137
head(residuals(model)[, 1:5])
#>              [,1]       [,2]       [,3]       [,4]        [,5]
#> [1,] -0.025303627  1.1744907 -1.2396965 -0.1875325 -0.02264756
#> [2,] -0.007326681  0.2936452  1.4298894 -0.3243118  0.48026484
#> [3,]  0.031606260 -1.8080550  0.4305853  0.4299975 -1.72511543
#> [4,]  0.016637411  0.6035596 -0.6269141  0.2299251 -0.29124169
#> [5,] -0.011787876 -0.6533226 -1.0943156  0.7888705  0.59735655
#> [6,]  0.007650956 -1.0803547  2.3473544 -1.0742540 -0.20595193
predict(model, ex$X[1:3, , drop = FALSE])[, 1:5]
#>          [,1]     [,2]     [,3]      [,4]      [,5]
#> [1,] 6.745300 6.776245 9.998767 4.6465796 2.0099839
#> [2,] 1.242137 1.247836 1.841259 0.8556609 0.3701356
#> [3,] 3.369161 3.384618 4.994212 2.3208865 1.0039523
logLik(model)
#> 'log Lik.' -454.4399 (df=48)
BIC(model)
#> [1] 1094.824
plot(model)
```
