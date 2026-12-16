# Methods for a Normal-Block Model

The usual methods of stats and base R for a model fitted by
[`normal_block()`](https://jchiquet.github.io/normalblockr/reference/normal_block.md),
of either family (see
[normal_block_models](https://jchiquet.github.io/normalblockr/reference/normal_block_models.md)).

## Usage

``` r
# S3 method for class 'NormalBlockBase'
coef(object, type = c("mean", "zero"), ...)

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

- type:

  for [`coef()`](https://rdrr.io/r/stats/coef.html), `"mean"` (the
  default) for the regression coefficients B, or `"zero"` for those of
  the probabilities of zero of a zero-inflated model.

- ...:

  not used, only here for S3 compatibility

- new_X:

  a matrix of covariates for new observations, with the columns of the
  design matrix X.

## Value

- [`coef()`](https://rdrr.io/r/stats/coef.html): a d x p
  (variance-block) or d x q (mean-block) matrix; with `type = "zero"`, a
  d0 x p matrix.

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
  mean-block models. With `type = "zero"`, for a zero-inflated model,
  the coefficients of the logistic regressions of the zeros on the
  zero-inflation design X0, one column per variable (see
  [`zero_probabilities()`](https://jchiquet.github.io/normalblockr/reference/zero_probabilities.md)).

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
data <- normal_block_data(ex$Y, ex$X)
model <- normal_block(data, blocks = 3, control = NB_control(verbose = FALSE))
model
#> A diagonal normal-block-var model with 3 unknown clusters.
#> ==============================================================================
#>  nb_param q n_edges sparsity   loglik deviance      BIC      ICL    EBIC niter
#>        48 3       3        0 -560.222 1120.444 1306.388 1306.388 1312.98    12
#> ==============================================================================
#> * Accessors: n_clusters(), clustering(), memberships(), cluster_sizes(),
#>     n_edges(), criteria(), latent_network(), plot_network()
#> * Methods: summary(), plot(), coef(), sigma(), fitted(), residuals(),
#>     predict(), logLik(), BIC(), nobs()
summary(model)
#> A diagonal normal-block-var model with 3 unknown clusters.
#> ==============================================================================
#>  nb_param q n_edges sparsity   loglik deviance      BIC      ICL    EBIC niter
#>        48 3       3        0 -560.222 1120.444 1306.388 1306.388 1312.98    12
#> ==============================================================================
#> * Cluster sizes: 9, 5, 6
#> * Network: 3 edge(s), density = 1
coef(model)[, 1:5]
#> [1] 0.5815556 0.7977739 0.1616973 0.6172516 0.4913899
sigma(model)
#>             Cluster_1   Cluster_2   Cluster_3
#> Cluster_1  0.56074709 -0.03547247 -0.39844332
#> Cluster_2 -0.03547247  0.36627838 -0.08182434
#> Cluster_3 -0.39844332 -0.08182434  0.48282481
head(fitted(model)[, 1:5])
#>             [,1]     [,2]       [,3]     [,4]         [,5]
#> [1,]  1.50150451 5.460763 -0.3296938 4.624144  1.216622548
#> [2,]  2.44642930 2.931444  1.3322672 2.490469  2.112583493
#> [3,]  4.52353043 7.607701  1.5519997 6.344151  3.842704638
#> [4,] -0.88037319 4.066386 -2.1591367 3.396986 -0.877326531
#> [5,]  1.13540300 4.675491 -0.7554398 3.795270  0.884699642
#> [6,]  0.03358203 3.211508 -0.4518890 2.970288 -0.003776388
head(residuals(model)[, 1:5])
#>            [,1]       [,2]       [,3]       [,4]       [,5]
#> [1,] -0.3775479 -0.1970539  1.4575324 -0.2702632 -0.7097061
#> [2,]  2.9504325  0.8704579 -3.1714929 -1.8843134 -1.2002228
#> [3,] -1.7582084 -0.3735674  0.5146933  1.1991461  0.2867037
#> [4,]  0.3372614 -0.5421969 -0.1402082  1.4714873 -0.9562919
#> [5,]  0.8002748 -0.2703387  1.0392337  0.5331255 -1.6155314
#> [6,] -0.2665589 -0.2128752  0.9573687  0.9043059  0.5446147
predict(model, ex$X[1:3, , drop = FALSE])[, 1:5]
#>          [,1]     [,2]      [,3]     [,4]     [,5]
#> [1,] 2.684069 3.681987 0.7462856 2.848817 2.267924
#> [2,] 1.414413 1.940282 0.3932672 1.501230 1.195119
#> [3,] 4.057793 5.566452 1.1282395 4.306861 3.428663
logLik(model)
#> 'log Lik.' -560.222 (df=48)
BIC(model)
#> [1] 1306.388
nobs(model)
#> [1] 50
plot(model)
```
