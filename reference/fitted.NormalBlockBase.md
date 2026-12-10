# Extract Fitted Values and Residuals

Extract the fitted values of a normal-block model, on the original scale
of Y. For the variance-block models, they include the posterior mean of
the latent block signals, `X B + E[W] C'`; for the mean-block models,
they are `X B C'` (with the posterior cluster probabilities when the
clustering is unknown). Zero-inflated models set the observed zeros to
0.

[`residuals()`](https://rdrr.io/r/stats/residuals.html) returns
`Y - fitted(object)`, on the original scale of Y.

## Usage

``` r
# S3 method for class 'NormalBlockBase'
fitted(object, ...)

# S3 method for class 'NormalBlockBase'
residuals(object, ...)
```

## Arguments

- object:

  An object of class NormalBlockBase.

- ...:

  not used, only here for S3 compatibility

## Value

An n x p matrix of fitted values, or of residuals.

## Examples

``` r
ex_data <- generate_normal_block_var_data(n = 50, p = 20, d = 1, q = 3)
data <- NormalBlockData$new(ex_data$Y, ex_data$X)
model <- normal_block(data, blocks = 3, control = NB_control(verbose = FALSE))
head(fitted(model)[, 1:5])
#>           [,1]      [,2]       [,3]       [,4]      [,5]
#> [1,] 11.638411 3.9858466  1.0226884  1.4534458 12.175954
#> [2,] 11.287650 4.5341125  2.0773758  2.5859589 13.796071
#> [3,]  1.963859 0.8081083  2.0068451  2.1888089  2.899594
#> [4,]  6.805615 1.9839373  0.2017286  0.4135287  6.112676
#> [5,]  4.046623 4.0462717  4.0809472  4.5468451 11.870119
#> [6,]  9.015104 1.5357381 -1.4841001 -1.1551624  6.670021
head(residuals(model)[, 1:5])
#>            [,1]       [,2]       [,3]       [,4]        [,5]
#> [1,] -1.1438410  1.2314225  0.1181187 -0.9605681  0.15055353
#> [2,] -1.2349935 -0.2872111  0.1447111  1.0853546  0.33556519
#> [3,]  0.5566914 -0.9396502  0.8857030  1.3280993 -1.08306367
#> [4,] -0.0749413 -0.3897948  0.8029194 -0.6530474 -0.80145517
#> [5,]  0.4603346  1.5009823  1.3093409  0.3627147 -0.07455485
#> [6,] -0.1512530 -0.5201091 -1.9370045  0.6730517  0.70202119
```
