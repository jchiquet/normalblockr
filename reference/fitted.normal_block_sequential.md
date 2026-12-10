# Fitted Values and Residuals of a Sequential Fit

The fitted values of a sequential fit add those of the two stages: the
mean-block fit, and the variance-block fit of its residuals. The
residuals are what remains, `Y - fitted(object)`. Both are on the
original scale of Y. The residuals of the first stage alone are those of
its model, `residuals(stage(object, "mean"))`.

## Usage

``` r
# S3 method for class 'normal_block_sequential'
fitted(object, ...)

# S3 method for class 'normal_block_sequential'
residuals(object, ...)
```

## Arguments

- object:

  an object of class `normal_block_sequential`

- ...:

  not used, only here for S3 compatibility

## Value

an n x p matrix.

## Examples

``` r
ex   <- generate_normal_block_mean_data(n = 80, p = 20, d = 1, q = 3)
data <- NormalBlockData$new(ex$Y, ex$X)
fit  <- normal_block_sequential(data, blocks_mean = 3, blocks_var = 2)
head(fitted(fit)[, 1:5])
#>            [,1]      [,2]       [,3]     [,4]      [,5]
#> [1,] -0.7493164 0.6517545 -0.6453891 1.153315 -0.935744
#> [2,]  8.1074119 6.8352840  5.1474348 4.535066  5.047821
#> [3,]  7.8222789 8.4709435  4.8152102 5.937584  4.426794
#> [4,]  2.0810560 1.7353594  1.2777547 1.501984  1.187839
#> [5,]  2.8095307 1.7923237  1.7841550 1.389815  1.767990
#> [6,]  5.7937977 4.6335618  3.6738816 3.147378  3.601419
head(residuals(fit)[, 1:5])
#>            [,1]        [,2]        [,3]       [,4]       [,5]
#> [1,]  0.9342907  1.30800576 -0.99980644 -1.1591038  1.1824936
#> [2,] -1.2051958 -1.12279644  2.65594043  0.1524952  2.0936070
#> [3,]  2.4665919  0.04226234 -0.01205618  0.5033123 -1.3675792
#> [4,]  1.9896204  1.77212868 -1.27358744  0.7381332 -0.9734931
#> [5,]  0.8838269  1.04750366 -0.72968381  1.2848337  2.2688042
#> [6,]  0.5359199  1.02697039  1.03675762 -1.7154962 -1.2098369
```
