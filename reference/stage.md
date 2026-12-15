# One Stage of a Sequential Fit

Extracts the model fitted at one stage of
[`normal_block_sequential()`](https://jchiquet.github.io/normalblockr/reference/normal_block_sequential.md).

## Usage

``` r
stage(x, which = c("mean", "var"))
```

## Arguments

- x:

  a sequential fit, from
  [`normal_block_sequential()`](https://jchiquet.github.io/normalblockr/reference/normal_block_sequential.md).

- which:

  the stage: "mean" (the mean-block model, fitted first) or "var" (the
  variance-block model, fitted on its residuals).

## Value

the fitted model of that stage.

## Examples

``` r
ex   <- generate_normal_block_mean_data(n = 80, p = 20, d = 1, q = 3)
data <- normal_block_data(ex$Y, ex$X)
fit  <- normal_block_sequential(data, blocks_mean = 3, blocks_var = 2)
coef(stage(fit, "mean"))
#>      Cluster_1  Cluster_2 Cluster_3
#> [1,] 0.2578258 0.05978365 0.7035791
```
