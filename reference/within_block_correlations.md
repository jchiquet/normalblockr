# Within-Block Correlations of a Variance-Block Model

Checks that the blocks gather positively co-varying variables, as the
variance-block model requires: compares, for each block, the empirical
correlations of the residuals `Y - XB` with those implied by the model.

## Usage

``` r
within_block_correlations(x, ...)
```

## Arguments

- x:

  a variance-block model fitted by
  [`normal_block()`](https://jchiquet.github.io/normalblockr/reference/normal_block.md).

- ...:

  not used, only here for S3 compatibility

## Value

a data frame with one row per block: `block`, `size`, the mean and
minimum of the empirical within-block correlations (`mean_cor`,
`min_cor`), the proportion of negative ones (`prop_negative`), and the
mean correlation implied by the model (`model_cor`). `NA` for blocks
with fewer than two variables.

## Examples

``` r
ex   <- generate_normal_block_var_data(n = 50, p = 20, d = 1, q = 3)
data <- NormalBlockData$new(ex$Y, ex$X)
model <- normal_block(data, blocks = 3, control = NB_control(verbose = FALSE))
within_block_correlations(model)
#>   block size  mean_cor   min_cor prop_negative model_cor
#> 1     1    7 0.8515841 0.7854689             0 0.8300644
#> 2     2   10 0.6947081 0.5708743             0 0.5928948
#> 3     3    3 0.8812851 0.8646099             0 0.6023139
```
