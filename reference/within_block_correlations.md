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
data <- normal_block_data(ex$Y, ex$X)
model <- normal_block(data, blocks = 3, control = NB_control(verbose = FALSE))
within_block_correlations(model)
#>   block size  mean_cor   min_cor prop_negative model_cor
#> 1     1    8 0.8373893 0.7680969             0 0.7766317
#> 2     2    5 0.8832950 0.8267054             0 0.8372967
#> 3     3    7 0.8611557 0.7522365             0 0.8318704
```
