# Plot a Sequential Fit

Crosses the partitions of the two stages: the number of variables in
each pair of a mean-block cluster and a variance-block cluster.
Unrelated partitions spread each row over all the columns.

## Usage

``` r
# S3 method for class 'normal_block_sequential'
plot(x, ...)
```

## Arguments

- x:

  an object of class `normal_block_sequential`

- ...:

  not used, only here for S3 compatibility

## Value

Invisibly returns the
[ggplot2::ggplot](https://ggplot2.tidyverse.org/reference/ggplot.html)
object; called for its side effect of plotting.

## Examples

``` r
ex   <- generate_normal_block_mean_data(n = 80, p = 20, d = 1, q = 3)
data <- NormalBlockData$new(ex$Y, ex$X)
fit  <- normal_block_sequential(data, blocks_mean = 3, blocks_var = 2)
plot(fit)
```
