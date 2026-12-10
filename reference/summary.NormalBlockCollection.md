# Summarize a Collection of Normal-Block Models

Summarizes a collection of normal-block models: model type, the full
criteria table, and the range of q/sparsity explored.

## Usage

``` r
# S3 method for class 'NormalBlockCollection'
summary(object, ...)
```

## Arguments

- object:

  An object inheriting from NormalBlockCollection.

- ...:

  not used, only here for S3 compatibility

## Value

An object of class `summary.NormalBlockCollection` (a list with the
collection's `who_am_I`, `criteria`, `q_range` and `sparsity_range`),
printed with a dedicated
[`print.summary.NormalBlockCollection()`](https://jchiquet.github.io/normalblockr/reference/print.summary.NormalBlockCollection.md)
method.

## Examples

``` r
ex_data <- generate_normal_block_var_data(n = 50, p = 20, d = 1, q = 3)
data <- NormalBlockData$new(ex_data$Y, ex_data$X)
models <- normal_block(data, blocks = 2:5, control = NB_control(verbose = FALSE))
summary(models)
#> A collection of diagonal normal-block-var models over q 
#> ===========================================================================
#>     q ranging from 2 to 5 
#> ===========================================================================
#>  nb_param q n_edges sparsity   loglik deviance      BIC      ICL     EBIC niter
#>        44 2       1        0 -518.127 1036.255 1207.468 1207.468 1208.854    10
#>        48 3       3        0 -410.446  820.892 1006.837 1006.837 1013.428     9
#>        53 4       6        0 -402.283  804.565 1009.154 1009.154 1025.789    15
#>        59 5      10        0 -403.037  806.073 1033.218 1033.218 1065.406    15
```
