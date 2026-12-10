# Number of Observations of a Normal-Block Fit

Number of Observations of a Normal-Block Fit

## Usage

``` r
# S3 method for class 'NormalBlockBase'
nobs(object, ...)

# S3 method for class 'NormalBlockCollection'
nobs(object, ...)

# S3 method for class 'normal_block_sequential'
nobs(object, ...)

# S3 method for class 'normal_block_cv'
nobs(object, ...)
```

## Arguments

- object:

  a model or a collection fitted by
  [`normal_block()`](https://jchiquet.github.io/normalblockr/reference/normal_block.md),
  a sequential fit
  ([`normal_block_sequential()`](https://jchiquet.github.io/normalblockr/reference/normal_block_sequential.md))
  or a cross-validation
  ([`normal_block_cv()`](https://jchiquet.github.io/normalblockr/reference/normal_block_cv.md)).

- ...:

  not used, only here for S3 compatibility

## Value

the number of observations n (rows of Y).

## Examples

``` r
ex   <- generate_normal_block_var_data(n = 50, p = 20, d = 1, q = 3)
data <- NormalBlockData$new(ex$Y, ex$X)
model <- normal_block(data, blocks = 3, control = NB_control(verbose = FALSE))
nobs(model)
#> [1] 50
```
