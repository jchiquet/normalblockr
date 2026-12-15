# Prepare the Data of a Normal-Block Model

Gathers the responses and the covariates of a Normal-Block analysis in a
[NormalBlockData](https://jchiquet.github.io/normalblockr/reference/NormalBlockData.md)
object, the form
[`normal_block()`](https://jchiquet.github.io/normalblockr/reference/normal_block.md),
[`normal_block_cv()`](https://jchiquet.github.io/normalblockr/reference/normal_block_cv.md)
and
[`normal_block_sequential()`](https://jchiquet.github.io/normalblockr/reference/normal_block_sequential.md)
work on. These functions also accept the matrix of responses directly
(with their own `X` argument), and build this object themselves;
building it once is worth it when several analyses are run on the same
data, since the computations that do not depend on the number of
clusters (least-squares fits, zero-inflation regressions) are then
shared by all of them.

## Usage

``` r
normal_block_data(
  Y,
  X = NULL,
  X0 = NULL,
  formula = NULL,
  scale = NULL,
  zeros = NULL
)
```

## Arguments

- Y:

  the responses: a numeric n x p matrix (or a data frame of numeric
  columns), possibly with missing values (see the section "Missing
  values" of
  [NormalBlockData](https://jchiquet.github.io/normalblockr/reference/NormalBlockData.md)).

- X:

  the covariates: a numeric n x d matrix (e.g. built with
  [`stats::model.matrix()`](https://rdrr.io/r/stats/model.matrix.html)).
  `NULL` (the default) for an intercept only, i.e. no covariate effect
  beyond a mean per variable.

- X0:

  the covariates of the zero-inflation probabilities, `NULL` (the
  default) for an intercept only, i.e. one probability per variable.

- formula:

  an optional formula selecting columns of `X` (and of `X0` after a
  `|`), e.g. `~ 0 + X1 | 1`.

- scale:

  whether to rescale each column of Y by its standard deviation: `NULL`
  (the default) for the model family's own default (rescaled for the
  variance-block family, raw for the mean-block one), `TRUE` or `FALSE`
  to force it (see
  [NormalBlockData](https://jchiquet.github.io/normalblockr/reference/NormalBlockData.md)).

- zeros:

  an optional n x p 0/1 matrix of structural zeros, overriding the
  default `Y == 0`.

## Value

a
[NormalBlockData](https://jchiquet.github.io/normalblockr/reference/NormalBlockData.md)
object.

## See also

[NormalBlockData](https://jchiquet.github.io/normalblockr/reference/NormalBlockData.md)
for the fields of the object and the choice of `scale`.

## Examples

``` r
ex <- generate_normal_block_var_data(n = 50, p = 20, d = 1, q = 3)
## responses and covariates
data <- normal_block_data(ex$Y, ex$X)
data
#> Data for a normal-block model
#> ===========================================================================
#>   n = 50 observations, p = 20 variables, d = 1 covariates
#>   Y rescaled: model family default (variance-block: yes, mean-block: no) 
#>   zeros in Y: 0% 
## responses only: an intercept per variable
data0 <- normal_block_data(ex$Y)
fit <- normal_block(data0, blocks = 3, control = NB_control(verbose = FALSE))
```
