# Data Container for Normal-Block Models

R6 class holding the responses and design matrix used to fit a
normal-block model.

## Missing values

Y may have missing values (`NA`), assumed missing at random. They are
handled by the mechanism of the zero-inflated models, which fit the
Gaussian part of the model on some entries of Y only: the missing
entries are left out as the zeros are. A model fitted on such data is
thus an object of a zero-inflated class (`ZINormalBlock...`), with
`zero_inflation = FALSE` and no zero-inflation probabilities unless
`zero_inflation = TRUE` is asked for.
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html) predicts the
missing entries from the observed entries of their row. As for the
zero-inflated models, a mean-block model then has a diagonal or
spherical residual covariance, and no penalty. Rows of Y without any
observed value are dropped, with a warning. The penalties of the
criteria count the observed entries only (see the `penalty_terms` field
of the models).

## Rescaling Y (`scale`)

Each column of Y can be divided by its own standard deviation before
fitting. `scale = NULL` (the default) leaves the choice to the model
family, resolved when a model is fitted: rescaled for variance-block
models, raw for mean-block ones; `TRUE` or `FALSE` forces it for both.
Columns are never centered: the model's own intercept already absorbs
each variable's mean. The standard deviations are those of the entries
the Gaussian part of the model sees: the observed entries, without the
zeros for a zero-inflated model.

The two families need opposite defaults. A variance-block model loads
every variable of a block on the same latent signal with the same
weight, while on real data the variables of a block may carry that
signal with different amplitudes; rescaling evens them out. A mean-block
model shares a mean profile within a block, which a division by
variable-specific standard deviations would break.

The resulting `B`, `Omega` and clustering are properties of the data the
model was fitted on; with rescaled data, use
[`coef()`](https://rdrr.io/r/stats/coef.html), the `$dm1_original` field
and [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) for
quantities in Y's original units (a shared block covariance has no
unique original-scale counterpart, since the scaling factors differ
within a block).

## Public fields

- `Y`:

  the matrix of responses (rescaled column-wise if `scale = TRUE`)

- `Y_scale`:

  the per-column standard deviation Y was divided by (all 1's if Y was
  not rescaled)

- `scale`:

  the `scale` argument as given: `TRUE`, `FALSE`, or `NULL` for the
  family default (see `for_family()`)

- `X`:

  the matrix of covariates

- `X0`:

  the matrix of zero-inflation covariates, if applicable

- `formula`:

  describes the relationship between Y and X, and X0 if applicable,
  useful if not all of X's or X0's covariates should be used, should be
  formatted ~ X1 + X2... \| Z1 + Z2... with the Normal formula before
  the \| and the ZI formula after the \|

- `n`:

  sample size

- `d`:

  number of covariates

- `d0`:

  number of zero-inflation covariates, if applicable

- `p`:

  number of variables

- `XtX`:

  useful for inference in some cases

- `XtXm1`:

  inverse of XtX, useful for inference

- `XtY`:

  useful for inference

- `npY`:

  total number of non zeros in Y

- `nY`:

  total number of non zeros for each column/variable in Y

- `zeros`:

  where are the observed zeros in Y

- `zeros_bar`:

  where are the observed non-zeros in Y

- `missing`:

  where are the missing values in Y

- `zero_inflation`:

  whether the standard deviations of a rescaled Y leave the zeros out,
  as the Gaussian part of a zero-inflated model does

## Active bindings

- `Y_original`:

  the matrix of responses as given, before any rescaling

- `has_missing`:

  whether Y has missing values

- `n_observed`:

  the number of observed (non-missing) entries of each variable, zeros
  included

## Methods

### Public methods

- [`NormalBlockData$new()`](#method-NormalBlockData-initialize)

- [`NormalBlockData$for_family()`](#method-NormalBlockData-for_family)

- [`NormalBlockData$subset()`](#method-NormalBlockData-subset)

- [`NormalBlockData$print()`](#method-NormalBlockData-print)

- [`NormalBlockData$is_masked()`](#method-NormalBlockData-is_masked)

- [`NormalBlockData$ols_fit()`](#method-NormalBlockData-ols_fit)

- [`NormalBlockData$gaussian_mask()`](#method-NormalBlockData-gaussian_mask)

- [`NormalBlockData$masked_fit()`](#method-NormalBlockData-masked_fit)

- [`NormalBlockData$zi_ols_fit()`](#method-NormalBlockData-zi_ols_fit)

- [`NormalBlockData$zi_fit()`](#method-NormalBlockData-zi_fit)

- [`NormalBlockData$clone()`](#method-NormalBlockData-clone)

------------------------------------------------------------------------

### `NormalBlockData$new()`

Create a new `NormalBlockData` object.

#### Usage

    NormalBlockData$new(
      Y,
      X,
      X0 = NULL,
      formula = NULL,
      scale = NULL,
      zeros = NULL,
      check_constant = TRUE,
      zero_inflation = FALSE
    )

#### Arguments

- `Y`:

  the matrix of responses (called Y in the model), or a data frame of
  numeric columns, possibly with missing values (see the section
  "Missing values").

- `X`:

  design matrix (called X in the model), or a data frame of numeric
  columns, without missing values.

- `X0`:

  zero-inflation design matrix, if applicable.

- `formula`:

  describes the relationship between Y and X, useful if not all of X's
  covariates should be used.

- `scale`:

  whether to rescale each column of Y by its own standard deviation (no
  centering): `NULL` (default) for the model family's default, see the
  section "Rescaling Y" below and `for_family()`.

- `zeros`:

  an optional 0/1 matrix of structural zeros, overriding the default
  `Y == 0`.

- `check_constant`:

  whether to refuse constant columns of Y, which carry no information to
  cluster on. `FALSE` for data only used to evaluate a fitted model (see
  [`heldout_loglik()`](https://jchiquet.github.io/normalblockr/reference/heldout_loglik.md)).

- `zero_inflation`:

  whether the data are rescaled for a zero-inflated model, whose
  Gaussian part leaves the zeros out: the standard deviations of `scale`
  then leave them out as well. Set by `for_family()`, not meant to be
  set by the end user.

------------------------------------------------------------------------

### `NormalBlockData$for_family()`

The data a model of the given family is fitted on. With `scale = NULL`,
the family decides: unscaled for the mean-block family, rescaled for the
variance-block family. Rescaled data are divided by the standard
deviations of the entries the Gaussian part of the model sees, which
leave the zeros out for a zero-inflated model. The object itself when it
already fits these needs, otherwise a copy, built once and shared by
every model fitted on it.

#### Usage

    NormalBlockData$for_family(model = c("var", "mean"), zero_inflation = FALSE)

#### Arguments

- `model`:

  the model family, `"var"` or `"mean"`

- `zero_inflation`:

  whether the model is zero-inflated

#### Returns

a `NormalBlockData` object

------------------------------------------------------------------------

### `NormalBlockData$subset()`

The data restricted to some observations, with the same covariates,
formula, zeros and scale request (a rescaled Y is rescaled again on
these rows).

#### Usage

    NormalBlockData$subset(rows, check_constant = TRUE)

#### Arguments

- `rows`:

  the observations to keep (indices or a logical vector)

- `check_constant`:

  as in `new()`

#### Returns

a `NormalBlockData` object

------------------------------------------------------------------------

### `NormalBlockData$print()`

Prints the dimensions of the data, the covariates, the rescaling
requested for Y and the proportions of zeros and missing values in Y.

#### Usage

    NormalBlockData$print()

------------------------------------------------------------------------

### `NormalBlockData$is_masked()`

Whether a model on these data is fitted with a mask on Y: zero-inflated,
or with missing values.

#### Usage

    NormalBlockData$is_masked(zero_inflation = FALSE)

#### Arguments

- `zero_inflation`:

  whether the model is zero-inflated

#### Returns

`TRUE` or `FALSE`

------------------------------------------------------------------------

### `NormalBlockData$ols_fit()`

Ordinary-least-squares fit of Y on X, with its residuals and their
covariance. Computed once and memoized.

#### Usage

    NormalBlockData$ols_fit()

#### Returns

a list with `B` (d x p), `R` (n x p residuals) and `Sigma` (p x p
residual covariance)

------------------------------------------------------------------------

### `NormalBlockData$gaussian_mask()`

The entries of Y seen by the Gaussian part of a model: the observed
entries, except the zeros of a zero-inflated model.

#### Usage

    NormalBlockData$gaussian_mask(zero_inflation)

#### Arguments

- `zero_inflation`:

  whether the model is zero-inflated

#### Returns

an n x p 0/1 matrix

------------------------------------------------------------------------

### `NormalBlockData$masked_fit()`

Masked counterpart of `ols_fit()`: a per-variable weighted least-squares
fit of B on the entries of `gaussian_mask()`, with its inverse residual
variances and residuals (see `zi_weighted_fit()`). Computed once and
memoized.

#### Usage

    NormalBlockData$masked_fit(zero_inflation)

#### Arguments

- `zero_inflation`:

  whether the model is zero-inflated

#### Returns

a list with `B` (d x p), `dm1` (p) and `R` (n x p masked residuals)

------------------------------------------------------------------------

### `NormalBlockData$zi_ols_fit()`

`masked_fit()` of a zero-inflated model.

#### Usage

    NormalBlockData$zi_ols_fit()

#### Returns

see `masked_fit()`

------------------------------------------------------------------------

### `NormalBlockData$zi_fit()`

Zero-inflation component: `p` independent logistic regressions of each
variable's zero pattern on `X0`, and the fixed contribution they make to
the log-likelihood. The (V)EM never revisits these, so they are a
property of the data rather than of a model.

#### Usage

    NormalBlockData$zi_fit()

#### Returns

a list with `B0` (d0 x p), `kappa` (n x p zero-inflation probabilities)
and `ZI_cond_mean` (a scalar)

------------------------------------------------------------------------

### `NormalBlockData$clone()`

The objects of this class are cloneable with this method.

#### Usage

    NormalBlockData$clone(deep = FALSE)

#### Arguments

- `deep`:

  Whether to make a deep clone.

## Examples

``` r
ex <- generate_normal_block_var_data(n = 50, p = 20, d = 1, q = 3)
data <- NormalBlockData$new(ex$Y, ex$X)
c(n = data$n, p = data$p, d = data$d)
#>  n  p  d 
#> 50 20  1 
```
