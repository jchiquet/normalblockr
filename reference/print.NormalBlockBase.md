# Print a Normal-Block Model

Print a short summary of a fitted normal-block model: model type,
goodness-of-fit criteria, and the functions to explore it further.

## Usage

``` r
# S3 method for class 'NormalBlockBase'
print(x, ...)
```

## Arguments

- x:

  An object of class NormalBlockBase.

- ...:

  not used, only here for S3 compatibility

## Value

Invisibly returns `x`.

## Examples

``` r
ex_data <- generate_normal_block_var_data(n = 50, p = 20, d = 1, q = 3)
data <- NormalBlockData$new(ex_data$Y, ex_data$X)
model <- normal_block(data, blocks = 3, control = NB_control(verbose = FALSE))
print(model)
#> A diagonal normal-block-var model with 3 unknown clusters.
#> ===========================================================================
#>  nb_param q n_edges sparsity   loglik deviance      BIC      ICL    EBIC niter
#>        48 3       3        0 -658.902 1317.804 1503.749 1503.749 1510.34    11
#> ===========================================================================
#> * Accessors: n_clusters(), clustering(), memberships(), cluster_sizes(),
#>     n_edges(), criteria(), latent_network(), plot_network()
#> * Methods: summary(), plot(), coef(), sigma(), fitted(), residuals(),
#>     predict(), logLik(), BIC(), nobs()
```
