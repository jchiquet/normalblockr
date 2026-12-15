# Select a Model in a Collection

`best_model()` selects a model of a collection by a criterion,
`pick_model()` by its number of clusters or its penalty. `refine()` and
`stability_selection()` improve a collection over q and a sparsity path.

## Usage

``` r
best_model(x, crit, ...)

pick_model(x, q = NULL, sparsity = NULL)

refine(x, ...)

stability_selection(x, ...)
```

## Arguments

- x:

  a collection of models, fitted by
  [`normal_block()`](https://jchiquet.github.io/normalblockr/reference/normal_block.md).

- crit:

  the selection criterion: "ICL" (the default for a collection over q,
  or over q and the penalty), "BIC" (the default along a sparsity path),
  "EBIC", "deviance" (collection over q only) or "StARS" (sparsity path
  only, see `stability_selection()`).

- ...:

  further arguments, passed to the R6 method:

  - `best_model()`: `stability`, the stability required by StARS (0.9 by
    default);

  - `refine()`: `trial_niter`, the number of iterations of the brief
    optimization of each candidate; `max_candidates`, the number of
    pairs of clusters tried for a merge; `directions`, `"split"`,
    `"merge"` or both; `split_rule`, `"kmeans"` or `"noise"`; `verbose`;

  - `stability_selection()`: `n_subsamples`, the number of subsamples
    (10 by default), or `subsamples`, a list of vectors of observation
    indices.

- q:

  the number of clusters of the model, for a collection over q, or over
  q and the penalty.

- sparsity:

  the penalty of the model, for a collection along a sparsity path, or
  over q and the penalty; the closest penalty of the path when it is not
  on it. With a collection over q and the penalty, leaving it out gives
  the whole sparsity path at that q.

## Value

- `best_model()`, `pick_model()`: a fitted model (or, for `pick_model()`
  without `sparsity` on a collection over q and the penalty, a sparsity
  path). `best_model()` returns a copy, `pick_model()` the model of the
  collection itself.

- `refine()`, `stability_selection()`: the collection, invisibly. Both
  modify the collection in place (R6 objects are references), so that
  `refine(fits)` and `fits <- refine(fits)` are equivalent.

## Details

`refine()` seeds each model of a collection over q from its neighbours,
by splitting a cluster of the model with q - 1 clusters and merging two
clusters of the model with q + 1. A candidate replaces the model only if
it lowers the deviance.
[`normal_block()`](https://jchiquet.github.io/normalblockr/reference/normal_block.md)
calls it by default.

`stability_selection()` refits a sparsity path on subsamples of the
observations, with the clustering held fixed (StARS, Liu et al., 2010).
The subsamples keep every category of a categorical design, and every
variable varies in them. `best_model(x, "StARS")` then returns the model
with the smallest penalty whose network is stable enough, and runs
`stability_selection()` first if needed.

## References

Liu, H., Roeder, K. and Wasserman, L. (2010). Stability approach to
regularization selection (StARS) for high dimensional graphical models.
*Advances in Neural Information Processing Systems*, 23.

## Examples

``` r
ex   <- generate_normal_block_var_data(n = 50, p = 20, d = 1, q = 3)
data <- normal_block_data(ex$Y, ex$X)
fits <- normal_block(data, blocks = 2:4,
                     control = NB_control(verbose = FALSE, refine = FALSE))
refine(fits)
n_clusters(best_model(fits, "BIC"))
#> [1] 4
n_clusters(pick_model(fits, q = 2))
#> [1] 2
## a sparsity path
path <- normal_block(data, blocks = 3, sparsity = TRUE,
                     control = NB_control(verbose = FALSE, n_sparsity_penalties = 5))
#> Warning: diagonal normal-block-var model with 3 unknown clusters: (V)EM stopped at the niter cap (500) without reaching the convergence threshold (last relative increment = 1.64e-07, threshold = 1.0e-07). Consider raising `niter` in NB_control(), especially with many clusters -- see plot_loglik() to check.
stability_selection(path, n_subsamples = 5)
n_edges(best_model(path, "StARS"))
#> [1] 2
```
