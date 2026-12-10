# Select a Model in a Collection

Functions equivalent to the methods of the collections returned by
[`normal_block()`](https://jchiquet.github.io/normalblockr/reference/normal_block.md):
`best_model()` selects a model by a criterion, `pick_model()` by its
number of clusters or its penalty, `refine()` runs the split and merge
search over a collection over q, and `stability_selection()` computes
the StARS stability along a sparsity path.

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

  passed to the R6 method: `stability` for `best_model(crit = "StARS")`;
  `trial_niter`, `max_candidates`, `directions`, `verbose` and
  `split_rule` for `refine()`; `subsamples` and `n_subsamples` for
  `stability_selection()`.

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

## Examples

``` r
ex   <- generate_normal_block_var_data(n = 50, p = 20, d = 1, q = 3)
data <- NormalBlockData$new(ex$Y, ex$X)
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
stability_selection(path, n_subsamples = 5)
n_edges(best_model(path, "StARS"))
#> [1] 2
```
