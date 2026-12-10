# Network of a Normal-Block Model

`latent_network()` extracts the network encoded by the precision matrix
Omega, between clusters for the variance-block family, between variables
for the mean-block family; `plot_network()` draws it.

## Usage

``` r
latent_network(x, type = c("partial_cor", "support", "precision"), ...)

plot_network(x, type = c("partial_cor", "support"), ...)
```

## Arguments

- x:

  a model fitted by
  [`normal_block()`](https://jchiquet.github.io/normalblockr/reference/normal_block.md).

- type:

  the value of the edges: "partial_cor" (partial correlations, the
  default), "support" (binary edges) or, for `latent_network()`,
  "precision" (entries of Omega, on the scale of the fit).

- ...:

  for `latent_network()`, not used; for `plot_network()`, passed to the
  `plot_network()` method of the model: `output` ("igraph" or
  "corrplot"), `edge.color`, `remove.isolated`, `node.labels`, `layout`
  and `plot`.

## Value

`latent_network()`: a sparse square matrix, q x q (variance-block) or p
x p (mean-block), with named rows and columns. `plot_network()`: the
igraph object or the matrix drawn, invisibly.

## Examples

``` r
ex   <- generate_normal_block_var_data(n = 50, p = 20, d = 1, q = 3)
data <- NormalBlockData$new(ex$Y, ex$X)
model <- normal_block(data, blocks = 3, sparsity = 0.1,
                      control = NB_control(verbose = FALSE))
latent_network(model, "support")
#> 3 x 3 sparse Matrix of class "dsCMatrix"
#>           Cluster_1 Cluster_2 Cluster_3
#> Cluster_1         .         1         .
#> Cluster_2         1         .         .
#> Cluster_3         .         .         .
plot_network(model)
```
