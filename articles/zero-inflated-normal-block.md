# Zero-inflated Normal-Block models (variance clustering): a worked example with fish biomass data

## Preliminaries

This vignette walks through an analysis of positive data with zeros,
using the zero-inflated variant of the Normal-Block model on the `onema`
dataset shipped with the package (see
[`?onema`](https://jchiquet.github.io/normalblockr/reference/onema.md)).
The data give the biomass of fish species, summed per sampling station,
together with environmental covariates. The `normal-block` vignette
([`vignette("normal-block")`](https://jchiquet.github.io/normalblockr/articles/normal-block.md))
introduces the Normal-Block model on simulated data; this one focuses on
what changes with zeros, and on what the zero-inflated model does and
does not say about them.

## Mathematical background

### The Normal-Block model

The Normal-Block model is a Gaussian latent-variable model for a table
of observations $`Y \in \mathbb{R}^{n \times p}`$ (here, $`n`$ stations
and $`p`$ species), possibly after correcting for covariates
$`X \in \mathbb{R}^{n \times d}`$ (here, water temperature).
Conditionally on $`q`$ latent factors $`W_i \in \mathbb{R}^q`$, one per
cluster of variables,

``` math
\begin{aligned}
\text{latent space:} \quad & W_i \sim \mathcal{N}(0, \Omega^{-1}) \\
\text{observation space:} \quad & Y_i \mid W_i \sim \mathcal{N}(C W_i + B^\top X_i,\ D).
\end{aligned}
```

$`C \in \{0,1\}^{p \times q}`$ assigns every variable to one of the
$`q`$ clusters. It is either given or, as in this vignette, inferred
jointly with the other parameters. $`D`$ is the diagonal residual
covariance of the variables. Two variables of the same cluster share the
same latent factor, so that their covariance is $`(\Omega^{-1})_{kk}`$,
a single value for the whole cluster. $`\Omega`$, the precision matrix
of the latent factors, is the network *between clusters* that
[`plot_network()`](https://jchiquet.github.io/normalblockr/reference/latent_network.md)
displays (Tous and Chiquet 2026).

### Zero-inflation, a two-part model

The zero-inflated variant adds a layer of zeros, independent of the
latent factors:

``` math
\begin{aligned}
\text{zero layer:} \quad & Z_{ij} \sim \mathcal{B}(\kappa_{ij}) \\
\text{observation space:} \quad & Y_{ij} \mid Z_{ij}, W_i = 0 \ \text{ if } Z_{ij} = 1, \quad \text{and } \mathcal{N}\big((C W_i + B^\top X_i)_j,\ D_{jj}\big) \ \text{ otherwise}.
\end{aligned}
```

A Gaussian distribution never produces an exact zero, so that every
observed zero comes from the zero layer, and every non-zero entry from
the Gaussian part. The likelihood then splits into two independent
parts:

- the probabilities of zero,
  $`\mathrm{logit}(\kappa_{ij}) = x_{0,i}^\top b_{0,j}`$, one logistic
  regression per variable on a design $`X_0`$ (the `X0` argument of
  [`normal_block_data()`](https://jchiquet.github.io/normalblockr/reference/normal_block_data.md),
  an intercept by default), estimated once before the (V)EM algorithm;
- the Normal-Block model, fitted on the non-zero entries only, as if the
  zeros were missing values.

The zero-inflated variant is thus a two-part model, as the hurdle models
of count data. Its Gaussian part describes the values *where they are
not zero*, and the zeros carry no information on the clusters or on the
network.

### Log-normal data with zeros

Abundance data are positive, and often modelled as log-normal. The model
is then fitted on the logarithms of the positive values, which leaves
the zeros, which have no logarithm, to the zero layer. Their positions
are given to
[`normal_block_data()`](https://jchiquet.github.io/normalblockr/reference/normal_block_data.md)
through its argument `zeros`. Reading them off the log-transformed
matrix would not work, since an abundance equal to one has a logarithm
equal to zero.

#### Requirements

``` r

library(normalblockr)
```

## The data

``` r

data(onema)
dim(onema$biomass)
#> [1] 399  46
```

`onema$biomass` is a station-by-species matrix of total biomass (grams),
and `onema$covariates` has one row per station, in the same order, with
14 environmental variables. Most entries are zeros:

``` r

mean(onema$biomass == 0) # overall
#> [1] 0.7019723
range(colMeans(onema$biomass == 0)) # per species
#> [1] 0.2155388 0.9749373
```

A zero means that the species was never caught at the station. The
species may be absent from it, or present but too rare to be caught. The
positive biomasses, on the log scale, have a unimodal, roughly
bell-shaped distribution:

``` r

positive <- onema$biomass[onema$biomass > 0]
hist(log(positive), breaks = 50, main = "", xlab = "log(biomass), where positive",
     col = "grey80", border = "white")
```

![](zero-inflated-normal-block_files/figure-html/histogram-Y-1.png)

## Preparing the data

The model is fitted on the log-biomasses of the species where they were
caught, and the zeros are given apart. One covariate, the median water
temperature at each station, is used both in the Gaussian part and in
the probabilities of zero, since the presence of a species depends on
its habitat as much as its biomass does:

``` r

X <- model.matrix(~ 1 + temperature_med, data = onema$covariates)
Y <- log(onema$biomass)
Y[onema$biomass == 0] <- 0  # any value: the zeros are given by `zeros`
data <- normal_block_data(Y, X, X0 = X, zeros = onema$biomass == 0)
data
#> Data for a normal-block model
#> ===========================================================================
#>   n = 399 observations, p = 46 variables, d = 2 covariates
#>   covariates: (Intercept), temperature_med
#>   Y rescaled: model family default (variance-block: yes, mean-block: no) 
#>   zeros in Y: 70.2%
```

The variables are rescaled by default for this family (see
[`?NormalBlockData`](https://jchiquet.github.io/normalblockr/reference/NormalBlockData.md)).
For a zero-inflated model, the standard deviations are those of the
non-zero entries, which the Gaussian part sees.

## Fitting a zero-inflated Normal-Block model

The only difference with the other models is `zero_inflation = TRUE`.
The number of clusters is unknown, so we let
[`normal_block()`](https://jchiquet.github.io/normalblockr/reference/normal_block.md)
explore a range of values and return a collection of fitted models, one
per number of clusters. The split and merge procedure, run by default on
every collection, is turned off to show what it changes in the next
section:

``` r

set.seed(1)
out <- normal_block(data, blocks = 2:10, zero_inflation = TRUE,
                    control = NB_control(refine = FALSE, verbose = FALSE))
```

``` r

plot(out, criteria = c("BIC", "ICL", "deviance"))
```

![](zero-inflated-normal-block_files/figure-html/plot-zi-1.png)

### Refining the collection

Each model of the collection above starts from its own heuristic
clustering and may end in a poor local optimum.
[`refine()`](https://jchiquet.github.io/normalblockr/reference/model_selection.md)
tries split and merge moves from the neighbouring models and keeps a
move only if it improves the fit (see
[`?refine`](https://jchiquet.github.io/normalblockr/reference/model_selection.md)):

``` r

refine(out)
plot(out, criteria = c("BIC", "ICL", "deviance"))
```

![](zero-inflated-normal-block_files/figure-html/refine-zi-1.png)

### Selecting a model and inspecting the clustering

A model is selected with
[`best_model()`](https://jchiquet.github.io/normalblockr/reference/model_selection.md),
here by the ICL, and its clusters are given by
[`clustering()`](https://jchiquet.github.io/normalblockr/reference/accessors.md):

``` r

myModel <- best_model(out, "ICL")
n_clusters(myModel)
#> [1] 6
split(colnames(Y), clustering(myModel))
#> $`1`
#>  [1] "GAR" "CCO" "TAN" "BRO" "CAS" "PER" "ABL" "ROT" "BRB" "BRE" "BOU" "SAN"
#> [13] "CHE" "PES" "PCH" "SIL" "ABH" "TOX" "BBG" "GAM"
#> 
#> $`2`
#> [1] "TRF"
#> 
#> $`3`
#> [1] "GOU" "VAN" "BAF" "HOT" "VAR" "GOX" "GOO"
#> 
#> $`4`
#> [1] "CHA" "LPP" "LOT" "BAM"
#> 
#> $`5`
#> [1] "EPI" "TAC" "ANG" "LOR" "GRE" "PSR" "OBR" "SPI" "IDE"
#> 
#> $`6`
#> [1] "LOF" "VAI" "EPT" "BLN" "PHX"
```

### The probabilities of zero

The coefficients of the logistic regressions of the zeros, one column
per species, are given by `coef(type = "zero")`, and the $`n \times p`$
matrix of the probabilities $`\kappa_{ij}`$ by
[`zero_probabilities()`](https://jchiquet.github.io/normalblockr/reference/zero_probabilities.md).
The effect of temperature on the probability that a species is not
caught varies from one species to another:

``` r

b0_temperature <- coef(myModel, type = "zero")["temperature_med", ]
round(sort(b0_temperature), 2)[c(1:3, (ncol(Y) - 2):ncol(Y))]
#>   GAM   ANG   ABL   CHA   OBR   TRF 
#> -1.71 -1.15 -1.10  0.08  0.19  1.01
```

A negative coefficient means a species more often caught in warmer
rivers, a positive one a species more often caught in colder rivers:

``` r

kappa_hat <- zero_probabilities(myModel)
temperature <- onema$covariates$temperature_med
extremes <- names(sort(b0_temperature))[c(1, ncol(Y))]
o <- order(temperature)
matplot(temperature[o], kappa_hat[o, extremes], type = "l", lty = 1,
        lwd = 2, col = c("tomato", "steelblue"), ylim = c(0, 1),
        xlab = "median water temperature", ylab = "probability of zero")
legend("right", legend = extremes, col = c("tomato", "steelblue"), lwd = 2, bty = "n")
```

![](zero-inflated-normal-block_files/figure-html/kappa-zi-1.png)

## The zeros as missing values

Since the zeros are left out of the Gaussian part, coding them as
missing values gives the same Normal-Block model, without the zero
layer:

``` r

Y_na <- log(onema$biomass)
Y_na[onema$biomass == 0] <- NA
set.seed(1)
out_na <- normal_block(normal_block_data(Y_na, X), blocks = 2:10,
                       control = NB_control(refine = FALSE, verbose = FALSE))
refine(out_na)
table(zero_inflated = clustering(myModel),
      missing = clustering(best_model(out_na, "ICL")))
#>              missing
#> zero_inflated  1  2  3  4  5  6
#>             1 20  0  0  0  0  0
#>             2  0  1  0  0  0  0
#>             3  0  0  7  0  0  0
#>             4  0  0  0  4  0  0
#>             5  0  0  0  0  9  0
#>             6  0  0  0  0  0  5
```

The two readings differ in what they assume. With missing values, the
biomass of a species exists at every station and is missing at random.
With the zero-inflated model, it only exists where the species is
present. For species that are truly absent from some stations, the
second reading is the natural one. For species present but not caught,
whether a biomass is observed depends on the biomass itself, the smaller
ones being missed more often; neither reading accounts for it, which
would call for a model of the detection.

## What the model leaves out

The zero layer is independent of the latent factors, so that the
clusters are inferred from the co-variation of the biomasses where the
species are present, and not from their co-occurrence. Yet the species
of a cluster also tend to be caught at the same stations:

``` r

presence <- cor(1 * (onema$biomass > 0))
same <- outer(clustering(myModel), clustering(myModel), "==")
up <- upper.tri(presence)
c(same_cluster = mean(presence[up & same]), different_clusters = mean(presence[up & !same]))
#>       same_cluster different_clusters 
#>          0.2940840          0.1043249
```

The patterns of presence and absence thus carry part of the structure,
which the model does not use. A model whose probabilities of zero depend
on the latent factors would let them inform the clustering and the
network.

## Sparsifying the association network

Once a model is chosen, its network between clusters can be sparsified
(see Tous and Chiquet 2026). Treating the selected clustering as known,
`sparsity = TRUE` explores a path of $`\ell_1`$ penalties on the
network:

``` r

C_selected <- model.matrix(~ 0 + factor(clustering(myModel)))
out_sp <- normal_block(data, blocks = C_selected, sparsity = TRUE, zero_inflation = TRUE,
                       control = NB_control(verbose = FALSE))
plot(out_sp, criteria = c("BIC", "EBIC", "deviance"))
```

![](zero-inflated-normal-block_files/figure-html/sparsify-zi-1.png)

Stability selection (StARS) refits the path on subsamples of the
stations, the clustering being held fixed, and keeps the smallest
penalty whose network is stable enough:

``` r

set.seed(1)
sparse_zi <- best_model(out_sp, "StARS")
c(edges = n_edges(sparse_zi), possible = choose(n_clusters(myModel), 2))
#>    edges possible 
#>        1       15
```

``` r

plot_network(sparse_zi, node.labels = seq_len(n_clusters(sparse_zi)), layout = igraph::layout_with_fr)
```

![](zero-inflated-normal-block_files/figure-html/network-zi-1.png)

## References

Tous, Jeanne, and Julien Chiquet. 2026. “An Integrated Method for
Clustering and Association Network Inference.” *Computational Statistics
& Data Analysis* 219: 108347.
<https://doi.org/10.1016/j.csda.2026.108347>.
