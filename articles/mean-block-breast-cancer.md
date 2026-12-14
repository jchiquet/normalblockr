# Mean-Block models: clustering variables by their response to covariates

## Preliminaries

This vignette introduces the **Mean-Block** model (`model = "mean"`),
the second model family shipped with `normalblockr`. Where the
Normal-Block model of the `normal-block` vignette puts the clustering in
the *latent covariance*, this one puts it in the *mean*: variables are
grouped by how their expected value responds to the covariates.

We use the same dataset as the `breast-cancer-proteomics` vignette
([`?brca_rppa`](https://jchiquet.github.io/normalblockr/reference/brca_rppa.md))
on purpose, so that the two families can be read side by side on the
same data: 163 proteins measured on 346 breast-cancer tumor samples,
with each sample’s PAM50 molecular subtype as the covariate.

``` r

library(normalblockr)
set.seed(1) # kmeans initializations draw random starts
```

## Mathematical background

The mean-block model is a Gaussian regression model for a table of
observations $`Y \in \mathbb{R}^{n \times p}`$ (here, $`n`$ tumor
samples and $`p`$ proteins) on covariates
$`X \in \mathbb{R}^{n \times d}`$ (here, the PAM50 subtype), in which
the regression coefficients are *shared within clusters of variables*:

``` math
Y_i \sim \mathcal{N}(\mu_i, \Sigma), \qquad \mu_i = C B^\top X_i
```

$`C \in \{0,1\}^{p \times q}`$ assigns every protein to exactly one of
the $`q`$ clusters; it is either given (known clustering, e.g. from an
independent source) or itself unknown and inferred jointly with
everything else, in which case the model carries a variational posterior
distribution over $`C`$ rather than a single point estimate.
$`B \in \mathbb{R}^{d \times q}`$ holds one regression profile *per
cluster*, so $`B^\top X_i \in \mathbb{R}^q`$ is the linear predictor of
each cluster for observation $`i`$, which $`C`$ maps back onto the $`p`$
proteins. $`\Sigma \in \mathbb{R}^{p \times p}`$ is the residual
covariance between proteins; its shape is a modelling choice in its own
right, and a section below is devoted to it. The key structural
assumption is that all proteins in a cluster share the *same* regression
profile: the regression part costs $`d \times q`$ parameters instead of
the $`d \times p`$ of an unconstrained multivariate regression, with
$`q \ll p`$.

Contrast this with the Normal-Block model of the other vignettes, where
$`C`$ structures $`\mathrm{Var}(Y_i)`$ and the covariates only enter
through a variable-wise $`B^\top X_i`$: there, two proteins are in the
same cluster when they *covary* the same way; here, when they *respond*
the same way. The two answer different questions and generally return
different groupings: on this dataset they are essentially unrelated,
which is a result rather than a defect.

See Tous and Chiquet (2026) for the Normal-Block model itself, and
Ngalala Manguitini et al. (2026) (unpublished yet) for the mean-block
family’s estimation details: the closed-form updates when $`C`$ is
known, and the variational lower bound maximized when it is not.

## The data

``` r

data(brca_rppa)
Y <- as.matrix(brca_rppa$expr)
X <- model.matrix(~ 0 + PAM50_SUBTYPE, data = brca_rppa$covariates)
nb_data <- NormalBlockData$new(Y, X)
dim(Y)
#> [1] 346 163
table(brca_rppa$covariates$PAM50_SUBTYPE)
#> 
#>    Basal-like HER2-enriched     Luminal A     Luminal B   Normal-like 
#>            66            43           150            82             5
```

`X` has one indicator column per PAM50 subtype, so each cluster’s
profile $`B_{\bullet k} \in \mathbb{R}^5`$ is simply its mean expression
level in each of the five subtypes. Clustering the proteins therefore
amounts to grouping them by *subtype signature*.

## A known clustering

The dataset ships a Gene Ontology annotation (one biological-process
term per protein), which gives a clustering built with no reference to
the model at all. Handing it to
[`normal_block()`](https://jchiquet.github.io/normalblockr/reference/normal_block.md)
as a matrix fixes $`C`$: only $`(B, \Sigma)`$ are estimated.

``` r

go_term  <- factor(brca_rppa$gene_annotation$go_bp_term)
C_go     <- model.matrix(~ 0 + go_term)
NB_go    <- normal_block(nb_data, blocks = C_go, model = "mean",
                         control = NB_control(verbose = FALSE))
NB_go
#> A diagonal normal-block-mean model with fixed clusters.
#> ===========================================================================
#>  nb_param  q n_edges sparsity    loglik deviance      BIC      ICL     EBIC
#>       303 28       0        0 -72448.57 144897.1 147381.7 147381.7 147381.7
#>  niter
#>     26
#> ===========================================================================
#> * Accessors: n_clusters(), clustering(), memberships(), cluster_sizes(),
#>     n_edges(), criteria(), latent_network(), plot_network()
#> * Methods: summary(), plot(), coef(), sigma(), fitted(), residuals(),
#>     predict(), logLik(), BIC(), nobs()
```

The fitted `B` is a $`5 \times q`$ matrix of subtype profiles, one
column per GO term, and
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html) maps them back
onto the proteins:

``` r

dim(coef(NB_go))
#> [1]  5 28
plot(Y, fitted(NB_go), pch = ".", xlab = "observed", ylab = "fitted")
abline(0, 1, col = "red")
```

![](mean-block-breast-cancer_files/figure-html/known-clustering-fitted-1.png)

## Letting the model infer the clustering

### A collection over the number of clusters

With `blocks` a range of values,
[`normal_block()`](https://jchiquet.github.io/normalblockr/reference/normal_block.md)
returns one fitted model per $`q`$. The initial clustering of each is
derived from every protein’s own fitted profile – the ordinary
least-squares fit of that protein on $`X`$ alone, unconstrained by any
clustering (see `NB_control(clustering_init = )`; `kmeans` is this
family’s default).

``` r

NB_means <- normal_block(nb_data, blocks = seq(5, 120, by = 5), model = "mean",
                         control = NB_control(verbose = FALSE))
```

The grid is deliberately wide and coarse. With the default diagonal
$`\Sigma`$ an extra cluster costs only $`d = 5`$ parameters, so the
criteria stay hungry for a long time: on a narrow range such as `1:15`
they would still be decreasing at the upper end, and “selecting” its
boundary would mean nothing.

``` r

plot(NB_means, criteria = c("deviance", "ICL"))
```

![](mean-block-breast-cancer_files/figure-html/collection-criteria-1.png)

``` r

selected <- best_model(NB_means, "ICL")
paste0("ICL selects ", n_clusters(selected), " clusters.")
#> [1] "ICL selects 60 clusters."
```

The model groups 163 proteins into a few dozen clusters, i.e. only a
handful of proteins per cluster. It is saying that subtype signatures
are largely protein-specific here, with limited sharing, a substantive
finding about this dataset, not a failure of the fit. The criteria do
turn: they reach an interior minimum and rise again afterwards, which is
what makes the selection meaningful.

[`normal_block()`](https://jchiquet.github.io/normalblockr/reference/normal_block.md)
polishes every collection with
[`refine()`](https://jchiquet.github.io/normalblockr/reference/model_selection.md),
which tries for each $`q`$ a short split-and-reoptimize seeded from its
$`q-1`$ neighbour and a merge from its $`q+1`$ one, keeping a candidate
only if it strictly lowers the deviance. It needs a contiguous range; on
the coarse grid above there are no adjacent $`q`$ to seed from, so it
leaves this collection unchanged.

### Reading the clusters

``` r

table(clustering(selected))
#> 
#>  1  2  3  4  5  6  7  8  9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 
#>  1  2  3  6  1  2  1  4  1  3  6  3  5  1  3  1  4  2  3  6  4  1  1  1  2  3 
#> 27 28 29 30 31 32 33 34 35 36 37 38 39 40 41 42 43 44 45 46 47 48 49 50 51 52 
#>  1  7  5  2  3  4  6  3  1  2  4  4  3  2  7  1  1  1  3  4  1  2  1  1  2  2 
#> 53 54 55 56 57 58 59 60 
#>  3  1  5  3  4  2  1  1
```

Each cluster’s profile across the five subtypes is a column of
[`coef()`](https://rdrr.io/r/stats/coef.html). A heatmap of these
profiles, clusters ordered by a hierarchical clustering of their
profiles, is the most direct summary of what the model found. The
profiles differ above all by their overall level, since a cluster shares
its whole profile, level included; centered on their mean, they show the
contrasts between subtypes.

``` r

library(ggplot2)
#> 
#> Attaching package: 'ggplot2'
#> The following object is masked from 'package:normalblockr':
#> 
#>     stage
profiles <- coef(selected)
subtypes <- sub("PAM50_SUBTYPE", "", rownames(profiles))
ord <- hclust(dist(t(profiles)), "ward.D2")$order
as_long <- function(M) data.frame(
  subtype = factor(rep(subtypes, ncol(M)), levels = rev(subtypes)),
  cluster = factor(rep(seq_len(ncol(M)), each = nrow(M)), levels = ord),
  value   = as.vector(M))
heatmap <- function(M, title) ggplot(as_long(M), aes(cluster, subtype, fill = value)) +
  geom_tile() +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", name = NULL) +
  labs(x = "clusters", y = NULL, subtitle = title) + theme_minimal() +
  theme(axis.text.x = element_blank(), panel.grid = element_blank())
heatmap(profiles, "cluster profiles")
```

![](mean-block-breast-cancer_files/figure-html/cluster-profiles-1.png)

``` r

heatmap(sweep(profiles, 2, colMeans(profiles)), "profiles centered on their mean")
```

![](mean-block-breast-cancer_files/figure-html/cluster-profiles-2.png)

## Choosing the shape of the residual covariance

Everything above used the default residual covariance, `"diagonal"` (one
variance per variable). Two other shapes are available through
`NB_control(noise_covariance = )`: `"spherical"` (a single variance) and
`"full"` (the unconstrained $`p \times p`$ matrix). Only the last one
has to be inverted, so it alone requires $`n > p`$.

The default is deliberate. A full $`\Sigma`$ costs
$`p(p+1)/2 \approx 13{,}000`$ parameters here, which drown the handful
of mean parameters that BIC and ICL are trying to weigh[^1]

``` r

shapes <- c("diagonal", "spherical", "full")
fits   <- lapply(shapes, function(s)
  normal_block(nb_data, blocks = n_clusters(selected), model = "mean",
               control = NB_control(verbose = FALSE, noise_covariance = s)))
data.frame(
  covariance = shapes,
  nb_param   = sapply(fits, function(fit) attr(logLik(fit), "df")),
  loglik     = round(sapply(fits, logLik), 1),
  BIC        = round(sapply(fits, BIC), 1)
)
#>   covariance nb_param   loglik     BIC
#> 1   diagonal      522 -29920.3 64376.2
#> 2  spherical      360 -44011.5 91616.6
#> 3       full    13725   3411.1 74903.9
```

BIC agrees with the default here. That is not a reason to forget the
full $`\Sigma`$ though: the three shapes answer different questions, and
a diagonal one says nothing about how proteins co-vary once the subtype
and the cluster structure are accounted for, which is what the next
section looks at.

## Sparsifying the residual covariance

If the residual associations *are* the object of interest, the full
$`\Sigma`$ is required. Asking for `sparsity > 0` selects it
automatically, since a penalty on a diagonal precision matrix would have
nothing to act on. A dense $`163 \times 163`$ precision matrix is
unreadable though, and poorly determined from 346 observations. Keeping
the selected clustering fixed, a graphical-lasso penalty on
$`\Sigma^{-1}`$ addresses both at once, turning it into a network of
*conditional* associations between proteins, given the subtype and the
cluster structure.

``` r

C_selected <- model.matrix(~ 0 + factor(clustering(selected)))
NB_sparse  <- normal_block(nb_data, blocks = C_selected, sparsity = 0.4,
                           model = "mean", control = NB_control(verbose = FALSE))
latent_network(NB_sparse) |> dim()
#> [1] 163 163
paste0(n_edges(NB_sparse), " edges out of ", choose(ncol(Y), 2), " possible ones.")
#> [1] "15 edges out of 13203 possible ones."
```

The network relates the proteins themselves; drawn without its isolated
proteins, it reads as a few small modules:

``` r

plot_network(NB_sparse, remove.isolated = TRUE, layout = igraph::layout_with_fr)
```

![](mean-block-breast-cancer_files/figure-html/sparse-network-1.png)

Passing `sparsity = TRUE` instead of a single value explores a whole
path of penalties and returns a collection, selected by BIC or EBIC as
usual. Be aware that each penalty triggers a graphical lasso on a
$`p \times p`$ matrix at *every* EM iteration: on this dataset a full
path costs a couple of orders of magnitude more than the single fit
above, which is why a fixed penalty is used here.

## References

Ngalala Manguitini, Nestor, Jeanne Tous, and Julien Chiquet. 2026.
*Modèle de Régression Log-Normale Multivarié Avec Clustering de
Variables Intégré Dans La Moyenne*. MsC manuscript, available upon
request.

Tous, Jeanne, and Julien Chiquet. 2026. “An Integrated Method for
Clustering and Association Network Inference.” *Computational Statistics
& Data Analysis* 219: 108347.
<https://doi.org/10.1016/j.csda.2026.108347>.

[^1]: In a simulation study over 12 replicates, selecting $`q`$ by BIC
    was correct 10/12 times with a diagonal $`\Sigma`$ against 5/12 with
    a full one at $`n/p \approx 1.3`$, *even when the data were
    generated with a full* $`\Sigma`$. The quality of the clustering at
    a fixed $`q`$ was the same either way, it is the choice of $`q`$
    that suffers.
