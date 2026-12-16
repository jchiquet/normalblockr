# French Stream Fish Community Data (ONEMA / OFB Electrofishing Surveys)

Fish biomass per species, aggregated by sampling station, together with
environmental covariates for each station. Derived from the fish
community monitoring of stream sections across metropolitan France
(1995-2018) by the French Office for Biodiversity (formerly ONEMA,
"Office National de l'Eau et des Milieux Aquatiques"), using
electrofishing.

## Usage

``` r
onema
```

## Format

A list with 2 elements:

- biomass:

  a 399 x 46 numeric matrix of total biomass (grams) per species
  (3-letter species code, columns) and station (row names).

- covariates:

  a data frame with one row per station, in the same order as the rows
  of `biomass`: `station` (matches `rownames(biomass)`) and 14
  environmental variables – `slope`, `alt` (altitude), `d_source`
  (distance to source), `strahler` (Strahler stream order),
  `width_river_mean`/`width_river_cv`, `avg_depth_station_mean`/
  `avg_depth_station_cv`, `DBO_med`/`DBO_cv` (biological oxygen demand),
  `flow_med`/`flow_cv` and `temperature_med`/`temperature_cv` (`_med` =
  median, `_cv` = coefficient of variation, over the monitoring period).

## Source

Danet, A., Mouchet, M., Bonnaffe, W., Thebault, E., Fontaine, C. (2021)
"Species richness and food-web structure jointly drive community biomass
and its temporal stability in fish communities", data set, Zenodo,
[doi:10.5281/zenodo.5095656](https://doi.org/10.5281/zenodo.5095656) .

## Details

The source data is organized around fishing *operations* (`opcod`):
several electrofishing operations can be carried out at the same
*station* over time. `onema` aggregates this to one row per station:
every operation is first mapped to its station (`fishing_protocol.csv`),
then biomass (in grams) is summed over every operation recorded at a
given station, separately for each species (i.e. `biomass[s, ]` is the
total biomass of each species ever caught at station `s`, not a single
operation's catch). Stations without environmental data are dropped.
Species observed at fewer than 10 stations are also dropped: at that
level of rarity, a zero-inflated fit's iterative initialization can fit
a species' handful of non-zero observations exactly, driving its
estimated noise precision to infinity (these species also carry
essentially no information for clustering anyway).

## Examples

``` r
## log-biomass where the species is present; the zeros are given apart
Y <- log(onema$biomass)
Y[onema$biomass == 0] <- 0
X <- model.matrix(~ 1, data = onema$covariates)
nb_data <- normal_block_data(Y, X, zeros = onema$biomass == 0)
# \donttest{
## zero-inflated fits
out <- normal_block(nb_data, 2:6, zero_inflation = TRUE,
                    control = NB_control(verbose = FALSE))
best_model(out, "ICL")
#> A zero-inflated diagonal normal-block-var model with 5 unknown clusters.
#> =============================================================================
#>  nb_param q n_edges sparsity    loglik deviance      BIC      ICL  EBIC niter
#>       157 5      10        0 -16006.59 32013.19 32944.82 32948.41 32977    15
#> =============================================================================
#> * Accessors: n_clusters(), clustering(), memberships(), cluster_sizes(),
#>     n_edges(), criteria(), latent_network(), plot_network()
#> * Methods: summary(), plot(), coef(), sigma(), fitted(), residuals(),
#>     predict(), logLik(), BIC(), nobs()
# }
```
