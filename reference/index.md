# Package index

## Fitting

Fit a Normal-Block model or a collection of them, in one or two stages,
or select the number of clusters by cross-validation

- [`normal_block()`](https://jchiquet.github.io/normalblockr/reference/normal_block.md)
  : Fit Normal-Block Models
- [`normal_block_sequential()`](https://jchiquet.github.io/normalblockr/reference/normal_block_sequential.md)
  : Cluster Variables in the Mean, then in the Residual Covariance
- [`normal_block_cv()`](https://jchiquet.github.io/normalblockr/reference/normal_block_cv.md)
  : Cross-Validated Log-Likelihood of Normal-Block Models
- [`NB_control()`](https://jchiquet.github.io/normalblockr/reference/NB_control.md)
  : Control Parameters for Normal-Block Models
- [`normal_block_data()`](https://jchiquet.github.io/normalblockr/reference/normal_block_data.md)
  : Prepare the Data of a Normal-Block Model
- [`NormalBlockData`](https://jchiquet.github.io/normalblockr/reference/NormalBlockData.md)
  : Data Container for Normal-Block Models

## Fitted objects

What normal_block() returns, and the functions that apply to it

- [`isNB()`](https://jchiquet.github.io/normalblockr/reference/normal_block_models.md)
  : Normal-Block Models
- [`normal_block_collections`](https://jchiquet.github.io/normalblockr/reference/normal_block_collections.md)
  : Collections of Normal-Block Models

## Exploring a fit

Accessors and functions to select a model in a collection, read its
network and check it, for the objects returned by normal_block(),
normal_block_sequential() and normal_block_cv()

- [`n_clusters()`](https://jchiquet.github.io/normalblockr/reference/accessors.md)
  [`clustering()`](https://jchiquet.github.io/normalblockr/reference/accessors.md)
  [`memberships()`](https://jchiquet.github.io/normalblockr/reference/accessors.md)
  [`cluster_sizes()`](https://jchiquet.github.io/normalblockr/reference/accessors.md)
  [`n_edges()`](https://jchiquet.github.io/normalblockr/reference/accessors.md)
  [`criteria()`](https://jchiquet.github.io/normalblockr/reference/accessors.md)
  : Accessors to Normal-Block Models and Collections
- [`zero_probabilities()`](https://jchiquet.github.io/normalblockr/reference/zero_probabilities.md)
  : Probabilities of Zero of a Zero-Inflated Model
- [`best_model()`](https://jchiquet.github.io/normalblockr/reference/model_selection.md)
  [`pick_model()`](https://jchiquet.github.io/normalblockr/reference/model_selection.md)
  [`refine()`](https://jchiquet.github.io/normalblockr/reference/model_selection.md)
  [`stability_selection()`](https://jchiquet.github.io/normalblockr/reference/model_selection.md)
  : Select a Model in a Collection
- [`latent_network()`](https://jchiquet.github.io/normalblockr/reference/latent_network.md)
  [`plot_network()`](https://jchiquet.github.io/normalblockr/reference/latent_network.md)
  : Network of a Normal-Block Model
- [`within_block_correlations()`](https://jchiquet.github.io/normalblockr/reference/within_block_correlations.md)
  : Within-Block Correlations of a Variance-Block Model
- [`heldout_loglik()`](https://jchiquet.github.io/normalblockr/reference/heldout_loglik.md)
  : Held-Out Log-Likelihood of a Normal-Block Model
- [`stage()`](https://jchiquet.github.io/normalblockr/reference/stage.md)
  : One Stage of a Sequential Fit

## S3 methods

Standard methods (print, summary, plot, coef, fitted, logLik…) for each
kind of fitted object

- [`coef(`*`<NormalBlockBase>`*`)`](https://jchiquet.github.io/normalblockr/reference/model_methods.md)
  [`sigma(`*`<NormalBlockBase>`*`)`](https://jchiquet.github.io/normalblockr/reference/model_methods.md)
  [`fitted(`*`<NormalBlockBase>`*`)`](https://jchiquet.github.io/normalblockr/reference/model_methods.md)
  [`residuals(`*`<NormalBlockBase>`*`)`](https://jchiquet.github.io/normalblockr/reference/model_methods.md)
  [`predict(`*`<NormalBlockBase>`*`)`](https://jchiquet.github.io/normalblockr/reference/model_methods.md)
  [`logLik(`*`<NormalBlockBase>`*`)`](https://jchiquet.github.io/normalblockr/reference/model_methods.md)
  [`BIC(`*`<NormalBlockBase>`*`)`](https://jchiquet.github.io/normalblockr/reference/model_methods.md)
  [`print(`*`<NormalBlockBase>`*`)`](https://jchiquet.github.io/normalblockr/reference/model_methods.md)
  [`summary(`*`<NormalBlockBase>`*`)`](https://jchiquet.github.io/normalblockr/reference/model_methods.md)
  [`print(`*`<summary.NormalBlockBase>`*`)`](https://jchiquet.github.io/normalblockr/reference/model_methods.md)
  [`plot(`*`<NormalBlockBase>`*`)`](https://jchiquet.github.io/normalblockr/reference/model_methods.md)
  [`nobs(`*`<NormalBlockBase>`*`)`](https://jchiquet.github.io/normalblockr/reference/model_methods.md)
  : Methods for a Normal-Block Model
- [`logLik(`*`<NormalBlockCollection>`*`)`](https://jchiquet.github.io/normalblockr/reference/collection_methods.md)
  [`BIC(`*`<NormalBlockCollection>`*`)`](https://jchiquet.github.io/normalblockr/reference/collection_methods.md)
  [`plot(`*`<NormalBlockCollection>`*`)`](https://jchiquet.github.io/normalblockr/reference/collection_methods.md)
  [`print(`*`<NormalBlockCollection>`*`)`](https://jchiquet.github.io/normalblockr/reference/collection_methods.md)
  [`summary(`*`<NormalBlockCollection>`*`)`](https://jchiquet.github.io/normalblockr/reference/collection_methods.md)
  [`print(`*`<summary.NormalBlockCollection>`*`)`](https://jchiquet.github.io/normalblockr/reference/collection_methods.md)
  [`nobs(`*`<NormalBlockCollection>`*`)`](https://jchiquet.github.io/normalblockr/reference/collection_methods.md)
  : Methods for a Collection of Normal-Block Models
- [`nobs(`*`<normal_block_sequential>`*`)`](https://jchiquet.github.io/normalblockr/reference/sequential_methods.md)
  [`print(`*`<normal_block_sequential>`*`)`](https://jchiquet.github.io/normalblockr/reference/sequential_methods.md)
  [`fitted(`*`<normal_block_sequential>`*`)`](https://jchiquet.github.io/normalblockr/reference/sequential_methods.md)
  [`residuals(`*`<normal_block_sequential>`*`)`](https://jchiquet.github.io/normalblockr/reference/sequential_methods.md)
  [`summary(`*`<normal_block_sequential>`*`)`](https://jchiquet.github.io/normalblockr/reference/sequential_methods.md)
  [`print(`*`<summary.normal_block_sequential>`*`)`](https://jchiquet.github.io/normalblockr/reference/sequential_methods.md)
  [`plot(`*`<normal_block_sequential>`*`)`](https://jchiquet.github.io/normalblockr/reference/sequential_methods.md)
  : Methods for a Sequential Mean-then-Variance Fit
- [`nobs(`*`<normal_block_cv>`*`)`](https://jchiquet.github.io/normalblockr/reference/cv_methods.md)
  [`summary(`*`<normal_block_cv>`*`)`](https://jchiquet.github.io/normalblockr/reference/cv_methods.md)
  [`print(`*`<summary.normal_block_cv>`*`)`](https://jchiquet.github.io/normalblockr/reference/cv_methods.md)
  [`print(`*`<normal_block_cv>`*`)`](https://jchiquet.github.io/normalblockr/reference/cv_methods.md)
  [`plot(`*`<normal_block_cv>`*`)`](https://jchiquet.github.io/normalblockr/reference/cv_methods.md)
  : Methods for a Cross-Validated Log-Likelihood

## Simulation

- [`generate_normal_block_var_data()`](https://jchiquet.github.io/normalblockr/reference/generate_normal_block_var_data.md)
  : Simulate Data from a Normal-Block-Var Model
- [`generate_normal_block_mean_data()`](https://jchiquet.github.io/normalblockr/reference/generate_normal_block_mean_data.md)
  : Simulate Data from a Normal-Block-Mean Model

## Data sets

- [`brca_rppa`](https://jchiquet.github.io/normalblockr/reference/brca_rppa.md)
  : Breast Cancer Proteomics Data (TCGA, RPPA)
- [`onema`](https://jchiquet.github.io/normalblockr/reference/onema.md)
  : French Stream Fish Community Data (ONEMA / OFB Electrofishing
  Surveys)
- [`university`](https://jchiquet.github.io/normalblockr/reference/university.md)
  : University Webpages Text Data (CMU "4 Universities" / WebKB)
