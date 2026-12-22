# normalblockr development log

Design decisions and the evidence behind them, for the developers. Users
should not need this file: the models and the algorithmic choices are
documented in the vignettes and in `inst/normal_block_models.qmd` (the
objectives and updates, published as the technical report on the pkgdown
site), the user-visible changes in `NEWS.md`.

The design studies cited below live in the article repository
(`normalblockr_jss`, `normalblockr-jss-article-quarto/experiments/design/`,
subfolders `mean_block/`, `initialization/` and `convergence/`), with their
results.

## Planned for 1.2.0

**Parallel computing.** Today nothing runs in parallel on purpose: the R
loops are sequential, the C++ cores use no OpenMP (no
`$(SHLIB_OPENMP_CXXFLAGS)`, no `#pragma omp`), `sbm` is called with
`nbCores = 1`, and the only parallelism is implicit, in the BLAS/LAPACK R
is linked to (often counterproductive on the small matrices of the
package; CI pins every BLAS/OpenMP to one thread). The independent loops
are the candidates:
- the models of a collection over q, before `refine()` (which is
  sequential by nature, each q starting from its neighbours);
- the folds of `normal_block_cv()`;
- the subsamples of `stability_selection()`;
- the candidates of `best_of_inits()`.

Points to settle:
- reproducibility: one independent random stream per task (L'Ecuyer), so
  that the results do not depend on the number of workers;
- portability: no `fork` on Windows, hence `future.apply` (the user
  chooses the `plan()`), rather than `parallel::mclapply()`;
- oversubscription: one BLAS thread per worker;
- the shared cache of `NormalBlockData` (least-squares fits, ZI
  regressions, rescaled copy): compute it before dispatching, each worker
  getting a copy;
- CRAN: at most 2 cores in examples, tests and vignettes.

## Lessons from real-data analyses (Dec 2026)

Learnt on public RNA-seq data (log-CPM of a few hundred genes, a 2 x 2 design
with a replicate factor of 22 levels, about 90 samples), analysed outside the
repository. Leads for 1.2.0 or a patch release.

1. **Variables fitted almost exactly.** A variable with few observed entries
   (zeros of a zero-inflated model, missing values) compared with the number
   of covariates is fitted nearly exactly: its residual variance is floored
   at machine precision only, its precision becomes huge, and the held-out
   log-likelihood of `normal_block_cv()` collapses (about -1e13 per fold for
   the large q). Leads: a relative floor on the residual variances (a
   fraction of the variable's own variance), and a warning when a variable
   has few observed entries per covariate; meanwhile, filter such variables
   before fitting.
2. **Cross-validation with a blocking factor.** With a replicate (batch,
   day) factor in X, every row of the design is distinct, so the folds are
   not stratified, and a fold can hold every observation of one level: its
   coefficient cannot be estimated on the training set. Folds spreading
   each level over the folds (given through `folds`) fix it. Lead: a
   `groups` argument to `normal_block_cv()` (and the StARS subsamples)
   spreading the levels of a factor over the folds.
3. **Effects shared by all the variables.** A batch effect (or sequencing
   depth, without normalization) left out of X is absorbed by the latent
   factors of the variance-block model, which costs fewer parameters than
   p coefficients per level: the BIC prefers it, but the clusters and the
   network then mix this effect with the biology (on these data, partitions
   with and without the factor in X agree only partly). Worth a paragraph in
   the documentation: put known nuisance effects in X, normalize counts by
   library size.
4. **knitr's lazy cache evaluates the active bindings of R6 objects.**
   `$loglik` of a collection stops on purpose, which breaks documents
   rendered with `cache.lazy = TRUE` (the README already sets it to
   `FALSE`). Lead: document it, or make that binding return `NULL` with a
   message instead of an error.

Then on the same data, genome-wide: about 11,000 variables (genes observed
in every sample, no zero-inflation), n = 87 and 25 covariates, i.e.
p >> n, variance-block model at fixed q and without `refine()`.

5. **Scaling.** Fine: one fit at q = 20 takes about 30 s on one thread.
   Time grows about linearly in p (the (V)EM only handles n x q, p x q and
   q x q objects). Memory, however, grows as p^2 (1.5 GB at p = 11,000):
   the initialization builds the p x p covariance of the OLS residuals
   (`NormalBlockData$ols_fit()$Sigma`, then `crossprod(C, Sigma %*% C)`, and
   `crossprod(R_masked)` for masked models). Lead: compute `C' S C` as
   `crossprod(R %*% C) / n` (and its masked counterpart), never forming
   S; check the other users of `ols_fit()$Sigma` (mean-block sparsity path).
6. **q above the rank of the residuals.** When q exceeds n - d (the rank
   of the OLS residuals), the heuristic initial Sigma_q (q x q, from
   `heuristic_Sigmaq_from_Sigma()`) is singular, and `get_Omega()` stops on
   a raw `chol()` error ("leading minor of order ... is not positive").
   In `init_Sigmaq_dm1()`, the branch of the heuristic mode
   (`NB_control(heuristic = TRUE)`) goes through `ensure_pd()`; the
   default one does not. It hits training sets of
   cross-validation first (fewer rows). Leads: `ensure_pd()` there too,
   and an explicit warning that Sigma_q is not identifiable beyond q =
   n - d.
7. **Criteria with p >> n.** BIC and ICL decrease up to the largest q that
   can be fitted: the parameters are mostly per variable (B, D), adding a
   cluster costs only O(q) Sigma_q terms, while its log-likelihood gain is
   summed over thousands of variables; the ICL entropy stays negligible
   (assignments are nearly hard). The held-out log-likelihood (exact, at
   the MAP partition) does plateau. Worth a sentence in the documentation
   of the criteria: with many more variables than observations, prefer
   `normal_block_cv()`.
8. **Held-out log-likelihood and atypical observations.** One or two
   observations far from the linear model can dominate the total held-out
   log-likelihood, and their contribution worsens as q grows (a more
   structured covariance predicts them worse), turning a fold's curve
   upside down. A paired, per-observation comparison (differences with
   the best q, with their standard error over observations) was more
   informative than the per-fold totals. Lead: report it in
   `normal_block_cv()` (per-observation values are already available
   through `heldout_loglik(per_observation = TRUE)`), and flag the
   observations that dominate.

## Open issues, for a patch release (1.0.x)

Found during the 1.0.0 review, deliberately left unchanged in 1.0.0 (they
change numerical results, and the article's replication code had to stay
stable).

1. **Penalized variance-block objective not monotone.** With `sparsity > 0`
   the (V)EM objective can decrease between iterations, by up to about 0.025
   (spherical noise, known clusters, `sparsity = 0.05`, on the
   `tests/testthat/testdata/testdata_normal.RDS` fixture), with or without
   SQUAREM. Likely cause: the graphical-lasso M-step is an inexact,
   warm-started iterative solve (`nb_omega::estimate()`), so the M-step is not
   an exact argmax. Leads: compare the penalized objective before/after each
   M-step and fall back to a cold or tighter solve when it decreases; check
   that the objective traced is exactly the one the M-step maximizes
   (penalty included, same threshold).
2. **Sparse variance-block fits converge slowly.** Partly addressed in
   1.1.0 (see "Stopping rule" below). The penalized EM is monotone but
   sublinear (on a small known-cluster fit, increments of 1e-3 at iteration
   100 and 4e-5 at 500, for an objective of -357), so that small penalized
   fits can still reach the 500-iteration cap with the relative 1e-7 rule
   (the StARS test uses `threshold = 1e-3`). Leads: a stopping rule on the
   change of the parameters, or of the support, when `sparsity > 0`.
3. **`refine()` does not remove every deviance monotonicity violation.**
   The models of a collection are nested, so the deviance should not
   increase with q. After `refine()`, about 1.3-1.8 violations per
   collection remain on simulated data (`var_init_study.R`), one on
   `brca_rppa` for the mean-block family (20 before), and on `onema` the
   `spectral` initialization goes from 1.7 to 2.6 violations (improving one
   q can expose its neighbour). The documentation only claims that
   `refine()` repairs poor local optima, not that it removes every
   violation. Leads: iterate `refine()` until no model improves, or retry
   the remaining violating q from both neighbours with more candidates.
   Diagnosed on `onema` (2026-12-16, zero-inflated variance-block model of
   the vignette, q = 2..10): the increases beyond q = 6, the ICL choice, are
   not local optima, and none of these leads would remove them. A much
   tighter stopping rule changes nothing, nor do `refine()` with 20 trial
   iterations, `best_of_inits` or 46 starts from the q = 6 partition with one
   species split off. The exact deviance of the MAP partitions, refitted with
   a known clustering, decreases up to q = 9. The ELBO deviance exceeds it by
   the cost of the partition (-2 sum tau log alpha, 48 to 184) and a
   variational gap on W (3 to 180), both growing with q, and beyond q = 6 an
   extra cluster gains less than this gap grows. Nestedness only holds
   through the fit with an empty cluster, which the (V)EM never reaches. On
   `brca_rppa` the gap also grows, but no increase remains after `refine()`.
   Since 1.1.0.9000 the warning of `print()` names this cause when the
   objective is an ELBO (`variational` field). Study:
   `convergence/deviance_gap.R` in the article repository.
4. **The relative rule stops large, slowly converging fits early.** On the
   variance-block fits of the article's complexity study with q = 40
   (n = 400, p = 200, objective about -1.25e5), relative 1e-8 amounts to an
   absolute threshold of about 1e-3, looser than the 1e-4 of 1.0.0. With
   SQUAREM, the fits stop 6.3 below a 1e-13 reference (median, worst 11.2),
   against 2.4 with the rule of 1.0.0, in a quarter of its time. Relative
   1e-9 gives 3.3 at twice the time of 1e-8. At q = 20 every rule ends
   within 0.07. Kept for 1.1.0: the gap is about 5e-5 relative, and no
   selected q changes on real data or in the criteria study. Leads: a
   tighter default for large problems, or stopping only after several
   successive small increments.

Minor, same family of issues: with SQUAREM, unknown-cluster variance-block
fits on the `testdata_normal.RDS` fixture decrease slightly once converged
(-4e-6 spherical, -1.8e-5 diagonal for an objective of -912, i.e. 2e-8
relative), in the EM cycles that follow an accepted extrapolation; without
SQUAREM the trace is monotone. Not the acceptance slack of the extrapolation
(the same decrease with a slack of 1e-12). The tighter rule of 1.1.0 runs
into it, hence a test tolerance relative to the objective.

(Fixed before the release: zero-inflated spherical models started from
per-variable variances; they now start from the pooled masked estimate.)

## Missing values and stratification (1.1.0 review, decided 2026-12-15)

- Rows of Y without any observed value are dropped by `NormalBlockData$new()`,
  with a warning (they counted in n).
- The penalties count the observed entries only: the number of observed
  cells for the parameters shared by every cell, and for the parameters of
  each variable its number of observed entries (`penalty_terms` reports the
  geometric mean). A zero of a zero-inflated model is an observed value, so
  ZI models without missing values are unchanged.
- One stratification (`design_strata()`) for the CV folds and the StARS
  subsamples; the draws of a given seed changed (accepted).

## Model-selection criteria (1.0.0, #55, checked in #59)

- **Per-group BIC penalties** `sum nu_g log N_g`, after Daudin, Picard &
  Robin (2008) and Keribin et al. (2015): alpha `log p`; mean-block profiles
  and a spherical noise variance `log(np)`; the rest `log n`. The `log(np)`
  on the mean-block profiles is slightly conservative with weakly separated
  clusters (under-selection), kept for consistency with the latent block
  model literature.
- **ICL = BIC + 2 H(tau)** only. The former ICL also added the Gaussian
  entropy of W, which made it differ from the BIC for a known clustering,
  depend on the scale of the data, and select q much worse (variance-block
  ICL 63% -> 89% of correct selections on separable simulated data with
  1.0.0; the exact ICL, W integrated out, does no better: 78%,
  `criteria_selection_study.R`).
- **EBIC** `BIC + 2|E| log(dim)`, dim = q (var) or p (mean, which used q
  before 1.0.0).
- **Open question, deliberately unchanged**: under `sparsity > 0` with a full
  mean-block Sigma, `nb_param` counts the non-zero off-diagonal terms of Omega
  (lasso df), which makes the BIC non-monotone in q and over-select; counting
  the dense parameters would be monotone but over-charge
  (`nestor_protocol.R`, unpenalised arm). The diagonal default is unaffected.

## Rescaling of Y per family (1.0.0, #60)

Data simulated from either model are misspecified once rescaled: every
criterion over-selects (mean-block 76-92% over-selection on separable
datasets, variance-block 27%). On real data the exact ICL on the original
scale (Jacobian included) favors rescaling for the variance-block family
(`brca_rppa`, `onema`; also the cross-validated log-likelihood,
`var_scale_cv_real_data.R`, rerun with 1.0.0: +2,074 (se 124) on brca,
+83 (se 66, n.s.) on onema, n.s. on university) and raw data for the mean-block family. Hence `scale = NULL`,
resolved per family.

## Initialization: kmeans + refine() for both families (1.0.0, #65)

- Mean-block: kmeans is the best of the four heuristics on `brca_rppa`,
  `onema`, a simulation, and Nestor's M2 grid (mean ARI 0.87 at SNR 0.3,
  0.98 at SNR 1.5 with 1.0.0; sbm close, ward2/spectral behind) (`nestor_protocol.R`,
  `diagnostic_mean_block_real_data.R`).
- Variance-block (`var_init_study.R`): heuristics equivalent on simulations;
  on real data kmeans + refine() best on brca (deviance gap to the best fit
  summed over q: 2,409 vs 8,624 for ward2 with 1.0.0), close on university, but ward2
  better on zero-inflated onema (197 vs 590), where best_of_inits is best. The 0.3.0 default was ward2,
  chosen on cold-started collections, where kmeans had more deviance
  monotonicity violations and a seed-dependent ICL choice: refine() is what
  fixes that, so do not turn refine off by default without revisiting the
  initialization.
- `kmeansvar` (ClustOfVar) ranked worst everywhere and was dropped, with the
  ClustOfVar dependency.
- A single SBM exploration over the whole q range is 15-90x cheaper than one
  per q, for the same ICL after the (V)EM.

## refine() (1.0.0, #56)

- Variance-block merges ranked by the signed correlation of the latent
  signals (was |Omega_kl|, which tried anticorrelated pairs first); splits by
  a 2-means on the residuals (was the median noise rule). On brca, refine()
  lowered the deviance summed over q = 1..30 by 15,758 (old rules), 18,588
  (signed merges), 22,166 (signed merges + kmeans splits), selected q 27 ->
  22, and ran faster.
- Mean-block split rule kept at "noise": 1.7% more deviance removed on brca
  (5 seeds), < 1% on onema (3 seeds), tie on simulations, same selected q and
  ARI (`split_rule_comparison.R`).
- Cost: refine() is 3 to 6 times the cold-started collection.

## Mean-block noise covariance: diagonal by default

A full Sigma's p(p+1)/2 parameters drown the mean structure: BIC picks the
true q 9-10/12 with a diagonal Sigma against 5/12 with a full one at
n/p = 1.3 (1.0.0), even on data generated with a full Sigma; the ARI at the true q is
the same (`covariance_shape_selection_study.R`). On brca, q = 1 -> 15 buys a
full Sigma 514 units of deviance against 97,056 for a diagonal one
(`deviance_monotonicity.R`). `sparsity > 0` implies "full"; zero-inflated
mean-block models have no full Sigma (each row would need its own submatrix
inverse), hence no sparsity.

## SQUAREM policy (1.0.0)

- Variance-block: decisive at large q (q = 40, p = 200: 182 iterations and
  2.7 s, against the 5,000-iteration cap without convergence in 26 s);
  roughly 2-3x fewer iterations for q <= 10, 5-9x at q = 25-30.
- Mean-block with a diagonal or spherical Sigma: never reduces the number of
  iterations (exact EM, a few dozen iterations), and costs 1.1 to 2.2x the
  time through rejected extrapolations: off by default.
- Never with `sparsity > 0`: the graphical lasso is an approximate M-step,
  and extrapolation amplified its non-monotonicity for a modest gain.

## Stopping rule (1.1.0)

`convergence/convergence_study.R` compares, from the same seeds, the rule of
1.0.0 (absolute increment below 1e-4, 500 iterations), relative rules at
1e-6, 1e-7 and 1e-8, and a reference at relative 1e-11 with 20,000
iterations.

- Collections over q (VEM with SQUAREM, or the exact EM of the mean-block
  family), with `refine()`, on brca_rppa (both families), onema (both, with
  zero-inflation) and university: the numbers of clusters selected by ICL
  and BIC are the same for every rule and every data set. Relative 1e-8
  behaves as the rule of 1.0.0. Relative 1e-6 and 1e-7 stop the exact
  mean-block EM early enough that `refine()` keeps worse optima at q = 31 to
  53 on brca_rppa (up to -87 in log-likelihood).
- Sparsity paths at the reference clustering (plain EM): with the rule of
  1.0.0, 6 of the 30 fits of the brca_rppa path and 44 of those of StARS
  stop at the cap; relative 1e-8 still caps; relative 1e-7 never does (at
  most 342 iterations) and runs 3-4 times faster (StARS on brca_rppa: 16 s
  against 32 s). The reference itself caps at times: the inexact graphical
  lasso M-step puts a floor at about 1e-8 relative. The EBIC and StARS
  choices are the same or a neighbouring penalty (brca_rppa EBIC: 217
  edges for 1.0.0 and the reference, 225 at 1e-7; StARS: 48 for all).
- Simulations of both families (n = 50 and 200, 20 datasets each): no rule
  changes the selected q, the ARI or the F1 of the EBIC network.

Hence the relative rule, at 1e-8 without penalty and 1e-7 with one,
resolved at fit time from `threshold = NULL`.

`convergence/slow_fits.R`, run after the release branch was merged, finds a
limit of this rule on slowly converging fits with many clusters (open issue
4 above).

SQUAREM with a penalty, tried again on the brca_rppa path (study-only
switch): 3 times fewer iterations but no gain in time, since each
extrapolation costs about three EM cycles, and decreases of the objective up
to 0.35 (5.5 for a reference run, which never converged in 20,000
iterations). Still off when `sparsity > 0`.

## Graphical lasso in-package (0.3.0) and shared with PLNmodels (1.0.0)

- Replaced `glassoFast`, called back from C++ into R once per M-step. That
  boundary was behind an intermittent heap corruption (CRAN
  r-devel-fedora-gcc on 0.2.1, ~10% of CI runs, never reproduced locally).
  Confidence in the fix is structural: the mechanism is gone.
- Two glassoFast bugs fixed: with no off-diagonal mass (every q = 1 problem)
  it returned ~9e15 instead of 1/S_ii; a NaN input hung its inner loop.
  Agreement elsewhere: 477 random problems (worst relative difference
  2.2e-13) and 40 (Sigma, rho) pairs captured from a real path (identical
  number of inner passes).
- Warm starts between M-steps: on 124 consecutive M-steps of a real path,
  1.355 s at 6.1e-5 from the exact solution cold (threshold 1e-4), 0.589 s
  at 8.9e-7 warm (threshold 1e-6). An earlier rejection of warm starts came
  from a synthetic micro-benchmark. A warm start can diverge on an
  ill-conditioned Sigma: `nb_omega::estimate()` retries cold before falling
  back to the unpenalized inverse (e591f28); keep that retry.
- Shared verbatim with PLNmodels (1.0.0): solved scaled to a unit diagonal
  (median number of sweeps from 646 to 4 on PLN residual covariances),
  indefinite results shifted on the diagonal rather than eigenvalue-clamped
  by `ensure_pd()` (which densified them). Change it in both packages
  together.

## Closed-form ZI updates and other implementation history

- The ZI updates of B and M were first implemented with `nloptr`'s L-BFGS
  inside the (V)EM; they are quadratic, now solved in closed form, and the
  nloptr dependency is gone.
- SPD solves with a reused buffer: 1.7-2x on a whole zero-inflated fit at
  q = 4..25.
- Earlier R6 revisions reused a one-iteration-stale residual in three of the
  four variance-block variants; fixed on both sides.
- `objective()` used to read back the previous E-step's Sigma-hat and
  log|Gamma|, one iteration behind; harmless for the profiled ELBO, wrong
  for the general criterion at a SQUAREM candidate.
- The mean-block tau update was first simultaneous over the rows: it fell
  into a period-2 cycle; it is now a sequential sweep.
- The singular weighted normal equations surfaced on `onema`, whose rarest
  species (seen at one station) drove dm1 to infinity; those species are now
  filtered out of the dataset, and the SSQ is floored.

## Sequential mean-then-variance fits

On a positive control the two structures are recovered exactly (ARI = 1 on
each); on brca the two partitions are unrelated (ARI 0.017, q = 50 in the
mean, 19 in the covariance), while the covariance clustering is close to the
direct one (ARI 0.715; with 1.0.0: ARI 0.018 and 0.644, q = 65 and 20) (`sequential_mean_then_variance.R`).

## Profiling (2026-09, -O2 builds)

Two regimes: on large real data (brca) the C++ (V)EM dominates; on small
problems initialization dominates (up to 90%, ZI mean-block). A mean-block
sparsity path over a full p x p Sigma is ~96% graphical lasso: the only lever
is calling it less (a 5-penalty path on brca takes ~36 s, never in a
vignette). The ZI variance-block E-step does one q x q `inv_sympd` per
observation (intrinsic). kmeans `nstart = 30` is a quality/speed dial.
