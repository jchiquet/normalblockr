## Regression battery: fits covering every variant of the package, saved to
## an .rds, to check that a refactoring changes no result.
##   Rscript dev/regression_battery.R <out.rds>          # fits the working tree (load_all)
##   Rscript dev/regression_compare.R <ref.rds> <new.rds>
## Run both with OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; set.seed() before
## every fit, kmeans initializations draw random starts.
suppressMessages(devtools::load_all(quiet = TRUE))
out <- commandArgs(trailingOnly = TRUE)[1]
ctrl <- NB_control(verbose = FALSE)
res  <- list()

snap <- function(x) {
  if (inherits(x, "NormalBlockCollection"))
    return(list(class = class(x)[1], criteria = criteria(x),
                stability = if (inherits(x, "NormalBlockCollectionSparsity")) x$stability_path))
  if (inherits(x, "normal_block_sequential"))
    return(list(mean = snap(stage(x, "mean")), var = snap(stage(x, "var"))))
  if (inherits(x, "normal_block_cv")) return(unclass(x))
  list(class = class(x)[1], criteria = criteria(x), clustering = clustering(x),
       coef = coef(x), sigma = sigma(x), fitted = fitted(x), memberships = memberships(x))
}
run <- function(name, expr) {
  t <- system.time(val <- tryCatch(suppressWarnings(expr), error = function(e) e))[["elapsed"]]
  res[[name]] <<- if (inherits(val, "error")) list(error = conditionMessage(val)) else snap(val)
  cat(sprintf("%-40s %6.1fs%s\n", name, t, if (inherits(val, "error")) "  ERROR" else ""))
}

## ---- data
set.seed(11); dv  <- generate_normal_block_var_data(n = 80, p = 24, d = 2, q = 3)
set.seed(12); dvz <- generate_normal_block_var_data(n = 80, p = 24, d = 1, q = 3, kappa = rep(0.2, 24))
set.seed(13); dm  <- generate_normal_block_mean_data(n = 80, p = 20, d = 2, q = 3)
set.seed(14); dmz <- generate_normal_block_mean_data(n = 80, p = 20, d = 2, q = 3, kappa = rep(0.2, 20))
DV <- normal_block_data(dv$Y, dv$X);  DVZ <- normal_block_data(dvz$Y, dvz$X)
DM <- normal_block_data(dm$Y, dm$X);  DMZ <- normal_block_data(dmz$Y, dmz$X)
Ymiss <- dv$Y; set.seed(15); Ymiss[sample(length(Ymiss), 40)] <- NA
DVNA <- normal_block_data(Ymiss, dv$X)
res$data <- list(dv = dv, dvz = dvz, dm = dm, dmz = dmz)

## ---- single models, every variant
for (fam in c("var", "mean")) {
  D  <- if (fam == "var") DV else DM;   DZ <- if (fam == "var") DVZ else DMZ
  C  <- (if (fam == "var") dv else dm)$parameters$C
  shapes <- if (fam == "var") c("diagonal", "spherical") else c("diagonal", "spherical", "full")
  for (nc in shapes) for (known in c(TRUE, FALSE)) {
    b <- if (known) C else 3
    k <- if (known) "known" else "unknown"
    cc <- NB_control(verbose = FALSE, noise_covariance = nc)
    run(paste(fam, k, nc), { set.seed(1); normal_block(D, b, model = fam, control = cc) })
    if (nc != "full")
      run(paste(fam, k, nc, "ZI"), { set.seed(1); normal_block(DZ, b, model = fam, zero_inflation = TRUE, control = cc) })
  }
  pen_nc <- if (fam == "var") "diagonal" else "full"
  cc <- NB_control(verbose = FALSE, noise_covariance = pen_nc)
  run(paste(fam, "known sparsity 0.1"),   { set.seed(1); normal_block(D, C, sparsity = 0.1, model = fam, control = cc) })
  run(paste(fam, "unknown sparsity 0.1"), { set.seed(1); normal_block(D, 3, sparsity = 0.1, model = fam, control = cc) })
  run(paste(fam, "heuristic"), { set.seed(1); normal_block(D, 3, model = fam, control = NB_control(verbose = FALSE, heuristic = TRUE)) })
  run(paste(fam, "best_of_inits"), { set.seed(1); normal_block(D, 3, model = fam, control = NB_control(verbose = FALSE, clustering_init = "best_of_inits")) })
  run(paste(fam, "missing values"), { set.seed(1); normal_block(if (fam == "var") DVNA else normal_block_data(replace(dm$Y, 1:30, NA), dm$X), 3, model = fam, control = ctrl) })

  ## ---- collections
  run(paste(fam, "collection q refine"),    { set.seed(1); normal_block(D, 2:5, model = fam, control = ctrl) })
  run(paste(fam, "collection q ZI refine"), { set.seed(1); normal_block(DZ, 2:5, model = fam, zero_inflation = TRUE, control = ctrl) })
  cp <- NB_control(verbose = FALSE, n_sparsity_penalties = 6)
  run(paste(fam, "path known StARS"), {
    set.seed(1); path <- normal_block(D, C, sparsity = TRUE, model = fam, control = cp)
    set.seed(2); stability_selection(path, n_subsamples = 3); path })
  run(paste(fam, "path unknown"), { set.seed(1); normal_block(D, 3, sparsity = TRUE, model = fam, control = cp) })
  run(paste(fam, "q x sparsity"), { set.seed(1); normal_block(D, 2:3, sparsity = TRUE, model = fam, control = NB_control(verbose = FALSE, n_sparsity_penalties = 3)) })
  run(paste(fam, "cv"), { set.seed(1); normal_block_cv(D, 2:4, model = fam, folds = 3) })
}
run("sequential", { set.seed(1); normal_block_sequential(DM, 2:4, 2:3) })
run("var ZI path StARS", {
  set.seed(1); path <- normal_block(DVZ, dvz$parameters$C, sparsity = TRUE, zero_inflation = TRUE,
                                    control = NB_control(verbose = FALSE, n_sparsity_penalties = 5))
  set.seed(2); stability_selection(path, n_subsamples = 3); path })

## ---- real data, cheap calls
Yb <- brca_rppa$expr; Xb <- model.matrix(~ 0 + PAM50_SUBTYPE, data = brca_rppa$covariates)
B <- normal_block_data(Yb, Xb)
run("brca var 1:12", { set.seed(1); normal_block(B, 1:12, control = ctrl) })
run("brca mean 2:15", { set.seed(1); normal_block(B, 2:15, model = "mean", control = ctrl) })
saveRDS(res, out)
cat("saved", out, "\n")
