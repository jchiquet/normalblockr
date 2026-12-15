## Compares two outputs of dev/regression_battery.R, entry by entry.
##   Rscript dev/regression_compare.R <ref.rds> <new.rds> [tolerance]
a <- commandArgs(trailingOnly = TRUE)
ref <- readRDS(a[1]); new <- readRDS(a[2])
tol <- if (length(a) > 2) as.numeric(a[3]) else 1e-10
n_diff <- 0
for (nm in union(names(ref), names(new))) {
  eq <- all.equal(ref[[nm]], new[[nm]], tolerance = tol)
  if (!isTRUE(eq)) { n_diff <- n_diff + 1; cat("==", nm, "==\n"); print(utils::head(eq, 6)) }
}
cat(n_diff, "differences out of", length(union(names(ref), names(new))), "entries\n")
