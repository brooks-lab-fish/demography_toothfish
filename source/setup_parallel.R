# =====================================================================
# setup_parallel.R
# Decide how many cores to use for the NIMBLE runs.
#
# The rule is simple: use the PHYSICAL cores of the machine (not the
# hyper-threads), keep one free so the computer stays usable, and never go
# above what the job can actually use (no point opening 10 workers for
# 6 models).
#
# Sourced by the run scripts. Not run standalone.
# Author: Etienne Rouby
# =====================================================================

pick_n_cores <- function(n_tasks = Inf, leave_free = 1, max_cores = Inf){

  n_physical <- parallel::detectCores(logical = FALSE)
  n_logical  <- parallel::detectCores(logical = TRUE)

  # detectCores(logical = FALSE) can return NA on some systems
  if(is.na(n_physical)) n_physical <- n_logical

  n_use <- n_physical - leave_free
  n_use <- min(n_use, max_cores, n_tasks)
  n_use <- max(1, n_use)

  cat(sprintf("Cores detected: %d physical / %d logical -> using %d worker(s)\n",
              n_physical, n_logical, n_use))
  n_use
}
