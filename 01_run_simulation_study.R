# =====================================================================
# 01_run_simulation_study.R
# Simulation study, NIMBLE version, run in parallel.
#
# For every scenario x sample size x replicate: simulate one two-sex data set,
# fit the whole candidate set, score each model against the truth, and save
# the replicate to its own file. Scenarios, generators and scoring live in
# source/simulation_design.R; the models in model/models_nimble.R.
#
# PARALLELISATION
#   The replicates are spread over the cores (load-balanced). Each worker
#   compiles every model ONCE when it starts (one compiled copy per chain),
#   then only swaps the data in for each replicate it receives. The chains of
#   a fit run one after the other inside the worker: with hundreds of
#   replicates to share out, putting each replicate on its own core keeps
#   every core busy, and running chains in parallel on top of that would ask
#   for more cores than exist.
#
# CRASH-SAFE AND RESUMABLE
#   Each replicate is saved as outputs/.../replicates/scXX_NXXXXX_repXXX.rds
#   as soon as it is done. Re-running the script skips replicates already on
#   disk, so a crash or a stopped run loses at most one replicate per core.
#   The combined tables are rebuilt from those files at the end.
#
# SMOKE TEST FIRST: uncomment the smoke-test line below. It takes ~15 min,
# mostly compilation.
#
# Run from the project root (open the .Rproj); paths are built from ROOT.
# Author: Etienne Rouby
# =====================================================================
rm(list = ls())
suppressMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(parallel)
})

# All paths start from the PROJECT ROOT (the folder with the .Rproj), so open
# the project in RStudio and run the script as is. ROOT is the folder holding
# this analysis; change it here only if the folder is renamed or moved.
ROOT <- "final_analyses"
source(file.path(ROOT, "source", "setup_parallel.R"))
source(file.path(ROOT, "source", "simulation_design.R"))   # SCENARIOS, PIPELINE_ID

# ---------------------- USER SETTINGS --------------------------------
SCENARIOS_TO_RUN <- 1:15                   # see SCENARIOS in simulation_design.R
SAMPLE_SIZES     <- c(1000, 2000, 5000)    # 2000 ~ the real sample (2,228 fish)
N_REPS           <- 100
N_CHAINS         <- 3

# MCMC, mimicking autojags: burn-in + `iter` iterations, extended by `iter`
# until Rhat < RHAT_OK or until `maxiter` iterations after burn-in.
# Slice samplers (see source/fit_tools.R) need far fewer iterations than the
# JAGS settings used before (40,000 + 20,000 burn-in): in tests 10,000 were
# enough for every fit.
MCMC    <- list(burn = 5000, iter = 10000, maxiter = 100000, thin = 5)
RHAT_OK <- 1.1                             # convergence rule for one fit
RHAT_FLAG <- 1.05                          # stricter level, reported only

# --- SMOKE TEST: uncomment for a quick end-to-end check ---------------
# SCENARIOS_TO_RUN <- c(1, 7, 11, 13, 15); SAMPLE_SIZES <- 1000; N_REPS <- 2
# MCMC <- list(burn = 2000, iter = 5000, maxiter = 10000, thin = 5)

OUT_DIR <- file.path(ROOT, "outputs", "simulation_study")
REP_DIR <- file.path(OUT_DIR, "replicates")
LOG_DIR <- file.path(ROOT, "outputs", "logs")
dir.create(REP_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(LOG_DIR, recursive = TRUE, showWarnings = FALSE)

# ---------------------- TASK LIST ------------------------------------
tasks <- expand_grid(scenario = SCENARIOS_TO_RUN,
                     N_total  = SAMPLE_SIZES,
                     rep      = seq_len(N_REPS)) %>%
  mutate(file = file.path(REP_DIR, sprintf("sc%02d_N%05d_rep%03d.rds",
                                           scenario, N_total, rep)))

# A replicate is done only if its file exists AND was written by the current
# version of the pipeline (PIPELINE_ID in simulation_design.R). Older files
# are redone and overwritten.
`%||%` <- function(a, b) if(is.null(a)) b else a
read_pipeline <- function(f) if(file.exists(f)) readRDS(f)$pipeline %||% "v1" else NA

tasks <- tasks %>%
  mutate(exists   = file.exists(file),
         pipeline = sapply(file, read_pipeline),
         done     = exists & pipeline %in% PIPELINE_ID)

n_stale <- sum(tasks$exists & !tasks$done)
if(n_stale > 0) cat(n_stale, "replicates from an older version will be redone.\n")

todo <- tasks %>% filter(!done)
cat(sprintf("Replicates: %d in the design, %d already done, %d to run.\n",
            nrow(tasks), nrow(tasks) - nrow(todo), nrow(todo)))

# ---------------------- RUN IN PARALLEL ------------------------------
if(nrow(todo) > 0){

  n_workers <- pick_n_cores(n_tasks = nrow(todo))
  # Worker console output is DISCARDED (nullfile): NIMBLE can print a line
  # per MCMC iteration, which once produced a 278 GB log. Errors are still
  # caught and reported below and in simulation_progress.log.
  cl <- makeCluster(n_workers, outfile = nullfile())
  invisible(clusterCall(cl, setwd, getwd()))
  clusterExport(cl, c("ROOT", "N_CHAINS", "MCMC", "RHAT_OK", "LOG_DIR"))

  # every worker compiles every model once (the slow step, done one time)
  cat("Compiling the models on each worker (one-off, a few minutes)...\n")
  t_compile <- Sys.time()
  invisible(clusterEvalQ(cl, {
    suppressMessages({
      source(file.path(ROOT, "model", "models_nimble.R"))
      source(file.path(ROOT, "source", "fit_tools.R"))
      source(file.path(ROOT, "source", "simulation_design.R"))
    })
    nimbleOptions(verbose = FALSE)
    cst_template <- list(S = S_GLOBAL, G = 2, d = D_GLOBAL, meds = MEDS_GLOBAL,
                         male = c(0, 1), lambda = 1,
                         class_par = CLASS_PAR, K = K_PAR,
                         alpha_flat = rep(1, S_GLOBAL))
    dat_template <- list(y = matrix(10L, 2, S_GLOBAL), N = rep(10 * S_GLOBAL, 2))
    all_models <- c(MULTINOMIAL_MODELS, "sex_interaction_ddirch")
    COMPILED <- lapply(setNames(all_models, all_models), function(m)
      build_chains(m, cst_template, dat_template, N_CHAINS))
    TRUE
  }))
  cat(sprintf("Compiled in %.1f min.\n",
              as.numeric(difftime(Sys.time(), t_compile, units = "mins"))))

  run_task <- function(task){
    t0  <- Sys.time()
    out <- run_one_replicate(scenario = task$scenario, N_total = task$N_total,
                             rep = task$rep, compiled = COMPILED, mcmc = MCMC,
                             rhat_ok = RHAT_OK)
    saveRDS(out, task$file)

    res <- out$results
    msg <- sprintf("[%s] sc%02d N=%5d rep=%3d | selected=%-22s | conv %d/%d | maxRhat %.3f | %.1f min",
                   format(Sys.time(), "%H:%M"), task$scenario, task$N_total, task$rep,
                   res$model[res$selected][1], sum(res$converged), nrow(res),
                   suppressWarnings(max(res$maxRhat, na.rm = TRUE)),
                   as.numeric(difftime(Sys.time(), t0, units = "mins")))
    cat(msg, "\n", file = file.path(LOG_DIR, "simulation_progress.log"), append = TRUE)
    msg
  }

  clusterExport(cl, "run_task")     # the workers need the function itself

  t_run <- Sys.time()
  task_list <- split(todo, seq_len(nrow(todo)))
  done <- parLapplyLB(cl, task_list, function(t)
    tryCatch(run_task(t), error = function(e){
      msg <- sprintf("ERROR sc%02d N=%d rep=%d: %s", t$scenario, t$N_total, t$rep,
                     conditionMessage(e))
      cat(msg, "\n", file = file.path(LOG_DIR, "simulation_progress.log"), append = TRUE)
      msg
    }))
  stopCluster(cl)

  n_err <- sum(grepl("^ERROR", unlist(done)))
  cat(sprintf("Run finished in %.2f h (%d replicate-level errors).\n",
              as.numeric(difftime(Sys.time(), t_run, units = "hours")), n_err))
  if(n_err > 0) print(head(unique(unlist(done)[grepl("^ERROR", unlist(done))])))
}

# ---------------------- COMBINE ALL REPLICATES -----------------------
files <- tasks$file[file.exists(tasks$file)]
if(length(files) == 0) stop("No replicate finished: see the errors above and ", LOG_DIR)
reps  <- lapply(files, readRDS)

results   <- bind_rows(lapply(reps, `[[`, "results"))
estimates <- bind_rows(lapply(reps, `[[`, "estimates"))
counts    <- bind_rows(lapply(reps, `[[`, "counts"))

write_csv(results,   file.path(OUT_DIR, "sim_results.csv"))      # one row per fit
write_csv(estimates, file.path(OUT_DIR, "sim_estimates.csv.gz")) # posterior summaries
write_csv(counts,    file.path(OUT_DIR, "sim_counts.csv"))       # simulated data
cat("\nCombined", length(files), "replicates ->", OUT_DIR, "\n")

# ---------------------- DIAGNOSTICS ----------------------------------
diagnostics <- results %>%
  group_by(scenario_n, scenario, N_total, model) %>%
  summarise(n_fit       = n(),
            conv_rate   = round(100 * mean(converged), 1),
            flag_rate   = round(100 * mean(maxRhat >= RHAT_FLAG, na.rm = TRUE), 1),
            median_rhat = round(median(maxRhat, na.rm = TRUE), 3),
            worst_rhat  = round(max(maxRhat, na.rm = TRUE), 3),
            median_iter = median(n_iter, na.rm = TRUE),
            n_error     = sum(!is.na(error)),
            .groups = "drop")
write_csv(diagnostics, file.path(OUT_DIR, "run_diagnostics.csv"))

cat(sprintf("\nFits: %d | converged (Rhat < %.2f): %.1f%% | errors: %d\n",
            nrow(results), RHAT_OK, 100 * mean(results$converged),
            sum(!is.na(results$error))))

cat("\nConvergence rate (%) by scenario and model, all sample sizes pooled:\n")
results %>%
  group_by(scenario_n, model) %>%
  summarise(conv = round(100 * mean(converged), 1), .groups = "drop") %>%
  pivot_wider(names_from = model, values_from = conv) %>%
  print(n = Inf, width = Inf)

problems <- diagnostics %>% filter(conv_rate < 90 | n_error > 0)
if(nrow(problems) > 0){
  cat("\nPROBLEM CELLS (convergence < 90% or errors):\n")
  print(problems, n = Inf, width = Inf)
} else {
  cat("\nNo problem cells: every scenario x N x model converged in >= 90% of replicates.\n")
}

cat("\nHow often the selection rule picks the true model (%):\n")
results %>%
  filter(selected) %>%
  group_by(scenario_n, scenario, N_total) %>%
  summarise(true_selected = round(100 * mean(model == true_model), 1),
            .groups = "drop") %>%
  pivot_wider(names_from = N_total, names_prefix = "N=",
              values_from = true_selected) %>%
  print(n = Inf)

cat("\nDone. Diagnostics table:", file.path(OUT_DIR, "run_diagnostics.csv"), "\n")
