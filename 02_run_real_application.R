# =====================================================================
# 02_run_real_application.R
# Ross Sea toothfish age-at-harvest -- FITTING AND SELECTION, NIMBLE version,
# run in parallel:
#   * the candidate set is fitted to the same two-sex count matrix, so DIC is
#     comparable within the multinomial models;
#   * selection: drop non-converged models -> keep adequate ones
#     (0.05 < bp < 0.95) -> lowest DIC among multinomial models; the
#     Dirichlet-multinomial is selected only if no multinomial model is
#     adequate (the empirical sign of overdispersion);
#   * the sex x period models are fitted afterwards, as a descriptive
#     contrast, and selected among themselves (same data array, so their DIC
#     are comparable with each other, not with the two-sex models).
# Selectivity variants (see "SELECTIVITY VARIANTS" in model/models_nimble.R):
#   logistic by sex (_selsex) and double-normal dome (_seldn) on the age and
#   sex-additive models; logistic by period (_selper), shared dome (_seldn)
#   and dome by period (_seldnper) on the sex x period model.
# Changes: selectivity now multiplies the whole class (Skelly et al. 2023,
# eq. 1; see model/models_nimble.R), constant_sel joins the candidate set (as
# in the simulation), and the two periods are labelled pre_MPA / post_MPA.
#
# PARALLELISATION
#   Every (model x chain) is one job, so the chains of a model run on
#   different cores at the same time: 15 models x 3 chains = 45 jobs, shared
#   over the available cores. Like autojags, a model whose Rhat is not below
#   RHAT_OK is continued: each of its chains restarts from its own last state
#   for another block of iterations (earlier draws dropped), until it
#   converges or reaches MCMC$maxiter.
#
# All figures come later, from what is saved here.
# Run from the project root (open the .Rproj); paths are built from ROOT.
# Author: Etienne Rouby
# =====================================================================
rm(list = ls())
suppressMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(readxl)
  library(janitor)
  library(stringr)
  library(parallel)
  library(coda)
})

# All paths start from the PROJECT ROOT (the folder with the .Rproj), so open
# the project in RStudio and run the script as is. ROOT is the folder holding
# this analysis; change it here only if the folder is renamed or moved.
ROOT <- "final_analyses"
source(file.path(ROOT, "source", "setup_parallel.R"))
source(file.path(ROOT, "model", "models_nimble.R"))
source(file.path(ROOT, "source", "fit_tools.R"))

# ---------------------- SETTINGS -------------------------------------
DATA_FILE <- file.path(ROOT, "data", "fish_catches.xlsx")

N_CHAINS <- 3
# Slice samplers (see source/fit_tools.R) mix much better per iteration than
# random walks; these settings are 3x what the simulation tests needed.
MCMC     <- list(burn = 100000, iter = 200000, maxiter = 500000, thin = 10)
CONTINUE_BURN <- 20000     # re-adaptation when a chain is continued
RHAT_OK  <- 1.05

S          <- 7
labels_age <- c("0-5", "6-12", "13-17", "18-20", "21-23", "24-26", "27+")
d          <- c(6, 7, 5, 3, 3, 3, 12)
meds       <- c(5, 10, 15, 19, 22, 25, 29)

# Fishing phases kept. "pre" = 34 fish from the 1970s-80s, with no capture
# year, haul or depth, and an uncertain processing history: excluded.
KEEP_PHASES <- c("early", "modern")

# Periods for the sex x period model. Fishing phase "early" (1999-2004) is
# before the MPA (designated 2016, in force Dec 2017); "modern" (2020-2023) is
# after it.
FIT_PERIOD    <- TRUE
PERIOD_LEVELS <- c("pre_MPA", "post_MPA")             # period 1 = reference
period_of <- function(phase){
  phase <- str_to_lower(str_trim(as.character(phase)))
  case_when(phase == "early"  ~ "pre_MPA",
            phase == "modern" ~ "post_MPA",
            TRUE              ~ NA_character_)
}

OUT_DIR <- file.path(ROOT, "outputs", "real_application")
LOG_DIR <- file.path(ROOT, "outputs", "logs")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(LOG_DIR, recursive = TRUE, showWarnings = FALSE)

# ---------------------- LOAD + CLEAN ---------------------------------
stage_of <- function(age)
  cut(age, breaks = c(-Inf, 5, 12, 17, 20, 23, 26, Inf),
      labels = labels_age, right = TRUE)

tf <- read_excel(DATA_FILE) %>%
  clean_names() %>%
  mutate(sex = na_if(as.character(sex), "NA"),
         sex = str_to_upper(str_trim(sex))) %>%
  filter(!is.na(age), sex %in% c("F", "M")) %>%
  filter(str_to_lower(str_trim(fishing_phase)) %in% KEEP_PHASES) %>%
  mutate(stage  = stage_of(age),
         period = factor(period_of(fishing_phase), levels = PERIOD_LEVELS))

cat("Aged fish with known sex:", nrow(tf),
    "(F =", sum(tf$sex == "F"), ", M =", sum(tf$sex == "M"), ")\n")

# two-sex count matrix y[sex, class] -- every candidate model is fit to this
counts <- tf %>%
  count(sex, stage, .drop = FALSE) %>%
  complete(sex = c("F", "M"), stage, fill = list(n = 0))
y_sex <- counts %>%
  pivot_wider(names_from = stage, values_from = n) %>%
  select(all_of(labels_age)) %>%
  as.matrix()
dimnames(y_sex) <- list(c("Female", "Male"), labels_age)
storage.mode(y_sex) <- "integer"
cat("\nCounts by sex:\n"); print(y_sex)

# sex x period x class array y[sex, period, class]
tf_p  <- tf %>% filter(!is.na(period))
y_arr <- array(0L, dim = c(2, length(PERIOD_LEVELS), S),
               dimnames = list(c("Female", "Male"), PERIOD_LEVELS, labels_age))
for(gi in 1:2) for(qi in seq_along(PERIOD_LEVELS)){
  sub <- tf_p %>% filter(sex == c("F", "M")[gi], period == PERIOD_LEVELS[qi])
  y_arr[gi, qi, ] <- as.integer(table(factor(sub$stage, levels = labels_age)))
}
cat("\nCounts by sex x period:\n"); print(y_arr)

# ---------------------- MODELS, DATA, CONSTANTS ----------------------
CANDIDATES <- c("constant_nosel", "age_nosel", "constant_sel", "age_sel",
                "sex_additive_sel", "sex_interaction_sel", "sex_interaction_ddirch",
                # selectivity variants on models 4 and 5
                "age_selsex", "sex_additive_selsex",      # logistic, by sex
                "age_seldn",  "sex_additive_seldn")       # double-normal (dome)
PERIOD_MODELS <- c("sex_period_interaction_sel",       # logistic, shared
                   "sex_period_interaction_selper",    # logistic, by period
                   "sex_period_interaction_seldn",     # dome, shared
                   "sex_period_interaction_seldnper")  # dome, by period
ALL_MODELS <- if(FIT_PERIOD) c(CANDIDATES, PERIOD_MODELS) else CANDIDATES

model_inputs <- function(model){
  cst <- list(S = S, G = 2, d = d, meds = meds, male = c(0, 1), lambda = 1,
              class_par = CLASS_PAR, K = K_PAR,   # see models_nimble.R
              alpha_flat = rep(1, S))
  if(MODEL_SPECS[[model]]$period){
    cst$Q <- length(PERIOD_LEVELS)
    dat <- list(y = y_arr, N = apply(y_arr, c(1, 2), sum))
  } else {
    dat <- list(y = y_sex, N = rowSums(y_sex))
  }
  list(cst = cst, dat = dat)
}
INPUTS <- lapply(setNames(ALL_MODELS, ALL_MODELS), model_inputs)

# ---------------------- RUN IN PARALLEL ------------------------------
jobs_round1 <- expand_grid(model = ALL_MODELS, chain = seq_len(N_CHAINS))
n_workers   <- pick_n_cores(n_tasks = nrow(jobs_round1))


# worker console output discarded (NIMBLE can print a line per iteration);
# errors still stop the script with their message
cl <- makeCluster(n_workers, outfile = nullfile())
invisible(clusterCall(cl, setwd, getwd()))
clusterExport(cl, "ROOT")
invisible(clusterEvalQ(cl, {
  suppressMessages({ source(file.path(ROOT, "model", "models_nimble.R"))
                     source(file.path(ROOT, "source", "fit_tools.R")) })
  nimbleOptions(verbose = FALSE)
  TRUE
}))

set.seed(2026)
chain_state <- jobs_round1 %>%
  mutate(seed  = sample.int(1e8, n()),
         inits = purrr::map(model, ~ make_inits(.x, INPUTS[[.x]]$dat, INPUTS[[.x]]$cst)))

fits    <- list()                          # per model: samples, n_iter, rounds
pending <- ALL_MODELS
round   <- 1
t_run   <- Sys.time()

while(length(pending) > 0){
  jobs <- chain_state %>% filter(model %in% pending)
  burn <- if(round == 1) MCMC$burn else CONTINUE_BURN
  cat(sprintf("\nRound %d: %d chains (%s)\n", round, nrow(jobs),
              paste(unique(jobs$model), collapse = ", ")))

  job_list <- lapply(seq_len(nrow(jobs)), function(j) list(
    model = jobs$model[j], inputs = INPUTS[[jobs$model[j]]],
    inits = jobs$inits[[j]], seed = jobs$seed[j] + round,
    burn = burn, iter = MCMC$iter, thin = MCMC$thin))
  # everything a job needs travels inside `job` (workers do not see this session)
  out <- parLapplyLB(cl, job_list, function(job)
    run_one_chain(job$model, job$inputs$cst, job$inputs$dat, job$inits,
                  burn = job$burn, iter = job$iter, thin = job$thin, seed = job$seed))

  for(m in unique(jobs$model)){
    idx <- which(jobs$model == m)
    samples <- as.mcmc.list(lapply(out[idx], function(o) as.mcmc(o$samples)))
    n_iter  <- if(is.null(fits[[m]])) MCMC$iter else fits[[m]]$n_iter + MCMC$iter
    fits[[m]] <- list(samples = samples, n_iter = n_iter, rounds = round,
                      max_rhat = max_rhat(samples))
    # next round (if any) starts each chain from where it stopped
    chain_state$inits[chain_state$model == m] <- lapply(out[idx], `[[`, "last_state")
    cat(sprintf("  %-28s max Rhat = %.3f after %d iterations\n",
                m, fits[[m]]$max_rhat, n_iter))
  }

  pending <- names(fits)[sapply(fits, function(f)
    (!is.finite(f$max_rhat) || f$max_rhat >= RHAT_OK) && f$n_iter < MCMC$maxiter)]
  round <- round + 1
}
stopCluster(cl)
cat(sprintf("\nAll chains done in %.1f min.\n",
            as.numeric(difftime(Sys.time(), t_run, units = "mins"))))

# ---------------------- FIT STATISTICS AND SUMMARIES ------------------
for(m in ALL_MODELS){
  fits[[m]]$stats <- fit_statistics(fits[[m]]$samples, m, INPUTS[[m]]$dat$y)
  fits[[m]]$rhat  <- rhat_table(fits[[m]]$samples)
}

estimates <- bind_rows(lapply(ALL_MODELS, function(m)
  summarise_draws(fits[[m]]$samples, m))) %>%
  mutate(stage_label = labels_age[stage],
         period = PERIOD_LEVELS[period])

rhat_all <- bind_rows(lapply(ALL_MODELS, function(m)
  fits[[m]]$rhat %>% mutate(model = m)))

# ---------------------- MODEL SELECTION ------------------------------
selection_table <- function(models){
  tibble(
    model       = models,
    selectivity = sapply(models, function(m) MODEL_SPECS[[m]]$sel),
    likelihood  = sapply(models, function(m) MODEL_SPECS[[m]]$likelihood),
    maxRhat     = sapply(models, function(m) fits[[m]]$max_rhat),
    worst_param = sapply(models, function(m) worst_rhat_param(fits[[m]]$samples)),
    n_iter      = sapply(models, function(m) fits[[m]]$n_iter),
    bp          = sapply(models, function(m) fits[[m]]$stats$bp),
    DIC         = sapply(models, function(m) fits[[m]]$stats$DIC),
    pD          = sapply(models, function(m) fits[[m]]$stats$pD)) %>%
    mutate(converged = is.finite(maxRhat) & maxRhat < RHAT_OK,
           adequate  = bp > 0.05 & bp < 0.95)
}
sel <- selection_table(CANDIDATES)

mult_dic_min <- sel %>%
  filter(likelihood == "multinomial", converged) %>%
  pull(DIC) %>% min()
sel <- sel %>%
  mutate(dDIC = if_else(likelihood == "multinomial" & converged,
                        round(DIC - mult_dic_min, 2), NA_real_))

mult_adeq <- sel %>% filter(likelihood == "multinomial", converged, adequate)
dm_adeq   <- sel %>% filter(likelihood != "multinomial", converged, adequate)
mult_conv <- sel %>% filter(likelihood == "multinomial", converged)

if(nrow(mult_adeq) > 0){
  best_name <- mult_adeq$model[which.min(mult_adeq$DIC)]
  route <- "converged + adequate multinomial (lowest DIC)"
} else if(nrow(dm_adeq) > 0){
  best_name <- dm_adeq$model[which.min(dm_adeq$DIC)]
  route <- "OVERDISPERSION: no adequate multinomial -> Dirichlet-multinomial"
} else if(nrow(mult_conv) > 0){
  best_name <- mult_conv$model[which.min(mult_conv$DIC)]
  route <- "NONE adequate: lowest-DIC converged multinomial (INTERPRET WITH CARE)"
} else {
  stop("No candidate model converged at Rhat < ", RHAT_OK, ".")
}
sel <- sel %>% mutate(selected = model == best_name)

cat("\n================= MODEL SELECTION =================\n")
print(sel %>% mutate(across(c(maxRhat, bp), ~ round(.x, 3)),
                     across(c(DIC, pD), ~ round(.x, 2))),
      n = Inf, width = Inf)
cat("\nSelected:", best_name, "\n  route:", route, "\n")

runner_up <- mult_adeq %>% arrange(DIC)
if(nrow(runner_up) >= 2){
  gap <- runner_up$DIC[2] - runner_up$DIC[1]
  cat(sprintf("Margin over the runner-up (%s): dDIC = %.2f%s\n",
              runner_up$model[2], gap,
              ifelse(gap < 2, "  <-- NOT a meaningful difference", "")))
}

tau_row <- estimates %>% filter(model == "sex_interaction_ddirch", parameter == "tau")
cat(sprintf("\nDirichlet-multinomial tau = %.1f (95%% %.1f-%.1f)\n",
            tau_row$mean, tau_row$q2.5, tau_row$q97.5),
    "  Variance inflation vs the multinomial is about (N + tau) / (1 + tau).\n",
    "  With only two rows of data (one per sex), tau is weakly identified:\n",
    "  compare its posterior with the Gamma(2, 0.01) prior before reading it.\n")

# ---------------------- PERIOD MODELS --------------------------------
# The four sex x period models share the same data (y_arr), so they are
# compared among themselves, with the same rule as above: converged ->
# adequate -> lowest DIC. The period shift is reported for all four, so the
# sensitivity of the shift to the selectivity assumption is visible.
best_period <- NA_character_; route_per <- NA_character_
if(FIT_PERIOD){
  sel_per <- selection_table(PERIOD_MODELS)
  per_ok  <- sel_per %>% filter(converged, adequate)
  route_per <- "converged + adequate (lowest DIC)"
  if(nrow(per_ok) == 0){
    per_ok    <- sel_per %>% filter(converged)
    route_per <- "NONE adequate: lowest-DIC converged period model (INTERPRET WITH CARE)"
  }
  if(nrow(per_ok) == 0) stop("No period model converged at Rhat < ", RHAT_OK, ".")
  best_period <- per_ok$model[which.min(per_ok$DIC)]

  per_dic_min <- sel_per %>% filter(converged) %>% pull(DIC) %>% min()
  sel_per <- sel_per %>%
    mutate(dDIC = if_else(converged, round(DIC - per_dic_min, 2), NA_real_),
           selected = model == best_period)

  var_prior <- pi^2 / 3                          # variance of dlogis(0, 1)
  period_effect_of <- function(m){
    draws <- as.matrix(fits[[m]]$samples)
    tibble(period = PERIOD_LEVELS) %>%
      mutate(q = row_number(),
             shift_logit = c(0, sapply(q[-1], function(k) median(draws[, sprintf("b_per[%d]", k)]))),
             lo  = c(0, sapply(q[-1], function(k) quantile(draws[, sprintf("b_per[%d]", k)], 0.025))),
             hi  = c(0, sapply(q[-1], function(k) quantile(draws[, sprintf("b_per[%d]", k)], 0.975))),
             contraction = c(NA, sapply(q[-1], function(k)
               1 - var(draws[, sprintf("b_per[%d]", k)]) / var_prior)),
             p_higher = c(NA, sapply(q[-1], function(k)
               mean(draws[, sprintf("b_per[%d]", k)] > 0)))) %>%
      select(-q) %>%
      mutate(model = m, selectivity = MODEL_SPECS[[m]]$sel, .before = 1)
  }
  period_effect <- bind_rows(lapply(PERIOD_MODELS, period_effect_of)) %>%
    mutate(selected = model == best_period)

  cat("\n================= SEX x PERIOD MODELS =================\n")
  print(sel_per %>% mutate(across(c(maxRhat, bp), ~ round(.x, 3)),
                           across(c(DIC, pD), ~ round(.x, 2))),
        n = Inf, width = Inf)
  cat("\nSelected period model:", best_period, "\n  route:", route_per, "\n")
  cat("\nPeriod shift (logit scale), every period model:\n")
  print(period_effect %>% filter(period != PERIOD_LEVELS[1]) %>%
          mutate(across(where(is.numeric), ~ round(.x, 3))),
        n = Inf, width = Inf)
  cat("contraction near 1 = data-driven, near 0 = prior-driven.",
      "Descriptive contrast only, not a causal MPA effect.\n")

  survival_by_period <- estimates %>%
    filter(model %in% PERIOD_MODELS, parameter == "p") %>%
    mutate(selected = model == best_period) %>%
    select(model, selected, sex, period, stage, stage_label, mean, q2.5, q50, q97.5)

  write_csv(sel_per,            file.path(OUT_DIR, "real_period_model_selection.csv"))
  write_csv(period_effect,      file.path(OUT_DIR, "real_period_effect.csv"))
  write_csv(survival_by_period, file.path(OUT_DIR, "real_survival_by_period.csv"))
}

# ---------------------- SAVE -----------------------------------------
saveRDS(fits, file.path(OUT_DIR, "real_fits.rds"))           # all draws
write_csv(sel,       file.path(OUT_DIR, "real_model_selection.csv"))
write_csv(estimates, file.path(OUT_DIR, "real_estimates.csv")) # every parameter
write_csv(rhat_all,  file.path(OUT_DIR, "real_rhat.csv"))
write_csv(estimates %>% filter(parameter == "p", model %in% CANDIDATES) %>%
            select(model, sex, stage, stage_label, mean, sd, q2.5, q50, q97.5),
          file.path(OUT_DIR, "real_survival_estimates.csv"))
saveRDS(list(S = S, labels_age = labels_age, d = d, meds = meds,
             y_sex = y_sex, y_arr = y_arr, period_levels = PERIOD_LEVELS,
             best_name = best_name, route = route,
             best_period = best_period, route_period = route_per,
             candidates = CANDIDATES, period_models = PERIOD_MODELS,
             RHAT_OK = RHAT_OK, mcmc = MCMC),
        file.path(OUT_DIR, "real_context.rds"))

cat("\nEverything saved to", OUT_DIR, "\n")
