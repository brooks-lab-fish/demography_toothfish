# =====================================================================
# simulation_design.R
# The simulation study, in one place: the scenario table, the true survival
# schedules, the data generators, and the function that simulates ONE data
# set and fits the whole candidate set to it.
#
# Ported from source/sim_fit_worker.R (S1-11) and 01b_run_lambda_scenarios.R
# (S12-14). What changed and why:
#
#   * Selectivity now multiplies the whole class (Skelly et al. 2023, eq. 1)
#     in BOTH the generator and the fitted models; see stage_proportions() in
#     model/models_nimble.R for the reason.
#
#   * S12-14 (lambda): data are now generated AGE BY AGE, with abundance at age
#     a proportional to l(a) * lambda^(-a), then summed into the 7 classes.
#     Before, lambda only entered the stage recursion while the within-class
#     age structure stayed the lambda = 1 one, which understates how much the
#     age structure moves when lambda != 1.
#   * S15 (new, "age_based_control"): the same age-by-age generator as
#     S8-14, with NO violation (stationary, lambda = 1, no overdispersion,
#     fixed selectivity). S8-14 differ from the fitted model in two ways at
#     once -- the generator itself (individual ages instead of classes,
#     truncation at 40 yr) AND the violation being tested. S15 isolates the
#     first, so the violation effect is (S8-14) minus S15.
#   * constant_sel (constant survival + selectivity) is now in every candidate
#     set: it is the proper null once selectivity is modelled.
#   * Pooled (non-sex) models are scored against BOTH sexes' true schedules,
#     not only the female one. A pooled model predicts the same survival for
#     males and females, so its error is measured against both. This changes
#     nothing in scenarios without a sex difference.
#   * Selection is recorded two ways: the old rule (lowest DIC among converged
#     multinomial models, `winner_dic`) and the rule used on the real data
#     (converged -> adequate bp -> lowest DIC; Dirichlet-multinomial only if no
#     multinomial model is adequate, `selected`), so the simulation evaluates
#     the pipeline we actually apply to the toothfish.
#
# Sourced by the run scripts. Not run standalone.
# Author: Etienne Rouby
# =====================================================================

# ---- Stage structure (identical to the real application) -------------
S_GLOBAL      <- 7
LABELS_GLOBAL <- c("0-5", "6-12", "13-17", "18-20", "21-23", "24-26", "27+")
D_GLOBAL      <- c(6, 7, 5, 3, 3, 3, 12)       # durations; 27+ spans 27-38
MEDS_GLOBAL   <- c(5, 10, 15, 19, 22, 25, 29)  # empirical median ages
MAX_AGE       <- 40                            # observed max age = 38

# ---- Nuisance magnitudes for the stress tests (unchanged) -------------
SIGMA_R     <- 1.0    # recruitment log-sd (non-stationarity)
SIGMA_GAMMA <- 2.0    # selectivity age-at-50% sd (varying selectivity)
SIGMA_BETA  <- 0.18   # selectivity steepness sd
TAU_OD      <- 50     # Dirichlet concentration (overdispersion)

# Version stamp written into every replicate file. Bump it whenever a change
# alters the results of already-finished replicates; the runner then redoes
# the affected ones (see 01_run_simulation_study.R).
#   "v2_dm_marginal"      : Dirichlet-multinomial with theta integrated out
#   "v3_shared_juvenile"  : one survival for 0-12; juvenile truth = 0.88
#   "v4_realistic_truths" : adult 0.94, senescent drop to 0.78 at 24+
PIPELINE_ID <- "v4_realistic_truths"

MULTINOMIAL_MODELS <- c("constant_nosel", "age_nosel", "constant_sel",
                        "age_sel", "sex_additive_sel", "sex_interaction_sel")


# =====================================================================
# SCENARIO TABLE -- the single source of truth for the design.
#   generator  : "stage" = the fitted model's own algebra (S1-7)
#                "age"   = age-by-age population, summed into classes (S8-15)
#   truth_from : which survival design the data come from (S8-15 use S7)
# =====================================================================
SCENARIOS <- data.frame(
  id = 1:15,
  name = c("constant_nosel", "plateau_nosel", "plateau_sel", "plateau_sex_sel",
           "senescent_nosel", "senescent_sel", "senescent_sex_sel",
           "nonstationary", "overdispersion", "varying_sel", "all_three",
           "lambda_declining", "lambda_realistic", "lambda_growing",
           "age_based_control"),
  family = c(rep("clean", 7), rep("stress", 4), rep("lambda", 3), "control"),
  generator = c(rep("stage", 7), rep("age", 8)),
  # survival design (only used by S1-7; S8-15 inherit S7)
  surv_shape = c("constant", "plateau", "plateau", "plateau",
                 "senescent", "senescent", "senescent", rep(NA, 8)),
  male_off = c("none", "none", "none", "constant", "none", "none", "growing",
               rep(NA, 8)),
  selectivity = c("flat", "flat", "logistic", "logistic", "flat", "logistic",
                  "logistic", rep(NA, 8)),
  # violations (S8-15)
  lambda_true   = c(rep(1, 11), 0.97, 0.99, 1.03, 1),
  nonstationary = c(rep(FALSE, 7), TRUE,  FALSE, FALSE, TRUE,  rep(FALSE, 4)),
  overdispersed = c(rep(FALSE, 7), FALSE, TRUE,  FALSE, TRUE,  rep(FALSE, 4)),
  varying_sel   = c(rep(FALSE, 7), FALSE, FALSE, TRUE,  TRUE,  rep(FALSE, 4)),
  true_model = c("constant_nosel", "age_nosel", "age_sel", "sex_interaction_sel",
                 "age_nosel", "age_sel", "sex_interaction_sel",
                 rep("sex_interaction_sel", 8)),
  # the Dirichlet-multinomial candidate is only fitted where overdispersion is
  # a question: the stress tests and their control
  fit_ddirch = c(rep(FALSE, 7), rep(TRUE, 4), rep(FALSE, 3), TRUE),
  stringsAsFactors = FALSE
)

candidate_models <- function(scenario){
  row <- SCENARIOS[SCENARIOS$id == scenario, ]
  if(row$fit_ddirch) c(MULTINOMIAL_MODELS, "sex_interaction_ddirch") else
    MULTINOMIAL_MODELS
}


# =====================================================================
# TRUE SURVIVAL SCHEDULES
# =====================================================================
# Truths aligned with the real Ross Sea estimates, so the study tests the
# effects actually reported:
#   * juvenile survival (classes 0-5 and 6-12, shared as in the fitted models)
#     = 0.88 = exp(-0.13): the natural mortality M = 0.13 used for Ross Sea
#     toothfish by the CCAMLR assessment (Mormede & Parker 2018, Review of the
#     Ross Sea region stock assessment); fish under 13 are largely unfished;
#   * adult survival 0.94 (real females 18-23: 0.92-0.95);
#   * senescent drop to 0.78 from age 24 (real females: 0.95 -> 0.78, a drop
#     of 0.16-0.17).
SURV_BASE <- list(
  constant  = rep(0.85, 7),
  plateau   = c(0.88, 0.88, 0.94, 0.94, 0.94, 0.94, 0.94),  # juvenile, then FLAT
  senescent = c(0.88, 0.88, 0.94, 0.94, 0.94, 0.78, 0.78)   # juvenile, flat, then DROP
)

MALE_OFFSET <- list(                                        # on the logit scale
  none     = rep(0, 7),
  constant = c(0, 0, 0, -0.6, -0.6, -0.6, -0.6),
  growing  = c(0, 0, 0, -0.5, -0.7, -0.9, -0.9)
)

logistic_alpha <- function(meds, gamma = 13.6, beta = 0.8){
  a <- 1 / (1 + exp(-beta * (meds - gamma)))
  a[1] <- 0.001                                  # class 0-5 ~ never selected
  a
}

scenario_truth <- function(scenario){
  ref <- if(scenario %in% 1:7) scenario else 7   # S8-15 use the S7 truth
  row <- SCENARIOS[SCENARIOS$id == ref, ]
  S   <- S_GLOBAL

  p_f <- SURV_BASE[[row$surv_shape]]
  p_m <- plogis(qlogis(p_f) + MALE_OFFSET[[row$male_off]])
  p_f[S] <- p_f[S-1]; p_m[S] <- p_m[S-1]         # plus-group constraint

  alpha <- if(row$selectivity == "flat") rep(1, S) else logistic_alpha(MEDS_GLOBAL)
  list(p_f = p_f, p_m = p_m, alpha = alpha)
}


# =====================================================================
# GENERATOR 1 -- "stage" (S1-7): the fitted model's own algebra.
# Same formulas as stage_proportions() in models_nimble.R, in plain R.
# =====================================================================
expected_props_stage <- function(p, alpha, d, lambda){
  S <- length(p)
  g <- z <- w <- ey <- numeric(S)
  for(s in 1:(S-1)){
    g[s] <- (p[s]^d[s] * (1 - p[s])) / (1 - p[s]^d[s])
    z[s] <- ((1 - p[s]^(d[s]-1)) / (1 - p[s]^d[s])) * p[s]
  }
  g[S] <- 0; z[S] <- p[S]
  w[1] <- 1
  for(s in 1:(S-1)) w[s+1] <- g[s] / (lambda - z[s+1]) * w[s]
  C <- w / sum(w)

  ey[1:(S-1)] <- alpha[1:(S-1)] * C[1:(S-1)]       # selectivity x abundance
  ey[S] <- C[S]                                    # plus group, fully selected
  ey / sum(ey)
}

simulate_stage <- function(truth, N_total){
  n_sex <- floor(N_total / 2)
  ey_f <- expected_props_stage(truth$p_f, truth$alpha, D_GLOBAL, 1)
  ey_m <- expected_props_stage(truth$p_m, truth$alpha, D_GLOBAL, 1)
  rbind(Female = as.vector(rmultinom(1, n_sex, ey_f)),
        Male   = as.vector(rmultinom(1, n_sex, ey_m)))
}


# =====================================================================
# GENERATOR 2 -- "age" (S8-15): an age-structured population.
# Abundance at age a = recruitment(a years ago) * l(a) * lambda^(-a), summed
# into the 7 classes; selectivity applied to each class; optional Dirichlet
# overdispersion; then a multinomial sample.
# =====================================================================
stage_of_age <- function(a) findInterval(a, c(0, 6, 13, 18, 21, 24, 27))

survivorship <- function(p){                       # l(a), a = 0 .. MAX_AGE-1
  s_age <- p[stage_of_age(0:(MAX_AGE - 2))]
  c(1, cumprod(s_age))
}

class_structure <- function(p, lambda, sigma_R, T_burn = 60){
  ages <- 0:(MAX_AGE - 1)
  R    <- exp(rnorm(T_burn, -sigma_R^2 / 2, sigma_R))   # = 1 when sigma_R = 0
  abundance <- R[T_burn - ages] * survivorship(p) * lambda^(-ages)
  by_class  <- tapply(abundance, stage_of_age(ages), sum)
  by_class / sum(by_class)
}

simulate_age <- function(truth, N_total, row){
  n_sex <- floor(N_total / 2)
  one_sex <- function(p){
    cls <- class_structure(p, row$lambda_true,
                           sigma_R = if(row$nonstationary) SIGMA_R else 0)
    gam <- if(row$varying_sel) rnorm(1, 13.6, SIGMA_GAMMA) else 13.6
    bet <- if(row$varying_sel) max(0.2, rnorm(1, 0.8, SIGMA_BETA)) else 0.8
    ey  <- cls * logistic_alpha(MEDS_GLOBAL, gam, bet)
    ey  <- ey / sum(ey)
    if(row$overdispersed){
      ey <- rgamma(length(ey), ey * TAU_OD); ey <- ey / sum(ey)
    }
    as.vector(rmultinom(1, n_sex, ey))
  }
  rbind(Female = one_sex(truth$p_f), Male = one_sex(truth$p_m))
}


# =====================================================================
# SCORING ONE FIT AGAINST THE TRUTH
# =====================================================================
score_fit <- function(est, truth){
  p_est <- est[est$parameter == "p", ]
  if(all(is.na(p_est$sex))){                      # pooled model: same p for both
    p_est <- rbind(transform(p_est, sex = "Female"), transform(p_est, sex = "Male"))
  }
  p_est <- p_est[order(p_est$sex, p_est$stage), ]
  true_p <- c(truth$p_f, truth$p_m)               # Female then Male, by stage
  data.frame(
    rmse     = sqrt(mean((p_est$mean - true_p)^2)),
    bias     = mean(p_est$mean - true_p),
    coverage = mean(true_p >= p_est$q2.5 & true_p <= p_est$q97.5))
}

# the selection rule applied to the real data
select_model <- function(res){
  ok   <- res$converged & is.finite(res$DIC)
  adeq <- ok & res$bp > 0.05 & res$bp < 0.95
  mult <- res$likelihood == "multinomial"
  pick <- function(i) if(any(i)) which(i)[which.min(res$DIC[i])] else NA_integer_

  winner_dic <- pick(ok & mult)
  selected   <- pick(adeq & mult)
  if(is.na(selected)) selected <- pick(adeq & !mult)   # overdispersion route
  if(is.na(selected)) selected <- winner_dic           # nothing adequate

  res$winner_dic <- seq_len(nrow(res)) %in% winner_dic
  res$selected   <- seq_len(nrow(res)) %in% selected
  res
}


# =====================================================================
# ONE REPLICATE: simulate one data set, fit every candidate, score them.
# `compiled` is the list of pre-compiled chains built once per worker.
# =====================================================================
run_one_replicate <- function(scenario, N_total, rep, compiled, mcmc,
                              rhat_ok){
  row   <- SCENARIOS[SCENARIOS$id == scenario, ]
  truth <- scenario_truth(scenario)
  S     <- S_GLOBAL

  # data: seed = rep, so every scenario sees the same random stream for a
  # given replicate (common random numbers -> sharper scenario comparisons)
  set.seed(rep)
  y <- if(row$generator == "stage") simulate_stage(truth, N_total) else
                                    simulate_age(truth, N_total, row)
  dat <- list(y = y, N = rowSums(y))
  cst <- list(S = S, G = 2, d = D_GLOBAL, meds = MEDS_GLOBAL, male = c(0, 1),
              lambda = 1, class_par = CLASS_PAR, K = K_PAR,
              alpha_flat = rep(1, S))

  mcmc_seed <- scenario * 1e7 + N_total * 100 + rep   # unique per replicate

  rows <- list(); ests <- list()
  for(model in candidate_models(scenario)){
    t0 <- Sys.time()
    out <- tryCatch({
      fit   <- run_chains(compiled[[model]], model, dat, cst, mcmc,
                          seed = mcmc_seed, rhat_ok = rhat_ok)
      stats <- fit_statistics(fit$samples, model, dat$y)
      est   <- summarise_draws(fit$samples, model)
      list(row = data.frame(model = model,
                            likelihood = MODEL_SPECS[[model]]$likelihood,
                            converged = is.finite(fit$max_rhat) && fit$max_rhat < rhat_ok,
                            maxRhat = fit$max_rhat,
                            worst_param = worst_rhat_param(fit$samples),
                            n_iter = fit$n_iter,
                            DIC = stats$DIC, pD = stats$pD, bp = stats$bp,
                            score_fit(est, truth),
                            error = NA_character_, stringsAsFactors = FALSE),
           est = est)
    }, error = function(e){
      list(row = data.frame(model = model,
                            likelihood = MODEL_SPECS[[model]]$likelihood,
                            converged = FALSE, maxRhat = NA_real_,
                            worst_param = NA_character_, n_iter = NA_real_,
                            DIC = NA_real_, pD = NA_real_, bp = NA_real_,
                            rmse = NA_real_, bias = NA_real_, coverage = NA_real_,
                            error = conditionMessage(e), stringsAsFactors = FALSE),
           est = NULL)
    })
    out$row$minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    rows[[model]] <- out$row
    if(!is.null(out$est)){
      out$est$converged <- out$row$converged
      ests[[model]] <- out$est
    }
  }

  res <- select_model(do.call(rbind, rows))

  stamp <- function(df){
    df$scenario_n <- scenario; df$scenario <- row$name; df$family <- row$family
    df$N_total <- N_total; df$rep <- rep; df
  }
  res$true_model <- row$true_model

  counts <- data.frame(sex = rep(c("Female", "Male"), each = S),
                       stage_idx = rep(seq_len(S), 2),
                       count = c(y[1, ], y[2, ]))
  counts$prop <- counts$count / rep(rowSums(y), each = S)

  list(pipeline  = PIPELINE_ID,
       results   = stamp(res),
       estimates = stamp(do.call(rbind, ests)),
       counts    = stamp(counts))
}
