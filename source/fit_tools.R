# =====================================================================
# fit_tools.R
# Everything needed to FIT a NIMBLE model and turn its draws into the numbers
# we report: Rhat, DIC, Bayesian p-value and posterior summaries.
#
# Two ways to run chains, one per use case:
#
#   * build_chains() + run_chains()   (simulation study)
#     Each worker compiles every model ONCE (one compiled copy per chain) and
#     then, replicate after replicate, only swaps the data in. Compiling is
#     the slow part of NIMBLE, so this is what makes 4,500 replicates feasible.
#     Chains run one after the other inside the worker; the parallelism is
#     across replicates.
#
#   * run_one_chain()                  (real application)
#     Builds, compiles and runs a single chain. The real application sends
#     every (model x chain) to its own core, so chains run in parallel.
#
# Both mimic jagsUI::autojags: burn-in + a first block of iterations, then, if
# Rhat is not below the threshold, the SAME chains are continued by another
# block (earlier draws discarded, as autojags does with save.all.iter = FALSE),
# up to a maximum number of iterations.
#
# Sourced by the run scripts. Not run standalone.
# Author: Etienne Rouby
# =====================================================================

library(nimble)
library(coda)

# =====================================================================
# 0. SAMPLERS
# Slice samplers for every parameter (what JAGS uses), and the two selectivity
# parameters beta1 (steepness) and gamma1 (age at 50%) sampled TOGETHER by an
# adaptive slice sampler (AF_slice), because they are strongly correlated.
# In tests on simulated data (S3, S7, S15, N = 2000) NIMBLE's default random-
# walk samplers left 7 of 12 fits with Rhat > 1.1 after 10,000 iterations
# (worst: beta1, gamma1); this set-up converged in 12 of 12 (median Rhat 1.02).
# Each iteration costs more, but far fewer iterations are needed.
# The same block is used for the selectivity variants (models 9-15): all
# their selectivity parameters (names starting with "sel_") are sampled
# together, for the same reason. For models 3-8 the block is still
# {beta1, gamma1}, so nothing changes for them.
# =====================================================================
configure_samplers <- function(Rmodel, monitors){
  conf <- configureMCMC(Rmodel, monitors = monitors, onlySlice = TRUE,
                        print = FALSE)
  sel_nodes <- grep("^(beta1|gamma1|sel_)",
                    Rmodel$getNodeNames(stochOnly = TRUE, includeData = FALSE),
                    value = TRUE)
  if(length(sel_nodes) >= 2){
    conf$removeSamplers(sel_nodes)
    conf$addSampler(target = sel_nodes, type = "AF_slice")
  }
  conf
}

# =====================================================================
# 1. COMPILING AND RUNNING (simulation study)
# =====================================================================

# Build and compile n_chains independent copies of one model. `dat` is only a
# template here (right dimensions); the real data are swapped in later.
build_chains <- function(model, cst, dat, n_chains){
  spec <- MODEL_SPECS[[model]]
  lapply(seq_len(n_chains), function(ch){
    Rmodel <- nimbleModel(spec$code, constants = cst, data = dat,
                          inits = make_inits(model, dat, cst),
                          check = FALSE, calculate = FALSE)
    conf   <- configure_samplers(Rmodel, spec$monitors)
    Rmcmc  <- buildMCMC(conf)
    Cmodel <- compileNimble(Rmodel)
    Cmcmc  <- compileNimble(Rmcmc, project = Rmodel)
    list(Cmodel = Cmodel, Cmcmc = Cmcmc)
  })
}

# Put new data and fresh initial values into an already compiled chain.
load_data_and_inits <- function(chain, model, dat, cst){
  for(nm in names(dat)) chain$Cmodel[[nm]] <- dat[[nm]]
  inits <- make_inits(model, dat, cst)
  for(nm in names(inits)){
    v <- inits[[nm]]
    if(anyNA(v)) v[is.na(v)] <- 0     # deterministic slots, overwritten below
    chain$Cmodel[[nm]] <- v
  }
  chain$Cmodel$calculate()
  invisible(chain)
}

# Run all chains of one model on one data set, extending until Rhat < rhat_ok
# or until mcmc$maxiter post-burn-in iterations have been run.
run_chains <- function(chains, model, dat, cst, mcmc, seed, rhat_ok){
  n_chains <- length(chains)
  set.seed(seed)
  chain_seeds <- sample.int(1e8, n_chains)

  for(ch in seq_len(n_chains)){
    set.seed(chain_seeds[ch])
    load_data_and_inits(chains[[ch]], model, dat, cst)
    chains[[ch]]$Cmcmc$run(niter = mcmc$burn + mcmc$iter, nburnin = mcmc$burn,
                           thin = mcmc$thin, reset = TRUE, progressBar = FALSE)
  }
  samples <- collect_samples(chains)
  rhat    <- max_rhat(samples)
  n_iter  <- mcmc$iter

  while((!is.finite(rhat) || rhat >= rhat_ok) && n_iter < mcmc$maxiter){
    for(ch in seq_len(n_chains)){
      chains[[ch]]$Cmcmc$run(niter = mcmc$iter, thin = mcmc$thin,
                             reset = FALSE, resetMV = TRUE, progressBar = FALSE)
    }
    samples <- collect_samples(chains)
    rhat    <- max_rhat(samples)
    n_iter  <- n_iter + mcmc$iter
  }

  list(samples = samples, max_rhat = rhat, n_iter = n_iter)
}

collect_samples <- function(chains){
  as.mcmc.list(lapply(chains, function(ch) as.mcmc(as.matrix(ch$Cmcmc$mvSamples))))
}


# =====================================================================
# 2. ONE CHAIN, BUILT FROM SCRATCH (real application)
# Returns the draws and the last state of the chain, so a later round can
# continue from where this one stopped.
# =====================================================================
run_one_chain <- function(model, cst, dat, inits, burn, iter, thin, seed){
  set.seed(seed)
  spec   <- MODEL_SPECS[[model]]
  Rmodel <- nimbleModel(spec$code, constants = cst, data = dat, inits = inits,
                        check = FALSE)
  conf   <- configure_samplers(Rmodel, spec$monitors)
  Rmcmc  <- buildMCMC(conf)
  Cmodel <- compileNimble(Rmodel)
  Cmcmc  <- compileNimble(Rmcmc, project = Rmodel)

  Cmcmc$run(niter = burn + iter, nburnin = burn, thin = thin,
            reset = TRUE, progressBar = FALSE)

  last_state <- lapply(setNames(names(inits), names(inits)),
                       function(nm) Cmodel[[nm]])

  list(samples = as.matrix(Cmcmc$mvSamples), last_state = last_state)
}


# =====================================================================
# 3. CONVERGENCE
# Gelman-Rubin Rhat on every monitored quantity except the bookkeeping nodes
# (ey_p, theta) and columns that never move (e.g. b_per[1] fixed at 0).
# =====================================================================
rhat_table <- function(samples){
  keep <- !grepl(paste0("^(", paste(c(NOT_FOR_RHAT, NOT_FOR_RHAT_ONLY),
                                    collapse = "|"), ")\\["),
                 varnames(samples))
  sub  <- samples[, keep, drop = FALSE]
  moving <- apply(as.matrix(sub), 2, sd) > 0
  sub  <- sub[, moving, drop = FALSE]
  rh <- gelman.diag(sub, autoburnin = FALSE, multivariate = FALSE)$psrf[, 1]
  data.frame(parameter = names(rh), rhat = as.numeric(rh))
}

max_rhat <- function(samples){
  rh <- tryCatch(rhat_table(samples)$rhat, error = function(e) NA_real_)
  if(all(is.na(rh))) return(NA_real_)
  max(rh, na.rm = TRUE)
}

worst_rhat_param <- function(samples){
  rt <- tryCatch(rhat_table(samples), error = function(e) NULL)
  if(is.null(rt) || nrow(rt) == 0) return(NA_character_)
  rt$parameter[which.max(rt$rhat)]
}


# =====================================================================
# 4. DIC AND BAYESIAN P-VALUE, from the draws of the cell probabilities
# =====================================================================

# The data as a list of rows (one multinomial each): y[G, S] -> G rows,
# y[G, Q, S] -> G*Q rows (sex within period).
data_rows <- function(y){
  if(length(dim(y)) == 2) return(lapply(seq_len(nrow(y)), function(i) y[i, ]))
  rows <- list()
  for(q in seq_len(dim(y)[2])) for(i in seq_len(dim(y)[1]))
    rows[[length(rows) + 1]] <- y[i, q, ]
  rows
}

# Matching draws of the cell probabilities: one (draws x S) matrix per row.
prob_draws <- function(draws, prob_node, y){
  S <- dim(y)[length(dim(y))]

  if(length(dim(y)) == 2){
    G <- nrow(y)
    shared <- paste0(prob_node, "[1]") %in% colnames(draws)   # non-sex models
    lapply(seq_len(G), function(i){
      nm <- if(shared) sprintf("%s[%d]", prob_node, 1:S) else
                       sprintf("%s[%d, %d]", prob_node, i, 1:S)
      draws[, nm, drop = FALSE]
    })
  } else {
    G <- dim(y)[1]; Q <- dim(y)[2]
    out <- list()
    for(q in seq_len(Q)) for(i in seq_len(G))
      out[[length(out) + 1]] <-
        draws[, sprintf("%s[%d, %d, %d]", prob_node, i, q, 1:S), drop = FALSE]
    out
  }
}

# Multinomial log-likelihood of one row, for every draw at once.
multinom_loglik <- function(y_row, prob){
  N <- sum(y_row)
  ll_cells <- sweep(log(prob), 2, y_row, "*")
  ll_cells[, y_row == 0] <- 0                     # 0 * log(anything) = 0
  lfactorial(N) - sum(lfactorial(y_row)) + rowSums(ll_cells)
}

# Dirichlet-multinomial log-likelihood of one row (theta integrated out),
# alpha = tau * prob; same formula as dDirchMulti in models_nimble.R.
dirmult_loglik <- function(y_row, prob, tau){
  N <- sum(y_row)
  a <- prob * tau                                   # draws x S
  lfactorial(N) - sum(lfactorial(y_row)) +
    lgamma(tau) - rowSums(lgamma(a)) +
    rowSums(lgamma(sweep(a, 2, y_row, "+"))) - lgamma(tau + N)
}

# Deviance-based G statistic used for the Bayesian p-value (as in the JAGS
# files): 2 * sum y * log(y / (N * p)), with 0 * log(0) = 0.
g_stat <- function(y_row, prob_row){
  N <- sum(y_row); keep <- y_row > 0
  2 * sum(y_row[keep] * log(y_row[keep] / (N * prob_row[keep])))
}

# DIC (jagsUI definition: pD = var(D) / 2) and Bayesian p-value.
# For the Dirichlet-multinomial both use the marginal likelihood: new data are
# drawn as theta ~ Dirichlet(tau * ey_p), then y_new ~ Multinomial(theta).
fit_statistics <- function(samples, model, y){
  draws <- as.matrix(samples)
  rows  <- data_rows(y)
  probs <- prob_draws(draws, MODEL_SPECS[[model]]$prob_node, y)
  is_dm <- MODEL_SPECS[[model]]$likelihood == "dirichlet-multinomial"
  tau   <- if(is_dm) draws[, "tau"] else NULL

  if(is_dm){
    deviance <- -2 * Reduce(`+`, Map(function(yr, pr) dirmult_loglik(yr, pr, tau),
                                     rows, probs))
  } else {
    deviance <- -2 * Reduce(`+`, Map(multinom_loglik, rows, probs))
  }

  n_draws <- nrow(draws)
  g_obs <- g_new <- numeric(n_draws)
  for(k in seq_len(n_draws)){
    for(r in seq_along(rows)){
      pr <- probs[[r]][k, ]
      draw_p <- pr
      if(is_dm){
        draw_p <- rgamma(length(pr), shape = pr * tau[k])
        draw_p <- draw_p / sum(draw_p)
      }
      y_new <- as.vector(rmultinom(1, sum(rows[[r]]), draw_p))
      g_obs[k] <- g_obs[k] + g_stat(rows[[r]], pr)
      g_new[k] <- g_new[k] + g_stat(y_new, pr)
    }
  }

  pD <- var(deviance) / 2
  list(DIC = mean(deviance) + pD, pD = pD, bp = mean(g_new >= g_obs))
}


# =====================================================================
# 5. POSTERIOR SUMMARIES
# One tidy row per monitored quantity (bookkeeping nodes dropped), with
# sex / period / stage indices split out when present.
# =====================================================================
summarise_draws <- function(samples, model){
  draws <- as.matrix(samples)
  keep  <- !grepl(paste0("^(", paste(NOT_FOR_RHAT, collapse = "|"), ")\\["),
                  colnames(draws))
  draws <- draws[, keep, drop = FALSE]

  out <- data.frame(
    node   = colnames(draws),
    mean   = colMeans(draws),
    sd     = apply(draws, 2, sd),
    q2.5   = apply(draws, 2, quantile, 0.025),
    q50    = apply(draws, 2, quantile, 0.500),
    q97.5  = apply(draws, 2, quantile, 0.975),
    row.names = NULL, stringsAsFactors = FALSE)

  out$parameter <- sub("\\[.*$", "", out$node)
  idx <- regmatches(out$node, regexpr("(?<=\\[).*(?=\\])", out$node, perl = TRUE))
  out$index <- NA_character_
  out$index[grepl("\\[", out$node)] <- idx

  # p is p[stage], p[sex, stage] or p[sex, period, stage]
  parts <- strsplit(ifelse(is.na(out$index), "", out$index), ",\\s*")
  n_idx <- lengths(parts)
  is_p  <- out$parameter == "p"
  out$sex <- NA_character_; out$period <- NA_integer_; out$stage <- NA_integer_
  out$stage[is_p] <- as.integer(sapply(parts[is_p], function(x) x[length(x)]))
  sx <- is_p & n_idx >= 2
  out$sex[sx] <- c("Female", "Male")[as.integer(sapply(parts[sx], `[`, 1))]
  pr <- is_p & n_idx == 3
  out$period[pr] <- as.integer(sapply(parts[pr], `[`, 2))
  # b[k], b_sex[k] are per class too
  # (b[k], b_sex[k], p_par[k] are indexed by SURVIVAL PARAMETER k, not by age
  #  class -- see CLASS_PAR in models_nimble.R -- so no stage is attached.)

  out$model <- model
  out[, c("model", "parameter", "node", "sex", "period", "stage",
          "mean", "sd", "q2.5", "q50", "q97.5")]
}


# =====================================================================
# 6. FIT SEVERAL MODELS IN PARALLEL, ONE JOB PER (MODEL x CHAIN)
# Same procedure as in 02_run_real_application.R, packed in a function so
# other scripts (e.g. 04_haul_sensitivity.R) can reuse it: round 1 runs every
# chain; models whose Rhat is not below rhat_ok are continued from the last
# state of each chain (earlier draws dropped), until mcmc$maxiter.
# `inputs` is a named list (one entry per model) of list(cst = , dat = ).
# The cluster `cl` must already have sourced models_nimble.R and fit_tools.R.
# =====================================================================
fit_models_parallel <- function(cl, inputs, mcmc, n_chains, rhat_ok,
                                continue_burn, seed){
  models <- names(inputs)
  set.seed(seed)
  state <- expand.grid(model = models, chain = seq_len(n_chains),
                       stringsAsFactors = FALSE)
  state$seed  <- sample.int(1e8, nrow(state))
  state$inits <- lapply(state$model, function(m)
    make_inits(m, inputs[[m]]$dat, inputs[[m]]$cst))

  fits <- list(); pending <- models; round <- 1
  while(length(pending) > 0){
    jobs <- which(state$model %in% pending)
    burn <- if(round == 1) mcmc$burn else continue_burn
    cat(sprintf("Round %d: %d chains\n", round, length(jobs)))

    job_list <- lapply(jobs, function(j) list(
      model = state$model[j], inputs = inputs[[state$model[j]]],
      inits = state$inits[[j]], seed = state$seed[j] + round,
      burn = burn, iter = mcmc$iter, thin = mcmc$thin))
    out <- parallel::parLapplyLB(cl, job_list, function(job)
      run_one_chain(job$model, job$inputs$cst, job$inputs$dat, job$inits,
                    burn = job$burn, iter = job$iter, thin = job$thin,
                    seed = job$seed))

    for(m in unique(state$model[jobs])){
      k <- which(state$model[jobs] == m)
      samples <- as.mcmc.list(lapply(out[k], function(o) as.mcmc(o$samples)))
      n_iter  <- if(is.null(fits[[m]])) mcmc$iter else fits[[m]]$n_iter + mcmc$iter
      fits[[m]] <- list(samples = samples, n_iter = n_iter, rounds = round,
                        max_rhat = max_rhat(samples))
      state$inits[state$model == m] <- lapply(out[k], `[[`, "last_state")
      cat(sprintf("  %-28s max Rhat = %.3f after %d iterations\n",
                  m, fits[[m]]$max_rhat, n_iter))
    }
    pending <- names(fits)[sapply(fits, function(f)
      (!is.finite(f$max_rhat) || f$max_rhat >= rhat_ok) && f$n_iter < mcmc$maxiter)]
    round <- round + 1
  }

  for(m in models){
    fits[[m]]$stats <- fit_statistics(fits[[m]]$samples, m, inputs[[m]]$dat$y)
    fits[[m]]$rhat  <- rhat_table(fits[[m]]$samples)
  }
  fits[models]
}
