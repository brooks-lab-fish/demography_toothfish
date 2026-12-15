# =====================================================================
# models_nimble.R
# All candidate age-at-harvest models, written for NIMBLE.
#
# These are direct ports of the JAGS models in ../model/*.txt. The only
# structural change: the stable-stage algebra (g, z, w, C, ey) that was
# copy-pasted into every JAGS file now lives ONCE, in the nimbleFunction
# stage_proportions() below. Every model calls it, so a change to the
# demographic machinery is made in one place and applies to all models.
#
# What is NOT in the models any more (moved to R, see source/fit_tools.R):
#   * y_new, g_obs, g_new, bp  -> the posterior predictive check is computed
#     from the posterior draws of ey_p. This keeps bp out of Rhat (its Rhat is
#     meaningless, it is a 0/1 indicator) and avoids 0 * log(0) for empty
#     classes.
#   * DIC                       -> computed from the same draws, with the same
#     definition as jagsUI (pD = var(deviance) / 2).
#
# Prior translation JAGS -> NIMBLE (careful, the parameterisations differ):
#   JAGS dnorm(13.6, 0.25)  is mean, PRECISION  -> NIMBLE dnorm(13.6, sd = 2)
#   JAGS dgamma(2, 2)       is shape, rate      -> NIMBLE dgamma(2, 2)  (same)
#   JAGS dlogis(0, 1)       is location, scale  -> NIMBLE dlogis(0, 1)  (same)
#
# Sourced by the run scripts. Not run standalone.
# Author: Etienne Rouby
# =====================================================================

library(nimble)

# =====================================================================
# SURVIVAL PARAMETERS PER AGE CLASS
# Each of the 7 age classes points to one survival parameter:
#   classes : 0-5  6-12  13-17  18-20  21-23  24-26  27+
#   param   :  1    1     2      3      4      5     5
# * 0-5 and 6-12 SHARE one juvenile survival (0-12 yr). With 22 fish aged
#   0-5 the data cannot separate the two (posterior correlation -0.87 between
#   them, very different splits fitting equally well). Survival to age 13 is
#   identified; how it splits between 0-5 and 6-12 is not.
# * 24-26 and 27+ share one survival (plus group), as before.
# The two juvenile classes are kept separate for the STAGE STRUCTURE and
# SELECTIVITY (selectivity differs a lot between ages 5 and 10); only their
# survival is shared. Skelly's within-class algebra assumes constant survival
# within a class, so two classes with equal survival reproduce exactly the
# age structure of one 13-year class.
# =====================================================================
CLASS_PAR <- c(1, 1, 2, 3, 4, 5, 5)
K_PAR     <- max(CLASS_PAR)

# =====================================================================
# STABLE-STAGE MACHINERY (Skelly et al. 2023, after Udevitz & Ballachey 1998)
#
# Takes a survival schedule p[1:S] (p[S] is the plus group), class durations
# d[1:S], selectivity alpha[1:S] and lambda, and returns the expected
# proportion of the harvest in each class.
#
# Expected harvest follows Skelly et al. (2023) eq. 1:
#       ey[s] = alpha[s] * C[s]
# i.e. selectivity multiplies EVERY fish of class s. All fish of a class share
# the same catchability, set by the age of the class (gear, depth, size), not
# by whether they entered the class this year.
#
# CHANGED from the original JAGS code, which had
#       ey[s] = g[s-1] * C[s-1] + z[s] * C[s] * alpha[s]
# (selectivity on the fish that stayed in the class only; newcomers counted as
# fully selected). That made the effective selectivity 1 - z[s] * (1 - alpha[s])
# instead of alpha[s] -- about x4 too high for 6-12 -- and biased survival in
# the partially selected classes. Without selectivity (alpha = 1) the two
# forms are identical, because newcomers + stayers = lambda * C[s].
# =====================================================================
stage_proportions <- nimbleFunction(
  run = function(p = double(1), alpha = double(1), d = double(1),
                 lambda = double(0)) {
    returnType(double(1))

    S  <- length(p)
    g  <- numeric(length = S, value = 0)
    z  <- numeric(length = S, value = 0)
    w  <- numeric(length = S, value = 0)
    ey <- numeric(length = S, value = 0)

    # probability to stay in (z) or graduate from (g) each class
    for(s in 1:(S-1)){
      g[s] <- (p[s]^d[s] * (1 - p[s])) / (1 - p[s]^d[s])
      z[s] <- ((1 - p[s]^(d[s]-1)) / (1 - p[s]^d[s])) * p[s]
    }
    g[S] <- 0
    z[S] <- p[S]

    # stable stage distribution
    w[1] <- 1
    for(s in 1:(S-1)){
      w[s+1] <- g[s] / (lambda - z[s+1]) * w[s]
    }
    C <- w / sum(w)

    # expected harvest in each class: selectivity x abundance
    for(s in 1:(S-1)){
      ey[s] <- alpha[s] * C[s]
    }
    ey[S] <- C[S]                                     # plus group, fully selected

    return(ey / sum(ey))
  })

# ---------------------------------------------------------------------
# Same machinery, but selectivity ALSO applies to the plus group:
#       ey[s] = alpha[s] * C[s]   for every class, 27+ included.
# Needed for dome-shaped selectivity, where the oldest fish are LESS
# selected than fish at the mode. stage_proportions() above keeps the plus
# group fully selected; with a logistic curve the two give the same answer in
# practice (alpha at age 29 is > 0.999 for the curve we estimate), so the
# logistic models keep using it and their results are unchanged.
# ---------------------------------------------------------------------
stage_proportions_full <- nimbleFunction(
  run = function(p = double(1), alpha = double(1), d = double(1),
                 lambda = double(0)) {
    returnType(double(1))

    S <- length(p)
    g <- numeric(length = S, value = 0)
    z <- numeric(length = S, value = 0)
    w <- numeric(length = S, value = 0)

    for(s in 1:(S-1)){
      g[s] <- (p[s]^d[s] * (1 - p[s])) / (1 - p[s]^d[s])
      z[s] <- ((1 - p[s]^(d[s]-1)) / (1 - p[s]^d[s])) * p[s]
    }
    g[S] <- 0
    z[S] <- p[S]

    w[1] <- 1
    for(s in 1:(S-1)){
      w[s+1] <- g[s] / (lambda - z[s+1]) * w[s]
    }
    C <- w / sum(w)

    ey <- alpha * C                                   # plus group included
    return(ey / sum(ey))
  })

# ---------------------------------------------------------------------
# DOUBLE-NORMAL (DOME) SELECTIVITY, Casal2 form, as in the CCAMLR Ross Sea
# toothfish assessment:
#   alpha(x) = 2^(-((x - a1) / sL)^2)   for x <= a1   (ascending limb)
#   alpha(x) = 2^(-((x - a1) / sR)^2)   for x >  a1   (descending limb)
# a1 = age of full selectivity (the mode); sL, sR = widths of the two limbs:
# selectivity is 0.5 at age a1 - sL and at age a1 + sR. A large sR means the
# curve hardly comes down (close to asymptotic, i.e. logistic-like).
# The height of the curve (Casal2 "amax") is not needed: each multinomial is
# normalised, so only RELATIVE selectivity between classes is identifiable.
# ---------------------------------------------------------------------
double_normal <- nimbleFunction(
  run = function(x = double(0), a1 = double(0), sL = double(0),
                 sR = double(0)) {
    returnType(double(0))
    if(x <= a1) return(2^(-((x - a1) / sL)^2))
    return(2^(-((x - a1) / sR)^2))
  })


# =====================================================================
# 1. CONSTANT SURVIVAL, NO SELECTIVITY  (was model_tf_simulated_survival~1.txt)
# One survival shared across sexes and classes. Fit to the same two-sex count
# matrix as every other model so DIC is comparable.
# =====================================================================
code_constant_nosel <- nimbleCode({
  p_const ~ dunif(0, 1)
  for(s in 1:S){ p[s] <- p_const }

  ey_p[1:S] <- stage_proportions(p[1:S], alpha_flat[1:S], d[1:S],
                                 lambda)
  for(i in 1:G){
    y[i, 1:S] ~ dmulti(prob = ey_p[1:S], size = N[i])
  }
})

# =====================================================================
# 2. AGE-VARYING SURVIVAL, NO SELECTIVITY  (was ..._survival~age.txt)
# =====================================================================
code_age_nosel <- nimbleCode({
  for(k in 1:K){ p_par[k] ~ dunif(0, 1) }
  for(s in 1:S){ p[s] <- p_par[class_par[s]] }

  ey_p[1:S] <- stage_proportions(p[1:S], alpha_flat[1:S], d[1:S],
                                 lambda)
  for(i in 1:G){
    y[i, 1:S] ~ dmulti(prob = ey_p[1:S], size = N[i])
  }
})

# =====================================================================
# 3. CONSTANT SURVIVAL, WITH SELECTIVITY  (was ..._selectivity_survival~1.txt)
# The proper null model once selectivity is in: is age variation in survival
# needed at all, given selectivity?
# =====================================================================
code_constant_sel <- nimbleCode({
  beta1  ~ dgamma(2, 2)            # steepness, mean = 1
  gamma1 ~ dnorm(13.6, sd = 2)     # age at 50% selectivity

  p_const ~ dunif(0, 1)
  for(s in 1:S){ p[s] <- p_const }

  alpha[1] <- 0.001
  for(s in 2:S){ alpha[s] <- 1 / (1 + exp(-beta1 * (meds[s] - gamma1))) }

  ey_p[1:S] <- stage_proportions(p[1:S], alpha[1:S], d[1:S],
                                 lambda)
  for(i in 1:G){
    y[i, 1:S] ~ dmulti(prob = ey_p[1:S], size = N[i])
  }
})

# =====================================================================
# 4. AGE-VARYING SURVIVAL, WITH SELECTIVITY  (was ..._selectivity_survival~age.txt)
# =====================================================================
code_age_sel <- nimbleCode({
  beta1  ~ dgamma(2, 2)
  gamma1 ~ dnorm(13.6, sd = 2)

  for(k in 1:K){ p_par[k] ~ dunif(0, 1) }
  for(s in 1:S){ p[s] <- p_par[class_par[s]] }

  alpha[1] <- 0.001
  for(s in 2:S){ alpha[s] <- 1 / (1 + exp(-beta1 * (meds[s] - gamma1))) }

  ey_p[1:S] <- stage_proportions(p[1:S], alpha[1:S], d[1:S],
                                 lambda)
  for(i in 1:G){
    y[i, 1:S] ~ dmulti(prob = ey_p[1:S], size = N[i])
  }
})

# =====================================================================
# 5. SEX ADDITIVE  (was model_tf_sex_additive_survival~age.txt)
# One male offset, the same in every class (negative control).
# =====================================================================
code_sex_additive_sel <- nimbleCode({
  beta1  ~ dgamma(2, 2)
  gamma1 ~ dnorm(13.6, sd = 2)

  for(k in 1:K){ b[k] ~ dlogis(0, 1) }       # == uniform(0, 1) on p
  b_sex ~ dlogis(0, 1)

  alpha[1] <- 0.001
  for(s in 2:S){ alpha[s] <- 1 / (1 + exp(-beta1 * (meds[s] - gamma1))) }

  for(i in 1:G){
    for(s in 1:S){
      logit(p[i, s]) <- b[class_par[s]] + b_sex * male[i]
    }

    ey_p[i, 1:S] <- stage_proportions(p[i, 1:S], alpha[1:S], d[1:S],
                                      lambda)
    y[i, 1:S] ~ dmulti(prob = ey_p[i, 1:S], size = N[i])
  }
})

# =====================================================================
# 6. SEX x AGE INTERACTION  (was model_tf_sex_interaction_survival~age.txt)
# One male offset per class. Option (A) of the JAGS file: independent
# dlogis(0, 1) offsets. Options (B, partial pooling) and (C, tight normal) are
# left as comments, exactly as in the JAGS file.
# =====================================================================
code_sex_interaction_sel <- nimbleCode({
  beta1  ~ dgamma(2, 2)
  gamma1 ~ dnorm(13.6, sd = 2)

  for(k in 1:K){ b[k] ~ dlogis(0, 1) }

  # ---- (A) independent offsets (DEFAULT, as in the JAGS file) ----
  for(k in 1:K){ b_sex[k] ~ dlogis(0, 1) }

  # ---- (B) partial pooling ----
  # mu_sex ~ dnorm(0, sd = 2)
  # sd_sex ~ dexp(1)
  # for(k in 1:K){ b_sex[k] ~ dnorm(mu_sex, sd = sd_sex) }

  # ---- (C) tight normal ----
  # for(k in 1:K){ b_sex[k] ~ dnorm(0, sd = 1) }

  alpha[1] <- 0.001
  for(s in 2:S){ alpha[s] <- 1 / (1 + exp(-beta1 * (meds[s] - gamma1))) }

  for(i in 1:G){
    for(s in 1:S){
      logit(p[i, s]) <- b[class_par[s]] + b_sex[class_par[s]] * male[i]
    }

    ey_p[i, 1:S] <- stage_proportions(p[i, 1:S], alpha[1:S], d[1:S],
                                      lambda)
    y[i, 1:S] ~ dmulti(prob = ey_p[i, 1:S], size = N[i])
  }
})

# =====================================================================
# DIRICHLET-MULTINOMIAL DISTRIBUTION (theta integrated out)
# y ~ DM(alpha, size) is exactly "theta ~ Dirichlet(alpha), y ~ Multinomial
# (theta, size)" with theta integrated out analytically (standard NIMBLE
# user-manual example). Used instead of the latent theta of the JAGS file:
#   * with alpha < 1 for the barely-selected 0-5 class, the latent Dirichlet
#     density goes to +infinity as theta -> 0; NIMBLE then printed a warning
#     at every iteration (a 278 GB log in the first full run) and the chains
#     stalled;
#   * without theta, the model has no such boundary, runs faster, and its
#     DIC is computed on the same (marginal) footing as the multinomial models.
# =====================================================================
dDirchMulti <- nimbleFunction(
  run = function(x = double(1), alpha = double(1), size = double(0),
                 log = integer(0, default = 0)) {
    returnType(double(0))
    logProb <- lgamma(size + 1) - sum(lgamma(x + 1)) +
               lgamma(sum(alpha)) - sum(lgamma(alpha)) +
               sum(lgamma(alpha + x)) - lgamma(sum(alpha) + size)
    if(log) return(logProb)
    else return(exp(logProb))
  })

rDirchMulti <- nimbleFunction(
  run = function(n = integer(0), alpha = double(1), size = double(0)) {
    returnType(double(1))
    p <- rdirch(1, alpha)
    return(rmulti(1, size = size, prob = p))
  })


# =====================================================================
# 7. SEX x AGE INTERACTION, DIRICHLET-MULTINOMIAL
#    (was model_tf_sex_interaction_ddirch_survival~age.txt)
# y ~ DM(ey_p * tau): mean proportions ey_p, tau = concentration
# (large tau -> multinomial, small tau -> overdispersion). Same model as the
# JAGS file, with theta integrated out (see dDirchMulti above).
# =====================================================================
code_sex_interaction_ddirch <- nimbleCode({
  beta1  ~ dgamma(2, 2)
  gamma1 ~ dnorm(13.6, sd = 2)
  tau    ~ dgamma(2, 0.01)                   # mean 200

  for(k in 1:K){ b[k] ~ dlogis(0, 1) }
  for(k in 1:K){ b_sex[k] ~ dlogis(0, 1) }   # keep identical to model 6

  alpha[1] <- 0.001
  for(s in 2:S){ alpha[s] <- 1 / (1 + exp(-beta1 * (meds[s] - gamma1))) }

  for(i in 1:G){
    for(s in 1:S){
      logit(p[i, s]) <- b[class_par[s]] + b_sex[class_par[s]] * male[i]
    }

    ey_p[i, 1:S] <- stage_proportions(p[i, 1:S], alpha[1:S], d[1:S],
                                      lambda)
    dir_alpha[i, 1:S] <- ey_p[i, 1:S] * tau   # NIMBLE needs this as its own node
    y[i, 1:S] ~ dDirchMulti(alpha = dir_alpha[i, 1:S], size = N[i])
  }
})

# =====================================================================
# 8. SEX x AGE INTERACTION + PERIOD SHIFT
#    (was model_tf_sex_period_interaction_survival~age.txt)
# One additive logit shift per period, period 1 = reference. Descriptive
# contrast only (see the header of the JAGS file for the caveats).
# =====================================================================
code_sex_period_interaction_sel <- nimbleCode({
  beta1  ~ dgamma(2, 2)
  gamma1 ~ dnorm(13.6, sd = 2)

  for(k in 1:K){ b[k] ~ dlogis(0, 1) }
  for(k in 1:K){ b_sex[k] ~ dlogis(0, 1) }

  b_per[1] <- 0
  for(q in 2:Q){ b_per[q] ~ dlogis(0, 1) }

  alpha[1] <- 0.001
  for(s in 2:S){ alpha[s] <- 1 / (1 + exp(-beta1 * (meds[s] - gamma1))) }

  for(i in 1:G){
    for(q in 1:Q){
      for(s in 1:S){
        logit(p[i, q, s]) <- b[class_par[s]] + b_sex[class_par[s]] * male[i] + b_per[q]
      }

      ey_p[i, q, 1:S] <- stage_proportions(p[i, q, 1:S], alpha[1:S], d[1:S],
                                           lambda)
      y[i, q, 1:S] ~ dmulti(prob = ey_p[i, q, 1:S], size = N[i, q])
    }
  }
})


# =====================================================================
# SELECTIVITY VARIANTS (models 9-15)
# Same survival structures as above, other selectivity curves. Added because
# the CCAMLR Ross Sea assessment (Casal2) uses double-normal, sex-specific
# selectivity, and finds asymptotic selectivity within time blocks but a
# dome when all years are pooled (CCAMLR Stock Assessment Report 2023).
#
#   suffix     curve                                   extra par. vs _sel
#   _sel       logistic, shared (models 3-8)            -
#   _selsex    logistic, age at 50% by sex              +1  sel_gamma[sex]
#   _seldn     double-normal (dome), shared             +1  sel_a1, sel_sL, sel_sR
#   _selper    logistic, by period                      +2  sel_beta[q], sel_gamma[q]
#   _seldnper  double-normal, mode and right limb by    +3  sel_a1[q], sel_sR[q],
#              period, left limb shared                     sel_sL
#
# The variants go on the age (4), sex-additive (5) and sex x period (8)
# models. Not on the sex x age interaction (6): it already has 12 parameters
# for the 12 cells of the two-sex count matrix.
#
# WHY "BY SEX" = AGE AT 50% BY SEX (and not a lower plateau for one sex):
# each sex has its own multinomial, normalised to 1, so multiplying all the
# selectivities of one sex by a constant leaves its likelihood unchanged. Only
# the SHAPE of the curve within a sex is identifiable, not its height.
#
# PRIORS
#   logistic variants: same as models 3-8, beta ~ Gamma(2, 2),
#     gamma ~ Normal(13.6, sd = 2), independently for each sex or period.
#   double-normal: read by eye from the base-case time-invariant ("all")
#     selectivity curves of the 2023 Ross Sea assessment (CCAMLR Stock
#     Assessment Report 2023, Fig. 8; areas S70, SRZ, N70, both sexes); see
#     also Mormede et al. 2014, CCAMLR Science 21:39-62 (Fig. 3).
#       sel_a1 ~ Normal(14, sd = 3.5)        modes read: 11.5-22 yr
#       sel_sL ~ Gamma(6.25, rate = 1.25)    mean 5, sd 2  (read: 3.5-6)
#       sel_sR ~ LogNormal(log 12, sd 0.35)  median 12, 95% 6-24 (read: 7-15)
#     The same priors are used for each period in _seldnper.
#   CAVEAT: the assessment estimates its curves with natural mortality fixed
#   (M = 0.13), so its descending limb also absorbs any drop in old-age
#   survival. Our data cannot separate "fewer old fish caught" (dome) from
#   "fewer old fish alive" (lower 24+ survival) without the prior: always
#   compare the posterior of sel_sR with its prior.
# All variants keep alpha[1] = 0.001 (class 0-5).
# =====================================================================

# ---------------------------------------------------------------------
# 9. AGE-VARYING SURVIVAL, LOGISTIC SELECTIVITY BY SEX (L-sex on model 4)
# Survival shared by the sexes, selectivity not: is the sex difference in the
# catch a difference in catchability rather than in survival?
# ---------------------------------------------------------------------
code_age_selsex <- nimbleCode({
  sel_beta ~ dgamma(2, 2)                                 # shared steepness
  for(i in 1:G){ sel_gamma[i] ~ dnorm(13.6, sd = 2) }     # age at 50%, by sex

  for(k in 1:K){ p_par[k] ~ dunif(0, 1) }
  for(s in 1:S){ p[s] <- p_par[class_par[s]] }

  for(i in 1:G){
    alpha[i, 1] <- 0.001
    for(s in 2:S){ alpha[i, s] <- 1 / (1 + exp(-sel_beta * (meds[s] - sel_gamma[i]))) }

    ey_p[i, 1:S] <- stage_proportions(p[1:S], alpha[i, 1:S], d[1:S],
                                      lambda)
    y[i, 1:S] ~ dmulti(prob = ey_p[i, 1:S], size = N[i])
  }
})

# ---------------------------------------------------------------------
# 10. SEX ADDITIVE, LOGISTIC SELECTIVITY BY SEX (L-sex on model 5)
# ---------------------------------------------------------------------
code_sex_additive_selsex <- nimbleCode({
  sel_beta ~ dgamma(2, 2)
  for(i in 1:G){ sel_gamma[i] ~ dnorm(13.6, sd = 2) }

  for(k in 1:K){ b[k] ~ dlogis(0, 1) }
  b_sex ~ dlogis(0, 1)

  for(i in 1:G){
    alpha[i, 1] <- 0.001
    for(s in 2:S){ alpha[i, s] <- 1 / (1 + exp(-sel_beta * (meds[s] - sel_gamma[i]))) }

    for(s in 1:S){
      logit(p[i, s]) <- b[class_par[s]] + b_sex * male[i]
    }

    ey_p[i, 1:S] <- stage_proportions(p[i, 1:S], alpha[i, 1:S], d[1:S],
                                      lambda)
    y[i, 1:S] ~ dmulti(prob = ey_p[i, 1:S], size = N[i])
  }
})

# ---------------------------------------------------------------------
# 11. AGE-VARYING SURVIVAL, DOUBLE-NORMAL SELECTIVITY (DN on model 4)
# ---------------------------------------------------------------------
code_age_seldn <- nimbleCode({
  sel_a1 ~ dnorm(14, sd = 3.5)                         # age of full selectivity
  sel_sL ~ dgamma(shape = 6.25, rate = 1.25)           # ascending width
  sel_sR ~ dlnorm(meanlog = log(12), sdlog = 0.35)     # descending width

  for(k in 1:K){ p_par[k] ~ dunif(0, 1) }
  for(s in 1:S){ p[s] <- p_par[class_par[s]] }

  alpha[1] <- 0.001
  for(s in 2:S){ alpha[s] <- double_normal(meds[s], sel_a1, sel_sL, sel_sR) }

  ey_p[1:S] <- stage_proportions_full(p[1:S], alpha[1:S], d[1:S],
                                      lambda)
  for(i in 1:G){
    y[i, 1:S] ~ dmulti(prob = ey_p[1:S], size = N[i])
  }
})

# ---------------------------------------------------------------------
# 12. SEX ADDITIVE, DOUBLE-NORMAL SELECTIVITY (DN on model 5)
# ---------------------------------------------------------------------
code_sex_additive_seldn <- nimbleCode({
  sel_a1 ~ dnorm(14, sd = 3.5)
  sel_sL ~ dgamma(shape = 6.25, rate = 1.25)
  sel_sR ~ dlnorm(meanlog = log(12), sdlog = 0.35)

  for(k in 1:K){ b[k] ~ dlogis(0, 1) }
  b_sex ~ dlogis(0, 1)

  alpha[1] <- 0.001
  for(s in 2:S){ alpha[s] <- double_normal(meds[s], sel_a1, sel_sL, sel_sR) }

  for(i in 1:G){
    for(s in 1:S){
      logit(p[i, s]) <- b[class_par[s]] + b_sex * male[i]
    }

    ey_p[i, 1:S] <- stage_proportions_full(p[i, 1:S], alpha[1:S], d[1:S],
                                           lambda)
    y[i, 1:S] ~ dmulti(prob = ey_p[i, 1:S], size = N[i])
  }
})

# ---------------------------------------------------------------------
# 13. SEX x AGE x PERIOD, LOGISTIC SELECTIVITY BY PERIOD (L-per on model 8)
# The fishery changed between periods (gear, depth, areas fished), so the
# selectivity may have changed too. If it did, part of the period shift in
# model 8 may be a selectivity change rather than a survival change.
# ---------------------------------------------------------------------
code_sex_period_interaction_selper <- nimbleCode({
  for(q in 1:Q){
    sel_beta[q]  ~ dgamma(2, 2)
    sel_gamma[q] ~ dnorm(13.6, sd = 2)

    alpha[q, 1] <- 0.001
    for(s in 2:S){ alpha[q, s] <- 1 / (1 + exp(-sel_beta[q] * (meds[s] - sel_gamma[q]))) }
  }

  for(k in 1:K){ b[k] ~ dlogis(0, 1) }
  for(k in 1:K){ b_sex[k] ~ dlogis(0, 1) }

  b_per[1] <- 0
  for(q in 2:Q){ b_per[q] ~ dlogis(0, 1) }

  for(i in 1:G){
    for(q in 1:Q){
      for(s in 1:S){
        logit(p[i, q, s]) <- b[class_par[s]] + b_sex[class_par[s]] * male[i] + b_per[q]
      }

      ey_p[i, q, 1:S] <- stage_proportions(p[i, q, 1:S], alpha[q, 1:S], d[1:S],
                                           lambda)
      y[i, q, 1:S] ~ dmulti(prob = ey_p[i, q, 1:S], size = N[i, q])
    }
  }
})

# ---------------------------------------------------------------------
# 14. SEX x AGE x PERIOD, DOUBLE-NORMAL SELECTIVITY, SHARED (DN on model 8)
# ---------------------------------------------------------------------
code_sex_period_interaction_seldn <- nimbleCode({
  sel_a1 ~ dnorm(14, sd = 3.5)
  sel_sL ~ dgamma(shape = 6.25, rate = 1.25)
  sel_sR ~ dlnorm(meanlog = log(12), sdlog = 0.35)

  alpha[1] <- 0.001
  for(s in 2:S){ alpha[s] <- double_normal(meds[s], sel_a1, sel_sL, sel_sR) }

  for(k in 1:K){ b[k] ~ dlogis(0, 1) }
  for(k in 1:K){ b_sex[k] ~ dlogis(0, 1) }

  b_per[1] <- 0
  for(q in 2:Q){ b_per[q] ~ dlogis(0, 1) }

  for(i in 1:G){
    for(q in 1:Q){
      for(s in 1:S){
        logit(p[i, q, s]) <- b[class_par[s]] + b_sex[class_par[s]] * male[i] + b_per[q]
      }

      ey_p[i, q, 1:S] <- stage_proportions_full(p[i, q, 1:S], alpha[1:S], d[1:S],
                                                lambda)
      y[i, q, 1:S] ~ dmulti(prob = ey_p[i, q, 1:S], size = N[i, q])
    }
  }
})

# ---------------------------------------------------------------------
# 15. SEX x AGE x PERIOD, DOUBLE-NORMAL SELECTIVITY BY PERIOD (DN-per)
# Mode (sel_a1) and descending limb (sel_sR) per period; the ascending limb
# (sel_sL) is shared, because only the 6-12 class sits on it and it cannot
# be estimated twice. This is where the assessment saw the change: a dome
# when all years are pooled, mostly asymptotic within time blocks.
# ---------------------------------------------------------------------
code_sex_period_interaction_seldnper <- nimbleCode({
  sel_sL ~ dgamma(shape = 6.25, rate = 1.25)
  for(q in 1:Q){
    sel_a1[q] ~ dnorm(14, sd = 3.5)
    sel_sR[q] ~ dlnorm(meanlog = log(12), sdlog = 0.35)

    alpha[q, 1] <- 0.001
    for(s in 2:S){ alpha[q, s] <- double_normal(meds[s], sel_a1[q], sel_sL, sel_sR[q]) }
  }

  for(k in 1:K){ b[k] ~ dlogis(0, 1) }
  for(k in 1:K){ b_sex[k] ~ dlogis(0, 1) }

  b_per[1] <- 0
  for(q in 2:Q){ b_per[q] ~ dlogis(0, 1) }

  for(i in 1:G){
    for(q in 1:Q){
      for(s in 1:S){
        logit(p[i, q, s]) <- b[class_par[s]] + b_sex[class_par[s]] * male[i] + b_per[q]
      }

      ey_p[i, q, 1:S] <- stage_proportions_full(p[i, q, 1:S], alpha[q, 1:S], d[1:S],
                                                lambda)
      y[i, q, 1:S] ~ dmulti(prob = ey_p[i, q, 1:S], size = N[i, q])
    }
  }
})


# =====================================================================
# MODEL CATALOGUE
# One entry per model: its code, what it needs, what to monitor, and which
# node carries the cell probabilities used for DIC and the Bayesian p-value
# (ey_p; for the Dirichlet-multinomial, ey_p together with tau).
#   sex    : survival differs by sex (parameters b, b_sex)
#   period : fitted to the sex x period array (parameter b_per)
#   sel    : selectivity curve, "none", "logistic" (shared), "logistic_sex",
#            "logistic_period", "dome" (double-normal, shared), "dome_period"
# =====================================================================
MODEL_SPECS <- list(
  constant_nosel = list(
    code = code_constant_nosel, sex = FALSE, period = FALSE, sel = "none",
    likelihood = "multinomial", prob_node = "ey_p",
    monitors = c("p", "p_const", "ey_p")),

  age_nosel = list(
    code = code_age_nosel, sex = FALSE, period = FALSE, sel = "none",
    likelihood = "multinomial", prob_node = "ey_p",
    monitors = c("p", "p_par", "ey_p")),

  constant_sel = list(
    code = code_constant_sel, sex = FALSE, period = FALSE, sel = "logistic",
    likelihood = "multinomial", prob_node = "ey_p",
    monitors = c("p", "p_const", "beta1", "gamma1", "ey_p")),

  age_sel = list(
    code = code_age_sel, sex = FALSE, period = FALSE, sel = "logistic",
    likelihood = "multinomial", prob_node = "ey_p",
    monitors = c("p", "p_par", "beta1", "gamma1", "ey_p")),

  sex_additive_sel = list(
    code = code_sex_additive_sel, sex = TRUE, period = FALSE, sel = "logistic",
    likelihood = "multinomial", prob_node = "ey_p",
    monitors = c("p", "b", "b_sex", "beta1", "gamma1", "ey_p")),

  sex_interaction_sel = list(
    code = code_sex_interaction_sel, sex = TRUE, period = FALSE, sel = "logistic",
    likelihood = "multinomial", prob_node = "ey_p",
    monitors = c("p", "b", "b_sex", "beta1", "gamma1", "ey_p")),

  sex_interaction_ddirch = list(
    code = code_sex_interaction_ddirch, sex = TRUE, period = FALSE, sel = "logistic",
    likelihood = "dirichlet-multinomial", prob_node = "ey_p",
    monitors = c("p", "b", "b_sex", "beta1", "gamma1", "tau", "ey_p")),

  sex_period_interaction_sel = list(
    code = code_sex_period_interaction_sel, sex = TRUE, period = TRUE, sel = "logistic",
    likelihood = "multinomial", prob_node = "ey_p",
    monitors = c("p", "b", "b_sex", "b_per", "beta1", "gamma1", "ey_p")),

  # ---- selectivity variants (models 9-15) ----
  age_selsex = list(
    code = code_age_selsex, sex = FALSE, period = FALSE, sel = "logistic_sex",
    likelihood = "multinomial", prob_node = "ey_p",
    monitors = c("p", "p_par", "sel_beta", "sel_gamma", "alpha", "ey_p")),

  sex_additive_selsex = list(
    code = code_sex_additive_selsex, sex = TRUE, period = FALSE, sel = "logistic_sex",
    likelihood = "multinomial", prob_node = "ey_p",
    monitors = c("p", "b", "b_sex", "sel_beta", "sel_gamma", "alpha", "ey_p")),

  age_seldn = list(
    code = code_age_seldn, sex = FALSE, period = FALSE, sel = "dome",
    likelihood = "multinomial", prob_node = "ey_p",
    monitors = c("p", "p_par", "sel_a1", "sel_sL", "sel_sR", "alpha", "ey_p")),

  sex_additive_seldn = list(
    code = code_sex_additive_seldn, sex = TRUE, period = FALSE, sel = "dome",
    likelihood = "multinomial", prob_node = "ey_p",
    monitors = c("p", "b", "b_sex", "sel_a1", "sel_sL", "sel_sR", "alpha", "ey_p")),

  sex_period_interaction_selper = list(
    code = code_sex_period_interaction_selper, sex = TRUE, period = TRUE,
    sel = "logistic_period",
    likelihood = "multinomial", prob_node = "ey_p",
    monitors = c("p", "b", "b_sex", "b_per", "sel_beta", "sel_gamma", "alpha", "ey_p")),

  sex_period_interaction_seldn = list(
    code = code_sex_period_interaction_seldn, sex = TRUE, period = TRUE, sel = "dome",
    likelihood = "multinomial", prob_node = "ey_p",
    monitors = c("p", "b", "b_sex", "b_per", "sel_a1", "sel_sL", "sel_sR", "alpha", "ey_p")),

  sex_period_interaction_seldnper = list(
    code = code_sex_period_interaction_seldnper, sex = TRUE, period = TRUE,
    sel = "dome_period",
    likelihood = "multinomial", prob_node = "ey_p",
    monitors = c("p", "b", "b_sex", "b_per", "sel_a1", "sel_sL", "sel_sR", "alpha", "ey_p"))
)

# Nodes that are only bookkeeping for DIC / bp: never used to judge convergence.
NOT_FOR_RHAT <- c("ey_p", "theta")
# Derived selectivity per class: kept in the posterior summaries, but not used
# to judge convergence. It is a function of the sel_* parameters (which are
# checked), and values pinned at 1 (e.g. alpha for 27+) give unstable Rhat
# that extended chains for nothing.
NOT_FOR_RHAT_ONLY <- c("alpha")


# =====================================================================
# INITIAL VALUES
# Drawn fresh for every chain, in plausible ranges for a long-lived fish.
# `dat` is the data list (y, N); `cst` the constants list (S, G, Q).
# =====================================================================
make_inits <- function(model, dat, cst){
  spec  <- MODEL_SPECS[[model]]
  inits <- list()

  if(model %in% c("constant_nosel", "constant_sel")){
    inits$p_const <- runif(1, 0.75, 0.95)
  }
  if(grepl("^age_", model)){                       # age_nosel, age_sel, age_sel*
    inits$p_par <- runif(cst$K, 0.70, 0.95)
  }

  # selectivity (names as in the model code)
  if(spec$sel == "logistic"){
    inits$beta1  <- runif(1, 0.5, 1.5)
    inits$gamma1 <- rnorm(1, 13.6, 1)
  }
  if(spec$sel == "logistic_sex"){
    inits$sel_beta  <- runif(1, 0.5, 1.5)
    inits$sel_gamma <- rnorm(cst$G, 13.6, 1)
  }
  if(spec$sel == "logistic_period"){
    inits$sel_beta  <- runif(cst$Q, 0.5, 1.5)
    inits$sel_gamma <- rnorm(cst$Q, 13.6, 1)
  }
  if(spec$sel %in% c("dome", "dome_period")){
    n_q <- if(spec$sel == "dome_period") cst$Q else 1
    inits$sel_a1 <- rnorm(n_q, 14, 1)
    inits$sel_sL <- runif(1, 4, 6)
    inits$sel_sR <- runif(n_q, 10, 14)
  }

  if(spec$sex){
    inits$b <- qlogis(runif(cst$K, 0.70, 0.95))
    inits$b_sex <- if(grepl("^sex_additive", model)) rnorm(1, 0, 0.3) else
                   rnorm(cst$K, 0, 0.3)
  }
  if(spec$period){
    inits$b_per <- c(NA, rnorm(cst$Q - 1, 0, 0.3))
  }
  if(spec$likelihood == "dirichlet-multinomial"){
    inits$tau   <- runif(1, 100, 300)
  }
  inits
}


# =====================================================================
# SELECTIVITY CURVES IN R (figures only; same formulas and priors as in the
# model code above -- change both together)
# =====================================================================
logistic_sel <- function(x, beta, gamma) 1 / (1 + exp(-beta * (x - gamma)))

double_normal_sel <- function(x, a1, sL, sR)
  ifelse(x <= a1, 2^(-((x - a1) / sL)^2), 2^(-((x - a1) / sR)^2))

# Selectivity at `ages` for every draw: a (draws x ages) matrix. `draws` is a
# matrix with node names as column names (posterior or prior draws). j picks
# the group for curves that differ by group: the sex for "logistic_sex", the
# period for "logistic_period" and "dome_period"; ignored otherwise.
sel_curve <- function(draws, ages, sel, j = 1){
  par <- function(nm)
    if(nm %in% colnames(draws)) draws[, nm] else draws[, sprintf("%s[%d]", nm, j)]

  if(sel == "logistic")
    return(sapply(ages, logistic_sel, beta = par("beta1"), gamma = par("gamma1")))
  if(sel %in% c("logistic_sex", "logistic_period"))
    return(sapply(ages, logistic_sel, beta = par("sel_beta"), gamma = par("sel_gamma")))
  if(sel %in% c("dome", "dome_period"))
    return(sapply(ages, double_normal_sel,
                  a1 = par("sel_a1"), sL = par("sel_sL"), sR = par("sel_sR")))
  matrix(1, nrow(draws), length(ages))                   # no selectivity
}

# n draws from the selectivity priors, with the same column names as the
# posterior draws. n_groups = number of sexes or periods.
sel_prior_draws <- function(sel, n, n_groups = 2){
  r_beta  <- function(k) rgamma(k, 2, 2)
  r_gamma <- function(k) rnorm(k, 13.6, 2)
  r_a1    <- function(k) rnorm(k, 14, 3.5)
  r_sL    <- function(k) rgamma(k, shape = 6.25, rate = 1.25)
  r_sR    <- function(k) rlnorm(k, meanlog = log(12), sdlog = 0.35)
  by_group <- function(nm, r){
    m <- matrix(r(n * n_groups), n, n_groups)
    colnames(m) <- sprintf("%s[%d]", nm, seq_len(n_groups))
    m
  }
  switch(sel,
    logistic        = cbind(beta1 = r_beta(n), gamma1 = r_gamma(n)),
    logistic_sex    = cbind(sel_beta = r_beta(n), by_group("sel_gamma", r_gamma)),
    logistic_period = cbind(by_group("sel_beta", r_beta), by_group("sel_gamma", r_gamma)),
    dome            = cbind(sel_a1 = r_a1(n), sel_sL = r_sL(n), sel_sR = r_sR(n)),
    dome_period     = cbind(by_group("sel_a1", r_a1), sel_sL = r_sL(n),
                            by_group("sel_sR", r_sR)),
    NULL)
}
