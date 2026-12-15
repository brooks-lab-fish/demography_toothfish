# =====================================================================
# 03_plot_real_application.R
# Figures and MCMC diagnostics for the real Ross Sea toothfish application.
# NO refitting: reads what 02_run_real_application.R saved.
#
# RESULT FIGURES  -> outputs/real_application/figures/
#   real_survival           (a) survival, (b) total mortality Z = -ln(p),
#                           selected model, by sex and age class
#   real_selectivity        (a) selectivity of the selected model, posterior
#                           median + 95% band, prior 95% band for comparison;
#                           (b) selectivity of the selected sex x period model,
#                           the two periods overlaid
#   catch_at_age_by_sex     observed counts the models were fitted to
#   period_survival_schedule  survival by sex and period (sex x period model)
#   period_survival_contrast  (a) survival difference, (b) mortality reduction
#
# DIAGNOSTICS  -> outputs/real_application/diagnostics/
#   trace_*, rank_*         bayesplot trace and rank plots
#   rhat_ess                Rhat and effective sample size ratio, per parameter
#   pairs_selectivity       joint posterior of selectivity and survival
#   period_selectivity      period model selectivity, one panel per period,
#                           with the prior band
#   ppc_catch_at_age_*      posterior predictive check, catch-at-age by class
#   ppc_discrepancy_*       observed vs replicated discrepancy (Bayesian p)
#   prior_posterior_*       contraction of survival; prior vs posterior of
#                           selectivity and period parameters
#
# The posterior predictive replicates are drawn from the SAVED posterior draws
# of the cell probabilities (ey_p), i.e. exactly what the model fitted, so no
# re-implementation of the stage algebra is needed here.
#
# Run from the project root (open the .Rproj); paths are built from ROOT.
# Author: Etienne Rouby
# =====================================================================
rm(list = ls())
suppressMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
  library(cowplot)
  library(bayesplot)
  library(coda)
})

# ---------------------- SETTINGS -------------------------------------
ROOT     <- "final_analyses"
IN_DIR   <- file.path(ROOT, "outputs", "real_application")
FIG_DIR  <- file.path(IN_DIR, "figures")
DIAG_DIR <- file.path(IN_DIR, "diagnostics")
dir.create(FIG_DIR,  recursive = TRUE, showWarnings = FALSE)
dir.create(DIAG_DIR, recursive = TRUE, showWarnings = FALSE)

N_PPC_DRAWS  <- 2000      # posterior draws used for the predictive checks
N_PRIOR      <- 40000     # prior simulation size
set.seed(2026)

# ---- MARK STYLE (greyscale; same language as the earlier paper figures) ----
# Shapes 21/24 are the FILLABLE variants: `colour` sets the outline, `fill`
# the interior. Identity rests on shape AND on the open/filled contrast, so
# nothing is lost in black-and-white printing.
INK       <- "grey15"
SEX_SHAPE <- c(Female = 21,  Male = 24)
SEX_COL   <- c(Female = INK, Male = INK)
SEX_FILL  <- c(Female = INK, Male = "white")
RANGE_COL <- "grey45"
RANGE_W   <- 0.4
PT_SIZE   <- 2.5
PT_STROKE <- 0.6
CAA_FILL  <- c(Female = INK, Male = "grey72")
Y_SURV_MIN <- 0.5

theme_paper <- function(base_size = 10){
  theme_minimal(base_size = base_size) +
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor   = element_blank(),
      panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.35),
      panel.border       = element_blank(),
      axis.line.x        = element_line(colour = "grey78", linewidth = 0.35),
      axis.ticks         = element_blank(),
      axis.text          = element_text(colour = "grey40"),
      axis.title.x       = element_text(colour = "grey30", margin = margin(t = 9)),
      axis.title.y       = element_text(colour = "grey30", margin = margin(r = 9)),
      plot.title         = element_text(face = "bold", size = base_size,
                                        colour = "grey15", margin = margin(b = 9)),
      strip.text         = element_text(face = "bold", size = base_size,
                                        colour = "grey20", hjust = 0),
      strip.background   = element_blank(),
      legend.title       = element_blank(),
      legend.key         = element_blank(),
      legend.background  = element_blank(),
      plot.margin        = margin(12, 14, 8, 12))
}

# bayesplot in the same greyscale language
color_scheme_set("gray")
bayesplot_theme_set(theme_minimal(base_size = 9) +
                      theme(panel.grid.minor = element_blank()))

save_both <- function(plot, dir, name, width, height){
  ggsave(file.path(dir, paste0(name, ".png")), plot, width = width,
         height = height, dpi = 320, bg = "white")
  ggsave(file.path(dir, paste0(name, ".pdf")), plot, width = width,
         height = height)
}

# ---------------------- LOAD -----------------------------------------
need <- file.path(IN_DIR, c("real_fits.rds", "real_model_selection.csv",
                            "real_context.rds"))
if(!all(file.exists(need)))
  stop("Missing input(s):\n  ", paste(need[!file.exists(need)], collapse = "\n  "),
       "\nRun 02_run_real_application.R first.")

fits <- readRDS(file.path(IN_DIR, "real_fits.rds"))
ctx  <- readRDS(file.path(IN_DIR, "real_context.rds"))
sel  <- read_csv(file.path(IN_DIR, "real_model_selection.csv"), show_col_types = FALSE)

S <- ctx$S; labels_age <- ctx$labels_age; meds <- ctx$meds
y_sex <- ctx$y_sex; y_arr <- ctx$y_arr; period_levels <- ctx$period_levels
sexes   <- c("Female", "Male")
per_lab <- setNames(c("Pre-MPA", "Post-MPA"), period_levels)

# MODEL_SPECS (selectivity type of each model) and the selectivity curves
# and priors (sel_curve, sel_prior_draws) come from the model file.
source(file.path(ROOT, "model", "models_nimble.R"))

best_name <- sel %>% filter(selected) %>% pull(model)
cat("Selected model:", best_name, "\n")
# selected sex x period model (02 selects it among the period models)
PERIOD_MODEL <- if(is.null(ctx$best_period)) "sex_period_interaction_sel" else ctx$best_period
cat("Selected period model:", PERIOD_MODEL, "\n")

best_draws <- as.matrix(fits[[best_name]]$samples)
# survival differs by sex in the selected model? (if not, p[s] is shared and
# the same schedule is drawn for both sexes)
has_sex_surv <- "p[2, 1]" %in% colnames(best_draws)

# Survival draws for one sex (and one period) as a (draws x S) matrix.
p_draws <- function(draws, g, q = NULL){
  nm <- if(!is.null(q)) sprintf("p[%d, %d, %d]", g, q, 1:S) else
        if(sprintf("p[%d, 1]", g) %in% colnames(draws)) sprintf("p[%d, %d]", g, 1:S) else
        sprintf("p[%d]", 1:S)
  draws[, nm, drop = FALSE]
}

# median and 95% interval of every column of a draws matrix
summarise_cols <- function(m){
  tibble(est = apply(m, 2, median),
         lo  = apply(m, 2, quantile, 0.025),
         hi  = apply(m, 2, quantile, 0.975))
}


# =====================================================================
# RESULT FIGURES
# =====================================================================

# ---------------------- 1. SURVIVAL AND TOTAL MORTALITY --------------
# Z = -ln(p) is the annual instantaneous TOTAL mortality rate (natural +
# fishing): p is the per-year survival of fish in a fished population, and
# the class duration already enters the likelihood, so no division by d.
est_df <- bind_rows(lapply(1:2, function(g){
  p <- p_draws(best_draws, g)
  bind_rows(
    summarise_cols(p)       %>% mutate(metric = "survival"),
    summarise_cols(-log(p)) %>% mutate(metric = "mortality")) %>%
    mutate(sex = sexes[g], stage = rep(labels_age, 2))
})) %>%
  mutate(stage = factor(stage, levels = labels_age),
         sex   = factor(sex, levels = sexes))

panel_by_sex <- function(dat, title, ylab){
  ggplot(dat, aes(stage, est, group = sex)) +
    geom_linerange(aes(ymin = lo, ymax = hi), position = position_dodge(0.55),
                   linewidth = RANGE_W, colour = RANGE_COL) +
    geom_point(aes(shape = sex, fill = sex, colour = sex),
               position = position_dodge(0.55), size = PT_SIZE, stroke = PT_STROKE) +
    scale_shape_manual(values = SEX_SHAPE) +
    scale_colour_manual(values = SEX_COL) +
    scale_fill_manual(values = SEX_FILL) +
    labs(x = "Age class (years)", y = ylab, title = title) +
    theme_paper() + theme(legend.position = "none")
}

surv_dat <- est_df %>% filter(metric == "survival")
mort_dat <- est_df %>% filter(metric == "mortality")

pA <- panel_by_sex(surv_dat, "(a)  Survival", "Annual survival probability") +
  coord_cartesian(ylim = c(min(Y_SURV_MIN, min(surv_dat$lo)), 1))
pB <- panel_by_sex(mort_dat, "(b)  Total mortality",
                   "Instantaneous total mortality rate (Z)") +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.14)))

# Legend taken from the bottom guide box: with ggplot2 >= 3.5, cowplot's
# get_legend() returns the empty right-hand box when the legend is at the bottom
legend_sex <- get_plot_component(
  pA + theme(legend.position = "bottom", legend.justification = "center") +
    guides(shape = guide_legend(override.aes = list(size = 2.8))),
  "guide-box-bottom")

fig_surv <- plot_grid(plot_grid(pA, pB, ncol = 2, align = "h", axis = "tb"),
                      legend_sex, ncol = 1, rel_heights = c(1, 0.08))
save_both(fig_surv, FIG_DIR, "real_survival", 9.2, 4.5)
write_csv(est_df, file.path(FIG_DIR, "real_survival_mortality.csv"))

# ---------------------- 2. SELECTIVITY -------------------------------
# Posterior curve computed per draw, so the band carries the joint
# uncertainty of the selectivity parameters; the prior band is drawn from the
# model priors. The curve (logistic or double-normal, shared or by sex /
# period) is read from MODEL_SPECS; formulas and priors are in
# model/models_nimble.R (sel_curve, sel_prior_draws).
age_grid <- seq(0, 40, by = 0.25)
curve_band <- function(a){
  tibble(age = age_grid,
         est = apply(a, 2, median),
         lo  = apply(a, 2, quantile, 0.025),
         hi  = apply(a, 2, quantile, 0.975))
}

selectivity_figure <- function(m){
  sel_type <- MODEL_SPECS[[m]]$sel
  draws    <- as.matrix(fits[[m]]$samples)
  groups   <- switch(sel_type,
                     logistic_sex    = sexes,
                     logistic_period = unname(per_lab),
                     dome_period     = unname(per_lab),
                     "All fish")
  keep  <- sample.int(nrow(draws), min(N_PPC_DRAWS, nrow(draws)))
  prior <- sel_prior_draws(sel_type, 4000, length(groups))

  bands <- bind_rows(lapply(seq_along(groups), function(j) bind_rows(
    curve_band(sel_curve(draws[keep, , drop = FALSE], age_grid, sel_type, j)) %>%
      mutate(kind = "Posterior"),
    curve_band(sel_curve(prior, age_grid, sel_type, j)) %>%
      mutate(kind = "Prior")) %>%
      mutate(group = factor(groups[j], levels = groups))))

  # selectivity used for each class in the model (class 0-5 fixed at 0.001)
  pts <- bind_rows(lapply(seq_along(groups), function(j)
    tibble(age = meds, stage = labels_age,
           group = factor(groups[j], levels = groups),
           alpha = apply(sel_curve(draws, meds, sel_type, j), 2, median)) %>%
      mutate(alpha = if_else(row_number() == 1, 0.001, alpha))))
  write_csv(pts, file.path(FIG_DIR, paste0("selectivity_by_class_", m, ".csv")))

  post <- bands %>% filter(kind == "Posterior")
  p <- ggplot() +
    geom_ribbon(data = bands %>% filter(kind == "Prior"),
                aes(age, ymin = lo, ymax = hi, linetype = "Prior, 95% interval"),
                fill = NA, colour = "grey60", linewidth = 0.35) +
    geom_ribbon(data = post, aes(age, ymin = lo, ymax = hi,
                                 fill = "Posterior, 95% interval"), colour = NA) +
    geom_line(data = post, aes(age, est, colour = "Posterior median"),
              linewidth = 0.8) +
    geom_point(data = pts, aes(age, alpha), shape = 21, fill = "white",
               colour = INK, size = 2.2, stroke = 0.6) +
    scale_linetype_manual(values = c("Prior, 95% interval" = "22")) +
    scale_fill_manual(values = c("Posterior, 95% interval" = "grey80")) +
    scale_colour_manual(values = c("Posterior median" = INK)) +
    coord_cartesian(ylim = c(0, 1)) +
    labs(x = "Age (years)", y = "Relative selectivity") +
    theme_paper() +
    theme(legend.position = "bottom")
  if(length(groups) > 1) p <- p + facet_wrap(~ group, nrow = 1)
  list(plot = p, width = if(length(groups) > 1) 10 else 6.5,
       bands = bands, pts = pts)
}

# Paper figure.
#   (a) selected model (both periods pooled), with the prior band;
#   (b) selected period model, the periods OVERLAID (no prior band), so the
#       change between periods is visible. Same marks as the period survival
#       figure: pre-MPA dashed line and open points, post-MPA solid and filled.
if(MODEL_SPECS[[best_name]]$sel != "none"){
  fa <- selectivity_figure(best_name)
  pA_sel <- fa$plot + labs(title = "(a)  Both periods")

  if(PERIOD_MODEL %in% names(fits)){
    fb     <- selectivity_figure(PERIOD_MODEL)
    post_b <- fb$bands %>% filter(kind == "Posterior")
    lev    <- levels(post_b$group)            # the two periods (or "All fish")
    lty    <- setNames(c("22", "solid")[seq_along(lev)], lev)
    fill   <- setNames(c("white", INK)[seq_along(lev)], lev)
    # 95% bands: light grey for the first period, darker for the second,
    # semi-transparent so their overlap stays readable (greyscale only)
    band_fill  <- c("grey72", "grey35")
    band_alpha <- c(0.55, 0.30)

    pB_sel <- ggplot()
    for(k in seq_along(lev)){
      pB_sel <- pB_sel +
        geom_ribbon(data = post_b %>% filter(group == lev[k]),
                    aes(age, ymin = lo, ymax = hi),
                    fill = band_fill[k], alpha = band_alpha[k])
    }
    pB_sel <- pB_sel +
      geom_line(data = post_b, aes(age, est, linetype = group),
                colour = INK, linewidth = 0.8) +
      geom_point(data = fb$pts, aes(age, alpha, fill = group), shape = 21,
                 colour = INK, size = 2.2, stroke = 0.6) +
      scale_linetype_manual(values = lty) +
      scale_fill_manual(values = fill) +
      coord_cartesian(ylim = c(0, 1)) +
      labs(x = "Age (years)", y = "Relative selectivity", title = "(b)  By period") +
      theme_paper() +
      theme(legend.position = "bottom")

    fig_sel <- plot_grid(pA_sel, pB_sel, ncol = 2, align = "h", axis = "tb")
    save_both(fig_sel, FIG_DIR, "real_selectivity", 11, 4.6)

    # per-period panels with their prior bands: diagnostics only
    save_both(fb$plot, DIAG_DIR, "period_selectivity", fb$width, 4)
  } else {
    save_both(pA_sel, FIG_DIR, "real_selectivity", fa$width, 4)
  }
}

# ---------------------- 3. CATCH-AT-AGE ------------------------------
caa_df <- as_tibble(y_sex, rownames = "sex") %>%
  pivot_longer(-sex, names_to = "stage", values_to = "n") %>%
  mutate(stage = factor(stage, levels = labels_age),
         sex   = factor(sex, levels = sexes))

p_caa <- ggplot(caa_df, aes(stage, n, fill = sex)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.66) +
  geom_text(aes(label = n, colour = sex), position = position_dodge(width = 0.72),
            vjust = -0.4, size = 3, show.legend = FALSE) +
  scale_fill_manual(values = CAA_FILL) +
  scale_colour_manual(values = c(Female = INK, Male = "grey40")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.10))) +
  labs(x = "Age class (years)", y = "Number of fish") +
  theme_paper(base_size = 11) +
  theme(legend.position = c(0.88, 0.9))
save_both(p_caa, FIG_DIR, "catch_at_age_by_sex", 7, 4.3)

# ---------------------- 4. PERIOD CONTRAST ---------------------------
# The two period schedules share b[s] and b_sex[s] and differ only by b_per,
# so the contrasts are computed PER DRAW (shared uncertainty cancels).
if(PERIOD_MODEL %in% names(fits)){
  per_draws <- as.matrix(fits[[PERIOD_MODEL]]$samples)

  sched <- bind_rows(lapply(1:2, function(g) bind_rows(lapply(1:2, function(q)
    summarise_cols(p_draws(per_draws, g, q)) %>%
      mutate(sex = sexes[g], period = per_lab[q], stage = labels_age))))) %>%
    mutate(stage  = factor(stage, levels = labels_age),
           sex    = factor(sex, levels = sexes),
           period = factor(period, levels = per_lab))

  contrast <- bind_rows(lapply(1:2, function(g){
    p_pre <- p_draws(per_draws, g, 1); p_post <- p_draws(per_draws, g, 2)
    bind_rows(
      summarise_cols(100 * (p_post - p_pre)) %>% mutate(metric = "survival_diff"),
      summarise_cols(100 * (1 - log(p_post) / log(p_pre))) %>%
        mutate(metric = "mortality_reduction")) %>%
      mutate(sex = sexes[g], stage = rep(labels_age, 2))
  })) %>%
    mutate(stage = factor(stage, levels = labels_age),
           sex   = factor(sex, levels = sexes))

  dodge <- position_dodge(width = 0.55)
  p_sched <- ggplot(sched, aes(stage, est, group = period)) +
    geom_line(aes(linetype = period), position = dodge, linewidth = 0.4,
              colour = "grey60") +
    geom_linerange(aes(ymin = lo, ymax = hi), position = dodge,
                   linewidth = RANGE_W, colour = RANGE_COL) +
    geom_point(aes(fill = period), shape = 21, colour = INK, position = dodge,
               size = PT_SIZE, stroke = PT_STROKE) +
    facet_wrap(~ sex, nrow = 1) +
    scale_fill_manual(values = setNames(c("white", INK), per_lab)) +
    scale_linetype_manual(values = setNames(c("22", "solid"), per_lab)) +
    coord_cartesian(ylim = c(Y_SURV_MIN, 1)) +
    labs(x = "Age class (years)", y = "Annual survival probability") +
    theme_paper(base_size = 11) +
    theme(legend.position = "bottom", legend.justification = "left")
  save_both(p_sched, FIG_DIR, "period_survival_schedule", 8, 4.4)

  contrast_panel <- function(dat, title, ylab){
    panel_by_sex(dat, title, ylab) +
      geom_hline(yintercept = 0, linewidth = 0.35, colour = "grey80") +
      scale_y_continuous(expand = expansion(mult = c(0.06, 0.12)))
  }
  cA <- contrast_panel(contrast %>% filter(metric == "survival_diff"),
                       "(a)  Survival difference",
                       "Post-MPA minus Pre-MPA (percentage points)")
  cB <- contrast_panel(contrast %>% filter(metric == "mortality_reduction"),
                       "(b)  Total mortality reduction",
                       "1 - Z(Post-MPA) / Z(Pre-MPA)  (%)")
  fig_contrast <- plot_grid(plot_grid(cA, cB, ncol = 2, align = "h", axis = "tb"),
                            legend_sex, ncol = 1, rel_heights = c(1, 0.08))
  save_both(fig_contrast, FIG_DIR, "period_survival_contrast", 9.2, 4.5)
  write_csv(contrast, file.path(FIG_DIR, "period_survival_contrast.csv"))
}


# =====================================================================
# DIAGNOSTICS
# =====================================================================

# parameters that are actually sampled (survival p is a transform of b, b_sex)
sampled_pars <- function(draws){
  nm <- colnames(draws)
  nm[grepl("^(b|b_sex|b_per|beta1|gamma1|tau|p_const|p_par)(\\[|$)|^sel_", nm) &
       apply(draws, 2, sd) > 0]
}

# ---------------------- 5. TRACE AND RANK PLOTS ----------------------
diag_models <- intersect(c(best_name, PERIOD_MODEL), names(fits))
for(m in diag_models){
  smp  <- fits[[m]]$samples
  pars <- sampled_pars(as.matrix(smp))
  n_col <- 4
  h <- 1.6 * ceiling(length(pars) / n_col) + 0.8

  p_tr <- mcmc_trace(smp, pars = pars, facet_args = list(ncol = n_col)) +
    labs(title = paste("Trace plots,", m))
  save_both(p_tr, DIAG_DIR, paste0("trace_", m), 11, h)

  p_rk <- mcmc_rank_overlay(smp, pars = pars, facet_args = list(ncol = n_col)) +
    labs(title = paste("Rank plots,", m))
  save_both(p_rk, DIAG_DIR, paste0("rank_", m), 11, h)
}

# ---------------------- 6. RHAT AND EFFECTIVE SAMPLE SIZE ------------
# Rhat as used for convergence in 02 (Gelman-Rubin, coda); ESS from coda.
conv_tab <- bind_rows(lapply(diag_models, function(m){
  smp  <- fits[[m]]$samples
  pars <- sampled_pars(as.matrix(smp))
  ess  <- effectiveSize(smp[, pars])
  n_total <- nrow(as.matrix(smp))
  fits[[m]]$rhat %>%
    filter(parameter %in% pars) %>%
    mutate(model = m,
           ess = as.numeric(ess[parameter]),
           ess_ratio = ess / n_total)
}))
write_csv(conv_tab, file.path(DIAG_DIR, "rhat_ess.csv"))

rhat_plots <- lapply(diag_models, function(m){
  d <- conv_tab %>% filter(model == m)
  plot_grid(
    mcmc_rhat(setNames(d$rhat, d$parameter)) + yaxis_text(hjust = 1) +
      labs(title = paste("Rhat,", m)),
    mcmc_neff(setNames(d$ess_ratio, d$parameter)) + yaxis_text(hjust = 1) +
      labs(title = paste("Effective sample size / total draws,", m)),
    ncol = 2)
})
save_both(plot_grid(plotlist = rhat_plots, ncol = 1), DIAG_DIR, "rhat_ess",
          11, 4.5 * length(rhat_plots))

# ---------------------- 7. SELECTIVITY x SURVIVAL PAIRS --------------
# Joint posterior of the selectivity parameters and the survival of the
# partially selected classes (6-12, 13-17), plus the correlation table.
pair_pars <- c(grep("^(beta1|gamma1|sel_)", colnames(best_draws), value = TRUE),
               intersect(c("p[1, 2]", "p[1, 3]", "p[2, 2]", "p[2, 3]", "p[2]", "p[3]"),
                         colnames(best_draws)))
p_pairs <- mcmc_pairs(fits[[best_name]]$samples, pars = pair_pars,
                      off_diag_args = list(size = 0.3, alpha = 0.2))
save_both(p_pairs, DIAG_DIR, "pairs_selectivity", 9, 9)

cor_tab <- as_tibble(cor(best_draws[, pair_pars]), rownames = "parameter") %>%
  mutate(across(where(is.numeric), ~ round(.x, 3)))
write_csv(cor_tab, file.path(DIAG_DIR, "posterior_correlation_selectivity_survival.csv"))

# ---------------------- 8. POSTERIOR PREDICTIVE CHECKS ---------------
# For each posterior draw: new catch-at-age y_rep ~ Multinomial(N, ey_p)
# (Dirichlet-multinomial if that model was selected), in every row of the
# data (sex, or sex x period). Two views:
#   * proportion per class, observed vs 50% and 95% predictive intervals;
#   * discrepancy G = 2 * sum y log(y / (N ey_p)) for observed vs replicated
#     data, per draw; the Bayesian p-value is P(G_rep >= G_obs).
g_stat <- function(y, prob){
  N <- sum(y); k <- y > 0
  2 * sum(y[k] * log(y[k] / (N * prob[k])))
}

posterior_predictive <- function(m, rows){
  draws <- as.matrix(fits[[m]]$samples)
  idx   <- sample.int(nrow(draws), min(N_PPC_DRAWS, nrow(draws)))
  is_dm <- "tau" %in% colnames(draws)

  y_rep <- matrix(NA, length(idx), S * nrow(rows))
  g_obs <- g_rep <- numeric(length(idx))
  for(k in seq_along(idx)){
    for(r in seq_len(nrow(rows))){
      prob <- draws[idx[k], rows$prob_cols[[r]]]
      draw_p <- prob
      if(is_dm){
        draw_p <- rgamma(S, shape = prob * draws[idx[k], "tau"])
        draw_p <- draw_p / sum(draw_p)
      }
      y_obs <- rows$y[[r]]
      y_new <- as.vector(rmultinom(1, sum(y_obs), draw_p))
      y_rep[k, (r - 1) * S + 1:S] <- y_new / sum(y_obs)
      g_obs[k] <- g_obs[k] + g_stat(y_obs, prob)
      g_rep[k] <- g_rep[k] + g_stat(y_new, prob)
    }
  }
  list(y     = unlist(lapply(rows$y, function(v) v / sum(v))),
       y_rep = y_rep, g_obs = g_obs, g_rep = g_rep,
       bp    = mean(g_rep >= g_obs))
}

plot_ppc <- function(m, rows, name, width, height){
  pp <- posterior_predictive(m, rows)
  group <- factor(rep(rows$label, each = S), levels = rows$label)   # panels in row order
  x     <- rep(seq_len(S), nrow(rows))

  p_int <- ppc_intervals_grouped(pp$y, pp$y_rep, x = x, group = group,
                                 prob = 0.5, prob_outer = 0.95,
                                 facet_args = list(ncol = 2)) +
    scale_x_continuous(breaks = seq_len(S), labels = labels_age) +
    labs(x = "Age class (years)", y = "Proportion of the catch",
         title = paste("Posterior predictive check, catch-at-age,", m)) +
    theme(axis.text.x = element_text(angle = 40, hjust = 1))
  save_both(p_int, DIAG_DIR, paste0("ppc_catch_at_age_", name), width, height)

  lim <- range(c(pp$g_obs, pp$g_rep))
  p_g <- ggplot(tibble(g_obs = pp$g_obs, g_rep = pp$g_rep), aes(g_obs, g_rep)) +
    geom_abline(intercept = 0, slope = 1, colour = "grey60", linetype = "22") +
    geom_point(size = 0.6, alpha = 0.3, colour = INK) +
    coord_equal(xlim = lim, ylim = lim) +
    labs(x = "Discrepancy, observed data", y = "Discrepancy, replicated data",
         title = sprintf("Posterior predictive discrepancy, %s (Bayesian p = %.2f)",
                         m, pp$bp)) +
    theme_paper()
  save_both(p_g, DIAG_DIR, paste0("ppc_discrepancy_", name), 5.5, 5.5)
  pp$bp
}

rows_sex <- tibble(label = sexes,
                   y = lapply(1:2, function(g) y_sex[g, ]),
                   prob_cols = lapply(1:2, function(g)
                     if(sprintf("ey_p[%d, 1]", g) %in% colnames(best_draws))
                       sprintf("ey_p[%d, %d]", g, 1:S) else sprintf("ey_p[%d]", 1:S)))
bp_best <- plot_ppc(best_name, rows_sex, "selected_model", 9, 4.5)

if(PERIOD_MODEL %in% names(fits)){
  rows_per <- expand_grid(q = 1:2, g = 1:2) %>%
    mutate(label = paste(sexes[g], c("Pre-MPA", "Post-MPA")[q], sep = ", "),
           y = mapply(function(g, q) y_arr[g, q, ], g, q, SIMPLIFY = FALSE),
           prob_cols = mapply(function(g, q) sprintf("ey_p[%d, %d, %d]", g, q, 1:S),
                              g, q, SIMPLIFY = FALSE))
  bp_per <- plot_ppc(PERIOD_MODEL, rows_per, "period_model", 9, 7.5)
}

# ---------------------- 9. PRIOR vs POSTERIOR ------------------------
# (a) contraction of survival, 1 - Var(posterior) / Var(prior), per class.
#     Prior on p: female invlogit(b), b ~ Logistic(0, 1) = Uniform(0, 1);
#     male invlogit(b + b_sex), both Logistic(0, 1) (sex x age interaction);
#     same as female when survival does not differ by sex.
prior_p <- list(Female = plogis(rlogis(N_PRIOR)),
                Male   = if(has_sex_surv) plogis(rlogis(N_PRIOR) + rlogis(N_PRIOR)) else
                         plogis(rlogis(N_PRIOR)))

contraction <- bind_rows(lapply(1:2, function(g)
  tibble(sex = sexes[g], stage = labels_age,
         contraction = 1 - apply(p_draws(best_draws, g), 2, var) /
                           var(prior_p[[sexes[g]]])))) %>%
  mutate(stage = factor(stage, levels = labels_age),
         sex   = factor(sex, levels = sexes))
write_csv(contraction, file.path(DIAG_DIR, "contraction_survival.csv"))

p_con <- ggplot(contraction, aes(stage, contraction, group = sex)) +
  geom_hline(yintercept = c(0, 1), colour = "grey85") +
  geom_line(colour = "grey60", linewidth = 0.4) +
  geom_point(aes(shape = sex, fill = sex), colour = INK, size = PT_SIZE,
             stroke = PT_STROKE) +
  scale_shape_manual(values = SEX_SHAPE) +
  scale_fill_manual(values = SEX_FILL) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(x = "Age class (years)", y = "Posterior contraction",
       title = paste("Prior-to-posterior contraction of survival,", best_name)) +
  theme_paper() + theme(legend.position = "bottom")
save_both(p_con, DIAG_DIR, "prior_posterior_contraction_survival", 7, 4.6)

# (b) prior vs posterior densities: selectivity (selected model), and the
#     period shift and selectivity of the selected period model.
prior_vs_post <- function(draws, sel_type, prefix = ""){
  pr   <- sel_prior_draws(sel_type, N_PRIOR, 2)
  pars <- intersect(colnames(pr), colnames(draws))
  bind_rows(lapply(pars, function(nm) bind_rows(
    tibble(parameter = paste0(prefix, nm), kind = "Prior",     value = pr[, nm]),
    tibble(parameter = paste0(prefix, nm), kind = "Posterior", value = draws[, nm]))))
}
prior_post <- prior_vs_post(best_draws, MODEL_SPECS[[best_name]]$sel)
if(PERIOD_MODEL %in% names(fits)){
  prior_post <- bind_rows(prior_post,
    tibble(parameter = "b_per[2]", kind = "Prior", value = rlogis(N_PRIOR)),
    tibble(parameter = "b_per[2]", kind = "Posterior", value = per_draws[, "b_per[2]"]),
    prior_vs_post(per_draws, MODEL_SPECS[[PERIOD_MODEL]]$sel, prefix = "period: "))
}

# contraction of the selectivity (and period) parameters. For the dome,
# sel_sR is the one to read: contraction near 0 = the descending limb comes
# from the prior (the assessment), not from our data.
contraction_par <- prior_post %>%
  group_by(parameter) %>%
  summarise(prior_median = median(value[kind == "Prior"]),
            post_median  = median(value[kind == "Posterior"]),
            post_lo      = quantile(value[kind == "Posterior"], 0.025),
            post_hi      = quantile(value[kind == "Posterior"], 0.975),
            contraction  = 1 - var(value[kind == "Posterior"]) / var(value[kind == "Prior"]),
            .groups = "drop")
write_csv(contraction_par, file.path(DIAG_DIR, "contraction_selectivity_period.csv"))

# show the central 98% of each prior (its long tails would squash the scale)
prior_post <- prior_post %>%
  group_by(parameter) %>%
  mutate(lo = quantile(value[kind == "Prior"], 0.01),
         hi = quantile(value[kind == "Prior"], 0.99)) %>%
  filter(value >= lo, value <= hi) %>%
  ungroup()

p_pp <- ggplot(prior_post, aes(value, fill = kind, colour = kind)) +
  geom_density(alpha = 0.35, linewidth = 0.4, adjust = 1.2) +
  facet_wrap(~ parameter, scales = "free", ncol = 4) +
  scale_fill_manual(values = c(Prior = "grey85", Posterior = "grey30")) +
  scale_colour_manual(values = c(Prior = "grey55", Posterior = "grey15")) +
  labs(x = NULL, y = "Density",
       title = "Prior and posterior densities, selectivity and period parameters") +
  theme_paper() + theme(legend.position = "bottom")
save_both(p_pp, DIAG_DIR, "prior_posterior_parameters", 10,
          3.2 * ceiling(n_distinct(prior_post$parameter) / 4) + 0.8)

# ---------------------- CONSOLE SUMMARY ------------------------------
cat("\n--- survival (posterior median, 95% CrI), ", best_name, " ---\n", sep = "")
print(as.data.frame(surv_dat %>% transmute(sex, stage, estimate = round(est, 3),
                                           CI = sprintf("[%.3f, %.3f]", lo, hi))),
      row.names = FALSE)
cat(sprintf("\nBayesian p-value (recomputed): selected model = %.2f", bp_best))
if(exists("bp_per")) cat(sprintf(" | period model = %.2f", bp_per))
cat("\n\n--- selectivity and period parameters: prior vs posterior ---\n")
print(as.data.frame(contraction_par %>% mutate(across(where(is.numeric), ~ round(.x, 3)))),
      row.names = FALSE)
cat("\nWorst Rhat:", round(max(conv_tab$rhat), 3),
    "| lowest ESS:", round(min(conv_tab$ess)), "\n")
cat("\nFigures     ->", FIG_DIR, "\nDiagnostics ->", DIAG_DIR, "\n")
