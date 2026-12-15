# =====================================================================
# 05_plot_simulation_study.R
# Supplementary figures and tables for the simulation study. NO fitting:
# reads what 01_run_simulation_study.R combined in outputs/simulation_study/.
#
# Each figure answers one plausibility question about the framework:
#   1. sim_recovery_schedule   Is the survival schedule recovered when the
#                              model's assumptions hold? (truth vs estimates,
#                              scenarios S1-S7 and the age-based control S15)
#   2. sim_performance         How accurate and how honest are the estimates?
#                              (RMSE and 95% coverage, every scenario, by N)
#   3. sim_model_selection     Does the selection rule pick the generating
#                              model? (% selected, scenario x candidate, by N)
#   4. sim_senescence_gap      Can an old-age decline be created where there is
#                              none, or missed / exaggerated where there is one?
#                              (estimated drop 21-23 -> 24+, with the real-data
#                              value as a reference line)
#   5. sim_lambda_bias         How much does assuming lambda = 1 bias survival
#                              when the population declines or grows?
#   6. sim_stress_tests        What do recruitment variability, overdispersion
#                              and varying selectivity do, and does the
#                              Dirichlet-multinomial fix the coverage?
#   7. sim_convergence         Convergence rate, scenario x model
# plus sim_performance_table.csv (all numbers behind figures 2-3 and 6-7).
#
# Truths are rebuilt with scenario_truth() from source/simulation_design.R,
# so the figures always match the design that generated the data.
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
})

# ---------------------- SETTINGS -------------------------------------
ROOT     <- "final_analyses"
SIM_DIR  <- file.path(ROOT, "outputs", "simulation_study")
REAL_DIR <- file.path(ROOT, "outputs", "real_application")
OUT_DIR  <- file.path(SIM_DIR, "figures")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

source(file.path(ROOT, "source", "simulation_design.R"))   # SCENARIOS, scenario_truth()

N_SHOW     <- 2000            # sample size shown in single-N figures (~ real sample)
S          <- S_GLOBAL
labels_age <- LABELS_GLOBAL
sexes      <- c("Female", "Male")

# ---- greyscale style (same language as the paper figures) ----------
INK      <- "grey15"
N_SHAPE  <- c(`1000` = 21, `2000` = 22, `5000` = 24)
N_FILL   <- c(`1000` = "white", `2000` = "grey60", `5000` = INK)
SEX_FILL <- c(Female = INK, Male = "white", `Both sexes` = "grey60")
SEX_SHAPE <- c(Female = 21, Male = 24, `Both sexes` = 22)

theme_paper <- function(base_size = 10){
  theme_minimal(base_size = base_size) +
    theme(panel.grid.minor   = element_blank(),
          panel.grid.major   = element_line(colour = "grey92", linewidth = 0.3),
          axis.ticks         = element_blank(),
          axis.text          = element_text(colour = "grey40"),
          axis.title.x       = element_text(colour = "grey30", margin = margin(t = 8)),
          axis.title.y       = element_text(colour = "grey30", margin = margin(r = 8)),
          strip.text         = element_text(face = "bold", size = base_size,
                                            colour = "grey20", hjust = 0),
          strip.background   = element_blank(),
          legend.title       = element_text(colour = "grey30", size = base_size - 1),
          legend.position    = "bottom",
          plot.margin        = margin(10, 12, 6, 10))
}

save_both <- function(plot, name, width, height){
  ggsave(file.path(OUT_DIR, paste0(name, ".png")), plot, width = width,
         height = height, dpi = 320, bg = "white")
  ggsave(file.path(OUT_DIR, paste0(name, ".pdf")), plot, width = width,
         height = height, bg = "white")
}

# ---------------------- LOAD -----------------------------------------
results   <- read_csv(file.path(SIM_DIR, "sim_results.csv"), show_col_types = FALSE)
estimates <- read_csv(file.path(SIM_DIR, "sim_estimates.csv.gz"), show_col_types = FALSE)

# readable scenario labels, in design order
scen_lab <- SCENARIOS %>%
  transmute(scenario_n = id,
            label = sprintf("S%d %s", id, gsub("_", " ", name)),
            family)
lab_levels <- scen_lab$label
add_labels <- function(df) df %>%
  left_join(scen_lab, by = "scenario_n") %>%
  mutate(label = factor(label, levels = lab_levels))

cat(sprintf("Replicates: %d | fits: %d | per scenario x N: %s\n",
            nrow(distinct(results, scenario_n, N_total, rep)), nrow(results),
            paste(range(count(distinct(results, scenario_n, N_total, rep),
                              scenario_n, N_total)$n), collapse = "-")))

# true survival of every scenario, class and sex
truth <- bind_rows(lapply(SCENARIOS$id, function(sc){
  tr <- scenario_truth(sc)
  tibble(scenario_n = sc, sex = rep(sexes, each = S), stage = rep(seq_len(S), 2),
         true = c(tr$p_f, tr$p_m))
}))

# survival estimates of the GENERATING model in each scenario. Pooled models
# (no sex effect) estimate one schedule for both sexes: shown as "Both sexes"
# and compared with the female truth (identical to the male one in those
# scenarios).
true_model_of <- results %>% distinct(scenario_n, true_model)
surv <- estimates %>%
  filter(parameter == "p") %>%
  inner_join(true_model_of, by = "scenario_n") %>%
  filter(model == true_model) %>%
  mutate(sex_plot = ifelse(is.na(sex), "Both sexes", sex),
         sex      = ifelse(is.na(sex), "Female", sex)) %>%
  left_join(truth, by = c("scenario_n", "sex", "stage")) %>%
  mutate(stage_label = factor(labels_age[stage], levels = labels_age))

# ---------------------- 1. RECOVERY OF THE SCHEDULE ------------------
# Point = median over replicates of the posterior mean; range = 2.5-97.5% of
# the replicate estimates; horizontal bar = truth.
recov <- surv %>%
  filter(N_total == N_SHOW, scenario_n %in% c(1:7, 15)) %>%
  group_by(scenario_n, sex_plot, stage_label, true) %>%
  summarise(est = median(mean), lo = quantile(mean, 0.025),
            hi = quantile(mean, 0.975), .groups = "drop") %>%
  add_labels()

dodge <- position_dodge(width = 0.6)
p_recov <- ggplot(recov, aes(stage_label, est, group = sex_plot)) +
  geom_errorbar(aes(ymin = true, ymax = true), position = dodge, width = 0.5,
                linewidth = 0.6, colour = "grey55") +
  geom_linerange(aes(ymin = lo, ymax = hi), position = dodge,
                 linewidth = 0.4, colour = "grey45") +
  geom_point(aes(shape = sex_plot, fill = sex_plot), position = dodge,
             colour = INK, size = 1.9, stroke = 0.5) +
  facet_wrap(~ label, ncol = 2) +
  scale_shape_manual(values = SEX_SHAPE, name = NULL) +
  scale_fill_manual(values = SEX_FILL, name = NULL) +
  coord_cartesian(ylim = c(0.4, 1)) +
  labs(x = "Age class (years)", y = "Annual survival probability") +
  theme_paper(base_size = 9)
save_both(p_recov, "sim_recovery_schedule", 8, 9)

# ---------------------- 2. ACCURACY AND COVERAGE ---------------------
perf <- results %>%
  filter(model == true_model) %>%
  group_by(scenario_n, N_total) %>%
  summarise(n_rep     = n(),
            conv_rate = mean(converged),
            rmse      = mean(rmse, na.rm = TRUE),
            bias      = mean(bias, na.rm = TRUE),
            coverage  = mean(coverage, na.rm = TRUE),
            .groups = "drop")
sel_rate <- results %>%
  filter(selected) %>%
  group_by(scenario_n, N_total) %>%
  summarise(true_selected = mean(model == true_model), .groups = "drop")
perf <- perf %>% left_join(sel_rate, by = c("scenario_n", "N_total")) %>% add_labels()
write_csv(perf, file.path(OUT_DIR, "sim_performance_table.csv"))

perf_long <- perf %>%
  select(label, N_total, RMSE = rmse, `95% coverage` = coverage) %>%
  pivot_longer(c(RMSE, `95% coverage`), names_to = "metric") %>%
  mutate(label = factor(label, levels = rev(lab_levels)),
         N = factor(N_total))
ref_lines <- tibble(metric = "95% coverage", x = 0.95)

p_perf <- ggplot(perf_long, aes(value, label)) +
  geom_vline(data = ref_lines, aes(xintercept = x), linetype = "22",
             colour = "grey55", linewidth = 0.4) +
  geom_line(aes(group = label), colour = "grey80", linewidth = 0.4) +
  geom_point(aes(shape = N, fill = N), colour = INK, size = 2, stroke = 0.5) +
  facet_wrap(~ metric, scales = "free_x") +
  scale_shape_manual(values = N_SHAPE, name = "Sample size") +
  scale_fill_manual(values = N_FILL, name = "Sample size") +
  labs(x = NULL, y = NULL) +
  theme_paper(base_size = 9)
save_both(p_perf, "sim_performance", 8, 5.5)

# ---------------------- 3. MODEL SELECTION ---------------------------
sel_tab <- results %>%
  filter(selected) %>%
  count(scenario_n, N_total, model) %>%
  group_by(scenario_n, N_total) %>%
  mutate(pct = 100 * n / sum(n)) %>%
  ungroup() %>%
  complete(scenario_n, N_total, model, fill = list(n = 0, pct = 0)) %>%
  left_join(true_model_of, by = "scenario_n") %>%
  add_labels() %>%
  mutate(model = factor(model, levels = c(MULTINOMIAL_MODELS, "sex_interaction_ddirch")),
         is_true = model == true_model,
         label = factor(label, levels = rev(lab_levels)),
         N = paste("N =", N_total))

p_sel <- ggplot(sel_tab, aes(model, label, fill = pct)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_tile(data = filter(sel_tab, is_true), fill = NA, colour = INK, linewidth = 0.7) +
  geom_text(aes(label = ifelse(pct > 0, round(pct), ""),
                colour = pct > 50), size = 2.4) +
  facet_wrap(~ N, nrow = 1) +
  scale_fill_gradient(low = "grey97", high = "grey20", limits = c(0, 100),
                      name = "% of replicates selected") +
  scale_colour_manual(values = c(`FALSE` = "grey20", `TRUE` = "white"), guide = "none") +
  labs(x = "Candidate model (outlined: generating model)", y = NULL) +
  theme_paper(base_size = 9) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank())
save_both(p_sel, "sim_model_selection", 11, 6)

# ---------------------- 4. OLD-AGE DECLINE ---------------------------
# Drop in survival from 21-23 (class 5) to 24+ (class 6), per replicate,
# generating model, against the true drop.
gap <- surv %>%
  filter(stage %in% c(5, 6), N_total == N_SHOW,
         scenario_n %in% c(2:7, 12:15)) %>%
  select(scenario_n, rep, sex_plot, stage, mean, true) %>%
  pivot_wider(names_from = stage, values_from = c(mean, true)) %>%
  mutate(gap_est = mean_5 - mean_6, gap_true = true_5 - true_6) %>%
  add_labels() %>%
  mutate(label = factor(label, levels = rev(lab_levels)))

# real-data reference: drop between the posterior medians of the selected model
real_gap <- NULL
sel_file <- file.path(REAL_DIR, "real_model_selection.csv")
est_file <- file.path(REAL_DIR, "real_estimates.csv")
if(file.exists(sel_file) && file.exists(est_file)){
  best <- read_csv(sel_file, show_col_types = FALSE) %>% filter(selected) %>% pull(model)
  real_gap <- read_csv(est_file, show_col_types = FALSE) %>%
    filter(model == best, parameter == "p", stage %in% c(5, 6)) %>%
    select(sex, stage, q50) %>%
    pivot_wider(names_from = stage, values_from = q50) %>%
    transmute(sex_plot = sex, gap = `5` - `6`)
}

p_gap <- ggplot(gap, aes(gap_est, label)) +
  geom_vline(xintercept = 0, colour = "grey80", linewidth = 0.4) +
  geom_point(aes(shape = sex_plot, fill = sex_plot), colour = INK, size = 1.6,
             stroke = 0.4, alpha = 0.7,
             position = position_jitter(height = 0.15, width = 0, seed = 1)) +
  geom_point(aes(x = gap_true), shape = 124, size = 5, colour = INK) +
  facet_wrap(~ sex_plot, nrow = 1) +
  scale_shape_manual(values = SEX_SHAPE, guide = "none") +
  scale_fill_manual(values = SEX_FILL, guide = "none") +
  labs(x = "Drop in survival from 21-23 to 24+ (vertical bar: true value)",
       y = NULL) +
  theme_paper(base_size = 9)
sexes_in_gap <- unique(gap$sex_plot)
if(!is.null(real_gap)){
  p_gap <- p_gap +
    geom_vline(data = real_gap %>% filter(sex_plot %in% sexes_in_gap),
               aes(xintercept = gap), linetype = "22", colour = "grey35",
               linewidth = 0.5)
}
save_both(p_gap, "sim_senescence_gap", 9, 4.8)
write_csv(gap %>% group_by(label, sex_plot) %>%
            summarise(gap_true = first(gap_true), median_est = median(gap_est),
                      q2.5 = quantile(gap_est, 0.025), q97.5 = quantile(gap_est, 0.975),
                      .groups = "drop"),
          file.path(OUT_DIR, "sim_senescence_gap.csv"))

# ---------------------- 5. LAMBDA MISSPECIFICATION -------------------
# Bias per class of the generating model, lambda = 1 control = S15 (same
# age-structured generator, no violation).
lam <- surv %>%
  filter(scenario_n %in% c(12, 13, 15, 14), N_total == N_SHOW) %>%
  left_join(SCENARIOS %>% select(scenario_n = id, lambda_true), by = "scenario_n") %>%
  group_by(lambda_true, sex_plot, stage_label) %>%
  summarise(bias = mean(mean - true), lo = quantile(mean - true, 0.025),
            hi = quantile(mean - true, 0.975), .groups = "drop") %>%
  mutate(lambda = factor(sprintf("%.2f", lambda_true)))

LAM_FILL <- c(`0.97` = "white", `0.99` = "grey80", `1.00` = "grey50", `1.03` = INK)
p_lam <- ggplot(lam, aes(stage_label, bias, group = lambda)) +
  geom_hline(yintercept = 0, colour = "grey75", linewidth = 0.4) +
  geom_linerange(aes(ymin = lo, ymax = hi), position = position_dodge(0.7),
                 linewidth = 0.35, colour = "grey55") +
  geom_point(aes(fill = lambda), shape = 21, colour = INK, size = 2, stroke = 0.5,
             position = position_dodge(0.7)) +
  facet_wrap(~ sex_plot, nrow = 1) +
  scale_fill_manual(values = LAM_FILL, name = "True lambda (models fit lambda = 1)") +
  labs(x = "Age class (years)", y = "Bias in survival (estimate - truth)") +
  theme_paper(base_size = 9)
save_both(p_lam, "sim_lambda_bias", 9, 4.2)

# ---------------------- 6. STRESS TESTS ------------------------------
stress <- results %>%
  filter(scenario_n %in% c(8:11, 15),
         model %in% c("sex_interaction_sel", "sex_interaction_ddirch")) %>%
  group_by(scenario_n, N_total, model) %>%
  summarise(RMSE = mean(rmse, na.rm = TRUE),
            `95% coverage` = mean(coverage, na.rm = TRUE), .groups = "drop") %>%
  pivot_longer(c(RMSE, `95% coverage`), names_to = "metric") %>%
  add_labels() %>%
  mutate(likelihood = ifelse(model == "sex_interaction_ddirch",
                             "Dirichlet-multinomial", "Multinomial"),
         N = factor(N_total))

p_stress <- ggplot(stress, aes(N, value, group = likelihood)) +
  geom_hline(data = ref_lines, aes(yintercept = x), linetype = "22",
             colour = "grey55", linewidth = 0.4) +
  geom_line(aes(linetype = likelihood), colour = "grey55", linewidth = 0.4) +
  geom_point(aes(fill = likelihood), shape = 21, colour = INK, size = 2, stroke = 0.5) +
  facet_grid(metric ~ label, scales = "free_y") +
  scale_fill_manual(values = c(Multinomial = INK, `Dirichlet-multinomial` = "white"),
                    name = NULL) +
  scale_linetype_manual(values = c(Multinomial = "solid", `Dirichlet-multinomial` = "22"),
                        name = NULL) +
  labs(x = "Sample size", y = NULL) +
  theme_paper(base_size = 9)
save_both(p_stress, "sim_stress_tests", 10, 5)

# ---------------------- 7. CONVERGENCE -------------------------------
conv <- results %>%
  group_by(scenario_n, model) %>%
  summarise(pct = 100 * mean(converged), .groups = "drop") %>%
  add_labels() %>%
  mutate(model = factor(model, levels = c(MULTINOMIAL_MODELS, "sex_interaction_ddirch")),
         label = factor(label, levels = rev(lab_levels)))

p_conv <- ggplot(conv, aes(model, label, fill = pct)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = round(pct), colour = pct < 50), size = 2.4) +
  scale_fill_gradient(low = "grey97", high = "grey35", limits = c(0, 100),
                      name = "% of fits converged") +
  scale_colour_manual(values = c(`FALSE` = "white", `TRUE` = "grey20"), guide = "none") +
  labs(x = "Model", y = NULL) +
  theme_paper(base_size = 9) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank())
save_both(p_conv, "sim_convergence", 7, 6)

# ---------------------- CONSOLE SUMMARY ------------------------------
cat("\n--- generating model, by scenario and N ---\n")
print(perf %>% transmute(label, N_total, conv = round(conv_rate, 2),
                         rmse = round(rmse, 3), bias = round(bias, 3),
                         coverage = round(coverage, 2),
                         true_selected = round(true_selected, 2)),
      n = Inf)
cat("\nFigures and tables in", OUT_DIR, "\n")
