# =====================================================================
# 04_haul_sensitivity.R
# Sensitivity of the survival schedule to haul (cluster) sampling.
#
# WHY. The models treat the 2,228 aged fish as independent draws from the
# catch-at-age. They are not: fish come in hauls, and fish from the same haul
# tend to be more alike in age than fish from the population at large, so a
# haul carries less information than its number of fish. Treating them as
# independent makes every credible interval too narrow. The effective sample
# size of a frequency distribution estimated from haul samples can be much
# smaller than the number of fish measured (Pennington, Burmeister & Hjellvik,
# ICES CM 2000/K:23, define it as the number of fish that would have to be
# sampled at random to reach the precision actually achieved).
#
# WHAT IT DOES
#   1. Effective sample size, per sex (and per sex x period), by a haul
#      bootstrap: hauls are resampled with replacement within each sampling
#      trip (batch x year), the catch-at-age proportions are recomputed, and
#        N_eff = sum_s p_s (1 - p_s) / sum_s Var_boot(p_s)
#      i.e. the sample size at which a multinomial would have the variance
#      the haul bootstrap actually shows (variances pooled over age classes).
#   2. Down-weights the counts to N_eff (counts x N_eff / N, rounded) and
#      refits the sex-additive, sex x age and sex x period models.
#   3. Compares with the main fit: survival, interval widths, the old-age
#      decline, model selection and the period shift.
#
# Reads outputs/real_application/ (run 02 first). Writes to
# outputs/haul_sensitivity/.
#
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
  library(ggplot2)
  library(cowplot)
  library(parallel)
  library(coda)
})

ROOT <- "final_analyses"
source(file.path(ROOT, "source", "setup_parallel.R"))
source(file.path(ROOT, "model", "models_nimble.R"))
source(file.path(ROOT, "source", "fit_tools.R"))

# ---------------------- SETTINGS -------------------------------------
DATA_FILE <- file.path(ROOT, "data", "fish_catches.xlsx")
REAL_DIR  <- file.path(ROOT, "outputs", "real_application")
# Which effective sample size the refit uses:
#   "within_trip" (main sensitivity): hauls resampled within each trip.
#   "two_stage"   (stress test): trips resampled, then hauls within trips.
#                 Also contains real between-year differences (recruitment,
#                 fishing grounds), so it is a worst case, not the sampling
#                 variance. Written to its own folder; the main one is untouched.
NEFF_TYPE <- "within_trip"          # "within_trip" or "two_stage"
OUT_DIR   <- file.path(ROOT, "outputs",
                       if(NEFF_TYPE == "two_stage") "haul_sensitivity_two_stage" else "haul_sensitivity")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

N_BOOT   <- 2000
N_CHAINS <- 3
MCMC     <- list(burn = 10000, iter = 30000, maxiter = 200000, thin = 10)
CONTINUE_BURN <- 2000
RHAT_OK  <- 1.05
set.seed(2026)

# Everything about the classes is read from what 02 actually used.
ctx <- readRDS(file.path(REAL_DIR, "real_context.rds"))
# period model = the one selected in 02 among the sex x period models
PERIOD_MODEL <- if(is.null(ctx$best_period)) "sex_period_interaction_sel" else ctx$best_period
MODELS <- c("sex_additive_sel", "sex_interaction_sel", PERIOD_MODEL)
S <- ctx$S; labels_age <- ctx$labels_age; d <- ctx$d; meds <- ctx$meds
period_levels <- ctx$period_levels
sexes <- c("Female", "Male")

# same fish and period mapping as in 02_run_real_application.R
# Fishing phases kept. "pre" = 34 fish from the 1970s-80s, with no capture
# year, haul or depth, and an uncertain processing history: excluded.
# "early" = 1999-2004 (pre-MPA); "modern" = 2020-2023 (post-MPA).
KEEP_PHASES <- c("early", "modern")
period_of <- function(phase){
  phase <- str_to_lower(str_trim(as.character(phase)))
  case_when(phase == "early"  ~ "pre_MPA",
            phase == "modern" ~ "post_MPA",
            TRUE              ~ NA_character_)
}

# ---------------------- DATA, WITH THE HAUL OF EACH FISH ------------
# A haul is identified by sampling batch (the ROSS-n / 882_n prefix of the ID)
# x year x haul number: haul numbers restart between batches.
tf <- read_excel(DATA_FILE) %>%
  clean_names() %>%
  mutate(sex = na_if(as.character(sex), "NA"),
         sex = str_to_upper(str_trim(sex))) %>%
  filter(!is.na(age), sex %in% c("F", "M")) %>%
  filter(str_to_lower(str_trim(fishing_phase)) %in% KEEP_PHASES) %>%
  mutate(sex      = factor(sex, levels = c("F", "M"), labels = sexes),
         stage    = cut(age, breaks = c(-Inf, 5, 12, 17, 20, 23, 26, Inf),
                        labels = labels_age, right = TRUE),
         period   = factor(period_of(fishing_phase), levels = period_levels),
         id_clean = str_to_upper(str_squish(str_replace_all(id, " ", " "))),
         batch    = str_extract(id_clean, "^(ROSS \\d+|882_\\d)"),
         trip     = paste(batch, year_caught),
         haul_id  = paste(trip, haul))

# the counts must be exactly those 02 fitted
y_check <- tf %>% count(sex, stage, .drop = FALSE) %>%
  pivot_wider(names_from = stage, values_from = n) %>%
  select(all_of(labels_age)) %>% as.matrix()
if(!all(y_check == ctx$y_sex))
  stop("Counts rebuilt here differ from those fitted in 02. Check the data file.")

cat(sprintf("Fish: %d | hauls: %d | sampling trips: %d\n",
            nrow(tf), n_distinct(tf$haul_id), n_distinct(tf$trip)))

# ---------------------- 1. EFFECTIVE SAMPLE SIZE ---------------------
# proportion of each age class within each group (sex, or sex x period)
class_props <- function(dat, group_vars){
  dat %>%
    count(across(all_of(group_vars)), stage, .drop = FALSE) %>%
    group_by(across(all_of(group_vars))) %>%
    mutate(p = n / sum(n)) %>%
    ungroup()
}

hauls <- tf %>% distinct(trip, haul_id)
trips <- unique(tf$trip)

# One bootstrap sample of hauls.
#   two_stage = FALSE (used for the refit): hauls resampled WITHIN each trip;
#     the trips themselves are fixed, as in a stratified design. Captures the
#     within-trip clustering only.
#   two_stage = TRUE (reported only): trips resampled first, then hauls within
#     the drawn trips. Adds the variation between trips, which also contains
#     between-year differences in recruitment and fishing grounds, i.e. more
#     than sampling error; it is the conservative bound.
resample_hauls <- function(two_stage){
  drawn <- if(two_stage) sample(trips, length(trips), replace = TRUE) else trips
  bind_rows(lapply(seq_along(drawn), function(k){
    h <- hauls$haul_id[hauls$trip == drawn[k]]
    tibble(haul_id = h[sample.int(length(h), length(h), replace = TRUE)])
  }))
}

boot_once <- function(b, two_stage){
  resampled <- resample_hauls(two_stage)
  dat_b <- resampled %>% left_join(tf, by = "haul_id", relationship = "many-to-many")
  bind_rows(
    class_props(dat_b, "sex") %>% mutate(group = as.character(sex)),
    class_props(dat_b %>% filter(!is.na(period)), c("sex", "period")) %>%
      mutate(group = paste(sex, period, sep = ", "))) %>%
    select(group, stage, p) %>%
    mutate(boot = b)
}

observed <- bind_rows(
  class_props(tf, "sex") %>% mutate(group = as.character(sex)),
  class_props(tf %>% filter(!is.na(period)), c("sex", "period")) %>%
    mutate(group = paste(sex, period, sep = ", "))) %>%
  select(group, stage, n, p)

neff_from <- function(boot_props){
  boot_props %>%
    group_by(group, stage) %>%
    summarise(var_boot = var(p), .groups = "drop") %>%
    left_join(observed, by = c("group", "stage")) %>%
    group_by(group) %>%
    summarise(N_fish = sum(n),
              N_eff  = sum(p * (1 - p)) / sum(var_boot),
              .groups = "drop") %>%
    mutate(N_eff = pmin(N_eff, N_fish),         # cannot exceed the fish count
           ratio = N_eff / N_fish)
}

cat("Haul bootstrap (", N_BOOT, " samples, twice)...\n", sep = "")
neff_tab <- neff_from(bind_rows(lapply(seq_len(N_BOOT), boot_once, two_stage = FALSE)))
neff_two <- neff_from(bind_rows(lapply(seq_len(N_BOOT), boot_once, two_stage = TRUE)))
neff_tab <- neff_tab %>%
  left_join(neff_two %>% select(group, N_eff_two_stage = N_eff,
                                ratio_two_stage = ratio), by = "group")

n_hauls <- bind_rows(
  tf %>% group_by(group = as.character(sex)) %>% summarise(n_hauls = n_distinct(haul_id)),
  tf %>% filter(!is.na(period)) %>%
    group_by(group = paste(sex, period, sep = ", ")) %>%
    summarise(n_hauls = n_distinct(haul_id)))
neff_tab <- neff_tab %>% left_join(n_hauls, by = "group")

write_csv(neff_tab, file.path(OUT_DIR, "effective_sample_size.csv"))
cat("\n--- effective sample size (haul bootstrap) ---\n")
print(neff_tab %>% mutate(across(where(is.double), ~ round(.x, 2))), n = Inf)
cat("Refit uses", if(NEFF_TYPE == "two_stage") "the TWO-STAGE N_eff (trips, then hauls): stress test."
    else "N_eff (hauls within trips); the two-stage columns are reported only.", "\n")

# ---------------------- 2. DOWN-WEIGHTED COUNTS ----------------------
ratio_col <- if(NEFF_TYPE == "two_stage") "ratio_two_stage" else "ratio"
ratio_of  <- function(g) neff_tab[[ratio_col]][neff_tab$group == g]

y_sex_eff <- ctx$y_sex
for(g in 1:2) y_sex_eff[g, ] <- round(ctx$y_sex[g, ] * ratio_of(sexes[g]))

y_arr_eff <- ctx$y_arr
for(g in 1:2) for(q in seq_along(period_levels))
  y_arr_eff[g, q, ] <- round(ctx$y_arr[g, q, ] *
                               ratio_of(paste(sexes[g], period_levels[q], sep = ", ")))
storage.mode(y_sex_eff) <- "integer"; storage.mode(y_arr_eff) <- "integer"

cat("\nDown-weighted counts by sex:\n"); print(y_sex_eff)
write_csv(as_tibble(y_sex_eff, rownames = "sex"),
          file.path(OUT_DIR, "counts_effective_by_sex.csv"))

# ---------------------- 3. REFIT ON THE DOWN-WEIGHTED COUNTS ---------
model_inputs <- function(model){
  cst <- list(S = S, G = 2, d = d, meds = meds, male = c(0, 1), lambda = 1,
              class_par = CLASS_PAR, K = K_PAR, alpha_flat = rep(1, S))
  if(MODEL_SPECS[[model]]$period){
    cst$Q <- length(period_levels)
    dat <- list(y = y_arr_eff, N = apply(y_arr_eff, c(1, 2), sum))
  } else {
    dat <- list(y = y_sex_eff, N = rowSums(y_sex_eff))
  }
  list(cst = cst, dat = dat)
}
inputs <- lapply(setNames(MODELS, MODELS), model_inputs)

cl <- makeCluster(pick_n_cores(n_tasks = length(MODELS) * N_CHAINS),
                  outfile = nullfile())
invisible(clusterCall(cl, setwd, getwd()))
clusterExport(cl, "ROOT")
invisible(clusterEvalQ(cl, {
  suppressMessages({ source(file.path(ROOT, "model", "models_nimble.R"))
                     source(file.path(ROOT, "source", "fit_tools.R")) })
  nimbleOptions(verbose = FALSE)
  TRUE
}))
fits_eff <- fit_models_parallel(cl, inputs, MCMC, N_CHAINS, RHAT_OK,
                                CONTINUE_BURN, seed = 2026)
stopCluster(cl)
saveRDS(fits_eff, file.path(OUT_DIR, "haul_fits.rds"))

not_conv <- names(fits_eff)[sapply(fits_eff, function(f) f$max_rhat >= RHAT_OK)]
if(length(not_conv) > 0)
  warning("NOT CONVERGED (Rhat >= ", RHAT_OK, ") at MCMC$maxiter: ",
          paste(not_conv, collapse = ", "),
          ". Increase MCMC$maxiter before reading the comparison.", immediate. = TRUE)

# ---------------------- 4. COMPARISON WITH THE MAIN FIT -------------
fits_main <- readRDS(file.path(REAL_DIR, "real_fits.rds"))
fit_label <- c(main = "All fish independent",
               eff  = if(NEFF_TYPE == "two_stage") "Trip-and-haul effective sample size"
                      else "Haul-based effective sample size")

surv_of <- function(fits, label){
  bind_rows(lapply(MODELS, function(m) summarise_draws(fits[[m]]$samples, m))) %>%
    filter(parameter == "p") %>%
    mutate(fit = label)
}
surv <- bind_rows(surv_of(fits_main, fit_label["main"]),
                  surv_of(fits_eff,  fit_label["eff"])) %>%
  mutate(stage_label = factor(labels_age[stage], levels = labels_age),
         fit = factor(fit, levels = fit_label))
write_csv(surv, file.path(OUT_DIR, "survival_main_vs_effective.csv"))

# (a) survival and interval width, selected model
width_tab <- surv %>%
  filter(model == "sex_interaction_sel") %>%
  mutate(width = q97.5 - q2.5) %>%
  select(sex, stage_label, fit, q50, q2.5, q97.5, width) %>%
  pivot_wider(names_from = fit, values_from = c(q50, q2.5, q97.5, width)) %>%
  mutate(width_ratio = .data[[paste0("width_", fit_label["eff"])]] /
                       .data[[paste0("width_", fit_label["main"])]])
write_csv(width_tab, file.path(OUT_DIR, "interval_width_ratio.csv"))

# (b) old-age decline: survival 21-23 minus 24+, per draw
decline_of <- function(fits, label){
  dr <- as.matrix(fits$sex_interaction_sel$samples)
  bind_rows(lapply(1:2, function(g){
    gap <- dr[, sprintf("p[%d, 5]", g)] - dr[, sprintf("p[%d, 6]", g)]
    tibble(fit = label, sex = sexes[g],
           decline = median(gap), lo = quantile(gap, 0.025),
           hi = quantile(gap, 0.975), p_decline = mean(gap > 0))
  }))
}
decline <- bind_rows(decline_of(fits_main, fit_label["main"]),
                     decline_of(fits_eff,  fit_label["eff"]))
write_csv(decline, file.path(OUT_DIR, "old_age_decline.csv"))

# (c) model selection: additive vs interaction
selection <- bind_rows(lapply(c("main", "eff"), function(k){
  fits <- if(k == "main") fits_main else fits_eff
  tibble(fit = fit_label[k],
         model = c("sex_additive_sel", "sex_interaction_sel"),
         DIC = sapply(c("sex_additive_sel", "sex_interaction_sel"),
                      function(m) fits[[m]]$stats$DIC),
         bp  = sapply(c("sex_additive_sel", "sex_interaction_sel"),
                      function(m) fits[[m]]$stats$bp),
         max_rhat = sapply(c("sex_additive_sel", "sex_interaction_sel"),
                           function(m) fits[[m]]$max_rhat)) %>%
    mutate(dDIC = DIC - min(DIC))
}))
write_csv(selection, file.path(OUT_DIR, "model_selection_main_vs_effective.csv"))

# (d) period shift
shift <- bind_rows(lapply(c("main", "eff"), function(k){
  fits <- if(k == "main") fits_main else fits_eff
  b <- as.matrix(fits[[PERIOD_MODEL]]$samples)[, "b_per[2]"]
  tibble(fit = fit_label[k], shift_logit = median(b),
         lo = quantile(b, 0.025), hi = quantile(b, 0.975),
         p_higher = mean(b > 0),
         bp = fits[[PERIOD_MODEL]]$stats$bp,
         model = PERIOD_MODEL)
}))
write_csv(shift, file.path(OUT_DIR, "period_shift_main_vs_effective.csv"))

# ---------------------- 5. FIGURE ------------------------------------
# Same greyscale language as the paper figures: filled = main fit,
# open = haul-based effective sample size.
INK <- "grey15"
theme_paper <- function(base_size = 10){
  theme_minimal(base_size = base_size) +
    theme(panel.grid.major.x = element_blank(),
          panel.grid.minor   = element_blank(),
          panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.35),
          axis.line.x        = element_line(colour = "grey78", linewidth = 0.35),
          axis.ticks         = element_blank(),
          axis.text          = element_text(colour = "grey40"),
          axis.title.x       = element_text(colour = "grey30", margin = margin(t = 9)),
          axis.title.y       = element_text(colour = "grey30", margin = margin(r = 9)),
          strip.text         = element_text(face = "bold", size = base_size,
                                            colour = "grey20", hjust = 0),
          strip.background   = element_blank(),
          legend.title       = element_blank(),
          legend.position    = "bottom",
          plot.margin        = margin(12, 14, 8, 12))
}

p_sens <- ggplot(surv %>% filter(model == "sex_interaction_sel"),
                 aes(stage_label, q50, group = fit)) +
  geom_linerange(aes(ymin = q2.5, ymax = q97.5), position = position_dodge(0.55),
                 linewidth = 0.4, colour = "grey45") +
  geom_point(aes(fill = fit), shape = 21, colour = INK, size = 2.5, stroke = 0.6,
             position = position_dodge(0.55)) +
  facet_wrap(~ sex, nrow = 1) +
  scale_fill_manual(values = setNames(c(INK, "white"), fit_label)) +
  coord_cartesian(ylim = c(0.5, 1)) +
  labs(x = "Age class (years)", y = "Annual survival probability") +
  theme_paper(base_size = 11)

ggsave(file.path(OUT_DIR, "survival_main_vs_effective.png"), p_sens,
       width = 8.5, height = 4.4, dpi = 320, bg = "white")
ggsave(file.path(OUT_DIR, "survival_main_vs_effective.pdf"), p_sens,
       width = 8.5, height = 4.4)

# ---------------------- CONSOLE SUMMARY ------------------------------
cat("\n--- interval width, haul-based / main (sex x age model) ---\n")
print(width_tab %>% transmute(sex, stage_label, width_ratio = round(width_ratio, 2)),
      n = Inf)
cat("\n--- old-age decline (survival 21-23 minus 24+) ---\n")
print(decline %>% mutate(across(where(is.numeric), ~ round(.x, 3))))
cat("\n--- model selection ---\n")
print(selection %>% mutate(across(where(is.numeric), ~ round(.x, 3))))
cat("\n--- period shift (logit scale) ---\n")
print(shift %>% mutate(across(where(is.numeric), ~ round(.x, 3))))
cat("\nAll outputs in", OUT_DIR, "\n")
