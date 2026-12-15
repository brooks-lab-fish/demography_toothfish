# =====================================================================
# 00_plot_sampling.R
# Descriptive figures and table of the aged toothfish sample. NO models.
#
#   1. lexis_sampling        Lexis diagram (x = calendar year, y = age): each
#                            fish is a 45-degree lifeline from its birth year
#                            to its capture; right panel = age distribution by
#                            period on the same age axis. Ported from
#                            scripts paper figures/toothfish_lifelines.R, in
#                            the greyscale style of the paper figures.
#   2. sampling_effort       (a) fish aged per capture year; (b) every haul
#                            sampled, by year and depth, sized by fish aged
#   3. catch_at_age_period   counts per age class, sex and period (the counts
#                            the sex x period model is fitted to)
#   4. sample_composition    table (csv + LaTeX) by period and sex, ported
#                            from scripts paper figures/01_base_stats.R
#
# PERIODS follow 02_run_real_application.R (fishing phase "early" = Pre-MPA,
# 1999-2004; "modern" = Post-MPA, 2020-2023), so the figures and the table
# describe exactly the data the models use. The 34 fish from the 1970s-80s
# ("pre" phase) are excluded everywhere, as in the models.
#
# Writes to outputs/sampling/. Run from the project root (open the .Rproj).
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
})

# ---------------------- SETTINGS -------------------------------------
ROOT      <- "final_analyses"
DATA_FILE <- file.path(ROOT, "data", "fish_catches.xlsx")
OUT_DIR   <- file.path(ROOT, "outputs", "sampling")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

FISHERY_START <- 1997      # Ross Sea toothfish fishery opens
MPA_START     <- 2017      # Ross Sea region MPA in force (1 December 2017)
labels_age    <- c("0-5", "6-12", "13-17", "18-20", "21-23", "24-26", "27+")
sexes         <- c("Female", "Male")
PERIOD_LAB    <- c(pre_MPA = "Pre-MPA", post_MPA = "Post-MPA")
KEEP_PHASES   <- c("early", "modern")   # "pre" (1970s-80s) excluded, as in 02

# ---- greyscale style (same language as 03_plot_real_application.R) ----
INK         <- "grey15"
PERIOD_FILL <- setNames(c("grey72", INK), PERIOD_LAB)   # light = before, dark = after
COHORT_GREY <- c("grey80", "grey10")                    # older cohorts light -> recent dark
LINE_A <- 0.14     # alpha of individual lifelines
LINE_W <- 0.45     # lifeline thickness
PT_SZ  <- 1.0      # capture point size
PT_A   <- 0.5      # capture point alpha
BAR_W  <- 0.85     # bar height, in years of age

theme_paper <- function(base_size = 10){
  theme_minimal(base_size = base_size) +
    theme(panel.grid.minor   = element_blank(),
          panel.grid.major   = element_line(colour = "grey92", linewidth = 0.3),
          axis.ticks         = element_blank(),
          axis.text          = element_text(colour = "grey40"),
          axis.title.x       = element_text(colour = "grey30", margin = margin(t = 9)),
          axis.title.y       = element_text(colour = "grey30", margin = margin(r = 9)),
          strip.text         = element_text(face = "bold", size = base_size + 1,
                                            colour = "grey20", hjust = 0,
                                            margin = margin(b = 5)),
          strip.background   = element_blank(),
          legend.title       = element_blank(),
          legend.position    = "bottom",
          legend.justification = "left",
          plot.margin        = margin(10, 12, 6, 10))
}

save_both <- function(plot, name, width, height){
  ggsave(file.path(OUT_DIR, paste0(name, ".png")), plot, width = width,
         height = height, dpi = 600, bg = "white")
  ggsave(file.path(OUT_DIR, paste0(name, ".pdf")), plot, width = width,
         height = height, bg = "white")
}

# ---------------------- DATA -----------------------------------------
period_of <- function(phase){
  phase <- str_to_lower(str_trim(as.character(phase)))
  case_when(phase == "early"  ~ "pre_MPA",
            phase == "modern" ~ "post_MPA",
            TRUE              ~ NA_character_)
}

dat <- read_excel(DATA_FILE) %>%
  clean_names() %>%
  mutate(sex = na_if(as.character(sex), "NA"),
         sex = str_to_upper(str_trim(sex))) %>%
  filter(!is.na(age), sex %in% c("F", "M")) %>%
  filter(str_to_lower(str_trim(fishing_phase)) %in% KEEP_PHASES) %>%
  mutate(sex          = factor(sex, levels = c("F", "M"), labels = sexes),
         age          = as.numeric(age),
         capture_year = suppressWarnings(as.numeric(year_caught)),
         birth_year   = capture_year - age,
         period       = factor(PERIOD_LAB[period_of(fishing_phase)], levels = PERIOD_LAB),
         stage        = cut(age, breaks = c(-Inf, 5, 12, 17, 20, 23, 26, Inf),
                            labels = labels_age, right = TRUE),
         id_clean     = str_to_upper(str_squish(str_replace_all(id, " ", " "))),
         batch        = str_extract(id_clean, "^(ROSS \\d+|882_\\d)"),
         haul_id      = paste(batch, year_caught, haul),
         length       = suppressWarnings(as.numeric(tl)),
         weight       = suppressWarnings(as.numeric(weight_kg)),
         depth        = suppressWarnings(as.numeric(depth_m)))

# every fish kept has a capture year and a period
stopifnot(!any(is.na(dat$capture_year)), !any(is.na(dat$period)))
cat(sprintf("Aged fish of known sex: %d (F = %d, M = %d)\n",
            nrow(dat), sum(dat$sex == "Female"), sum(dat$sex == "Male")))
cat("Year range in each period:\n")
print(dat %>% group_by(period) %>%
        summarise(years = paste(sort(unique(year_caught)), collapse = ", "), n = n()))

# ---------------------- 1. LEXIS DIAGRAM -----------------------------
x_lo <- min(dat$birth_year) - 1
x_hi <- max(dat$capture_year) + 2
y_hi <- max(dat$age) + 3

p_lexis <- ggplot(dat) +
  geom_vline(xintercept = c(FISHERY_START, MPA_START), linetype = "22",
             linewidth = 0.45, colour = "grey45") +
  geom_segment(aes(x = birth_year, y = 0, xend = capture_year, yend = age,
                   colour = birth_year),
               alpha = LINE_A, linewidth = LINE_W) +
  geom_point(aes(x = capture_year, y = age, colour = birth_year),
             alpha = PT_A, size = PT_SZ) +
  annotate("text", x = FISHERY_START - 0.8, y = y_hi - 0.6,
           label = "Fishery opens\n1997", hjust = 1, vjust = 1,
           size = 2.6, colour = "grey30") +
  annotate("text", x = MPA_START + 0.8, y = y_hi - 0.6,
           label = "MPA\n2017", hjust = 0, vjust = 1,
           size = 2.6, colour = "grey30") +
  facet_wrap(~ sex, ncol = 1) +
  coord_fixed(ratio = 1, xlim = c(x_lo, x_hi), ylim = c(0, y_hi), expand = FALSE) +
  scale_x_continuous(breaks = seq(1960, 2030, 10)) +
  scale_y_continuous(breaks = seq(0, 40, 10)) +
  scale_colour_gradient(low = COHORT_GREY[1], high = COHORT_GREY[2],
                        name = "Birth year",
                        guide = guide_colourbar(barheight = unit(3, "pt"),
                                                barwidth = unit(150, "pt"),
                                                title.position = "top",
                                                ticks = FALSE)) +
  labs(x = "Calendar year", y = "Age read from otoliths (years)") +
  theme_paper(base_size = 11) +
  theme(legend.title = element_text(colour = "grey30", size = 9))

age_counts <- dat %>% count(sex, period, age, name = "n")

p_ages <- ggplot(age_counts, aes(x = n, y = age, fill = period)) +
  geom_col(width = BAR_W, orientation = "y") +
  facet_wrap(~ sex, ncol = 1) +
  scale_fill_manual(values = PERIOD_FILL) +
  scale_y_continuous(breaks = seq(0, 40, 10)) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.08))) +
  coord_cartesian(ylim = c(0, y_hi), expand = FALSE) +
  labs(x = "Fish aged", y = NULL) +
  theme_paper(base_size = 11) +
  theme(strip.text  = element_blank(),
        axis.text.y = element_blank(),
        plot.margin = margin(10, 14, 6, 4))

bodies  <- plot_grid(p_lexis + theme(legend.position = "none"),
                     p_ages  + theme(legend.position = "none"),
                     ncol = 2, rel_widths = c(1, 0.42), align = "h", axis = "tb")
# Legends taken from the bottom guide box (cowplot's get_legend() returns an
# empty box with ggplot2 >= 3.5 when the legend is at the bottom)
legends <- plot_grid(get_plot_component(p_lexis, "guide-box-bottom"),
                     get_plot_component(p_ages,  "guide-box-bottom"),
                     ncol = 2)
fig_lexis <- plot_grid(bodies, legends, ncol = 1, rel_heights = c(1, 0.10))
save_both(fig_lexis, "lexis_sampling", 7.5, 8)

# ---------------------- 2. SAMPLING EFFORT PER YEAR ------------------
# How the fish were caught. A "haul" is the retrieval of one longline set
# (CCAMLR "haul-by-haul" data); it is identified by trip (batch x year) and
# haul number.
#   (a) fish aged per capture year, by sex; label = hauls and trips sampled
#   (b) every haul sampled: capture year (jittered) x capture depth, point
#       area = number of fish aged from that haul. Shows the two sampling
#       designs (many hauls with 1-2 fish before the MPA, fewer hauls with
#       ~8-10 fish after) and the move to deeper water.
effort <- dat %>%
  group_by(capture_year, sex) %>%
  summarise(fish = n(), .groups = "drop")
effort_year <- dat %>%
  group_by(capture_year) %>%
  summarise(hauls = n_distinct(haul_id),
            trips = n_distinct(batch),
            fish  = n(), .groups = "drop") %>%
  mutate(label = paste0(hauls, " hauls\n", trips, if_else(trips == 1, " trip", " trips")))

# one row per haul: fish aged and capture depth (one depth per haul; median
# in case of small recording differences between fish of the same haul)
hauls <- dat %>%
  group_by(period, capture_year, haul_id) %>%
  summarise(fish  = n(),
            depth = median(depth, na.rm = TRUE), .groups = "drop") %>%
  mutate(depth = if_else(is.finite(depth), depth, NA_real_))
cat(sprintf("Hauls without depth (not drawn in panel b): %d of %d\n",
            sum(is.na(hauls$depth)), nrow(hauls)))

years <- sort(unique(dat$capture_year))
x_scale <- scale_x_discrete(limits = as.character(years), drop = FALSE)
# the year axis is discrete (1999-2004, then 2020-2023): mark the break
# between the two periods, where the MPA came into force
x_break <- sum(years <= MPA_START) + 0.5
mpa_line <- geom_vline(xintercept = x_break, linetype = "22", colour = "grey55",
                       linewidth = 0.4)

pA_eff <- ggplot(effort, aes(factor(capture_year), fish, fill = sex)) +
  mpa_line +
  annotate("label", x = x_break, y = Inf, label = "MPA in force\n(Dec 2017)",
           vjust = 1.05, hjust = 0.5, size = 2.6, colour = "grey45", lineheight = 0.9,
           fill = "white", label.size = 0) +
  geom_col(width = 0.7) +
  geom_text(data = effort_year, aes(factor(capture_year), fish, label = label),
            inherit.aes = FALSE, vjust = -0.25, size = 2.6, lineheight = 0.9,
            colour = "grey30") +
  scale_fill_manual(values = c(Female = INK, Male = "grey72")) +
  x_scale +
  scale_y_continuous(expand = expansion(mult = c(0, 0.22))) +
  labs(x = NULL, y = "Fish aged", title = "(a)  Fish aged per year") +
  theme_paper(base_size = 10) +
  theme(panel.grid.major.x = element_blank(),
        plot.title = element_text(face = "bold", size = 10, colour = "grey15"))

set.seed(1)   # jitter only
pB_eff <- ggplot(hauls %>% filter(!is.na(depth)),
                 aes(factor(capture_year), depth)) +
  mpa_line +
  geom_point(aes(size = fish, fill = period), shape = 21, colour = INK,
             stroke = 0.3, alpha = 0.75,
             position = position_jitter(width = 0.28, height = 0)) +
  scale_fill_manual(values = PERIOD_FILL) +
  scale_size_area(max_size = 6, breaks = c(1, 5, 10, 25, 50),
                  name = "Fish aged per haul") +
  x_scale +
  scale_y_reverse() +
  labs(x = "Capture year", y = "Capture depth (m)", fill = NULL,
       title = "(b)  Hauls sampled: depth and fish aged per haul") +
  guides(fill = guide_legend(override.aes = list(size = 3.5), order = 1),
         size = guide_legend(order = 2)) +
  theme_paper(base_size = 10) +
  theme(panel.grid.major.x = element_blank(),
        legend.title = element_text(size = 9, colour = "grey30"),
        plot.title = element_text(face = "bold", size = 10, colour = "grey15"))

fig_effort <- plot_grid(pA_eff, pB_eff, ncol = 1, align = "v", axis = "lr",
                        rel_heights = c(1, 1.25))
save_both(fig_effort, "sampling_effort", 8, 7.5)

write_csv(hauls, file.path(OUT_DIR, "hauls_sampled.csv"))
write_csv(effort_year, file.path(OUT_DIR, "sampling_effort_per_year.csv"))

# ---------------------- 3. CATCH-AT-AGE BY PERIOD --------------------
caa <- dat %>%
  filter(!is.na(period)) %>%
  count(sex, period, stage, .drop = FALSE)

p_caa <- ggplot(caa, aes(stage, n, fill = period)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  geom_text(aes(label = n), position = position_dodge(width = 0.75),
            vjust = -0.4, size = 2.7, colour = "grey30") +
  facet_wrap(~ sex, nrow = 1) +
  scale_fill_manual(values = PERIOD_FILL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.10))) +
  labs(x = "Age class (years)", y = "Number of fish") +
  theme_paper(base_size = 11) +
  theme(panel.grid.major.x = element_blank())
save_both(p_caa, "catch_at_age_period", 9, 4.2)
write_csv(caa, file.path(OUT_DIR, "catch_at_age_period.csv"))

# ---------------------- 4. SAMPLE COMPOSITION TABLE ------------------
summarise_group <- function(d){
  tibble(n            = nrow(d),
         hauls        = n_distinct(d$haul_id),
         length_mean  = mean(d$length, na.rm = TRUE),
         weight_mean  = mean(d$weight, na.rm = TRUE),
         age_mean     = mean(d$age,    na.rm = TRUE),
         age_median   = median(d$age,  na.rm = TRUE),
         age_max      = max(d$age,     na.rm = TRUE),
         depth_mean   = mean(d$depth,  na.rm = TRUE))
}
tab <- bind_rows(
  dat %>% group_by(period, sex) %>% group_modify(~ summarise_group(.x)) %>%
    ungroup() %>% mutate(sex = as.character(sex)),
  dat %>% group_by(period) %>% group_modify(~ summarise_group(.x)) %>%
    ungroup() %>% mutate(sex = "All")) %>%
  mutate(sex = factor(sex, levels = c(sexes, "All"))) %>%
  arrange(period, sex)
write_csv(tab, file.path(OUT_DIR, "sample_composition.csv"))

years_of <- function(p){
  y <- dat$capture_year[dat$period == p]
  sprintf("%d--%d", min(y), max(y))
}
f1 <- function(x) formatC(x, format = "f", digits = 1)
body <- character(0)
for(p in levels(tab$period)){
  body <- c(body, sprintf("\\multicolumn{9}{l}{\\textit{%s (%s)}} \\\\", p, years_of(p)))
  sub <- tab %>% filter(period == p)
  for(i in seq_len(nrow(sub))){
    r <- sub[i, ]
    body <- c(body, sprintf("\\quad %s & %s & %d & %s & %s & %s & %s & %d & %s \\\\",
      r$sex, formatC(r$n, format = "d", big.mark = ","), r$hauls,
      f1(r$length_mean), f1(r$weight_mean), f1(r$age_mean),
      formatC(r$age_median, format = "f", digits = 0), as.integer(r$age_max),
      formatC(r$depth_mean, format = "f", digits = 0)))
  }
  if(p != tail(levels(tab$period), 1)) body <- c(body, "\\addlinespace")
}
tex <- c(
  "% Generated by 00_plot_sampling.R -- do not edit by hand. Needs \\usepackage{booktabs}.",
  "\\begin{table}[htbp]", "\\centering",
  paste0("\\caption{Composition of the aged Antarctic toothfish sample from the Ross Sea, ",
         "by sampling period and sex. Means are computed on non-missing values.}"),
  "\\label{tab:sample-composition}",
  "\\begin{tabular}{lrrrrrrrr}", "\\toprule",
  "Sex & $n$ & Hauls & Total length & Weight & Mean age & Median age & Max age & Depth \\\\",
  " & & & (cm) & (kg) & (yr) & (yr) & (yr) & (m) \\\\",
  "\\midrule", body, "\\bottomrule", "\\end{tabular}", "\\end{table}")
writeLines(tex, file.path(OUT_DIR, "sample_composition.tex"))

cat("\n--- sample composition ---\n")
print(as.data.frame(tab %>% mutate(across(where(is.numeric), ~ round(.x, 1)))),
      row.names = FALSE)
cat("\nAll outputs in", OUT_DIR, "\n")
