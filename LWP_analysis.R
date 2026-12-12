# Loading packages ----
library(tidyverse)
library(readxl)
library(writexl)
library(lme4)
library(lmerTest)
library(emmeans)
library(broom)
library(patchwork)
library(moments)
library(car)
library(multcomp)
library(multcompView)

setwd("C:/Gebre/RLWC")

# Load data
aalp <- read_excel("Final_dataset_RRR.xlsx", sheet = "LWPaa_clean")
amlp <- read_excel("Final_dataset_RRR.xlsx", sheet = "LWPamRevised1")

aalp$Site <- "Addis Ababa"
amlp$Site <- "Arba Minch"

LP <- bind_rows(aalp, amlp)

# Standardize growth-medium casing
LP <- LP |>
  mutate(GM = str_to_title(GM))

# Treat missing-like strings as NA
LP <- LP |>
  mutate(
    LWP = as.numeric(ifelse(LWP %in% c("", "NA", "na"), NA, LWP))
  )

# Convert grouping variables to factors
LP <- LP |>
  mutate(
    Site = factor(Site),
    GM = factor(GM),
    DL = factor(DL),
    SP = factor(SP),
    Block = factor(Block),
    PID = factor(PID),
    DI = as.numeric(DI)
  )

# Fix WS casing inconsistency
LP <- LP |>
  mutate(
    WS = str_replace(WS, "Sixth-day", "Sixth_day")
  )

# Time-response plots
plot_site <- function(site_name) {
  LP |>
    filter(Site == site_name) |>
    group_by(DI, SP, GM, DL) |>
    summarise(mean_LWP = mean(LWP, na.rm = TRUE), .groups = "drop") |>
    ggplot(aes(x = DI, y = mean_LWP, color = DL, group = DL)) +
    geom_line(linewidth = 0.7) +
    geom_point(size = 1.2) +
    facet_wrap(~ SP, scales = "free_y", ncol = 2) +
    scale_color_brewer(palette = "Set1", name = "Drought Level") +
    labs(
      x = "Days after experiment",
      y = "Leaf water potential (LWP)",
      title = site_name
    ) +
    theme_bw(base_size = 9) +
    theme(
      strip.text.x = element_text(size = 8, face = "bold"),
      legend.position = "bottom",
      panel.spacing = unit(0.3, "lines")
    )
}

p_aa <- plot_site("Addis Ababa")
p_am <- plot_site("Arba Minch")

p_aa + p_am +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

# Define control group
control_pids <- c(0:15, 46:60, 91:105, 136:150)

LP <- LP |>
  mutate(
    group = ifelse(
      PID %in% control_pids & GM == "Horticultural",
      "control",
      "non_control"
    )
  )

# Compute control and treatment means
control_means <- LP |>
  filter(group == "control") |>
  group_by(DI, Site, SP) |>
  summarise(LWP_control = mean(LWP, na.rm = TRUE), .groups = "drop")

noncontrol_means <- LP |>
  filter(group == "non_control") |>
  group_by(DI, Site, SP, GM, Substrate, DL) |>
  summarise(LWP_treatment = mean(LWP, na.rm = TRUE), .groups = "drop")

RR_LWP <- noncontrol_means |>
  left_join(control_means, by = c("DI", "Site", "SP")) |>
  mutate(RR = log(LWP_treatment / LWP_control)) |>
  mutate(RR = ifelse(is.finite(RR), RR, NA_real_))

# Structural-GM response-ratio model
structural_rr <- LP |>
  filter(GM == "Structural", group == "non_control") |>
  left_join(
    LP |>
      filter(group == "control") |>
      group_by(DI, Site, SP) |>
      summarise(LWP_control = mean(LWP, na.rm = TRUE), .groups = "drop"),
    by = c("DI", "Site", "SP")
  ) |>
  mutate(RR = log(LWP / LWP_control)) |>
  filter(is.finite(RR))

mod_aa <- lmer(
  RR ~ SP * DL + (1 | Block),
  data = structural_rr |> filter(Site == "Addis Ababa"),
  REML = FALSE
)

mod_am <- lmer(
  RR ~ SP * DL + (1 | Block),
  data = structural_rr |> filter(Site == "Arba Minch"),
  REML = FALSE
)

cat("=== Addis Ababa: SP x DL interaction ===\n")
anova(mod_aa) |> print()

cat("\n=== Arba Minch: SP x DL interaction ===\n")
anova(mod_am) |> print()

mod_aa_r <- lmer(
  RR ~ SP * DL + (1 | Block),
  data = structural_rr |> filter(Site == "Addis Ababa")
)

mod_am_r <- lmer(
  RR ~ SP * DL + (1 | Block),
  data = structural_rr |> filter(Site == "Arba Minch")
)

emm_options(pbkrtest.limit = 4000, lmerTest.limit = 4000)

emm_aa <- emmeans(mod_aa_r, ~ DL | SP) |>
  pairs(adjust = "tukey") |>
  as.data.frame() |>
  mutate(Site = "Addis Ababa")

emm_am <- emmeans(mod_am_r, ~ DL | SP) |>
  pairs(adjust = "tukey") |>
  as.data.frame() |>
  mutate(Site = "Arba Minch")

emm_contrasts <- bind_rows(emm_aa, emm_am) |>
  mutate(
    sig = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01 ~ "**",
      p.value < 0.05 ~ "*",
      TRUE ~ "ns"
    )
  )

print(emm_contrasts)

# Combined actual-LWP model
mod_lp_combined_r <- lmer(
  LWP ~ Site * GM * DL + SP + DI + (1 | Block) + (1 | Site:PID),
  data = LP,
  REML = TRUE
)

cat("=== Combined model ANOVA ===\n")
anova(mod_lp_combined_r) |> print()

# Per-site actual-LWP models
mod_lp_aa_r <- lmer(
  LWP ~ SP * GM * DL + DI + (1 | Block) + (1 | PID),
  data = LP |> filter(Site == "Addis Ababa")
)

mod_lp_am_r <- lm(
  LWP ~ SP * GM * DL + DI,
  data = LP |> filter(Site == "Arba Minch")
)

cat("=== Addis Ababa actual-LWP model ===\n")
anova(mod_lp_aa_r) |> print()

cat("\n=== Arba Minch actual-LWP model ===\n")
anova(mod_lp_am_r) |> print()

# Species-specific divergence models
spmod_aa_r <- lmer(
  LWP ~ SP * DL * DI + GM + (1 | Block) + (1 | PID),
  data = LP |> filter(Site == "Addis Ababa")
)

spmod_am_r <- lmer(
  LWP ~ SP * DL * DI + GM + (1 | Block),
  data = LP |> filter(Site == "Arba Minch")
)

sp_slopes_all <- bind_rows(
  emtrends(spmod_aa_r, ~ SP | DL, var = "DI") |>
    as.data.frame() |>
    mutate(Site = "Addis Ababa"),
  emtrends(spmod_am_r, ~ SP | DL, var = "DI") |>
    as.data.frame() |>
    mutate(Site = "Arba Minch")
)

slope_contrasts <- bind_rows(
  emtrends(spmod_aa_r, pairwise ~ DL | SP, var = "DI")$contrasts |>
    as.data.frame() |>
    mutate(Site = "Addis Ababa"),
  emtrends(spmod_am_r, pairwise ~ DL | SP, var = "DI")$contrasts |>
    as.data.frame() |>
    mutate(Site = "Arba Minch")
) |>
  mutate(
    sig = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01 ~ "**",
      p.value < 0.05 ~ "*",
      TRUE ~ "ns"
    )
  )

# Linear slopes
slopes <- LP |>
  group_by(Site, SP, GM, DL) |>
  summarise(
    n = n(),
    slope = coef(lm(LWP ~ DI))[["DI"]],
    r2 = summary(lm(LWP ~ DI))$r.squared,
    p_slope = summary(lm(LWP ~ DI))$coefficients["DI", "Pr(>|t|)"],
    .groups = "drop"
  ) |>
  mutate(
    sig = case_when(
      p_slope < 0.001 ~ "***",
      p_slope < 0.01 ~ "**",
      p_slope < 0.05 ~ "*",
      TRUE ~ "ns"
    )
  )

# Percent change
pct_change <- LP |>
  group_by(Site, SP, GM, DL) |>
  summarise(
    LWP_start = mean(LWP[DI == min(DI)], na.rm = TRUE),
    LWP_end = mean(LWP[DI == max(DI)], na.rm = TRUE),
    .groups = "drop"
  ) |>
  mutate(
    abs_change = LWP_end - LWP_start,
    pct_change = ((LWP_end - LWP_start) / abs(LWP_start)) * 100
  )

# Export summary tables
sheet_slopes <- slopes |>
  select(Site, SP, GM, DL, n, slope, r2, p_slope, sig) |>
  rename(
    `Slope (LWP/day)` = slope,
    `R-squared` = r2,
    `p-value` = p_slope,
    Significance = sig
  ) |>
  mutate(across(where(is.numeric), \(x) round(x, 4)))

sheet_pct <- pct_change |>
  select(Site, SP, GM, DL, LWP_start, LWP_end, abs_change, pct_change) |>
  rename(
    `LWP at minimum DI` = LWP_start,
    `LWP at maximum DI` = LWP_end,
    `Absolute change` = abs_change,
    `% change` = pct_change
  ) |>
  mutate(across(where(is.numeric), \(x) round(x, 2)))

sheet_sp_slopes <- sp_slopes_all |>
  select(Site, SP, DL, DI.trend, SE, lower.CL, upper.CL) |>
  rename(
    `Slope (LWP/day)` = DI.trend,
    `Lower 95% CI` = lower.CL,
    `Upper 95% CI` = upper.CL
  ) |>
  mutate(across(where(is.numeric), \(x) round(x, 4)))

sheet_contrasts <- slope_contrasts |>
  select(Site, SP, contrast, estimate, SE, p.value, sig) |>
  rename(
    `Slope difference` = estimate,
    `p-value` = p.value,
    Significance = sig
  ) |>
  mutate(across(where(is.numeric), \(x) round(x, 4)))

write_xlsx(
  list(
    "Linear_slopes" = as.data.frame(sheet_slopes),
    "Percent_change" = as.data.frame(sheet_pct),
    "Species_DL_slopes" = as.data.frame(sheet_sp_slopes),
    "Slope_contrasts" = as.data.frame(sheet_contrasts)
  ),
  path = "LWP_divergence_tables.xlsx"
)
