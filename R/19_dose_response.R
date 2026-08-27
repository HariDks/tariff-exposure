# ============================================================================
# Phase 8 (part 3) — Is the dose-response actually linear?
#
# The problem with the published specification:
#
#   unemp_rate ~ exposure_pp:post_aug | cz20 + date
#
#   Interacting a CONTINUOUS exposure with a post dummy imposes a strong
#   assumption: that moving from 0.5pp to 1.0pp of exposure does exactly the
#   same thing as moving from 2.0pp to 2.5pp. One straight line, no curvature.
#
#   Callaway, Goodman-Bacon and Sant'Anna (2024) show that when the true
#   dose-response is NOT linear, two-way fixed effects returns a weighted
#   average of effects in which some weights can be negative. The coefficient
#   then corresponds to no quantity anyone actually wants.
#
# What this script does instead:
#
#   Split CZs into exposure deciles and let EACH decile have its own post-August
#   effect, measured against the lowest-exposure decile. That is a flexible
#   step-function version of the same comparison. Then look at whether those
#   steps line up on a straight line.
#
#   If they do, the published linear spec is defensible and we can say so with
#   a figure. If they curve, that is a substantive finding and the full
#   Callaway-Sant'Anna machinery becomes worth the trouble.
#
#   This is deliberately the cheap version. It needs no extra packages and it
#   sidesteps the fact that only ~21 CZs have near-zero exposure, which is too
#   thin a control group for the full continuous-treatment estimator.
#
# Inputs:
#   data/processed/cz_unemployment_panel.parquet
#   data/processed/cz_exposure_index.parquet
#
# Output:
#   output/tables/19_dose_response.csv
#   output/figures/19_dose_response.png
#
# Course concepts:
#   - binning a continuous variable to relax a functional-form assumption
#   - reading an interaction as a set of group-specific effects
#   - testing linearity as a second stage on estimated coefficients
# ============================================================================

library(here)
library(dplyr)
library(readr)
library(arrow)
library(lubridate)
library(ggplot2)
library(fixest)

panel <- read_parquet(here("data", "processed", "cz_unemployment_panel.parquet"))
expo  <- read_parquet(here("data", "processed", "cz_exposure_index.parquet"))

df <- panel |>
  inner_join(expo |> select(cz20, exposure_pp), by = "cz20") |>
  filter(!is.na(unemp_rate), is.finite(unemp_rate))

n_cz_total <- n_distinct(df$cz20)
df <- df |>
  group_by(date) |>
  filter(n() >= 0.50 * n_cz_total) |>
  ungroup() |>
  mutate(post_aug = as.integer(date >= ymd("2025-08-01")))

cat("CZs:", n_distinct(df$cz20), " months:", n_distinct(df$date),
    " obs:", format(nrow(df), big.mark = ","), "\n")

# ---- 1. Exposure deciles ------------------------------------------------
# Deciles are assigned on the CZ cross-section, not on CZ-months, so each CZ
# lands in exactly one bin.
cz_bins <- expo |>
  filter(cz20 %in% df$cz20) |>
  select(cz20, exposure_pp) |>
  mutate(dose_bin = ntile(exposure_pp, 10))

bin_summary <- cz_bins |>
  group_by(dose_bin) |>
  summarise(n_cz = n(),
            mean_dose = mean(exposure_pp),
            min_dose  = min(exposure_pp),
            max_dose  = max(exposure_pp), .groups = "drop")

cat("\n--- Exposure deciles ---\n")
print(as.data.frame(bin_summary))

df <- df |> left_join(cz_bins |> select(cz20, dose_bin), by = "cz20")

# ---- 2. Flexible model: one post-August effect per decile ---------------
# i(dose_bin, post_aug, ref = 1) gives, for each decile d > 1, the differential
# post-August effect relative to the lowest-exposure decile.
m_flex <- feols(unemp_rate ~ i(dose_bin, post_aug, ref = 1) | cz20 + date,
                data = df, cluster = ~cz20)

cat("\n=== Decile-specific post-August effects (ref = decile 1) ===\n")
print(summary(m_flex))

# The linear spec, for comparison on the same sample.
m_lin <- feols(unemp_rate ~ exposure_pp:post_aug | cz20 + date,
               data = df, cluster = ~cz20)
cat("\n=== Linear specification, same sample ===\n")
print(summary(m_lin))

# ---- 3. Is there any dose-response at all? -----------------------------
cat("\n--- Joint test: are the decile effects all zero? ---\n")
print(wald(m_flex, "dose_bin"))

# ---- 4. Second stage: do the steps lie on a line? ----------------------
# Pull the 9 estimated decile effects and pair each with its mean dose.
cf <- coef(m_flex)
sef <- se(m_flex)
keep <- grepl("^dose_bin::", names(cf))

dose_pts <- tibble(
  dose_bin  = as.integer(sub("^dose_bin::([0-9]+):.*$", "\\1", names(cf)[keep])),
  estimate  = as.numeric(cf[keep]),
  std_error = as.numeric(sef[keep])
) |>
  left_join(bin_summary, by = "dose_bin") |>
  mutate(
    ci_lo = estimate - 1.96 * std_error,
    ci_hi = estimate + 1.96 * std_error,
    # What the linear model predicts for this bin, relative to decile 1.
    linear_pred = coef(m_lin)[["exposure_pp:post_aug"]] *
                  (mean_dose - bin_summary$mean_dose[bin_summary$dose_bin == 1])
  )

cat("\n--- Decile effects vs the linear prediction ---\n")
print(as.data.frame(dose_pts |>
  select(dose_bin, n_cz, mean_dose, estimate, std_error, linear_pred)))

# Weighted least squares of the estimated effects on mean dose, linear vs
# quadratic. If the quadratic term is not distinguishable from zero, a straight
# line describes the dose-response adequately.
w <- 1 / dose_pts$std_error^2
fit_lin  <- lm(estimate ~ mean_dose, data = dose_pts, weights = w)
fit_quad <- lm(estimate ~ mean_dose + I(mean_dose^2), data = dose_pts, weights = w)

cat("\n--- Linearity test (second stage, weighted by precision) ---\n")
print(summary(fit_quad)$coefficients)
cat("\nF-test, quadratic vs linear:\n")
print(anova(fit_lin, fit_quad))

p_quad <- summary(fit_quad)$coefficients["I(mean_dose^2)", "Pr(>|t|)"]
cat("\nInterpretation:\n")
if (is.finite(p_quad) && p_quad > 0.10) {
  cat("  Curvature is not detectable (p = ", round(p_quad, 3), "). The linear\n",
      "  specification in the published report is an adequate summary of the\n",
      "  dose-response, and this figure is the evidence for saying so.\n", sep = "")
} else {
  cat("  Curvature IS detectable (p = ", round(p_quad, 3), "). The linear\n",
      "  specification is hiding structure. Report the decile figure as the\n",
      "  main result and treat the single linear coefficient with caution.\n", sep = "")
}

# ---- 5. Figure ----------------------------------------------------------
dir.create(here("output", "tables"),  showWarnings = FALSE, recursive = TRUE)
dir.create(here("output", "figures"), showWarnings = FALSE, recursive = TRUE)

p <- ggplot(dose_pts, aes(mean_dose, estimate)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey40") +
  geom_line(aes(y = linear_pred), colour = "firebrick",
            linetype = "dashed", linewidth = 0.7) +
  geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi), width = 0.04,
                colour = "grey55", linewidth = 0.4) +
  geom_point(size = 2.2) +
  labs(
    title    = "Does the tariff effect scale linearly with exposure?",
    subtitle = paste("Points: post-August effect for each exposure decile,",
                     "relative to the least-exposed decile.",
                     "\nDashed line: what the published linear specification predicts."),
    x        = "Mean tariff exposure in decile (pp)",
    y        = "Differential post-August effect (pp)"
  ) +
  theme_minimal(base_size = 11)

ggsave(here("output", "figures", "19_dose_response.png"), p,
       width = 7.5, height = 5, dpi = 200)
write_csv(dose_pts, here("output", "tables", "19_dose_response.csv"))

cat("\nSaved:\n  output/tables/19_dose_response.csv\n",
    "  output/figures/19_dose_response.png\n", sep = "")
