# ============================================================================
# Phase 8 (part 4) — How large would a parallel-trends violation have to be
#                    before the result disappears?
#
# Why this script exists:
#
#   Script 18 and the event study in script 12 establish that parallel trends
#   fails here. A joint test of the pre-treatment event-study coefficients
#   rejects at p < 0.001, and there is a linear pre-trend of about +0.013 pp
#   per month. Adding a linear trend control strengthens the estimate rather
#   than weakening it, which is reassuring but is itself an assumption.
#
#   Rambachan and Roth (2023) ask the sharper question. Instead of assuming
#   parallel trends holds, assume it fails by some bounded amount and ask how
#   large that amount can be before the effect is no longer distinguishable
#   from zero. That threshold is the "breakdown" value.
#
#   The relative-magnitudes version bounds the post-treatment violation as a
#   multiple (Mbar) of the LARGEST violation actually visible in the
#   pre-period. This is self-calibrating: no need to invent units.
#     Mbar = 0   exact parallel trends
#     Mbar = 1   post-treatment violation as large as the worst pre-treatment one
#
# Honest warning about what this script returns:
#   The breakdown value here is LOW (0.25). This analysis does not support the
#   causal reading of the DiD. It is reported because it is the correct test to
#   run, not because it returns a convenient answer.
#
# Inputs:
#   data/processed/cz_unemployment_panel.parquet
#   data/processed/cz_exposure_index.parquet
#
# Output:
#   output/tables/20_honestdid_sensitivity.csv
#
# Course concepts:
#   - identification vs estimation: this is about assumptions, not standard errors
#   - partial identification: a set of values consistent with weaker assumptions
#   - reading a breakdown value as a statement about assumptions, not data
# ============================================================================

library(here)
library(dplyr)
library(readr)
library(arrow)
library(lubridate)
library(stringr)
library(fixest)
library(HonestDiD)

# ---- 1. Event study, same panel as everywhere else ---------------------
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
  mutate(mr = as.integer(round(as.numeric(
           difftime(date, ymd("2025-03-01"), units = "days")) / 30.44)),
         mr = factor(mr, levels = sort(unique(mr))))

es <- feols(unemp_rate ~ i(mr, exposure_pp, ref = "0") | cz20 + date,
            data = df, cluster = ~cz20)

# HonestDiD wants coefficients ordered pre-periods then post-periods, with the
# reference period omitted, and the matching vcov block.
nm  <- names(coef(es))
k   <- as.integer(str_extract(nm, "-?[0-9]+"))
ord <- order(k); nm <- nm[ord]; k <- k[ord]
betahat <- coef(es)[nm]
sigma   <- vcov(es)[nm, nm]

pre  <- which(k < 0)
post <- which(k > 0)

cat("pre-periods :", length(pre), "(event time", min(k[pre]), "to", max(k[pre]), ")\n")
cat("post-periods:", length(post), "(event time", paste(k[post], collapse = ","), ")\n")
cat("note: event time +7 (Oct 2025) is absent, the one month dropped for coverage.\n")

# ---- 2. Target parameter ------------------------------------------------
# Event time is months from March 2025, so August 2025 (implementation) is +5.
# The announcement window (+1 to +4) gets zero weight; the ten implementation
# months share weight equally. This targets the quantity the report headlines.
impl  <- k[post] >= 5
l_avg <- matrix(ifelse(impl, 1 / sum(impl), 0), ncol = 1)

# A single near horizon, reported alongside so readers can see the breakdown
# value is not an artifact of averaging over a long window.
l_h6 <- matrix(as.numeric(k[post] == 6), ncol = 1)

Mbarvec <- c(0.25, 0.5, 0.75, 1)

# HonestDiD returns lb/ub as one-column matrices, which write_csv refuses.
# as.numeric() flattens them.
run_one <- function(l_vec, label) {
  orig <- constructOriginalCS(betahat = betahat, sigma = sigma,
                              numPrePeriods = length(pre),
                              numPostPeriods = length(post), l_vec = l_vec)
  sens <- createSensitivityResults_relativeMagnitudes(
            betahat = betahat, sigma = sigma,
            numPrePeriods = length(pre), numPostPeriods = length(post),
            l_vec = l_vec, Mbarvec = Mbarvec)
  bind_rows(as.data.frame(orig) |> mutate(Mbar = 0), as.data.frame(sens)) |>
    mutate(lb       = as.numeric(lb),
           ub       = as.numeric(ub),
           target   = label,
           estimate = as.numeric(sum(betahat[post] * l_vec)),
           excludes_zero = (lb > 0 | ub < 0))
}

cat("\nrunning sensitivity (slow: one linear program per grid point)...\n")
res <- bind_rows(
  run_one(l_avg, "Average post-implementation (10 months)"),
  run_one(l_h6,  "Sep 2025 only (event time +6)")
)

print(as.data.frame(res |> select(target, Mbar, lb, ub, excludes_zero)))

for (tg in unique(res$target)) {
  r  <- res |> filter(target == tg)
  bd <- r |> filter(!excludes_zero) |> slice_min(Mbar, n = 1)
  cat(sprintf("\n%s\n  point estimate: %+.4f\n  breakdown Mbar: %s\n",
              tg, r$estimate[1],
              if (nrow(bd)) as.character(bd$Mbar[1]) else paste(">", max(Mbarvec))))
}

dir.create(here("output", "tables"), showWarnings = FALSE, recursive = TRUE)
write_csv(res, here("output", "tables", "20_honestdid_sensitivity.csv"))

# ---- 3. Smoothness restriction, for contrast ---------------------------
# DeltaSD bounds the CURVATURE of the differential trend rather than its level
# changes, so it permits an arbitrary linear path to continue. That sounds like
# the right restriction here, since the observed pre-trend is close to linear.
# In practice it is worse, because curvature compounds quadratically across the
# post-window. The M grid is calibrated to the observed pre-period curvature,
# whose median absolute second difference is about 0.10. FLCI fails on this
# problem, so the conditional least-favourable method is used instead.
cat("\nrunning smoothness (DeltaSD) for contrast...\n")
sd_res <- createSensitivityResults(
            betahat = betahat, sigma = sigma,
            numPrePeriods = length(pre), numPostPeriods = length(post),
            l_vec = l_avg, Mvec = c(0.01, 0.05, 0.10, 0.20), method = "C-LF") |>
          as.data.frame() |>
          mutate(lb = as.numeric(lb), ub = as.numeric(ub),
                 excludes_zero = (lb > 0 | ub < 0))

print(sd_res)
cat("\nNote how wide these are. Over 15 post-periods a curvature allowance of M\n",
    "compounds to roughly M * T^2 / 2, so M = 0.20 permits about +/- 11.\n", sep = "")
write_csv(sd_res, here("output", "tables", "20_honestdid_smoothness.csv"))

cat("\nSaved:\n  output/tables/20_honestdid_sensitivity.csv\n",
    "  output/tables/20_honestdid_smoothness.csv\n", sep = "")

# Caveats worth carrying into the write-up:
#   1. The bounds widen with the horizon because a per-period violation
#      allowance compounds. A smoothness restriction (DeltaSD) is worse still
#      here, since curvature compounds quadratically and returns bounds of
#      roughly +/- 11 over 15 post-periods.
#   2. The monthly event-study coefficients have standard errors of 0.03 to
#      0.11, which is the same order as the pre-period violations used to
#      calibrate Mbar. Some of what is treated as a trend violation is
#      sampling noise, and the method cannot separate the two. Aggregating to
#      quarters would reduce this.
#   3. HonestDiD warns that some CIs are open at an endpoint, so interval
#      lengths are approximate. The breakdown value is not sensitive to this.
