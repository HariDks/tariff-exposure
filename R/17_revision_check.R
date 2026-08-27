# ============================================================================
# Phase 8 — What did the BLS benchmark revision do to our DiD estimate?
#
# Background:
#   The report was built on a LAUS county file downloaded 18 May 2026. BLS has
#   since run its annual benchmark revision and restated 2025. Spot checks found
#   roughly 40% of county-months changed, some by as much as 0.7pp, and the
#   revisions land squarely on the treatment window.
#
#   Before re-running everything we want to know one thing: does the revision
#   move our headline coefficient, or does it wash out?
#
# The key idea:
#   Two-way fixed effects identify the treatment effect from the DIFFERENCE
#   between high- and low-exposure CZs in how they changed from pre to post.
#   Month fixed effects absorb anything that hit every county equally, so a
#   uniform national revision is harmless by construction.
#
#   The danger is a revision that CORRELATES WITH EXPOSURE. So we compute, for
#   each CZ, how much the revision changed its own pre-to-post change:
#
#     delta_old = mean(post, old vintage) - mean(pre, old vintage)
#     delta_new = mean(post, new vintage) - mean(pre, new vintage)
#     revision_effect = delta_new - delta_old
#
#   Then regress revision_effect on exposure_pp. That slope is approximately
#   how much the DiD coefficient will move when we re-run. A precise zero means
#   our published result survives the revision, which is a robustness check
#   worth reporting in its own right.
#
# Inputs:
#   data/raw/la.data.64.County.2026-05-18.txt   (old vintage, rename before
#                                                overwriting with the new file)
#   data/raw/la.data.64.County.txt              (freshly downloaded vintage)
#   data/raw/la.area.txt, la.series.txt         (lookups, unchanged)
#   data/raw/usda_commuting_zones_2020.csv      (county -> CZ crosswalk)
#   data/processed/cz_exposure_index.parquet    (exposure_pp per CZ)
#
# Output:
#   output/tables/17_revision_diagnostics.csv
#   output/figures/17_revision_vs_exposure.png
#
# Course concepts:
#   - joining two vintages of the same table to measure change (Lec 2/3)
#   - weighted aggregation of rates, same as script 11 (Lec 3)
#   - reading a regression slope as a sensitivity, not a causal estimate
# ============================================================================

library(here)
library(dplyr)
library(tidyr)
library(readr)
library(stringr)
library(arrow)
library(lubridate)
library(ggplot2)
library(fixest)

old_file <- here("data", "raw", "la.data.64.County.2026-05-18.txt")
new_file <- here("data", "raw", "la.data.64.County.txt")

if (!file.exists(old_file)) {
  stop(
    "Old vintage not found at:\n  ", old_file,
    "\n\nRename the 18 May 2026 file BEFORE saving the new download:\n",
    "  mv la.data.64.County.txt la.data.64.County.2026-05-18.txt\n",
    "Without it we cannot measure the revision."
  )
}
stopifnot(file.exists(new_file))

# ---- 1. Lookups, identical logic to script 11 --------------------------
area_lookup <- read_tsv(here("data", "raw", "la.area.txt"), show_col_types = FALSE) |>
  filter(area_type_code == "F") |>
  transmute(area_code, geoid = str_sub(area_code, 3, 7))

series_lookup <- read_tsv(here("data", "raw", "la.series.txt"), show_col_types = FALSE) |>
  transmute(series_id, area_code, measure_code, seasonal)

# ---- 2. Read one vintage down to county x month ------------------------
# We keep measure 04 (unemployed level) and 06 (labor force) so CZ rates are
# built the same way script 11 builds them: ratio of sums, not mean of rates.
read_vintage <- function(path, label) {
  read_tsv(
    path,
    col_select = c("series_id", "year", "period", "value"),
    col_types  = cols(series_id = col_character(), year = col_integer(),
                      period = col_character(), value = col_double()),
    show_col_types = FALSE, trim_ws = TRUE
  ) |>
    filter(period != "M13") |>
    inner_join(series_lookup, by = "series_id") |>
    inner_join(area_lookup,   by = "area_code") |>
    filter(measure_code %in% c("04", "06"), seasonal == "U") |>
    mutate(
      metric = c("04" = "unemployed", "06" = "labor_force")[measure_code],
      date   = ymd(sprintf("%d-%02d-01", year, as.integer(str_remove(period, "^M"))))
    ) |>
    filter(date >= ymd("2024-01-01")) |>
    select(geoid, date, metric, value) |>
    pivot_wider(names_from = metric, values_from = value) |>
    mutate(vintage = label)
}

cat("Reading old vintage...\n")
old_raw <- read_vintage(old_file, "old")
cat("Reading new vintage...\n")
new_raw <- read_vintage(new_file, "new")

# ---- 3. Aggregate each vintage to CZ x month ---------------------------
cz_xwalk <- read_csv(here("data", "raw", "usda_commuting_zones_2020.csv"),
                     show_col_types = FALSE)
fips_col <- names(cz_xwalk)[str_detect(tolower(names(cz_xwalk)), "fips")][1]
cz_col   <- names(cz_xwalk)[str_detect(tolower(names(cz_xwalk)), "^cz") &
                            !str_detect(tolower(names(cz_xwalk)), "name|contain")][1]
cz_xwalk <- cz_xwalk |>
  transmute(geoid = str_pad(as.character(.data[[fips_col]]), 5, pad = "0"),
            cz20  = as.character(.data[[cz_col]]))

to_cz <- function(d) {
  d |>
    inner_join(cz_xwalk, by = "geoid") |>
    filter(!is.na(unemployed), !is.na(labor_force), labor_force > 0) |>
    group_by(cz20, date) |>
    summarise(unemp_rate = 100 * sum(unemployed) / sum(labor_force),
              n_counties = n(), .groups = "drop")
}

cz_old <- to_cz(old_raw)
cz_new <- to_cz(new_raw)

cat("\nOld vintage: ", n_distinct(cz_old$date), " months, latest ",
    as.character(max(cz_old$date)), "\n", sep = "")
cat("New vintage: ", n_distinct(cz_new$date), " months, latest ",
    as.character(max(cz_new$date)), "\n", sep = "")

# ---- 4. Pre and post windows -------------------------------------------
# Restrict to months BOTH vintages cover, so we are measuring revision and not
# simply the arrival of new data. Post here means the August 2025 implementation
# through the end of the old vintage, which keeps this comparable to the
# published two-phase specification.
shared_months <- intersect(as.character(cz_old$date), as.character(cz_new$date)) |> ymd()
impl_date <- ymd("2025-08-01")

cat("Months common to both vintages:", length(unique(shared_months)), "\n")

# Drop badly covered months, same 50% rule the DiD script uses. Without this,
# October 2025 (78 of 3,221 counties) would contaminate the pre-period average
# for whichever CZs happen to contain one of those 78 counties.
n_cz_max <- max(count(cz_new, date)$n)
good_months <- cz_new |>
  count(date) |>
  filter(n >= 0.50 * n_cz_max) |>
  pull(date)

shared_months <- shared_months[shared_months %in% good_months]
cat("Months kept after 50% coverage rule:", length(unique(shared_months)), "\n")

cz_change <- bind_rows(
    cz_old |> mutate(vintage = "old"),
    cz_new |> mutate(vintage = "new")
  ) |>
  filter(date %in% shared_months) |>
  mutate(period = if_else(date >= impl_date, "post", "pre")) |>
  group_by(cz20, vintage, period) |>
  summarise(rate = mean(unemp_rate, na.rm = TRUE), .groups = "drop") |>
  # names_from order sets the column names: period first gives pre_old, post_old,
  # pre_new, post_new, which is what the mutate below expects.
  pivot_wider(names_from = c(period, vintage), values_from = rate) |>
  mutate(
    delta_old       = post_old - pre_old,
    delta_new       = post_new - pre_new,
    revision_effect = delta_new - delta_old
  ) |>
  filter(!is.na(revision_effect))

# ---- 5. The actual test -------------------------------------------------
expo <- read_parquet(here("data", "processed", "cz_exposure_index.parquet")) |>
  select(cz20, exposure_pp)

test_df <- cz_change |> inner_join(expo, by = "cz20")

cat("\nCZs in test:", nrow(test_df), "\n")
cat("Mean revision to the pre-post change: ",
    round(mean(test_df$revision_effect), 4), " pp\n", sep = "")
cat("SD of that revision across CZs:       ",
    round(sd(test_df$revision_effect), 4), " pp\n", sep = "")

# The slope below is the headline. It approximates how much the published DiD
# coefficient will shift once we re-run on revised data.
m <- feols(revision_effect ~ exposure_pp, data = test_df, vcov = "hetero")
cat("\n--- Does the revision correlate with exposure? ---\n")
print(summary(m))

slope <- coef(m)[["exposure_pp"]]
se    <- se(m)[["exposure_pp"]]
cat("\nInterpretation:\n")
cat("  Approximate shift in the DiD coefficient: ", round(slope, 4),
    " (SE ", round(se, 4), ")\n", sep = "")
if (abs(slope) < 2 * se) {
  cat("  The slope is not distinguishable from zero. The revision does not\n",
      "  differentially affect high-exposure CZs, so the published result is\n",
      "  robust to it. Worth reporting as a robustness check.\n", sep = "")
} else {
  cat("  The slope is statistically distinguishable from zero. The revision\n",
      "  DOES correlate with exposure, so expect the headline coefficient to\n",
      "  move by roughly this amount. Report the revised estimate as primary.\n", sep = "")
}

# ---- 6. Save diagnostics ------------------------------------------------
dir.create(here("output", "tables"),  showWarnings = FALSE, recursive = TRUE)
dir.create(here("output", "figures"), showWarnings = FALSE, recursive = TRUE)

write_csv(test_df, here("output", "tables", "17_revision_diagnostics.csv"))

p <- ggplot(test_df, aes(exposure_pp, revision_effect)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey40") +
  geom_point(alpha = 0.4, size = 1.2) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, linewidth = 0.7) +
  labs(
    title    = "Did the BLS benchmark revision favour high-exposure places?",
    subtitle = "Each point is a commuting zone. A flat line means the revision is harmless to the DiD.",
    x        = "Tariff exposure (pp)",
    y        = "Revision to the pre-to-post change (pp)"
  ) +
  theme_minimal(base_size = 11)

ggsave(here("output", "figures", "17_revision_vs_exposure.png"),
       p, width = 7, height = 5, dpi = 200)

cat("\nSaved:\n  output/tables/17_revision_diagnostics.csv\n",
    "  output/figures/17_revision_vs_exposure.png\n", sep = "")
