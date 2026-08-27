# ============================================================================
# Phase 8 (part 2) — Three-phase DiD with spatially-robust standard errors
#
# Why this script exists:
#
#   1. THE THIRD PHASE. The published model has two event dummies: April 2025
#      (announced) and August 2025 (in effect). The panel now runs to June 2026,
#      which means it crosses the February 2026 Learning Resources ruling that
#      partially restricted the tariffs. Leaving that out would pool two
#      different policy regimes into one "post-August" indicator and bias the
#      implementation effect toward zero. So we add a third step dummy.
#
#      Coefficients are INCREMENTAL, matching how the published report reads the
#      two-phase model. The net effect in any regime is the running sum:
#         announcement window : b_apr
#         implementation      : b_apr + b_aug
#         after the ruling    : b_apr + b_aug + b_rule
#
#   2. SPATIAL STANDARD ERRORS. Clustering at CZ assumes errors are correlated
#      within a commuting zone and independent across them. The Moran's I result
#      in this project (I = 0.354, p < 0.001) says that is false: neighbouring
#      CZs move together. Conley standard errors instead let correlation decay
#      with physical distance. Point estimates do not change at all, only the
#      standard errors, and they usually widen.
#
#      There is no correct distance cutoff, so we report several. Conclusions
#      that hold across all of them are the ones worth stating.
#
# Inputs:
#   data/processed/cz_unemployment_panel.parquet   (rebuilt by script 11)
#   data/processed/cz_exposure_index.parquet
#   data/processed/cz_l48.gpkg                     (for CZ centroids)
#
# Output:
#   output/tables/18_three_phase_did.csv
#
# Course concepts:
#   - step dummies and reading incremental vs cumulative effects
#   - inference vs estimation: same coefficients, different standard errors
#   - distance-based dependence (Lec on spatial weights) applied to inference
# ============================================================================

library(here)
library(dplyr)
library(readr)
library(arrow)
library(lubridate)
library(sf)
library(fixest)

# ---- 1. Panel, same construction as script 12 --------------------------
panel <- read_parquet(here("data", "processed", "cz_unemployment_panel.parquet"))
expo  <- read_parquet(here("data", "processed", "cz_exposure_index.parquet"))

df <- panel |>
  inner_join(expo |> select(cz20, exposure_pp), by = "cz20") |>
  filter(!is.na(unemp_rate), is.finite(unemp_rate))

# Same 50% coverage rule as script 12. This is what automatically excludes
# October 2025 (78 of 3,221 counties, a permanent BLS gap) and July 2026
# (3 counties, preliminary release).
n_cz_total <- n_distinct(df$cz20)
df <- df |>
  group_by(date) |>
  filter(n() >= 0.50 * n_cz_total) |>
  ungroup()

cat("Months retained:", n_distinct(df$date), "\n")
cat("Date range:", as.character(range(df$date)), "\n")
cat("Observations:", format(nrow(df), big.mark = ","), "\n")

# ---- 2. Three phases ----------------------------------------------------
#   April 2025    tariffs announced
#   August 2025   tariffs took effect
#   February 2026 Learning Resources v. Trump partially restricts them
df <- df |>
  mutate(
    post_apr  = as.integer(date >= ymd("2025-04-01")),
    post_aug  = as.integer(date >= ymd("2025-08-01")),
    post_rule = as.integer(date >= ymd("2026-02-01"))
  )

n_post_rule <- n_distinct(df$date[df$post_rule == 1])
cat("Post-ruling months available:", n_post_rule, "\n")
if (n_post_rule < 4) {
  warning("Fewer than 4 post-ruling months. The ruling coefficient will be very imprecise.")
}

# ---- 3. CZ centroids for Conley ----------------------------------------
# fixest's conley() looks for columns named lat and lon. We take centroids in
# a projected CRS for correctness, then convert back to lon/lat degrees.
cz_geo <- st_read(here("data", "processed", "cz_l48.gpkg"), quiet = TRUE)
cz_col <- names(cz_geo)[tolower(names(cz_geo)) %in% c("cz20", "cz")][1]

cz_cent <- cz_geo |>
  st_transform(5070) |>            # CONUS Albers, so centroids are sensible
  st_centroid() |>
  st_transform(4326)

xy <- st_coordinates(cz_cent)      # works whatever the geometry column is named
cz_pts <- tibble(
  cz20 = as.character(st_drop_geometry(cz_cent)[[cz_col]]),
  lon  = xy[, 1],
  lat  = xy[, 2]
)

df <- df |> inner_join(cz_pts, by = "cz20")
cat("CZs with centroids:", n_distinct(df$cz20), "\n")

# ---- 4. Estimate --------------------------------------------------------
# Two-phase first, so we can compare like with like against the published
# result before adding the third phase.
m_two <- feols(unemp_rate ~ exposure_pp:post_apr + exposure_pp:post_aug |
                 cz20 + date, data = df, cluster = ~cz20)

m_three <- feols(unemp_rate ~ exposure_pp:post_apr + exposure_pp:post_aug +
                   exposure_pp:post_rule | cz20 + date, data = df, cluster = ~cz20)

cat("\n=== Two-phase (published spec, refreshed data) ===\n")
print(summary(m_two))

cat("\n=== Three-phase (adds the February 2026 ruling) ===\n")
print(summary(m_three))

# ---- 5. Same model, spatially-robust inference --------------------------
cutoffs <- c(100, 200, 500)
cat("\n=== Three-phase with Conley SEs ===\n")
cat("Point estimates are identical throughout. Only the SEs move.\n")

conley_fits <- lapply(cutoffs, function(cut) {
  s <- summary(m_three, vcov = conley(cutoff = cut))
  cat("\n--- cutoff:", cut, "km ---\n")
  print(s)
  tibble(
    cutoff_km = cut,
    term      = names(coef(m_three)),
    estimate  = as.numeric(coef(m_three)),
    std_error = as.numeric(se(s)),
    p_value   = as.numeric(pvalue(s))
  )
})

# ---- 6. Net effects by regime ------------------------------------------
# The incremental coefficients answer "what changed at this step". Policy
# readers usually want the cumulative level, so report both.
cat("\n=== Net (cumulative) effect by regime, three-phase model ===\n")
cat("Announcement window     : b_apr\n")
cat("After implementation    : b_apr + b_aug\n")
cat("After the ruling        : b_apr + b_aug + b_rule\n\n")

b <- coef(m_three)
net_apr  <- b[["exposure_pp:post_apr"]]
net_aug  <- net_apr + b[["exposure_pp:post_aug"]]
net_rule <- net_aug + b[["exposure_pp:post_rule"]]
cat(sprintf("\n  announcement : %+.4f pp per pp\n", net_apr))
cat(sprintf("  implemented  : %+.4f pp per pp\n", net_aug))
cat(sprintf("  post-ruling  : %+.4f pp per pp\n", net_rule))

# ---- 7. Save ------------------------------------------------------------
dir.create(here("output", "tables"), showWarnings = FALSE, recursive = TRUE)

out <- bind_rows(
  tibble(cutoff_km = NA_real_, term = names(coef(m_three)),
         estimate = as.numeric(coef(m_three)),
         std_error = as.numeric(se(m_three)),
         p_value = as.numeric(pvalue(m_three))) |>
    mutate(vcov = "cluster(cz20)"),
  bind_rows(conley_fits) |> mutate(vcov = paste0("conley(", cutoff_km, "km)"))
)

write_csv(out, here("output", "tables", "18_three_phase_did.csv"))
cat("\nSaved: output/tables/18_three_phase_did.csv\n")
