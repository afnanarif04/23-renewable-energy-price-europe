# ============================================================
# 01_packages_data.R  —  Package installation and data loading
# Loads the panel dataset, constructs variables, creates
# panel structures used by all downstream estimation scripts.
# Output: panel_data (data.frame), pdata (pdata.frame),
#         matrices Y, RES, GAS, GDP, DEM, INTER, STOR
# ============================================================

# ---- Install packages if not present ----------------------
required_pkgs <- c("readxl", "dplyr", "plm", "MASS", "openxlsx",
                   "ggplot2", "Matrix")
new_pkgs <- required_pkgs[!(required_pkgs %in% installed.packages()[, "Package"])]
if (length(new_pkgs) > 0) {
  cat("Installing packages:", paste(new_pkgs, collapse = ", "), "\n")
  install.packages(new_pkgs, repos = "https://cloud.r-project.org")
}

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(plm)
  library(MASS)
  library(openxlsx)
})

# ---- Load panel data ----------------------------------------
# File: data/replication_panel_data.xlsx
# Sheet contains N=28 European countries, T=2015-2024 (annual)
cat("Loading panel data...\n")
panel_data <- read_excel("data/replication_panel_data.xlsx")
panel_data <- panel_data |>
  dplyr::filter(!is.na(ISO3), !is.na(Year)) |>
  dplyr::mutate(
    Year    = as.integer(Year),
    ISO3    = as.character(ISO3),
    country = as.character(country)
  ) |>
  dplyr::arrange(ISO3, Year)

cat(sprintf("  Loaded: %d observations, %d countries, years %d-%d\n",
    nrow(panel_data), length(unique(panel_data$ISO3)),
    min(panel_data$Year), max(panel_data$Year)))

# ---- Panel data frame (plm) ---------------------------------
pdata <- pdata.frame(panel_data, index = c("ISO3", "Year"))

# ---- Build balanced matrix form (N x T) ---------------------
# Used by IFE-corrected estimators (HPS-TQML, DF-IV, BCMM, etc.)
ctys   <- sort(unique(panel_data$ISO3))
yrs    <- sort(unique(panel_data$Year))
N      <- length(ctys)
T_len  <- length(yrs)

mkmat <- function(var_name) {
  m <- matrix(NA_real_, nrow = N, ncol = T_len,
              dimnames = list(ctys, as.character(yrs)))
  for (r in seq_len(nrow(panel_data))) {
    i <- panel_data$ISO3[r]; t <- as.character(panel_data$Year[r])
    m[i, t] <- as.numeric(panel_data[[var_name]][r])
  }
  m
}

Y     <- mkmat("ln_p")              # log wholesale price (outcome)
VOL   <- mkmat("ln_p_sd")          # log within-year price SD (volatility)
RES   <- mkmat("vre_pct") / 100    # VRE share, 0-1
WIND  <- mkmat("wind_pct") / 100
SOLAR <- mkmat("solar_pct") / 100
GDP   <- mkmat("ln_gdp_pc")
DEM   <- mkmat("ln_demand")
GAS   <- mkmat("ln_gas")           # cross-section-invariant; varies only in t
INTER <- mkmat("interconnect_intensity")
STOR  <- mkmat("storage_intensity")

cat(sprintf("  Matrix form: N=%d x T=%d\n", N, T_len))
cat("  Variables created: Y, VOL, RES, WIND, SOLAR, GDP, DEM, GAS, INTER, STOR\n")

# ---- Sub-panel index vectors --------------------------------
# These are used by scripts 06 and 07
med_vre <- median(dplyr::summarise(
  dplyr::group_by(panel_data, ISO3), m = mean(vre_pct))$m)

high_vre_iso <- panel_data |>
  dplyr::group_by(ISO3) |>
  dplyr::summarise(mean_vre = mean(vre_pct), .groups = "drop") |>
  dplyr::filter(mean_vre >= med_vre) |>
  dplyr::pull(ISO3)

low_vre_iso <- setdiff(ctys, high_vre_iso)

nordic_iso       <- c("NOR","SWE","FIN","DNK","EST","LVA","LTU")
continental_iso  <- c("DEU","FRA","AUT","CHE","BEL","NLD","LUX",
                       "CZE","POL","HUN","SVK","SVN")
mediterranean_iso <- c("ESP","PRT","ITA","GRC","BGR","ROU","HRV","IRL","GBR")

# Validate all countries assigned
all_assigned <- c(nordic_iso, continental_iso, mediterranean_iso)
missing <- setdiff(ctys, all_assigned)
if (length(missing) > 0) warning("Countries unassigned to cluster: ", paste(missing, collapse=", "))

cat("  Sub-panel indices created (high/low VRE; Nordic/Continental/Mediterranean)\n")
cat("01_packages_data.R complete\n\n")
