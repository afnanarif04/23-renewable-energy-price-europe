# ============================================================
# 00_run_all.R  —  Master replication script
# Runs all estimation scripts in order.
# Run this file to reproduce every table in the paper.
# Set working directory to the repository root before running.
# ============================================================
# Expected runtime: ~10–20 minutes on a standard desktop
# Tested on R 4.3.x, Windows/macOS/Linux
# ============================================================

cat("=== Merit-Order Panel Estimation — Replication Package ===\n\n")

# Set seed for reproducibility
set.seed(20260619)

# All scripts assumed to be in code/ relative to repo root
code_dir <- "code"

scripts <- c(
  "01_packages_data.R",         # Load packages, import data, prepare panel
  "02_prelim_tests.R",          # Table 4: CD, CIPS, slope homogeneity, BIC
  "03_main_estimation.R",       # Table 5 Panel A: price level (7 estimators)
  "04_volatility.R",            # Table 5 Panel B: price volatility
  "05_panel_c_robust.R",        # Table 5 Panel C: CCE-IV, LGS, CRE
  "06_subpanel_penetration.R",  # Table 6: High vs Low VRE sub-panels
  "07_temporal_geographic.R",   # Table 7: Temporal and geographic robustness
  "08_endogeneity_factors.R",   # Table 8: Endogeneity + factor sensitivity
  "09_sensitivity.R"            # Table 9: Sample sensitivity + wind vs solar
)

for (s in scripts) {
  path <- file.path(code_dir, s)
  cat(sprintf("--- Running %-35s", s))
  t0 <- proc.time()["elapsed"]
  tryCatch(
    source(path, echo = FALSE, local = FALSE),
    error = function(e) cat(sprintf("\n  *** ERROR: %s\n", conditionMessage(e)))
  )
  elapsed <- proc.time()["elapsed"] - t0
  cat(sprintf(" [%.1f s]\n", elapsed))
}

cat("\n=== All scripts complete. Check output/ for results. ===\n")
