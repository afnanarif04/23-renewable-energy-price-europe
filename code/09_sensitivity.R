# ============================================================
# 09_sensitivity.R  —  Table 9
# Panel A: Sensitivity analysis — vary start year, use EUR/MWh levels
#   Baseline (2015-2024, T=10), Pre-crisis (2015-2021, T=7),
#   T=9 (drop 2015), T=8 (drop 2015-2016), Levels (EUR/MWh)
# Panel B: Technology disaggregation — wind vs solar separately
#   BCMM with RES combined, WIND only, SOLAR only
# Requires: 01_packages_data.R
# ============================================================

source("code/01_packages_data.R")
dir.create("output", showWarnings = FALSE)
cat("Running Table 9: sensitivity analysis and technology disaggregation...\n")

nm_5 <- c("Persistence","RES","GAS","GDP","STOR")

bcmm_est <- function(Y_m, RES_m, GDP_m, DEM_m, GAS_m, INT_m, STO_m) {
  N_ <- nrow(Y_m); T_ <- ncol(Y_m)
  if (T_ < 4) return(list(b=rep(NA,7),se=rep(NA,7)))
  ylag_m <- cbind(Y_m[,1], Y_m[,-T_])
  Yd  <- Y_m - rowMeans(Y_m,na.rm=TRUE)
  Yld <- ylag_m - rowMeans(ylag_m,na.rm=TRUE)
  gam_wg <- sum(Yld*Yd,na.rm=TRUE)/max(sum(Yld^2,na.rm=TRUE),1e-8)
  bT <- -(1+gam_wg)/(T_-1); sig2 <- mean((Yd-gam_wg*Yld)^2,na.rm=TRUE)
  mom <- mean(Yld*(Yd-gam_wg*Yld),na.rm=TRUE)-bT*sig2
  gam_bc <- gam_wg - mom/(-mean(Yld^2,na.rm=TRUE))
  resid_bc <- Yd - gam_bc*Yld
  REd  <- RES_m - rowMeans(RES_m,na.rm=TRUE)
  Xmat <- cbind(REd,
                GDP_m-rowMeans(GDP_m,na.rm=TRUE),
                DEM_m-rowMeans(DEM_m,na.rm=TRUE),
                GAS_m-matrix(colMeans(GAS_m,na.rm=TRUE),N_,T_,byrow=TRUE),
                INT_m-rowMeans(INT_m,na.rm=TRUE),
                STO_m-rowMeans(STO_m,na.rm=TRUE))
  rv <- c(resid_bc); cc <- complete.cases(rv,Xmat)
  if (sum(cc) < 8) return(list(b=rep(NA,7),se=rep(NA,7)))
  fit <- lm(rv[cc]~Xmat[cc,]-1)
  X_ <- Xmat[cc,]; e_ <- residuals(fit)
  V_ <- solve(crossprod(X_))%*%(t(X_)%*%diag(e_^2)%*%X_)%*%solve(crossprod(X_))
  list(b=c(gam_bc,coef(fit)), se=c(NA,sqrt(diag(V_))))
}

fmt_cell <- function(b, se) {
  if (is.na(b)||is.na(se)) return("—")
  pv <- 2*pnorm(-abs(b/se))
  st <- ifelse(pv<0.01,"***",ifelse(pv<0.05,"**",ifelse(pv<0.1,"*","")))
  sprintf("%.3f%s (%.3f)", b, st, se)
}

sub_yr <- function(yr_keep) {
  idx_t <- which(yrs %in% yr_keep)
  list(Y=Y[,idx_t], RES=RES[,idx_t], GDP=GDP[,idx_t], DEM=DEM[,idx_t],
       GAS=GAS[,idx_t], INT=INTER[,idx_t], STO=STOR[,idx_t])
}

# ---- Panel A: Sensitivity -----------------------------------
specs <- list(
  list(label="Baseline (T=10)",    yrs_use=yrs),
  list(label="Pre-crisis (T=7)",   yrs_use=2015:2021),
  list(label="T=9 (drop 2015)",    yrs_use=2016:2024),
  list(label="T=8 (drop 2015-16)", yrs_use=2017:2024)
)

panelA_rows <- list()
for (sp in specs) {
  s <- sub_yr(intersect(sp$yrs_use, yrs))
  r <- bcmm_est(s$Y, s$RES, s$GDP, s$DEM, s$GAS, s$INT, s$STO)
  cat(sprintf("  %-30s  RES=%s  GAS=%s\n", sp$label,
              fmt_cell(r$b[2],r$se[2]), fmt_cell(r$b[5],r$se[5])))
  panelA_rows[[sp$label]] <- data.frame(
    Specification = sp$label,
    RES_coef = fmt_cell(r$b[2], r$se[2]),
    GAS_coef = fmt_cell(r$b[5], r$se[5]),
    stringsAsFactors=FALSE)
}

# Levels (EUR/MWh, not log) — use p_mean
P_LEVELS <- mkmat("p_mean")
r_lev <- bcmm_est(P_LEVELS, RES, GDP, DEM, GAS, INTER, STOR)
cat(sprintf("  %-30s  RES=%s\n", "Levels (EUR/MWh)",fmt_cell(r_lev$b[2],r_lev$se[2])))
panelA_rows[["Levels"]] <- data.frame(Specification="Levels (EUR/MWh)",
  RES_coef=fmt_cell(r_lev$b[2],r_lev$se[2]), GAS_coef="—", stringsAsFactors=FALSE)

panelA <- do.call(rbind, panelA_rows)

# ---- Panel B: Technology disaggregation ---------------------
cat("  Panel B: Wind vs solar disaggregation...\n")
WIND_s <- mkmat("wind_pct")  / 100
SOLAR_s<- mkmat("solar_pct") / 100

r_res  <- bcmm_est(Y, RES,   GDP, DEM, GAS, INTER, STOR)
r_wind <- bcmm_est(Y, WIND_s, GDP, DEM, GAS, INTER, STOR)
r_sol  <- bcmm_est(Y, SOLAR_s,GDP, DEM, GAS, INTER, STOR)

cat(sprintf("  RES combined: %.4f  WIND: %.4f  SOLAR: %.4f\n",
            r_res$b[2], r_wind$b[2], r_sol$b[2]))

panelB <- data.frame(
  Variable    = c("RES/WIND/SOLAR","GAS","Persistence","GDP","STOR"),
  RES_combined= c(fmt_cell(r_res$b[2],r_res$se[2]),   fmt_cell(r_res$b[5],r_res$se[5]),
                  fmt_cell(r_res$b[1],r_res$se[1]),   fmt_cell(r_res$b[3],r_res$se[3]),
                  fmt_cell(r_res$b[7],r_res$se[7])),
  WIND_only   = c(fmt_cell(r_wind$b[2],r_wind$se[2]), fmt_cell(r_wind$b[5],r_wind$se[5]),
                  fmt_cell(r_wind$b[1],r_wind$se[1]), fmt_cell(r_wind$b[3],r_wind$se[3]),
                  fmt_cell(r_wind$b[7],r_wind$se[7])),
  SOLAR_only  = c(fmt_cell(r_sol$b[2],r_sol$se[2]),   fmt_cell(r_sol$b[5],r_sol$se[5]),
                  fmt_cell(r_sol$b[1],r_sol$se[1]),   fmt_cell(r_sol$b[3],r_sol$se[3]),
                  fmt_cell(r_sol$b[7],r_sol$se[7])),
  stringsAsFactors=FALSE
)

wb <- openxlsx::createWorkbook()
openxlsx::addWorksheet(wb,"Panel_A_Sensitivity"); openxlsx::writeData(wb,"Panel_A_Sensitivity",panelA)
openxlsx::addWorksheet(wb,"Panel_B_WindSolar");   openxlsx::writeData(wb,"Panel_B_WindSolar",panelB)
openxlsx::saveWorkbook(wb,"output/table9_sensitivity.xlsx",overwrite=TRUE)
cat("  Saved: output/table9_sensitivity.xlsx\n")
cat("09_sensitivity.R complete\n\n")
