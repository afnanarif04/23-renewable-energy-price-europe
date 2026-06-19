# ============================================================
# 07_temporal_geographic.R  —  Table 7
# Panel A: Temporal sub-panels (pre-crisis 2015-2019, co-crisis 2020-2024)
# Panel B: Geographic clusters (Nordic, Continental, Mediterranean)
# Estimator: BCMM for all; HPS-TQML for pre-crisis Panel A
# Requires: 01_packages_data.R
# ============================================================

source("code/01_packages_data.R")
dir.create("output", showWarnings = FALSE)
cat("Running Table 7: temporal and geographic robustness...\n")

ylag <- cbind(Y[,1], Y[,-T_len])
nm_7 <- c("Persistence","RES","GDP","DEM","GAS","INTER","STOR")

# BCMM for an arbitrary sub-panel (country subset x time subset)
bcmm_sub <- function(iso_sub, yr_sub) {
  idx_i <- which(ctys %in% iso_sub)
  idx_t <- which(yrs %in% yr_sub)
  Ys  <- Y[idx_i, idx_t, drop=FALSE]
  Yls <- ylag[idx_i, idx_t, drop=FALSE]
  Ts  <- length(idx_t)
  Yd  <- Ys - rowMeans(Ys,na.rm=TRUE); Yld <- Yls - rowMeans(Yls,na.rm=TRUE)
  gam_wg <- sum(Yld*Yd,na.rm=TRUE)/max(sum(Yld^2,na.rm=TRUE),1e-8)
  bT  <- -(1+gam_wg)/(Ts-1)
  sig2 <- mean((Yd-gam_wg*Yld)^2,na.rm=TRUE)
  mom  <- mean(Yld*(Yd-gam_wg*Yld),na.rm=TRUE) - bT*sig2
  gam_bc <- gam_wg - mom/(-mean(Yld^2,na.rm=TRUE))
  resid_bc <- Yd - gam_bc*Yld
  # Regressors (sub-panel slices)
  sub <- function(m) m[idx_i,idx_t,drop=FALSE]
  X_list <- list(RES=sub(RES)-rowMeans(sub(RES),na.rm=TRUE),
                 GDP=sub(GDP)-rowMeans(sub(GDP),na.rm=TRUE),
                 DEM=sub(DEM)-rowMeans(sub(DEM),na.rm=TRUE),
                 GAS=sub(GAS)-matrix(colMeans(sub(GAS),na.rm=TRUE),
                                      length(idx_i),Ts,byrow=TRUE),
                 INTER=sub(INTER)-rowMeans(sub(INTER),na.rm=TRUE),
                 STOR=sub(STOR)-rowMeans(sub(STOR),na.rm=TRUE))
  Xmat <- do.call(cbind, X_list)
  rv <- c(resid_bc); cc <- complete.cases(rv, Xmat)
  if (sum(cc) < 10) return(list(b=rep(NA,7), se=rep(NA,7), n=length(idx_i), T=Ts))
  fit <- lm(rv[cc] ~ Xmat[cc,]-1)
  X_ <- Xmat[cc,]; e_ <- residuals(fit)
  V_ <- solve(crossprod(X_))%*%(t(X_)%*%diag(e_^2)%*%X_)%*%solve(crossprod(X_))
  b  <- c(gam_bc, coef(fit)); se <- c(NA, sqrt(diag(V_)))
  list(b=setNames(b,nm_7), se=setNames(se,nm_7), n=length(idx_i), T=Ts)
}

fmt_cell <- function(b, se) {
  if (is.na(b)||is.na(se)) return("—")
  pv <- 2*pnorm(-abs(b/se))
  st <- ifelse(pv<0.01,"***",ifelse(pv<0.05,"**",ifelse(pv<0.1,"*","")))
  sprintf("%.3f%s (%.3f)", b, st, se)
}

# ---- Panel A: Temporal --------------------------------------
yr_pre    <- 2015:2019
yr_co     <- 2020:2024

r_pre  <- bcmm_sub(ctys, yr_pre)
r_co   <- bcmm_sub(ctys, yr_co)
cat(sprintf("  Pre-crisis RES=%.4f  Co-crisis RES=%.4f\n",
            r_pre$b["RES"], r_co$b["RES"]))

# ---- Panel B: Geographic clusters ---------------------------
r_nordic  <- bcmm_sub(nordic_iso,       yrs)
r_cont    <- bcmm_sub(continental_iso,  yrs)
r_mediter <- bcmm_sub(mediterranean_iso, yrs)
cat(sprintf("  Nordic RES=%.4f  Continental RES=%.4f  Mediterranean RES=%.4f\n",
            r_nordic$b["RES"], r_cont$b["RES"], r_mediter$b["RES"]))

# Compile Table 7
out <- data.frame(Variable = nm_7,
  PreCrisis  = mapply(fmt_cell, r_pre$b[nm_7],  r_pre$se[nm_7]),
  CoCrisis   = mapply(fmt_cell, r_co$b[nm_7],   r_co$se[nm_7]),
  Nordic     = mapply(fmt_cell, r_nordic$b[nm_7], r_nordic$se[nm_7]),
  Continental= mapply(fmt_cell, r_cont$b[nm_7],  r_cont$se[nm_7]),
  Mediterranean=mapply(fmt_cell,r_mediter$b[nm_7],r_mediter$se[nm_7]),
  stringsAsFactors=FALSE)
write.csv(out, "output/table7_temporal_geographic.csv", row.names=FALSE)
cat("  Saved: output/table7_temporal_geographic.csv\n")
cat("07_temporal_geographic.R complete\n\n")
