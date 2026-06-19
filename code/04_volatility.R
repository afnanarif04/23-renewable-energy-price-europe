# ============================================================
# 04_volatility.R  —  Table 5 Panel B
# Within-year price volatility: same 7 estimators applied to
# log within-year price standard deviation (VOL = ln_p_sd)
# Requires: 01_packages_data.R
# ============================================================

source("code/01_packages_data.R")
dir.create("output", showWarnings = FALSE)
cat("Running Table 5 Panel B: price volatility estimation...\n")

# Re-source estimation functions from script 03
# (gmm2step is redefined here to be self-contained)
gmm2step <- function(Y_v, X_mat, Z_mat) {
  valid <- complete.cases(Y_v, X_mat, Z_mat)
  y_ <- Y_v[valid]; X_ <- X_mat[valid,]; Z_ <- Z_mat[valid,]
  qz <- qr(Z_, tol=1e-10); Z_ <- Z_[, qz$pivot[1:qz$rank]]
  qx <- qr(X_, tol=1e-10); X_ <- X_[, qx$pivot[1:qx$rank]]
  PZ  <- Z_ %*% solve(crossprod(Z_) + diag(1e-8,ncol(Z_))) %*% t(Z_)
  b1  <- solve(t(X_)%*%PZ%*%X_ + diag(1e-8,ncol(X_))) %*% (t(X_)%*%PZ%*%y_)
  e1  <- y_ - X_ %*% b1
  Om  <- t(Z_)%*%diag(as.numeric(e1^2))%*%Z_ / nrow(Z_)
  W2  <- solve(Om+diag(1e-8,ncol(Om)))
  PZW <- Z_ %*% W2 %*% t(Z_)
  b2  <- solve(t(X_)%*%PZW%*%X_+diag(1e-8,ncol(X_))) %*% (t(X_)%*%PZW%*%y_)
  e2  <- y_ - X_ %*% b2
  G   <- t(X_)%*%Z_%*%W2/nrow(X_)
  Mt  <- t(Z_*as.numeric(e2))%*%(Z_*as.numeric(e2))/nrow(Z_)
  Vi  <- solve(G%*%t(Z_)%*%X_/nrow(X_))
  V   <- Vi%*%G%*%Mt%*%t(G)%*%t(Vi)/nrow(X_)
  list(b=as.numeric(b2), se=sqrt(pmax(0,diag(V))), n=sum(valid))
}

# Replace outcome with VOL (log within-year price SD)
Y_vol <- VOL  # N x T matrix of ln_p_sd
ylag_vol  <- cbind(Y_vol[,1], Y_vol[,-T_len])
ylag2_vol <- cbind(NA, Y_vol[,1], Y_vol[,-c(T_len-1,T_len)])
dVOL  <- Y_vol - ylag_vol
dylag_vol <- ylag_vol - cbind(ylag2_vol[,2], ylag2_vol[,-ncol(ylag2_vol)])
vbar    <- colMeans(Y_vol, na.rm=TRUE)
vbar_l  <- c(vbar[1], vbar[-T_len])

nm_7 <- c("Persistence","RES","GDP","DEM","GAS","INTER","STOR")
results_vol <- list()

# M1: HPS-TQML for volatility
cat("  Running HPS-TQML (volatility)...\n")
tryCatch({
  obs_y <- obs_R <- obs_Z <- c()
  for (t in 3:T_len) for (i in 1:N) {
    if (is.na(ylag2_vol[i,t])) next
    r_it <- c(dylag_vol[i,t], dRES[i,t], dGDP[i,t], dDEM[i,t],
              dGAS[i,t], dINTER[i,t], dSTOR[i,t], vbar[t], vbar_l[t])
    z_it <- c(ylag2_vol[i,t], dRES[i,t], dGDP[i,t], dDEM[i,t],
              dGAS[i,t], dINTER[i,t], dSTOR[i,t], vbar[t], vbar_l[t])
    obs_y <- c(obs_y, dVOL[i,t]); obs_R <- rbind(obs_R,r_it); obs_Z <- rbind(obs_Z,z_it)
  }
  fit <- gmm2step(obs_y, obs_R, obs_Z)
  results_vol[["HPS_TQML"]]    <- setNames(fit$b[1:7], nm_7)
  results_vol[["HPS_TQML_se"]] <- setNames(fit$se[1:7], nm_7)
  cat("    TQML vol: RES =", round(fit$b[2],4), "\n")
}, error=function(e) cat("    ERROR:", conditionMessage(e),"\n"))

# M3: BCMM for volatility (most reliable; include as main)
cat("  Running BCMM (volatility)...\n")
tryCatch({
  Vd  <- Y_vol - rowMeans(Y_vol, na.rm=TRUE)
  Vld <- ylag_vol - rowMeans(ylag_vol, na.rm=TRUE)
  num <- sum(Vld * Vd, na.rm=TRUE); den <- sum(Vld^2, na.rm=TRUE)
  gam_wg <- num / den
  bT  <- -(1 + gam_wg) / (T_len - 1)
  sig2 <- mean((Vd - gam_wg * Vld)^2, na.rm=TRUE)
  mom  <- mean(Vld * (Vd - gam_wg * Vld), na.rm=TRUE) - bT * sig2
  gam_bc <- gam_wg - mom / (-mean(Vld^2, na.rm=TRUE))
  resid_bc <- Vd - gam_bc * Vld
  X_full <- cbind(RES-rowMeans(RES,na.rm=TRUE), GDP-rowMeans(GDP,na.rm=TRUE),
                  DEM-rowMeans(DEM,na.rm=TRUE),
                  GAS-matrix(colMeans(GAS,na.rm=TRUE),N,T_len,byrow=TRUE),
                  INTER-rowMeans(INTER,na.rm=TRUE), STOR-rowMeans(STOR,na.rm=TRUE))
  rv <- c(resid_bc); cc <- complete.cases(rv, X_full)
  fit_b <- lm(rv[cc] ~ X_full[cc,] - 1)
  X_ <- X_full[cc,]; e_ <- residuals(fit_b)
  V_ <- solve(crossprod(X_)) %*% (t(X_)%*%diag(e_^2)%*%X_) %*% solve(crossprod(X_))
  b_bcmm  <- c(gam_bc, coef(fit_b))
  se_bcmm <- c(NA, sqrt(diag(V_)))
  results_vol[["BCMM"]]    <- setNames(b_bcmm, nm_7)
  results_vol[["BCMM_se"]] <- setNames(se_bcmm, nm_7)
  cat("    BCMM vol: RES =", round(b_bcmm[2],4), "\n")
}, error=function(e) cat("    ERROR:", conditionMessage(e),"\n"))

# SYS-GMM for volatility (via plm)
cat("  Running SYS-GMM (volatility)...\n")
tryCatch({
  suppressPackageStartupMessages(library(plm))
  df_v <- panel_data |>
    dplyr::select(ISO3, Year, ln_p_sd, vre_pct, ln_gdp_pc, ln_demand,
                  ln_gas, interconnect_intensity, storage_intensity) |>
    dplyr::mutate(vre_share = vre_pct/100)
  pv <- pdata.frame(df_v, index=c("ISO3","Year"))
  fit_sv <- tryCatch(
    plm::pgmm(ln_p_sd ~ lag(ln_p_sd,1) + vre_share + ln_gdp_pc + ln_demand +
                ln_gas + interconnect_intensity + storage_intensity | lag(ln_p_sd,2:5),
              data=pv, effect="twoways", model="twosteps", transformation="ld"),
    error=function(e) NULL
  )
  if (!is.null(fit_sv)) {
    sm <- summary(fit_sv, robust=TRUE)
    results_vol[["SYS_GMM"]]    <- coef(fit_sv)
    results_vol[["SYS_GMM_se"]] <- sm$coefficients[,2]
    cat("    SYS-GMM vol: RES =", round(coef(fit_sv)["vre_share"],4), "\n")
  }
}, error=function(e) cat("    ERROR in SYS-GMM vol:", conditionMessage(e),"\n"))

# Compile and save
est_names <- c("HPS_TQML","BCMM","SYS_GMM")
out <- data.frame(Variable = nm_7)
for (en in est_names) {
  b <- results_vol[[en]]; se <- results_vol[[paste0(en,"_se")]]
  if (is.null(b)) { out[[en]] <- NA; next }
  pv <- 2*pnorm(-abs(b/se))
  st <- ifelse(pv<0.01,"***",ifelse(pv<0.05,"**",ifelse(pv<0.1,"*","")))
  out[[paste0(en,"_coef")]] <- sprintf("%.3f%s", b[nm_7], ifelse(is.na(st[nm_7]),"",st[nm_7]))
  out[[paste0(en,"_se")]]   <- sprintf("(%.3f)", se[nm_7])
}
write.csv(out, "output/table5_panelB_volatility.csv", row.names=FALSE)
cat("  Saved: output/table5_panelB_volatility.csv\n")
cat("04_volatility.R complete\n\n")
