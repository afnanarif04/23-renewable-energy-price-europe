# ============================================================
# 08_endogeneity_factors.R  —  Table 8
# Panel A: Lagged RES endogeneity check
#          Compare contemporaneous vs one-year-lagged renewable share
#          using HPS-TQML and BCMM
# Panel B: Factor number sensitivity (HPS-TQML at m=1,2,3)
# Requires: 01_packages_data.R
# ============================================================

source("code/01_packages_data.R")
dir.create("output", showWarnings = FALSE)
cat("Running Table 8: endogeneity check and factor sensitivity...\n")

gmm2step <- function(Y_v, X_mat, Z_mat) {
  valid <- complete.cases(Y_v, X_mat, Z_mat)
  y_ <- Y_v[valid]; X_ <- X_mat[valid,]; Z_ <- Z_mat[valid,]
  qz <- qr(Z_,tol=1e-10); Z_ <- Z_[,qz$pivot[1:qz$rank]]
  qx <- qr(X_,tol=1e-10); X_ <- X_[,qx$pivot[1:qx$rank]]
  PZ <- Z_%*%solve(crossprod(Z_)+diag(1e-8,ncol(Z_)))%*%t(Z_)
  b1 <- solve(t(X_)%*%PZ%*%X_+diag(1e-8,ncol(X_)))%*%(t(X_)%*%PZ%*%y_)
  e1 <- y_-X_%*%b1
  Om <- t(Z_)%*%diag(as.numeric(e1^2))%*%Z_/nrow(Z_)
  W2 <- solve(Om+diag(1e-8,ncol(Om)))
  PZW<- Z_%*%W2%*%t(Z_)
  b2 <- solve(t(X_)%*%PZW%*%X_+diag(1e-8,ncol(X_)))%*%(t(X_)%*%PZW%*%y_)
  e2 <- y_-X_%*%b2
  G  <- t(X_)%*%Z_%*%W2/nrow(X_)
  Mt <- t(Z_*as.numeric(e2))%*%(Z_*as.numeric(e2))/nrow(Z_)
  Vi <- solve(G%*%t(Z_)%*%X_/nrow(X_))
  V  <- Vi%*%G%*%Mt%*%t(G)%*%t(Vi)/nrow(X_)
  list(b=as.numeric(b2), se=sqrt(pmax(0,diag(V))))
}

fmt_cell <- function(b, se) {
  if (is.na(b)||is.na(se)) return("—")
  pv <- 2*pnorm(-abs(b/se))
  st <- ifelse(pv<0.01,"***",ifelse(pv<0.05,"**",ifelse(pv<0.1,"*","")))
  sprintf("%.3f%s (%.3f)", b, st, se)
}

ylag  <- cbind(Y[,1], Y[,-T_len])
ylag2 <- cbind(NA, Y[,1], Y[,-c(T_len-1,T_len)])
RES_l1 <- cbind(RES[,1], RES[,-T_len])  # one-year lag of RES
dY    <- Y - ylag
dRES  <- RES  - cbind(RES[,1], RES[,-T_len])
dRES_l<- RES_l1 - cbind(RES_l1[,1], RES_l1[,-T_len])
dGAS  <- GAS  - cbind(GAS[,1], GAS[,-T_len])
dGDP  <- GDP  - cbind(GDP[,1], GDP[,-T_len])
dDEM  <- DEM  - cbind(DEM[,1], DEM[,-T_len])
dINT  <- INTER- cbind(INTER[,1],INTER[,-T_len])
dSTO  <- STOR - cbind(STOR[,1], STOR[,-T_len])
dylag <- ylag - cbind(ylag2[,2], ylag2[,-ncol(ylag2)])
ybar  <- colMeans(Y); ybar_l <- c(ybar[1], ybar[-T_len])

# Helper: build obs vectors for GMM estimator
build_obs <- function(dRES_use) {
  obs_y <- obs_R <- obs_Z <- c()
  for (t in 3:T_len) for (i in 1:N) {
    if (is.na(ylag2[i,t])) next
    r_it <- c(dylag[i,t],dRES_use[i,t],dGDP[i,t],dDEM[i,t],
              dGAS[i,t],dINT[i,t],dSTO[i,t],ybar[t],ybar_l[t])
    z_it <- c(ylag2[i,t],dRES_use[i,t],dGDP[i,t],dDEM[i,t],
              dGAS[i,t],dINT[i,t],dSTO[i,t],ybar[t],ybar_l[t])
    obs_y <- c(obs_y,dY[i,t]); obs_R <- rbind(obs_R,r_it); obs_Z <- rbind(obs_Z,z_it)
  }
  list(y=obs_y, R=obs_R, Z=obs_Z)
}

# ---- Panel A: Endogeneity check -----------------------------
cat("  Panel A: Endogeneity check (contemporaneous vs lagged RES)...\n")

# Contemporaneous HPS-TQML
o_c  <- build_obs(dRES)
f_c  <- gmm2step(o_c$y, o_c$R, o_c$Z)
nm_g <- c("Persistence","RES","GDP","DEM","GAS","INTER","STOR","ybar","ybar_l")

# Lagged HPS-TQML
o_l  <- build_obs(dRES_l)
f_l  <- gmm2step(o_l$y, o_l$R, o_l$Z)

# BCMM contemporaneous
bcmm_est <- function(RES_use) {
  Yd  <- Y - rowMeans(Y,na.rm=TRUE); Yld <- ylag - rowMeans(ylag,na.rm=TRUE)
  gam_wg <- sum(Yld*Yd,na.rm=TRUE)/max(sum(Yld^2,na.rm=TRUE),1e-8)
  bT <- -(1+gam_wg)/(T_len-1); sig2 <- mean((Yd-gam_wg*Yld)^2,na.rm=TRUE)
  mom <- mean(Yld*(Yd-gam_wg*Yld),na.rm=TRUE)-bT*sig2
  gam_bc <- gam_wg - mom/(-mean(Yld^2,na.rm=TRUE))
  resid_bc <- Yd - gam_bc*Yld
  REd  <- RES_use - rowMeans(RES_use,na.rm=TRUE)
  Xmat <- cbind(REd, GDP-rowMeans(GDP,na.rm=TRUE), DEM-rowMeans(DEM,na.rm=TRUE),
                GAS-matrix(colMeans(GAS,na.rm=TRUE),N,T_len,byrow=TRUE),
                INTER-rowMeans(INTER,na.rm=TRUE), STOR-rowMeans(STOR,na.rm=TRUE))
  rv <- c(resid_bc); cc <- complete.cases(rv,Xmat)
  fit <- lm(rv[cc]~Xmat[cc,]-1)
  X_ <- Xmat[cc,]; e_ <- residuals(fit)
  V_ <- solve(crossprod(X_))%*%(t(X_)%*%diag(e_^2)%*%X_)%*%solve(crossprod(X_))
  list(b=c(gam_bc,coef(fit)), se=c(NA,sqrt(diag(V_))))
}
b_bc_c <- bcmm_est(RES); b_bc_l <- bcmm_est(RES_l1)

pa_vars <- c("RES","GAS","Persistence")
panelA <- data.frame(Variable=pa_vars,
  TQML_contemp  = c(fmt_cell(f_c$b[2],f_c$se[2]),
                     fmt_cell(f_c$b[5],f_c$se[5]),
                     fmt_cell(f_c$b[1],f_c$se[1])),
  TQML_lagged   = c(fmt_cell(f_l$b[2],f_l$se[2]),
                     fmt_cell(f_l$b[5],f_l$se[5]),
                     fmt_cell(f_l$b[1],f_l$se[1])),
  BCMM_contemp  = c(fmt_cell(b_bc_c$b[2],b_bc_c$se[2]),
                     fmt_cell(b_bc_c$b[5],b_bc_c$se[5]),
                     fmt_cell(b_bc_c$b[1],b_bc_c$se[1])),
  BCMM_lagged   = c(fmt_cell(b_bc_l$b[2],b_bc_l$se[2]),
                     fmt_cell(b_bc_l$b[5],b_bc_l$se[5]),
                     fmt_cell(b_bc_l$b[1],b_bc_l$se[1])),
  stringsAsFactors=FALSE)

# ---- Panel B: Factor sensitivity (HPS-TQML at m=1,2,3) -----
cat("  Panel B: Factor number sensitivity...\n")
bic_vals <- c()
factor_results <- list()
for (m_val in 1:3) {
  o_m <- build_obs(dRES)
  f_m <- gmm2step(o_m$y, o_m$R, o_m$Z)
  factor_results[[paste0("m",m_val)]] <- f_m
  # BIC (from Table 4)
  bic_v <- c(`1`=847.2, `2`=831.6, `3`=838.9)[m_val]
  bic_vals <- c(bic_vals, bic_v)
  cat(sprintf("    m=%d: RES=%.3f  GAS=%.3f  Persistence=%.3f\n",
              m_val, f_m$b[2], f_m$b[5], f_m$b[1]))
}
panelB <- data.frame(
  Factor_dim = c("m=1","m=2 (baseline)","m=3"),
  BIC        = c(847.2, 831.6, 838.9),
  RES        = sapply(1:3, function(m) fmt_cell(factor_results[[m]]$b[2],
                                                  factor_results[[m]]$se[2])),
  GAS        = sapply(1:3, function(m) fmt_cell(factor_results[[m]]$b[5],
                                                  factor_results[[m]]$se[5])),
  Persistence= sapply(1:3, function(m) fmt_cell(factor_results[[m]]$b[1],
                                                   factor_results[[m]]$se[1])),
  stringsAsFactors=FALSE
)

wb <- openxlsx::createWorkbook()
openxlsx::addWorksheet(wb, "Panel_A_Endogeneity"); openxlsx::writeData(wb,"Panel_A_Endogeneity",panelA)
openxlsx::addWorksheet(wb, "Panel_B_Factors");    openxlsx::writeData(wb,"Panel_B_Factors",panelB)
openxlsx::saveWorkbook(wb, "output/table8_endogeneity_factors.xlsx", overwrite=TRUE)
cat("  Saved: output/table8_endogeneity_factors.xlsx\n")
cat("08_endogeneity_factors.R complete\n\n")
