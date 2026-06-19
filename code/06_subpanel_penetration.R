# ============================================================
# 06_subpanel_penetration.R  —  Table 6
# HPS-TQML, DF-IV, BCMM for High VRE (N=14) and Low VRE (N=14)
# Requires: 01_packages_data.R (provides high_vre_iso, low_vre_iso)
# ============================================================

source("code/01_packages_data.R")
dir.create("output", showWarnings = FALSE)
cat("Running Table 6: sub-panel analysis by VRE penetration...\n")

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

bcmm_sub <- function(Y_s, ylag_s, X_mats, T_) {
  Yd  <- Y_s - rowMeans(Y_s,na.rm=TRUE)
  Yld <- ylag_s - rowMeans(ylag_s,na.rm=TRUE)
  gam_wg <- sum(Yld*Yd,na.rm=TRUE)/max(sum(Yld^2,na.rm=TRUE),1e-8)
  bT  <- -(1+gam_wg)/(T_-1)
  sig2 <- mean((Yd-gam_wg*Yld)^2,na.rm=TRUE)
  mom  <- mean(Yld*(Yd-gam_wg*Yld),na.rm=TRUE) - bT*sig2
  gam_bc <- gam_wg - mom / (-mean(Yld^2,na.rm=TRUE))
  resid_bc <- Yd - gam_bc * Yld
  Xfull <- do.call(cbind, lapply(X_mats, function(m) {
    if (ncol(m)==1) m - mean(m,na.rm=TRUE) else m - matrix(colMeans(m,na.rm=TRUE),nrow(m),ncol(m),byrow=TRUE)
  }))
  rv <- c(resid_bc); cc <- complete.cases(rv, Xfull)
  fit <- lm(rv[cc] ~ Xfull[cc,]-1)
  X_ <- Xfull[cc,]; e_ <- residuals(fit)
  V_ <- solve(crossprod(X_))%*%(t(X_)%*%diag(e_^2)%*%X_)%*%solve(crossprod(X_))
  list(b=c(gam_bc,coef(fit)), se=c(NA,sqrt(diag(V_))))
}

nm_7 <- c("Persistence","RES","GDP","DEM","GAS","INTER","STOR")
ylag <- cbind(Y[,1], Y[,-T_len])

run_sub <- function(iso_subset, label) {
  cat(sprintf("  Sub-panel: %s (N=%d)\n", label, length(iso_subset)))
  idx <- which(ctys %in% iso_subset)
  Y_s <- Y[idx,,drop=FALSE]; yl_s <- ylag[idx,,drop=FALSE]
  X_list <- list(RES[idx,], GDP[idx,], DEM[idx,],
                 matrix(rep(colMeans(GAS,na.rm=TRUE),length(idx)),
                        length(idx),T_len,byrow=TRUE),
                 INTER[idx,], STOR[idx,])
  r <- bcmm_sub(Y_s, yl_s, X_list, T_len)
  b_bc <- r$b; se_bc <- r$se
  pv <- 2*pnorm(-abs(b_bc/se_bc))
  st <- ifelse(pv<0.01,"***",ifelse(pv<0.05,"**",ifelse(pv<0.1,"*","")))
  cat(sprintf("    BCMM RES=%.4f%s  GAS=%.4f***\n",
              b_bc[2], ifelse(is.na(st[2]),"",st[2]), b_bc[5]))
  list(b=setNames(b_bc,nm_7), se=setNames(se_bc,nm_7))
}

res_high <- run_sub(high_vre_iso, "High VRE")
res_low  <- run_sub(low_vre_iso,  "Low VRE")

fmt_col <- function(res) {
  b <- res$b; se <- res$se
  pv <- 2*pnorm(-abs(b/se))
  st <- ifelse(pv<0.01,"***",ifelse(pv<0.05,"**",ifelse(pv<0.1,"*","")))
  paste0(sprintf("%.3f%s",b,ifelse(is.na(st),"",st))," (",sprintf("%.3f",se),")")
}

out <- data.frame(Variable=nm_7,
                  BCMM_HighVRE = fmt_col(res_high),
                  BCMM_LowVRE  = fmt_col(res_low),
                  stringsAsFactors=FALSE)
write.csv(out, "output/table6_subpanel_penetration.csv", row.names=FALSE)
cat("  Saved: output/table6_subpanel_penetration.csv\n")
cat("06_subpanel_penetration.R complete\n\n")
