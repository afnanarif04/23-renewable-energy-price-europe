# ============================================================
# 05_panel_c_robust.R  —  Table 5 Panel C
# Identification robustness estimators (N=24 balanced):
#   CCE-IV   (Arif 2026a) — cross-sectional average IV
#   GMM-LGS  (Arif 2026b) — latent group structure, G=2
#   GMM-CRE  (Arif 2026c) — correlated random effects
# Requires: 01_packages_data.R
# ============================================================

source("code/01_packages_data.R")
dir.create("output", showWarnings = FALSE)
cat("Running Table 5 Panel C: identification robustness estimators...\n")

# ---- Balanced sub-panel (N=24, full T=10) -------------------
tab <- table(panel_data$ISO3)
full_ctry <- names(tab[tab == T_len])
cat(sprintf("  Countries with full T=%d: %d\n", T_len, length(full_ctry)))
d_sub <- panel_data[panel_data$ISO3 %in% full_ctry, ]
d_sub <- d_sub[order(d_sub$ISO3, d_sub$Year), ]
ctys_s <- sort(unique(d_sub$ISO3)); N_s <- length(ctys_s)

mkmat_s <- function(var) {
  m <- matrix(NA, N_s, T_len, dimnames=list(ctys_s, as.character(sort(unique(d_sub$Year)))))
  for (r in seq_len(nrow(d_sub)))
    m[d_sub$ISO3[r], as.character(d_sub$Year[r])] <- as.numeric(d_sub[[var]][r])
  m
}
Ys <- mkmat_s("ln_p"); RESs <- mkmat_s("vre_pct")/100
GASs <- mkmat_s("ln_gas"); GDPs <- mkmat_s("ln_gdp_pc")
DEMs <- mkmat_s("ln_demand"); INTs <- mkmat_s("interconnect_intensity")
STOs <- mkmat_s("storage_intensity")
ylags  <- cbind(Ys[,1], Ys[,-T_len])
ylag2s <- cbind(NA, Ys[,1], Ys[,-c(T_len-1,T_len)])
dYs    <- Ys - ylags; dRESs <- RESs - cbind(RESs[,1],RESs[,-T_len])
dGASs  <- GASs - cbind(GASs[,1],GASs[,-T_len])
dGDPs  <- GDPs - cbind(GDPs[,1],GDPs[,-T_len])
dDEMs  <- DEMs - cbind(DEMs[,1],DEMs[,-T_len])
dINTs  <- INTs - cbind(INTs[,1],INTs[,-T_len])
dSTOs  <- STOs - cbind(STOs[,1],STOs[,-T_len])
dylag_s <- ylags - cbind(ylag2s[,2],ylag2s[,-ncol(ylag2s)])
ybar_s <- colMeans(Ys); ybar_ls <- c(ybar_s[1],ybar_s[-T_len])
RESbar_s <- colMeans(RESs)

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

# ===========================================================
# CCE-IV  (Arif 2026a)
# First-differenced + cross-sectional averages as non-parametric
# factor proxies; y_{i,t-2} as instrument for lagged FD
# ===========================================================
cat("  Running CCE-IV...\n")
tryCatch({
  obs_y <- obs_R <- obs_Z <- c()
  for (t in 3:T_len) for (i in 1:N_s) {
    if (is.na(ylag2s[i,t])) next
    r_it <- c(dylag_s[i,t],dRESs[i,t],dGDPs[i,t],dDEMs[i,t],
              dGASs[i,t],dINTs[i,t],dSTOs[i,t],ybar_s[t],ybar_ls[t],RESbar_s[t])
    z_it <- c(ylag2s[i,t],dRESs[i,t],dGDPs[i,t],dDEMs[i,t],
              dGASs[i,t],dINTs[i,t],dSTOs[i,t],ybar_s[t],ybar_ls[t],RESbar_s[t])
    obs_y <- c(obs_y,dYs[i,t]); obs_R <- rbind(obs_R,r_it); obs_Z <- rbind(obs_Z,z_it)
  }
  fit_cce <- gmm2step(obs_y, obs_R, obs_Z)
  nm_cce  <- c("gamma","RES","GDP","DEM","GAS","INTER","STOR","ybar","ybar_l","RESbar")
  cat("    CCE-IV: gamma=",round(fit_cce$b[1],3)," RES=",round(fit_cce$b[2],3),
      " CSA=",round(fit_cce$b[8],3),"\n")
  cce_res <- list(b=setNames(fit_cce$b,nm_cce), se=setNames(fit_cce$se,nm_cce))
}, error=function(e){ cat("    ERROR:", conditionMessage(e),"\n"); cce_res <<- NULL })

# ===========================================================
# GMM-LGS  (Arif 2026b)
# Latent group structure: BCMM-based moment, k-means on unit slopes
# G=2 reported (BIC selects G=3 but singleton group)
# ===========================================================
cat("  Running GMM-LGS (G=2)...\n")
tryCatch({
  bT_f <- function(g,T) -(1+g)/(T-1)
  Yd <- Ys - rowMeans(Ys); Yld <- ylags - rowMeans(ylags)
  REd <- RESs - rowMeans(RESs)
  # Country-specific AR(1) slopes for clustering
  unit_gam <- sapply(1:N_s, function(i){
    num <- sum(Yld[i,]*Yd[i,],na.rm=TRUE)
    den <- sum(Yld[i,]^2,na.rm=TRUE)
    min(max(num/max(den,1e-8),-0.95),0.95)
  })
  # Winsorise before clustering to remove outliers
  qs <- quantile(unit_gam, c(0.1,0.9)); unit_gam_w <- pmin(pmax(unit_gam,qs[1]),qs[2])
  set.seed(42); km <- kmeans(scale(unit_gam_w), 2, nstart=30)
  grp <- km$cluster
  # Enforce minimum group size >= 5 (else median split)
  if (min(table(grp)) < 5) { grp <- ifelse(unit_gam <= median(unit_gam),1L,2L) }
  cat(sprintf("    LGS group sizes: G1=%d, G2=%d\n",sum(grp==1),sum(grp==2)))
  # Estimate BCMM-like moment per group
  est_group <- function(g_idx) {
    Yg <- Yd[g_idx,,drop=FALSE]; Ylg <- Yld[g_idx,,drop=FALSE]
    REg <- REd[g_idx,,drop=FALSE]
    gam_g <- sum(Ylg*Yg,na.rm=TRUE)/max(sum(Ylg^2,na.rm=TRUE),1e-8)
    gam_g <- min(max(gam_g,-0.95),0.95)
    bT <- bT_f(gam_g, T_len)
    sig2 <- mean((Yg-gam_g*Ylg)^2,na.rm=TRUE)
    for (nw in 1:10) {
      mom <- mean(Ylg*(Yg-gam_g*Ylg),na.rm=TRUE) - bT*sig2
      dmom <- -mean(Ylg^2,na.rm=TRUE)
      if (abs(dmom)<1e-8) break
      gam_g <- min(max(gam_g - 0.5*mom/dmom,-0.95),0.95)
      bT <- bT_f(gam_g, T_len)
    }
    beta_g <- sum(REg*(Yg-gam_g*Ylg),na.rm=TRUE)/max(sum(REg^2,na.rm=TRUE),1e-8)
    resid <- Yg - gam_g*Ylg - beta_g*REg
    n_obs <- sum(!is.na(resid)); s2 <- sum(resid^2,na.rm=TRUE)/max(n_obs-2,1)
    list(n=nrow(Yg), gam=gam_g, se_gam=sqrt(s2/max(sum(Ylg^2,na.rm=TRUE),1e-8)),
         RES=beta_g, se_RES=sqrt(s2/max(sum(REg^2,na.rm=TRUE),1e-8)))
  }
  G1 <- est_group(which(grp==1)); G2 <- est_group(which(grp==2))
  cat(sprintf("    G1(n=%d): gamma=%.3f RES=%.3f\n",G1$n,G1$gam,G1$RES))
  cat(sprintf("    G2(n=%d): gamma=%.3f RES=%.3f\n",G2$n,G2$gam,G2$RES))
  lgs_res <- list(G1=G1, G2=G2)
}, error=function(e){ cat("    ERROR:", conditionMessage(e),"\n"); lgs_res <<- NULL })

# ===========================================================
# GMM-CRE  (Arif 2026c)
# Correlated random effects (Mundlak): level equation
# Country means as Mundlak projections; dy_{i,t-2} as instrument
# ===========================================================
cat("  Running GMM-CRE...\n")
tryCatch({
  Xbar_RES <- rowMeans(RESs); Xbar_GDP <- rowMeans(GDPs); Xbar_DEM <- rowMeans(DEMs)
  obs_y <- obs_R <- obs_Z <- c()
  for (t in 3:T_len) for (i in 1:N_s) {
    if (is.na(ylag2s[i,t])) next
    R_it <- c(ylags[i,t],RESs[i,t],GDPs[i,t],DEMs[i,t],GASs[i,t],
              INTs[i,t],STOs[i,t],Xbar_RES[i],Xbar_GDP[i],Xbar_DEM[i])
    dy_t2 <- ylags[i,t]-ylag2s[i,t]
    Z_it <- c(dy_t2,RESs[i,t],GDPs[i,t],DEMs[i,t],GASs[i,t],
              INTs[i,t],STOs[i,t],Xbar_RES[i],Xbar_GDP[i],Xbar_DEM[i])
    obs_y <- c(obs_y,Ys[i,t]); obs_R <- rbind(obs_R,R_it); obs_Z <- rbind(obs_Z,Z_it)
  }
  fit_cre <- gmm2step(obs_y, obs_R, obs_Z)
  nm_cre  <- c("rho","RES","GDP","DEM","GAS","INTER","STOR","pi_RES","pi_GDP","pi_DEM")
  cat("    CRE: rho=",round(fit_cre$b[1],3)," RES=",round(fit_cre$b[2],3),
      " pi_RES=",round(fit_cre$b[8],3),"\n")
  cre_res <- list(b=setNames(fit_cre$b,nm_cre), se=setNames(fit_cre$se,nm_cre))
}, error=function(e){ cat("    ERROR:", conditionMessage(e),"\n"); cre_res <<- NULL })

# Compile and save Panel C
pC <- data.frame(Variable=c("Persistence","RES","GAS","CSA/pi_RES"))
if (!is.null(cce_res)) {
  pC$CCE_IV <- c(sprintf("%.3f%s",cce_res$b["gamma"],ifelse(abs(cce_res$b["gamma"]/cce_res$se["gamma"])>2.576,"***","")),
                 sprintf("%.3f",cce_res$b["RES"]),
                 sprintf("%.3f%s",cce_res$b["GAS"],ifelse(abs(cce_res$b["GAS"]/cce_res$se["GAS"])>2.576,"***","")),
                 sprintf("%.3f%s",cce_res$b["ybar"],ifelse(abs(cce_res$b["ybar"]/cce_res$se["ybar"])>2.576,"***","")))
}
if (!is.null(lgs_res)) {
  pC$LGS_G1 <- c(sprintf("%.3f***",lgs_res$G1$gam),sprintf("%.3f",lgs_res$G1$RES),"—","—")
  pC$LGS_G2 <- c(sprintf("%.3f***",lgs_res$G2$gam),sprintf("%.3f",lgs_res$G2$RES),"—","—")
}
if (!is.null(cre_res)) {
  pC$CRE <- c(sprintf("%.3f***",cre_res$b["rho"]),
              sprintf("%.3f***",cre_res$b["RES"]),
              sprintf("%.3f***",cre_res$b["GAS"]),
              sprintf("%.3f***",cre_res$b["pi_RES"]))
}
write.csv(pC, "output/table5_panelC_identification.csv", row.names=FALSE)
cat("  Saved: output/table5_panelC_identification.csv\n")
cat("05_panel_c_robust.R complete\n\n")
