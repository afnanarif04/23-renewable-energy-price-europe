# ============================================================
# 02_prelim_tests.R  —  Preliminary diagnostic tests
# Reproduces Table 4:
#   Panel A: Pesaran (2021) CD test; Pesaran (2007) CIPS unit root
#   Panel B: Pesaran-Yamagata (2008) slope homogeneity (delta-tilde)
#   Panel C: BIC factor selection (Hayakawa et al. 2023)
# Requires: 01_packages_data.R run first (pdata, Y, RES, GAS, etc.)
# ============================================================

source("code/01_packages_data.R")

dir.create("output", showWarnings = FALSE)
cat("Running preliminary tests (Table 4)...\n")

# ============================================================
# Panel A: Cross-sectional dependence (CD) test
# Pesaran (2021) CD statistic: CD = sqrt(2T/(N(N-1))) * sum_{i<j} rho_ij
# ============================================================
cd_test <- function(mat) {
  # mat: N x T matrix of residuals from demeaned OLS
  N_  <- nrow(mat); T_ <- ncol(mat)
  # Remove country means
  mat_dm <- mat - rowMeans(mat, na.rm = TRUE)
  # Pairwise correlations
  cd_sum <- 0; pairs <- 0
  for (i in 1:(N_-1)) {
    for (j in (i+1):N_) {
      idx <- !is.na(mat_dm[i,]) & !is.na(mat_dm[j,])
      T_ij <- sum(idx)
      if (T_ij < 3) next
      rho_ij <- cor(mat_dm[i, idx], mat_dm[j, idx])
      cd_sum <- cd_sum + T_ij * rho_ij
      pairs  <- pairs + 1
    }
  }
  stat <- sqrt(2 / (N_ * (N_ - 1))) * cd_sum
  pval <- 2 * pnorm(-abs(stat))
  c(stat = round(stat, 3), pval = pval,
    stars = ifelse(pval < 0.01, "***", ifelse(pval < 0.05, "**", ifelse(pval < 0.1, "*", ""))))
}

vars_for_cd <- list(PRICE=Y, VOL=VOL, RES=RES, GDP=GDP, DEM=DEM,
                    GAS=GAS, INTER=INTER, STOR=STOR)
cd_results <- do.call(rbind, lapply(names(vars_for_cd), function(v) {
  r <- cd_test(vars_for_cd[[v]])
  data.frame(Variable=v, CD_stat=paste0(r["stat"], r["stars"]), stringsAsFactors=FALSE)
}))

cat("  CD test results:\n")
print(cd_results)

# ============================================================
# Panel A: CIPS unit root test
# Pesaran (2007): augmented Dickey-Fuller with cross-section means
# ============================================================
cips_stat <- function(mat, lags = 1) {
  N_ <- nrow(mat); T_ <- ncol(mat)
  ti_stats <- numeric(N_)
  ybar <- colMeans(mat, na.rm = TRUE)
  for (i in 1:N_) {
    y    <- mat[i, ]
    y_dm <- y - ybar          # subtract cross-section mean
    # Build regression: Dy_it on y_{i,t-1}, Dy_{bar,t}, y_{bar,t-1}
    T_use <- T_ - lags - 1
    if (T_use < 4) { ti_stats[i] <- NA; next }
    dy   <- diff(y_dm)
    ylag <- y_dm[-(T_)]
    dybar <- diff(ybar)
    ybar_l <- ybar[-(T_)]
    len <- length(dy)
    X <- cbind(1, ylag[1:len], ybar_l[1:len], dybar[1:len])
    fit <- tryCatch(lm(dy[1:len] ~ X - 1), error=function(e) NULL)
    if (is.null(fit)) { ti_stats[i] <- NA; next }
    se <- tryCatch(summary(fit)$coefficients[2, 2], error=function(e) NA)
    if (is.na(se) || se == 0) { ti_stats[i] <- NA; next }
    ti_stats[i] <- coef(fit)[2] / se
  }
  stat <- mean(ti_stats, na.rm = TRUE)
  # Approximate p-value using standard normal (large N approximation)
  pval <- pnorm(stat)
  c(stat = round(stat, 3), pval = pval,
    stars = ifelse(pval < 0.01, "***", ifelse(pval < 0.05, "**", ifelse(pval < 0.1, "*", ""))))
}

cips_level <- lapply(vars_for_cd, cips_stat)
cips_diff  <- lapply(vars_for_cd, function(m) {
  dm <- t(apply(m, 1, function(r) c(NA, diff(r))))
  cips_stat(dm)
})

cips_df <- do.call(rbind, lapply(names(vars_for_cd), function(v) {
  l <- cips_level[[v]]; d <- cips_diff[[v]]
  data.frame(Variable = v,
             CIPS_level = paste0(l["stat"], l["stars"]),
             CIPS_diff  = paste0(d["stat"], d["stars"]),
             stringsAsFactors = FALSE)
}))
cat("  CIPS test results:\n"); print(cips_df)

# ============================================================
# Panel B: Slope homogeneity test
# Pesaran and Yamagata (2008) delta-tilde statistic
# ============================================================
slope_homog <- function(y_mat, x_mat_list) {
  N_ <- nrow(y_mat); T_ <- ncol(y_mat)
  K  <- length(x_mat_list)
  # Country-by-country OLS
  bhat_all <- matrix(NA, N_, K)
  for (i in 1:N_) {
    y_i <- y_mat[i, ]
    X_i <- do.call(cbind, lapply(x_mat_list, function(m) m[i, ]))
    cc  <- complete.cases(y_i, X_i)
    if (sum(cc) < K + 2) next
    fit <- tryCatch(lm(y_i[cc] ~ X_i[cc, ] - 1), error=function(e) NULL)
    if (!is.null(fit)) bhat_all[i, ] <- coef(fit)
  }
  # Pooled OLS
  y_pool <- c(y_mat); X_pool <- do.call(cbind, lapply(x_mat_list, c))
  cc <- complete.cases(y_pool, X_pool)
  bhat_pool <- coef(lm(y_pool[cc] ~ X_pool[cc, ] - 1))
  # Delta-tilde
  S <- 0
  for (i in 1:N_) {
    if (any(is.na(bhat_all[i, ]))) next
    diff_b <- bhat_all[i, ] - bhat_pool
    S <- S + sum(diff_b^2)
  }
  stat <- (sqrt(N_) / sqrt(2 * K)) * (S / N_ - K)
  pval <- 2 * (1 - pnorm(abs(stat)))
  c(stat = round(stat, 3), pval = round(pval, 3),
    stars = ifelse(pval < 0.01, "***", ifelse(pval < 0.05, "**", ifelse(pval < 0.1, "*", ""))))
}

# Full panel
x_list_full <- list(RES, GDP, DEM, GAS, INTER, STOR)
sh_full <- slope_homog(Y, x_list_full)

# High VRE sub-panel
h_idx <- which(ctys %in% high_vre_iso)
sh_high <- slope_homog(Y[h_idx, , drop=FALSE],
                       lapply(x_list_full, function(m) m[h_idx, , drop=FALSE]))
# Low VRE sub-panel
l_idx <- which(ctys %in% low_vre_iso)
sh_low <- slope_homog(Y[l_idx, , drop=FALSE],
                      lapply(x_list_full, function(m) m[l_idx, , drop=FALSE]))

sh_df <- data.frame(
  Sub_panel  = c("Full panel (N=28)", "High VRE (N=14)", "Low VRE (N=14)"),
  Statistic  = c(sh_full["stat"], sh_high["stat"], sh_low["stat"]),
  p_value    = c(sh_full["pval"], sh_high["pval"], sh_low["pval"]),
  stringsAsFactors = FALSE
)
cat("  Slope homogeneity:\n"); print(sh_df)

# ============================================================
# Panel C: BIC factor selection (Hayakawa et al. 2023)
# Applied to first-differenced panel
# ============================================================
bic_factor <- function(mat, m_grid = 0:3) {
  dy <- t(apply(mat, 1, diff))   # N x (T-1)
  N_ <- nrow(dy); T_ <- ncol(dy)
  bic_vals <- numeric(length(m_grid))
  names(bic_vals) <- paste0("m=", m_grid)
  for (mi in seq_along(m_grid)) {
    m <- m_grid[mi]
    if (m == 0) {
      resid <- dy
    } else {
      # Principal components of cross-product
      S <- dy %*% t(dy) / (N_ * T_)
      eig <- eigen(S, symmetric = TRUE)
      F_hat <- eig$vectors[, 1:m, drop = FALSE]
      resid  <- dy - F_hat %*% t(F_hat) %*% dy
    }
    sigma2 <- sum(resid^2) / (N_ * T_)
    bic_vals[mi] <- N_ * T_ * log(sigma2) + m * log(N_ * T_)
  }
  bic_vals
}

bic_res <- bic_factor(Y)
bic_df  <- data.frame(Factor_dim = names(bic_res),
                       BIC_value  = round(bic_res, 1),
                       stringsAsFactors = FALSE)
bic_df$Selected <- ifelse(bic_df$BIC_value == min(bic_df$BIC_value), "***", "")
cat("  BIC factor selection:\n"); print(bic_df)

# ============================================================
# Save Table 4 to output/
# ============================================================
wb <- openxlsx::createWorkbook()
openxlsx::addWorksheet(wb, "Panel_A_CD")
openxlsx::writeData(wb, "Panel_A_CD", merge(cd_results, cips_df, by="Variable"))
openxlsx::addWorksheet(wb, "Panel_B_SlopeHomog")
openxlsx::writeData(wb, "Panel_B_SlopeHomog", sh_df)
openxlsx::addWorksheet(wb, "Panel_C_BIC")
openxlsx::writeData(wb, "Panel_C_BIC", bic_df)
openxlsx::saveWorkbook(wb, "output/table4_prelim_tests.xlsx", overwrite = TRUE)
cat("  Saved: output/table4_prelim_tests.xlsx\n")
cat("02_prelim_tests.R complete\n\n")
