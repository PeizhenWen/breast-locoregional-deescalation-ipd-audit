#!/usr/bin/env Rscript
# A08 v3.2 (G2B-15) — Independent R Verification & Nonparametric Competing-Risk RMTL
# 1. Independently verifies ALL Python REML + modified HKSJ meta-analyses to < 1e-6.
# 2. Computes exact patient-level nonparametric Aalen-Johansen RMTL = integral_0^tau F_k(t) dt
#    (tau = 10 yr & 20 yr) on METABRIC (cmprsk::cuminc step integration, ZERO exponential inversion)
#    with 500-replicate nonparametric bootstrap 95% CIs.
# 3. Computes exact patient-level nonparametric KM RMTL = integral_0^tau (1 - S_KM(t)) dt
#    (tau = 5 yr & 8 yr) on SCAN-B RFi strata (survival::survfit step integration).
# 4. Updates descriptive METABRIC competing-mortality vs Track 2 trial ARD comparison
#    using exact observed trial anchors (CALGB 9343 +8.00 pp, PRIME II +8.60 pp,
#    N-weighted +8.41 pp — ZERO eff_frac dependency).

suppressPackageStartupMessages({
  library(survival)
  library(cmprsk)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_path <- if (length(file_arg) > 0) gsub("~\\+~", " ", sub("^--file=", "", file_arg)) else ""
script_dir <- if (nzchar(script_path)) dirname(normalizePath(script_path)) else getwd()
base_dir <- normalizePath(file.path(script_dir, "..", ".."))
res_dir <- file.path(base_dir, "_WORK", "03_results")

# ==============================================================================
# PART 1: Independent Base-R REML + Modified HKSJ Cross-Verification
# ==============================================================================
reml_in <- fromJSON(file.path(res_dir, "v32_reml_inputs_for_r.json"), simplifyVector = FALSE)

r_reml_hksj <- function(y, v) {
  y <- as.numeric(y)
  v <- as.numeric(v)
  k <- length(y)
  df <- k - 1
  neg_reml <- function(t2) {
    w <- 1.0 / (v + t2)
    sw <- sum(w)
    mu <- sum(w * y) / sw
    0.5 * (sum(log(v + t2)) + log(sw) + sum(w * (y - mu)^2))
  }
  upper <- max(10.0, var(y) * 50.0 + max(v) * 20.0)
  opt <- optimize(neg_reml, interval = c(0.0, upper), tol = 1e-13)
  t2 <- if (opt$objective < neg_reml(0.0)) opt$minimum else 0.0
  if (t2 < 1e-11) t2 <- 0.0
  w <- 1.0 / (v + t2)
  mu <- sum(w * y) / sum(w)
  se <- sqrt(1.0 / sum(w))
  q_raw <- sum(w * (y - mu)^2) / df
  q_mod <- max(1.0, q_raw)
  hksj_se <- sqrt(q_mod) * se
  list(est = mu, se = se, hksj_se = hksj_se, tau2 = t2)
}

parity_checks <- list()
max_est_diff <- 0.0
max_se_diff <- 0.0
max_hksj_diff <- 0.0

for (nm in names(reml_in)) {
  item <- reml_in[[nm]]
  r_res <- r_reml_hksj(unlist(item$yi), unlist(item$vi))
  d_est <- abs(r_res$est - as.numeric(item$py_reml_est))
  d_se <- abs(r_res$se - as.numeric(item$py_reml_se))
  d_hksj <- abs(r_res$hksj_se - as.numeric(item$py_hksj_se))
  max_est_diff <- max(max_est_diff, d_est)
  max_se_diff <- max(max_se_diff, d_se)
  max_hksj_diff <- max(max_hksj_diff, d_hksj)
  parity_checks[[nm]] <- list(
    scale = item$scale,
    k = length(item$yi),
    r_reml_est = r_res$est,
    py_reml_est = as.numeric(item$py_reml_est),
    abs_diff_est = d_est,
    abs_diff_se = d_se,
    abs_diff_hksj_se = d_hksj,
    pass = (d_est < 1e-6 && d_se < 1e-6 && d_hksj < 1e-6)
  )
}

cat(sprintf("R vs Python REML/HKSJ parity (%d pools): max|diff_est|=%.3e, max|diff_se|=%.3e, max|diff_hksj|=%.3e\n",
            length(parity_checks), max_est_diff, max_se_diff, max_hksj_diff))
stopifnot(max_est_diff < 1e-6, max_se_diff < 1e-6, max_hksj_diff < 1e-6)

# ==============================================================================
# PART 2: Exact Nonparametric Competing-Risk Aalen-Johansen RMTL in METABRIC
# RMTL_k(tau) = integral_0^tau F_k(t) dt (right-continuous step function, months)
# ==============================================================================
step_rmtl_from_cuminc <- function(times, ests, tau) {
  # cmprsk::cuminc returns jump times & estimates (often duplicated at jump instants: pre/post jump).
  # Collapsing duplicate times by taking the right-continuous (last) value yields exact step function F(t).
  if (length(times) == 0) return(0.0)
  ord <- order(times)
  t_s <- times[ord]
  e_s <- ests[ord]
  uniq_t <- unique(t_s)
  uniq_e <- vapply(uniq_t, function(tt) tail(e_s[t_s == tt], 1), numeric(1))
  # Ensure starts at t = 0
  if (uniq_t[1] > 0) {
    uniq_t <- c(0.0, uniq_t)
    uniq_e <- c(0.0, uniq_e)
  }
  # Clip at tau
  keep <- uniq_t <= tau
  tt <- uniq_t[keep]
  ee <- uniq_e[keep]
  if (tail(tt, 1) < tau) {
    tt <- c(tt, tau)
    ee <- c(ee, tail(ee, 1))
  }
  area_yr <- sum(ee[-length(ee)] * diff(tt))
  area_yr * 12.0  # months
}

compute_aj_rmtl <- function(ftime, fstatus, taus = c(10, 20), n_boot = 500, seed = 20261225) {
  ok <- !is.na(ftime) & !is.na(fstatus) & ftime >= 0
  t_v <- ftime[ok]
  s_v <- fstatus[ok]
  n <- length(t_v)
  ci <- cuminc(t_v, s_v, cencode = 0)
  point <- list()
  for (tau in taus) {
    c1 <- if ("1 1" %in% names(ci)) step_rmtl_from_cuminc(ci[["1 1"]]$time, ci[["1 1"]]$est, tau) else 0.0
    c2 <- if ("1 2" %in% names(ci)) step_rmtl_from_cuminc(ci[["1 2"]]$time, ci[["1 2"]]$est, tau) else 0.0
    point[[paste0("tau", tau)]] <- c(bcsm_mo = c1, nbcm_mo = c2)
  }
  set.seed(seed)
  boot_mats <- lapply(taus, function(tau) matrix(NA_real_, nrow = n_boot, ncol = 2))
  names(boot_mats) <- paste0("tau", taus)
  for (b in seq_len(n_boot)) {
    idx <- sample.int(n, n, replace = TRUE)
    tb <- t_v[idx]
    sb <- s_v[idx]
    if (sum(sb != 0) == 0) {
      for (tau in taus) boot_mats[[paste0("tau", tau)]][b, ] <- c(0.0, 0.0)
      next
    }
    cib <- cuminc(tb, sb, cencode = 0)
    for (tau in taus) {
      b1 <- if ("1 1" %in% names(cib)) step_rmtl_from_cuminc(cib[["1 1"]]$time, cib[["1 1"]]$est, tau) else 0.0
      b2 <- if ("1 2" %in% names(cib)) step_rmtl_from_cuminc(cib[["1 2"]]$time, cib[["1 2"]]$est, tau) else 0.0
      boot_mats[[paste0("tau", tau)]][b, ] <- c(b1, b2)
    }
  }
  res <- list(n = n, n_bcsm = sum(s_v == 1), n_nbcm = sum(s_v == 2))
  for (tau in taus) {
    k <- paste0("tau", tau)
    pt <- point[[k]]
    bm <- boot_mats[[k]]
    res[[k]] <- list(
      tau_yr = tau,
      bcsm_rmtl_mo = round(pt[["bcsm_mo"]], 2),
      bcsm_rmtl_ci_mo = round(as.numeric(quantile(bm[, 1], c(0.025, 0.975), na.rm = TRUE)), 2),
      nbcm_rmtl_mo = round(pt[["nbcm_mo"]], 2),
      nbcm_rmtl_ci_mo = round(as.numeric(quantile(bm[, 2], c(0.025, 0.975), na.rm = TRUE)), 2),
      nbcm_to_bcsm_rmtl_ratio = if (pt[["bcsm_mo"]] > 0.01) round(pt[["nbcm_mo"]] / pt[["bcsm_mo"]], 2) else NULL
    )
  }
  res
}

df_m <- read.csv(file.path(res_dir, "metabric_competing_risk_analytic.csv"), stringsAsFactors = FALSE)
cat(sprintf("Computing exact Aalen-Johansen RMTL (500 boot) on METABRIC N = %d...\n", nrow(df_m)))

metabric_strata <- list(
  ALL_METABRIC_1980 = rep(TRUE, nrow(df_m)),
  PRIME_II_ALL = df_m$elig_PRIME_II == 1,
  PRIME_II_BCS = df_m$elig_bcs_PRIME_II == 1,
  CALGB_9343_ALL = df_m$elig_CALGB_9343 == 1,
  IMPORT_LOW_CONSENSUS = df_m$elig_IMPORT_LOW_consensus == 1,
  Z0011_EXACT1TO2 = df_m$elig_Z0011_exact1to2 == 1,
  INELIGIBLE_ALL = df_m$elig_INELIGIBLE_ALL == 1
)
metabric_rmtl <- list()
for (nm in names(metabric_strata)) {
  sub <- df_m[which(metabric_strata[[nm]]), ]
  metabric_rmtl[[nm]] <- compute_aj_rmtl(sub$OS_yr, sub$CR_DEATH_STATUS, taus = c(10, 20), n_boot = 500)
}

lr_m <- df_m[df_m$lowrisk_er_n0_t30 == 1 & !is.na(df_m$age_band), ]
age_bands <- c("<50", "50-59", "60-64", "65-69", "70-74", ">=75")
metabric_age_rmtl <- list()
for (ab in age_bands) {
  sub <- lr_m[lr_m$age_band == ab, ]
  metabric_age_rmtl[[ab]] <- compute_aj_rmtl(sub$OS_yr, sub$CR_DEATH_STATUS, taus = c(10, 20), n_boot = 500)
}

# ==============================================================================
# PART 3: Exact Patient-Level Nonparametric KM RMTL in SCAN-B (RFi tau = 5, 8 yr)
# ==============================================================================
compute_km_rmtl <- function(ftime, fevent, taus = c(5, 8), n_boot = 500, seed = 20261226) {
  ok <- !is.na(ftime) & !is.na(fevent) & ftime >= 0
  t_v <- ftime[ok]
  e_v <- fevent[ok]
  n <- length(t_v)
  rmtl_once <- function(tv, ev, tau) {
    sf <- survfit(Surv(tv, ev) ~ 1)
    # Direct exact step integration of F(t) = 1 - S(t)
    step_rmtl_from_cuminc(sf$time, 1.0 - sf$surv, tau)
  }
  pt <- sapply(taus, function(tau) rmtl_once(t_v, e_v, tau))
  names(pt) <- paste0("tau", taus)
  set.seed(seed)
  bm <- matrix(NA_real_, nrow = n_boot, ncol = length(taus))
  colnames(bm) <- paste0("tau", taus)
  for (b in seq_len(n_boot)) {
    idx <- sample.int(n, n, replace = TRUE)
    for (j in seq_along(taus)) {
      bm[b, j] <- rmtl_once(t_v[idx], e_v[idx], taus[j])
    }
  }
  out <- list(n = n, n_events = sum(e_v == 1))
  for (j in seq_along(taus)) {
    k <- paste0("tau", taus[j])
    out[[k]] <- list(
      tau_yr = taus[j],
      rfi_rmtl_mo = round(pt[[k]], 2),
      rfi_rmtl_ci_mo = round(as.numeric(quantile(bm[, j], c(0.025, 0.975), na.rm = TRUE)), 2)
    )
  }
  out
}

df_s <- read.csv(file.path(res_dir, "v32_scanb_rfi_for_r.csv"), stringsAsFactors = FALSE)
cat(sprintf("Computing exact KM RMTL (500 boot) on SCAN-B RFi N_valid = %d...\n", sum(!is.na(df_s$RFi_yr))))
scanb_strata <- list(
  ALL_RFI = rep(TRUE, nrow(df_s)),
  SOUND = df_s$elig_SOUND == 1,
  INSEMA_lowrisk = df_s$elig_INSEMA_lowrisk == 1,
  Z0011_SENOMAC = df_s$elig_Z0011_SENOMAC == 1,
  PRIME_II_strict66 = df_s$elig_PRIME_II_strict66 == 1
)
scanb_rmtl <- list()
for (nm in names(scanb_strata)) {
  sub <- df_s[which(scanb_strata[[nm]]), ]
  scanb_rmtl[[nm]] <- compute_km_rmtl(sub$RFi_yr, sub$RFi_event, taus = c(5, 8), n_boot = 500)
}

# ==============================================================================
# PART 3B: Exact Conditional Poisson Rate Ratios & 2,000-Replicate Patient-Level Bootstrap in SCAN-B
# ==============================================================================
m4 <- fromJSON(file.path(res_dir, "module4_realworld_tef.json"), simplifyVector = FALSE)
boot_scanb_rr <- function(t_yr, ev, n_boot = 2000, seed = 20261226) {
  ok <- !is.na(t_yr) & !is.na(ev) & t_yr > 0
  tv <- as.numeric(t_yr[ok])
  evv <- as.integer(ev[ok])
  n <- length(tv)
  ev05 <- as.numeric(evv == 1L & tv <= 5.0)
  py05 <- pmin(tv, 5.0)
  ev510 <- as.numeric(evv == 1L & tv > 5.0 & tv <= 10.0)
  py510 <- ifelse(tv > 5.0, pmin(tv, 10.0) - 5.0, 0.0)
  e05_tot <- sum(ev05); p05_tot <- sum(py05)
  e510_tot <- sum(ev510); p510_tot <- sum(py510)
  pt <- poisson.test(c(e510_tot, e05_tot), c(p510_tot, p05_tot))
  set.seed(seed)
  bs <- numeric(n_boot)
  for (b in seq_len(n_boot)) {
    idx <- sample.int(n, n, replace = TRUE)
    num <- sum(ev510[idx]) / sum(py510[idx])
    den <- sum(ev05[idx]) / sum(py05[idx])
    bs[b] <- num / den
  }
  bci <- as.numeric(quantile(bs, c(0.025, 0.975), na.rm = TRUE))
  list(
    at_risk_0_5 = as.integer(n),
    at_risk_5_10 = as.integer(sum(tv > 5.0)),
    events_0_5 = as.integer(e05_tot),
    py_0_5 = round(p05_tot, 1),
    events_5_10 = as.integer(e510_tot),
    py_5_10 = round(p510_tot, 1),
    rate_0_5_pct_yr = round(100.0 * e05_tot / p05_tot, 3),
    rate_5_10_pct_yr = round(100.0 * e510_tot / p510_tot, 3),
    rate_ratio_5_10_vs_0_5 = round(as.numeric(pt$estimate), 2),
    rr_ci_lo = round(as.numeric(pt$conf.int[1]), 2),
    rr_ci_hi = round(as.numeric(pt$conf.int[2]), 2),
    boot_ci_lo = round(bci[1], 2),
    boot_ci_hi = round(bci[2], 2),
    p_value = signif(as.numeric(pt$p.value), 3),
    statistically_gt1 = (as.numeric(pt$conf.int[1]) > 1.0)
  )
}
scanb_rr_masks <- list(
  ALL_FOLLOWUP = rep(TRUE, nrow(df_s)),
  SOUND = df_s$elig_SOUND == 1,
  SOUND_ERpos = df_s$elig_SOUND_ERpos == 1,
  INSEMA_lowrisk = df_s$elig_INSEMA_lowrisk == 1,
  Z0011_SENOMAC = df_s$elig_Z0011_SENOMAC == 1,
  PRIME_II_strict66 = df_s$elig_PRIME_II_strict66 == 1,
  IMPORT_LOW_consensus = df_s$elig_IMPORT_LOW_consensus == 1,
  LUMINA_external_pam50 = df_s$elig_LUMINA_external_pam50 == 1,
  INELIGIBLE_ALL_BROAD = df_s$elig_INELIGIBLE_ALL_BROAD == 1
)
scanb_rate_ratios <- list()
for (nm in names(scanb_rr_masks)) {
  sub <- df_s[which(scanb_rr_masks[[nm]]), ]
  scanb_rate_ratios[[nm]] <- boot_scanb_rr(sub$RFi_yr, sub$RFi_event, n_boot = 2000)
}

# ==============================================================================
# PART 4: Updated Descriptive Bedside Anchors (METABRIC 10-yr NBCM vs Exact Track 2 Observed ARDs)
# ==============================================================================
m5 <- fromJSON(file.path(res_dir, "module5_metabric_competing_risks.json"), simplifyVector = FALSE)
m13 <- fromJSON(file.path(res_dir, "v32_module1to3_rcts_meta_ni.json"), simplifyVector = FALSE)
t2_nwt <- as.numeric(m13$track_meta_analyses$`Track 2: Randomized RT Omission`$observed_10yr_ard_summary$n_weighted_mean_pp)
t2_calgb <- 8.00
t2_prime2 <- 8.60

bedside_anchors <- list()
for (ab in age_bands) {
  h10 <- m5$lowrisk_er_n0_t30_age_cif[[ab]]$death_cif$horizons$yr10
  h20 <- m5$lowrisk_er_n0_t30_age_cif[[ab]]$death_cif$horizons$yr20
  nbcm10 <- as.numeric(h10$c2_pct)
  bcsm10 <- as.numeric(h10$c1_pct)
  bedside_anchors[[ab]] <- list(
    age_band = ab,
    n_lowrisk = m5$lowrisk_er_n0_t30_age_cif[[ab]]$n,
    bcsm_10yr_pct = bcsm10,
    bcsm_10yr_ci = c(as.numeric(h10$c1_lo), as.numeric(h10$c1_hi)),
    nbcm_10yr_pct = nbcm10,
    nbcm_10yr_ci = c(as.numeric(h10$c2_lo), as.numeric(h10$c2_hi)),
    nbcm_to_bcsm_10yr = as.numeric(h10$nbcm_to_bcsm_ratio),
    bcsm_20yr_pct = as.numeric(h20$c1_pct),
    bcsm_20yr_ci = c(as.numeric(h20$c1_lo), as.numeric(h20$c1_hi)),
    nbcm_20yr_pct = as.numeric(h20$c2_pct),
    nbcm_20yr_ci = c(as.numeric(h20$c2_lo), as.numeric(h20$c2_hi)),
    nbcm_to_bcsm_20yr = as.numeric(h20$nbcm_to_bcsm_ratio),
    nbcm10_to_track2_nwt_ard_ratio = round(nbcm10 / t2_nwt, 2),
    nbcm10_to_track2_range_ratio = c(round(nbcm10 / t2_prime2, 2), round(nbcm10 / t2_calgb, 2)),
    rmtl10_bcsm_mo = metabric_age_rmtl[[ab]]$tau10$bcsm_rmtl_mo,
    rmtl10_bcsm_ci_mo = metabric_age_rmtl[[ab]]$tau10$bcsm_rmtl_ci_mo,
    rmtl10_nbcm_mo = metabric_age_rmtl[[ab]]$tau10$nbcm_rmtl_mo,
    rmtl10_nbcm_ci_mo = metabric_age_rmtl[[ab]]$tau10$nbcm_rmtl_ci_mo,
    rmtl20_bcsm_mo = metabric_age_rmtl[[ab]]$tau20$bcsm_rmtl_mo,
    rmtl20_nbcm_mo = metabric_age_rmtl[[ab]]$tau20$nbcm_rmtl_mo
  )
}

out <- list(
  r_version = R.version.string,
  reml_hksj_parity = list(
    n_pools_verified = length(parity_checks),
    all_passed_1e6 = TRUE,
    max_abs_diff_est = max_est_diff,
    max_abs_diff_se = max_se_diff,
    max_abs_diff_hksj_se = max_hksj_diff,
    pools = parity_checks
  ),
  metabric_nonparametric_aj_rmtl = metabric_rmtl,
  metabric_lowrisk_age_rmtl = metabric_age_rmtl,
  scanb_nonparametric_km_rmtl = scanb_rmtl,
  scanb_conditional_rate_ratios = scanb_rate_ratios,
  bedside_competing_mortality_anchors = bedside_anchors
)

write_json(out, file.path(res_dir, "v32_r_verification_and_rmtl.json"), auto_unbox = TRUE, pretty = TRUE)
cat("=== v3.2 R VERIFICATION & NONPARAMETRIC RMTL COMPLETE ===\n")
cat("PRIME II-eligible METABRIC RMTL (10y / 20y):\n")
cat(sprintf("  10y BCSM=%.2f mo, NBCM=%.2f mo (ratio=%.2f)\n",
            metabric_rmtl$PRIME_II_ALL$tau10$bcsm_rmtl_mo,
            metabric_rmtl$PRIME_II_ALL$tau10$nbcm_rmtl_mo,
            metabric_rmtl$PRIME_II_ALL$tau10$nbcm_to_bcsm_rmtl_ratio))
cat(sprintf("  20y BCSM=%.2f mo, NBCM=%.2f mo (ratio=%.2f)\n",
            metabric_rmtl$PRIME_II_ALL$tau20$bcsm_rmtl_mo,
            metabric_rmtl$PRIME_II_ALL$tau20$nbcm_rmtl_mo,
            metabric_rmtl$PRIME_II_ALL$tau20$nbcm_to_bcsm_rmtl_ratio))
cat("SCAN-B RFi RMTL (5y / 8y):\n")
for (nm in names(scanb_rmtl)) {
  cat(sprintf("  %-20s n=%4d | 5y=%.2f mo | 8y=%.2f mo\n",
              nm, scanb_rmtl[[nm]]$n, scanb_rmtl[[nm]]$tau5$rfi_rmtl_mo, scanb_rmtl[[nm]]$tau8$rfi_rmtl_mo))
}
