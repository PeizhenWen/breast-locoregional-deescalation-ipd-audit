#!/usr/bin/env Rscript
# Module 5: 20-Year Real-World Competing-Risk Analysis (Aalen-Johansen CIF & Fine-Gray sHR) in METABRIC
# Uses exact R cmprsk::cuminc() and cmprsk::crr() + age-stratified 10-year risk transport.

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

df <- read.csv(file.path(res_dir, "metabric_competing_risk_analytic.csv"), stringsAsFactors = FALSE)
cat(sprintf("Loaded METABRIC competing-risk cohort: N = %d\n", nrow(df)))

# Helper: extract Aalen-Johansen CIF & 95% CI at horizons t = 5, 10, 15, 20 yr for causes 1 & 2
extract_cif_horizons <- function(time, status, horizons = c(5, 10, 15, 20)) {
  ok <- !is.na(time) & !is.na(status) & time >= 0
  t_v <- time[ok]
  s_v <- status[ok]
  n_tot <- length(t_v)
  n_c1 <- sum(s_v == 1)
  n_c2 <- sum(s_v == 2)
  if (n_tot < 15 || (n_c1 == 0 && n_c2 == 0)) {
    return(list(n = n_tot, n_cause1 = n_c1, n_cause2 = n_c2, horizons = list()))
  }
  ci_obj <- cuminc(ftime = t_v, fstatus = s_v, cencode = 0)
  out_h <- list()
  for (h in horizons) {
    rec <- list(year = h)
    for (cause in c(1, 2)) {
      key <- paste0("1 ", cause)
      if (key %in% names(ci_obj)) {
        tp <- timepoints(ci_obj[key], times = h)
        est <- as.numeric(tp$est[1, 1])
        var <- as.numeric(tp$var[1, 1])
        if (is.na(est)) {
          # If max follow-up < h, carry last estimate only if max(t_v) >= h*0.9
          if (max(t_v) >= h * 0.9) {
            est <- tail(ci_obj[[key]]$est, 1)
            var <- tail(ci_obj[[key]]$var, 1)
          }
        }
        se <- if (!is.na(var) && var >= 0) sqrt(var) else NA_real_
        lo <- if (!is.na(est) && !is.na(se)) max(0, est - 1.96 * se) else NA_real_
        hi <- if (!is.na(est) && !is.na(se)) min(1, est + 1.96 * se) else NA_real_
        rec[[paste0("c", cause, "_pct")]] <- if (!is.na(est)) round(est * 100, 2) else NULL
        rec[[paste0("c", cause, "_lo")]] <- if (!is.na(lo)) round(lo * 100, 2) else NULL
        rec[[paste0("c", cause, "_hi")]] <- if (!is.na(hi)) round(hi * 100, 2) else NULL
      } else {
        rec[[paste0("c", cause, "_pct")]] <- 0.0
        rec[[paste0("c", cause, "_lo")]] <- 0.0
        rec[[paste0("c", cause, "_hi")]] <- 0.0
      }
    }
    if (!is.null(rec$c1_pct) && !is.null(rec$c2_pct)) {
      rec$nbcm_to_bcsm_ratio <- if (rec$c1_pct > 0.01) round(rec$c2_pct / rec$c1_pct, 2) else NULL
    }
    out_h[[paste0("yr", h)]] <- rec
  }
  # Also export full step curve (0..20 yr at 0.5-yr grid) for plotting Figure 5
  grid_t <- seq(0, 20, by = 0.5)
  curve_c1 <- rep(0, length(grid_t))
  curve_c2 <- rep(0, length(grid_t))
  if ("1 1" %in% names(ci_obj)) {
    tp1 <- as.numeric(timepoints(ci_obj["1 1"], times = grid_t)$est[1, ])
    # forward-fill NAs beyond last event within observed max time
    last_v <- 0
    for (i in seq_along(tp1)) {
      if (!is.na(tp1[i])) last_v <- tp1[i]
      curve_c1[i] <- round(last_v * 100, 2)
    }
  }
  if ("1 2" %in% names(ci_obj)) {
    tp2 <- as.numeric(timepoints(ci_obj["1 2"], times = grid_t)$est[1, ])
    last_v <- 0
    for (i in seq_along(tp2)) {
      if (!is.na(tp2[i])) last_v <- tp2[i]
      curve_c2[i] <- round(last_v * 100, 2)
    }
  }
  list(
    n = n_tot,
    n_cause1 = n_c1,
    n_cause2 = n_c2,
    median_fu_yr = round(median(t_v), 2),
    horizons = out_h,
    curve = list(t_yr = grid_t, c1_pct = curve_c1, c2_pct = curve_c2)
  )
}

# 1. Competing-risk Death (Cause 1 = BCSM, Cause 2 = NBCM) across Eligibility Strata
strata_defs <- list(
  ALL_METABRIC_1980 = rep(TRUE, nrow(df)),
  PRIME_II_ALL = df$elig_PRIME_II == 1,
  PRIME_II_BCS = df$elig_bcs_PRIME_II == 1,
  CALGB_9343_ALL = df$elig_CALGB_9343 == 1,
  LUMINA_EXTERNAL = df$elig_LUMINA_external == 1,
  IMPORT_LOW_CONSENSUS = df$elig_IMPORT_LOW_consensus == 1,
  SOUND_ALL = df$elig_SOUND == 1,
  Z0011_EXACT1TO2 = df$elig_Z0011_exact1to2 == 1,
  INELIGIBLE_ALL = df$elig_INELIGIBLE_ALL == 1
)

death_cif_by_stratum <- list()
first_event_cif_by_stratum <- list()

for (nm in names(strata_defs)) {
  idx <- which(strata_defs[[nm]])
  sub <- df[idx, ]
  death_cif_by_stratum[[nm]] <- extract_cif_horizons(sub$OS_yr, sub$CR_DEATH_STATUS)
  first_event_cif_by_stratum[[nm]] <- extract_cif_horizons(sub$CR_FIRST_YR, sub$CR_FIRST_STATUS)
}

# Gray's test comparing PRIME II eligible vs Ineligible on BCSM and NBCM
df_grp <- df[df$elig_PRIME_II == 1 | df$elig_INELIGIBLE_ALL == 1, ]
df_grp$grp <- ifelse(df_grp$elig_PRIME_II == 1, "PRIME_II_Elig", "Ineligible")
gray_prime_vs_inelig <- cuminc(df_grp$OS_yr, df_grp$CR_DEATH_STATUS, group = df_grp$grp, cencode = 0)
gray_p_from_stat <- function(stat) {
  p <- pchisq(as.numeric(stat), df = 1, lower.tail = FALSE)
  if (!is.finite(p) || p == 0) p <- .Machine$double.xmin
  p
}
gray_tests <- list(
  prime_ii_vs_ineligible_bcsm_stat = round(as.numeric(gray_prime_vs_inelig$Tests["1", "stat"]), 3),
  prime_ii_vs_ineligible_bcsm_p = gray_p_from_stat(gray_prime_vs_inelig$Tests["1", "stat"]),
  prime_ii_vs_ineligible_bcsm_p_exact = sprintf("%.8e", gray_p_from_stat(gray_prime_vs_inelig$Tests["1", "stat"])),
  prime_ii_vs_ineligible_nbcm_stat = round(as.numeric(gray_prime_vs_inelig$Tests["2", "stat"]), 3),
  prime_ii_vs_ineligible_nbcm_p = gray_p_from_stat(gray_prime_vs_inelig$Tests["2", "stat"]),
  prime_ii_vs_ineligible_nbcm_p_exact = sprintf("%.8e", gray_p_from_stat(gray_prime_vs_inelig$Tests["2", "stat"]))
)

# 2. Age-Stratified Competing-Risk CIF among Low-Risk ER+/N0/T<=30mm Patients (Finding the Exact Crossover Age!)
lr_df <- df[df$lowrisk_er_n0_t30 == 1 & !is.na(df$age_band), ]
age_bands <- c("<50", "50-59", "60-64", "65-69", "70-74", ">=75")
age_cif <- list()
for (ab in age_bands) {
  sub <- lr_df[lr_df$age_band == ab, ]
  d_res <- extract_cif_horizons(sub$OS_yr, sub$CR_DEATH_STATUS)
  f_res <- extract_cif_horizons(sub$CR_FIRST_YR, sub$CR_FIRST_STATUS)
  age_cif[[ab]] <- list(
    n = nrow(sub),
    death_cif = d_res,
    first_event_cif = f_res
  )
}

# Gray's test across age bands in low-risk ER+/N0/T<=30mm
gray_age <- cuminc(lr_df$OS_yr, lr_df$CR_DEATH_STATUS, group = lr_df$age_band, cencode = 0)
gray_p_df <- function(stat, df) {
  p <- pchisq(as.numeric(stat), df = as.numeric(df), lower.tail = FALSE)
  if (!is.finite(p) || p == 0) p <- .Machine$double.xmin
  p
}
age_df <- as.numeric(gray_age$Tests["1", "df"])
pv_age_bcsm <- as.numeric(gray_age$Tests["1", "pv"])
pv_age_nbcm <- as.numeric(gray_age$Tests["2", "pv"])
gray_tests$lowrisk_age_df <- age_df
gray_tests$lowrisk_age_bcsm_stat <- round(as.numeric(gray_age$Tests["1", "stat"]), 3)
gray_tests$lowrisk_age_nbcm_stat <- round(as.numeric(gray_age$Tests["2", "stat"]), 3)
gray_tests$lowrisk_age_bcsm_p <- if (is.finite(pv_age_bcsm) && pv_age_bcsm > 0) pv_age_bcsm else gray_p_df(gray_age$Tests["1", "stat"], age_df)
gray_tests$lowrisk_age_nbcm_p <- if (is.finite(pv_age_nbcm) && pv_age_nbcm > 0) pv_age_nbcm else gray_p_df(gray_age$Tests["2", "stat"], age_df)
gray_tests$lowrisk_age_bcsm_p_exact <- sprintf("%.8e", gray_tests$lowrisk_age_bcsm_p)
gray_tests$lowrisk_age_nbcm_p_exact <- sprintf("%.8e", gray_tests$lowrisk_age_nbcm_p)

# 3. Multivariable Fine-Gray Subdistribution Hazard Models (BCSM vs NBCM)
fg_df <- df[!is.na(df$OS_yr) & !is.na(df$CR_DEATH_STATUS) & !is.na(df$AGE_AT_DIAGNOSIS) &
            !is.na(df$TUMOR_SIZE) & !is.na(df$LYMPH_NODES_EXAMINED_POSITIVE) &
            !is.na(df$GRADE) & df$ER_STATUS %in% c("Positive", "Negative") &
            df$BREAST_SURGERY %in% c("BREAST CONSERVING", "MASTECTOMY"), ]

X_fg <- cbind(
  age_per10yr = fg_df$AGE_AT_DIAGNOSIS / 10.0,
  size_per10mm = fg_df$TUMOR_SIZE / 10.0,
  ln_pos_1to3 = as.numeric(fg_df$LYMPH_NODES_EXAMINED_POSITIVE >= 1 & fg_df$LYMPH_NODES_EXAMINED_POSITIVE <= 3),
  ln_pos_4plus = as.numeric(fg_df$LYMPH_NODES_EXAMINED_POSITIVE >= 4),
  grade3 = as.numeric(fg_df$GRADE == 3),
  er_pos = as.numeric(fg_df$ER_STATUS == "Positive"),
  bcs_vs_mast = as.numeric(fg_df$BREAST_SURGERY == "BREAST CONSERVING")
)

fit_crr <- function(ftime, fstatus, cov1, failcode) {
  fit <- crr(ftime = ftime, fstatus = fstatus, cov1 = cov1, failcode = failcode, cencode = 0)
  s <- summary(fit)
  coef_tab <- s$coef
  out <- list()
  for (rn in rownames(coef_tab)) {
    b <- coef_tab[rn, "coef"]
    se <- coef_tab[rn, "se(coef)"]
    z <- b / se
    p <- 2 * stats::pnorm(-abs(z))
    out[[rn]] <- list(
      shr = round(exp(b), 3),
      ci_lo = round(exp(b - 1.96 * se), 3),
      ci_hi = round(exp(b + 1.96 * se), 3),
      p = p,
      p_exact = sprintf("%.8e", p)
    )
  }
  out
}

fg_bcsm <- fit_crr(fg_df$OS_yr, fg_df$CR_DEATH_STATUS, X_fg, failcode = 1)
fg_nbcm <- fit_crr(fg_df$OS_yr, fg_df$CR_DEATH_STATUS, X_fg, failcode = 2)

# RADIO_THERAPY in METABRIC has no start date. An ever-treated contrast can credit survival
# time before radiotherapy and was not estimated.
bcs_rt <- fg_df[fg_df$BREAST_SURGERY == "BREAST CONSERVING" & fg_df$RADIO_THERAPY %in% c("YES", "NO"), ]
n_bcs_obs <- nrow(bcs_rt)
n_bcs_rt_yes <- sum(bcs_rt$RADIO_THERAPY == "YES")
n_bcs_rt_no <- sum(bcs_rt$RADIO_THERAPY == "NO")

# 4. Place the trial absolute risk difference beside the observed competing-mortality CIF.
# The marginal CIF is not inverted into a cause-specific hazard. The ratio is descriptive:
# observed 10-year non-breast mortality divided by the track-level 10-year absolute difference.
mod13 <- fromJSON(file.path(res_dir, "module1to3_rcts_meta_ni.json"))
ard_t2 <- mod13$track_meta_analyses$`Track 2: Randomized RT Omission`$lrr_10yr_ard_pp$est
ard_t3a <- mod13$track_meta_analyses$`Track 3A: EBRT/Brachy PBI & Hypo WBI`$lrr_10yr_ard_pp$est

transport_rows <- list()
for (ab in c("50-59", "60-64", "65-69", "70-74", ">=75")) {
  nbcm10 <- age_cif[[ab]]$death_cif$horizons$yr10$c2_pct / 100.0
  bcsm10 <- age_cif[[ab]]$death_cif$horizons$yr10$c1_pct / 100.0
  ratio_t2 <- if (!is.null(ard_t2) && ard_t2 > 0.5) round((nbcm10 * 100) / ard_t2, 2) else NA_real_
  ratio_t3a <- if (!is.null(ard_t3a) && ard_t3a > 0.5) round((nbcm10 * 100) / ard_t3a, 2) else NA_real_
  transport_rows[[ab]] <- list(
    age_band = ab,
    n_metabric_lowrisk = age_cif[[ab]]$n,
    obs_10yr_bcsm_pct = round(bcsm10 * 100, 2),
    obs_10yr_nbcm_pct = round(nbcm10 * 100, 2),
    obs_20yr_bcsm_pct = age_cif[[ab]]$death_cif$horizons$yr20$c1_pct,
    obs_20yr_nbcm_pct = age_cif[[ab]]$death_cif$horizons$yr20$c2_pct,
    trial_track2_10yr_ard_pp = ard_t2,
    trial_track3a_10yr_ard_pp = ard_t3a,
    nbcm_to_excess_lrr_ratio = ratio_t2,
    nbcm_to_track3a_ard_ratio = ratio_t3a,
    nbcm_to_bcsm_ratio_10yr = age_cif[[ab]]$death_cif$horizons$yr10$nbcm_to_bcsm_ratio,
    method = "Observed non-breast-cancer CIF divided by the published-trial absolute risk difference. Not a cause-specific hazard and not a transported cumulative incidence."
  )
}

out <- list(
  n_metabric_cr_cohort = nrow(df),
  n_fine_gray_complete = nrow(fg_df),
  n_bcs_obs_triangulation = n_bcs_obs,
  n_bcs_rt_yes = n_bcs_rt_yes,
  n_bcs_rt_no = n_bcs_rt_no,
  competing_risk_method = "Aalen-Johansen cumulative incidence and Fine-Gray subdistribution hazards. Marginal non-breast-cancer incidence was not converted to a cause-specific hazard.",
  gray_tests = gray_tests,
  death_cif_by_stratum = death_cif_by_stratum,
  first_event_cif_by_stratum = first_event_cif_by_stratum,
  lowrisk_er_n0_t30_age_cif = age_cif,
  fine_gray_multivariable = list(bcsm = fg_bcsm, nbcm = fg_nbcm),
  baseline_radiotherapy_indicator = list(
    inference_allowed = FALSE,
    n_bcs_recorded = n_bcs_obs,
    n_recorded_yes = n_bcs_rt_yes,
    n_recorded_no = n_bcs_rt_no,
    reason = "RADIO_THERAPY has no treatment start date. An ever-treated contrast can include radiotherapy given after baseline and was not estimated."
  ),
  age_stratified_10yr_risk_transport = transport_rows
)

write_json(out, file.path(res_dir, "module5_metabric_competing_risks.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)

cat("\n=== MODULE 5 METABRIC 20-YR COMPETING-RISK SUMMARY ===\n")
for (nm in names(death_cif_by_stratum)) {
  d <- death_cif_by_stratum[[nm]]
  h10 <- d$horizons$yr10
  h20 <- d$horizons$yr20
  cat(sprintf("  %-22s (n=%4d): 10-yr BCSM=%5.2f%% vs NBCM=%5.2f%% (ratio=%.2f) | 20-yr BCSM=%5.2f%% vs NBCM=%5.2f%% (ratio=%.2f)\n",
              nm, d$n,
              ifelse(is.null(h10$c1_pct), NA, h10$c1_pct),
              ifelse(is.null(h10$c2_pct), NA, h10$c2_pct),
              ifelse(is.null(h10$nbcm_to_bcsm_ratio), NA, h10$nbcm_to_bcsm_ratio),
              ifelse(is.null(h20$c1_pct), NA, h20$c1_pct),
              ifelse(is.null(h20$c2_pct), NA, h20$c2_pct),
              ifelse(is.null(h20$nbcm_to_bcsm_ratio), NA, h20$nbcm_to_bcsm_ratio)))
}

cat("\n--- LOW-RISK ER+/N0/T<=30mm BY AGE BAND (CROSSOVER AUDIT & RISK TRANSPORT) ---\n")
for (ab in age_bands) {
  d <- age_cif[[ab]]$death_cif
  h10 <- d$horizons$yr10
  h20 <- d$horizons$yr20
  cat(sprintf("  Age %-5s (n=%3d): 10-yr BCSM=%5.2f%% vs NBCM=%5.2f%% | 20-yr BCSM=%5.2f%% vs NBCM=%5.2f%%\n",
              ab, d$n, h10$c1_pct, h10$c2_pct, h20$c1_pct, h20$c2_pct))
}
cat("\n--- OBSERVED NBCM BESIDE TRIAL ABSOLUTE DIFFERENCES ---\n")
for (ab in names(transport_rows)) {
  tr <- transport_rows[[ab]]
  cat(sprintf("  Age %-5s: NBCM10=%5.2f%% | Track2 ARD=%s | NBCM/ARD=%s | Track3A ARD=%s\n",
              ab, tr$obs_10yr_nbcm_pct, tr$trial_track2_10yr_ard_pp,
              tr$nbcm_to_excess_lrr_ratio, tr$trial_track3a_10yr_ard_pp))
}
cat("\n--- FINE-GRAY MULTIVARIABLE (Age per 10 yr) ---\n")
cat(sprintf("  BCSM age/10yr: sHR=%.3f (%.3f-%.3f, P=%.4g) | NBCM age/10yr: sHR=%.3f (%.3f-%.3f, P=%.4g)\n",
            fg_bcsm$age_per10yr$shr, fg_bcsm$age_per10yr$ci_lo, fg_bcsm$age_per10yr$ci_hi, fg_bcsm$age_per10yr$p,
            fg_nbcm$age_per10yr$shr, fg_nbcm$age_per10yr$ci_lo, fg_nbcm$age_per10yr$ci_hi, fg_nbcm$age_per10yr$p))
cat("  Baseline radiotherapy indicator was not modeled (no treatment start date).\n")
