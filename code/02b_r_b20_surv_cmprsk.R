#!/usr/bin/env Rscript
# Breast Cancer Tri-Agency Regulatory Audit — Reproducible R 4.5.3 Statistical Verification Engine
# Enforces all frozen methodological standards:
#   1. ZERO pmax(+0.5d) truncation of negative approval lags; exact Walsh/Wilcoxon Hodges-Lehmann
#      estimates when tie-free; agency-specific administrative censoring cutoffs:
#      EMA = 2026-12-13, PMDA = 2026-02-19 (exact termination of PMDA English Approved New Drugs PDF).
#   2. Strictly disjoint non-overlapping two-sample cluster bootstrap (B = 10,000, seed = 20261225)
#      for Boxed Warnings: 26 cohort originator NMEs vs 53 strictly non-overlapping non-cohort
#      breast-cancer generic/legacy substance clusters (explicitly disclosing 426/914 = 46.6%
#      openFDA top-100 generic-facet coverage and within-26 copy-weighted rate 25/82 = 30.49%).
#   3. Active FDA-EMA co-authorized (n = 22) vs ever-authorized (n = 24) denominator
#      separation with exact McNemar directional restrictiveness tests + core-biomarker/line sensitivity.
#   4. Strict-date purified postmarketing competing-risk audit (cmprsk::cuminc & crr) excluding
#      verified non-breast/oral-paclitaxel contaminants, 14 uninitiated WITHDRAWN trials, and 1
#      missing-completion_date trial; drug-clustered robust Cox sensitivity; explicit termination
#      reference sensitivity excluding East-Asian Bridging (0 terminations).
#   5. Eventual AND Timely (<=365-day) ClinicalTrials.gov results posting across phase/US-site
#      regulatory-scope proxies with drug-clustered robust SEs (sandwich::vcovCL + lmtest::coeftest)
#      and strict completion-date 365-day clock sensitivity.
#   6. Paired drug-clustered Cox PH for FDA Labeling vs CMC negative control (full N=26 + breast-first n=21).

suppressPackageStartupMessages({
  library(jsonlite)
  library(survival)
  library(cmprsk)
  library(sandwich)
  library(lmtest)
})

args <- commandArgs(trailingOnly = TRUE)
res_dir <- if (length(args) >= 1) args[1] else "results"
ver_dir <- if (length(args) >= 2) args[2] else "environment"
add_dir <- if (length(args) >= 3) args[3] else res_dir

df   <- read.csv(file.path(res_dir, "b20_master_26nmes.csv"), stringsAsFactors = FALSE)
pmr  <- read.csv(file.path(res_dir, "b20_ctgov_postmarketing_studies.csv"), stringsAsFactors = FALSE)
disc <- read.csv(file.path(res_dir, "b20_dated_label_divergence_26nmes.csv"), stringsAsFactors = FALSE)

safe_num <- function(x) {
  if (is.null(x) || length(x) == 0 || is.na(x) || is.nan(x) || is.infinite(x)) return(NULL)
  as.numeric(x)
}

wilson_ci <- function(k, n, z = 1.959963984540054) {
  if (n <= 0) return(list(k = k, n = n, prop = NULL, pct = NULL, ci_lo_pct = NULL, ci_hi_pct = NULL))
  p <- k / n
  denom <- 1 + z^2 / n
  center <- (p + z^2 / (2 * n)) / denom
  half <- (z * sqrt((p * (1 - p) + z^2 / (4 * n)) / n)) / denom
  list(
    k = as.integer(k),
    n = as.integer(n),
    prop = round(p, 4),
    pct = round(100 * p, 2),
    ci_lo_pct = round(100 * max(0, center - half), 2),
    ci_hi_pct = round(100 * min(1, center + half), 2)
  )
}

walsh_pseudomedian <- function(x) {
  m <- outer(x, x, "+") / 2
  median(m[upper.tri(m, diag = TRUE)])
}

signed_lag_summary <- function(vals) {
  x <- vals[!is.na(vals)]
  n <- length(x)
  has_ties <- (length(unique(x)) < n) || any(x == 0)
  use_exact <- !has_ties
  wt <- suppressWarnings(wilcox.test(x, mu = 0, exact = use_exact, conf.int = TRUE))
  w_exact <- walsh_pseudomedian(x)
  n_pos <- sum(x > 0)
  n_neg <- sum(x < 0)
  n_zero <- sum(x == 0)
  st <- binom.test(n_pos, n_pos + n_neg, p = 0.5)
  list(
    n = as.integer(n),
    median_days = round(median(x), 2),
    q1_days = round(as.numeric(quantile(x, 0.25)), 2),
    q3_days = round(as.numeric(quantile(x, 0.75)), 2),
    min_days = round(min(x), 2),
    max_days = round(max(x), 2),
    hl_median_days = round(safe_num(wt$estimate), 2),
    hl_walsh_exact_days = round(w_exact, 2),
    hl_ci_lo_days = round(safe_num(wt$conf.int[1]), 2),
    hl_ci_hi_days = round(safe_num(wt$conf.int[2]), 2),
    wilcoxon_exact_used = use_exact,
    wilcoxon_p = safe_num(wt$p.value),
    n_positive_lag = as.integer(n_pos),
    n_negative_pre_ref = as.integer(n_neg),
    n_zero_lag = as.integer(n_zero),
    pre_ref_share_among_auth = wilson_ci(n_neg, n),
    sign_test_p = safe_num(st$p.value)
  )
}

extract_cox <- function(fit) {
  sm <- summary(fit)
  zph <- tryCatch(cox.zph(fit), error = function(e) NULL)
  global_zph_p <- if (!is.null(zph)) safe_num(zph$table["GLOBAL", "p"]) else NULL
  pcol <- if ("Pr(>|z|)" %in% colnames(sm$coefficients)) "Pr(>|z|)" else colnames(sm$coefficients)[ncol(sm$coefficients)]
  terms <- list()
  for (rn in rownames(sm$coefficients)) {
    terms[[rn]] <- list(
      hr = safe_num(sm$coefficients[rn, "exp(coef)"]),
      ci_lo = safe_num(sm$conf.int[rn, "lower .95"]),
      ci_hi = safe_num(sm$conf.int[rn, "upper .95"]),
      p = safe_num(sm$coefficients[rn, pcol])
    )
  }
  list(
    n = as.integer(fit$n),
    events = as.integer(fit$nevent),
    concordance = safe_num(sm$concordance[1]),
    schoenfeld_global_p = global_zph_p,
    terms = terms
  )
}

# ==============================================================================
# 1. SIGNED PAIRED APPROVAL-LAG ANALYSIS (ZERO pmax(+0.5d) TRUNCATION!)
# ==============================================================================
ema_vs_fda  <- signed_lag_summary(df$ema_minus_fda_bc_days)
pmda_vs_fda <- signed_lag_summary(df$pmda_minus_fda_bc_days)
pmda_vs_ema <- signed_lag_summary(df$pmda_minus_ema_bc_days)

pre_fda_ema_full  <- wilson_ci(sum(!is.na(df$ema_minus_fda_bc_days) & df$ema_minus_fda_bc_days < 0), nrow(df))
pre_fda_pmda_full <- wilson_ci(sum(!is.na(df$pmda_minus_fda_bc_days) & df$pmda_minus_fda_bc_days < 0), nrow(df))

ema_leg  <- df$ema_minus_fda_bc_days[!is.na(df$ema_minus_fda_bc_days) & df$era == "2005-2015"]
ema_mod  <- df$ema_minus_fda_bc_days[!is.na(df$ema_minus_fda_bc_days) & df$era == "2016-2025"]
mw_ema_era <- suppressWarnings(wilcox.test(ema_mod, ema_leg, exact = FALSE, conf.int = TRUE))

pmda_leg <- df$pmda_minus_fda_bc_days[!is.na(df$pmda_minus_fda_bc_days) & df$era == "2005-2015"]
pmda_mod <- df$pmda_minus_fda_bc_days[!is.na(df$pmda_minus_fda_bc_days) & df$era == "2016-2025"]
mw_pmda_era <- suppressWarnings(wilcox.test(pmda_mod, pmda_leg, exact = FALSE, conf.int = TRUE))

bf  <- df[df$is_breast_first == 1, ]
reg <- df[df$initial_bc_pathway == "Regular", ]
ema_bf   <- signed_lag_summary(bf$ema_minus_fda_bc_days)
pmda_bf  <- signed_lag_summary(bf$pmda_minus_fda_bc_days)
ema_reg  <- signed_lag_summary(reg$ema_minus_fda_bc_days)
pmda_reg <- signed_lag_summary(reg$pmda_minus_fda_bc_days)
ema_init  <- signed_lag_summary(df$ema_minus_fda_init_days)
pmda_init <- signed_lag_summary(df$pmda_minus_fda_init_days)

# Agency-specific administrative censoring cutoffs:
#   EMA_CUTOFF  = 2026-12-13 (followup_years_ema_from_bc)
#   PMDA_CUTOFF = 2026-02-19 (followup_years_pmda_from_bc; exact end of PMDA English PDF!)
cum_auth_unclamped <- function(lag_days, auth_flag, fu_days, horizons_yr = c(0, 1, 3, 5), B = 10000, seed = 20261225) {
  n <- length(auth_flag)
  eval_point <- function(idx, h_yr) {
    ld <- lag_days[idx]; af <- auth_flag[idx]; fd <- fu_days[idx]
    is_pre <- (af == 1) & !is.na(ld) & (ld <= 0)
    p_pre <- mean(is_pre)
    if (h_yr <= 0) return(p_pre)
    rem <- !is_pre
    if (sum(rem) == 0) return(1.0)
    t_rem <- ifelse(af[rem] == 1, ld[rem] / 365.25, fd[rem] / 365.25)
    e_rem <- af[rem]
    stopifnot(all(t_rem > 0))
    fit <- survfit(Surv(t_rem, e_rem) ~ 1)
    s <- summary(fit, times = h_yr, extend = TRUE)$surv[1]
    if (is.na(s)) s <- tail(fit$surv, 1)
    p_pre + (1 - p_pre) * (1 - s)
  }

  set.seed(seed)
  boot_idx <- replicate(B, sample.int(n, n, replace = TRUE), simplify = FALSE)
  res <- list()
  for (h in horizons_yr) {
    est <- eval_point(seq_len(n), h)
    bvals <- vapply(boot_idx, function(ii) eval_point(ii, h), numeric(1))
    elig <- (fu_days >= h * 365.25)
    k_mat <- sum(auth_flag[elig] == 1 & !is.na(lag_days[elig]) & (lag_days[elig] <= h * 365.25))
    n_mat <- sum(elig)
    lbl <- paste0("yr_", h)
    res[[lbl]] <- list(
      horizon_years = h,
      cum_auth_prop = round(est, 4),
      cum_auth_pct = round(100 * est, 2),
      boot_ci_lo_pct = round(100 * as.numeric(quantile(bvals, 0.025)), 2),
      boot_ci_hi_pct = round(100 * as.numeric(quantile(bvals, 0.975)), 2),
      mature_landmark = wilson_ci(k_mat, n_mat)
    )
  }
  res
}

fu_days_ema  <- df$followup_years_ema_from_bc * 365.25
fu_days_pmda <- df$followup_years_pmda_from_bc * 365.25
stopifnot(all(fu_days_ema > 0) && all(fu_days_pmda > 0))

cum_ema  <- cum_auth_unclamped(df$ema_minus_fda_bc_days,  df$ema_authorized,  fu_days_ema,  c(0, 1, 3, 5), B = 10000, seed = 20261225)
cum_pmda <- cum_auth_unclamped(df$pmda_minus_fda_bc_days, df$pmda_authorized, fu_days_pmda, c(0, 1, 3, 5), B = 10000, seed = 20261225)

# Exact paired McNemar tests on drugs with COMPLETE follow-up under BOTH agency cutoffs (EMA 2026-12-13 & PMDA 2026-02-19)
paired_mcnemar_horizon <- function(h_yr) {
  if (is.infinite(h_yr)) {
    elig <- rep(TRUE, nrow(df))
    ema_yes  <- df$ema_authorized == 1
    pmda_yes <- df$pmda_authorized == 1
  } else {
    elig <- (fu_days_ema >= h_yr * 365.25) & (fu_days_pmda >= h_yr * 365.25)
    ema_yes  <- (df$ema_authorized[elig] == 1) & !is.na(df$ema_minus_fda_bc_days[elig]) & (df$ema_minus_fda_bc_days[elig] <= h_yr * 365.25)
    pmda_yes <- (df$pmda_authorized[elig] == 1) & !is.na(df$pmda_minus_fda_bc_days[elig]) & (df$pmda_minus_fda_bc_days[elig] <= h_yr * 365.25)
  }
  both <- sum(ema_yes & pmda_yes)
  ema_only <- sum(ema_yes & !pmda_yes)
  pmda_only <- sum(!ema_yes & pmda_yes)
  neither <- sum(!ema_yes & !pmda_yes)
  disc_n <- ema_only + pmda_only
  p_mc <- if (disc_n > 0) binom.test(ema_only, disc_n, p = 0.5)$p.value else 1.0
  list(
    n_eligible = as.integer(sum(elig)),
    ema_n = as.integer(sum(ema_yes)),
    ema_pct = round(100 * mean(ema_yes), 2),
    pmda_n = as.integer(sum(pmda_yes)),
    pmda_pct = round(100 * mean(pmda_yes), 2),
    diff_pp = round(100 * (mean(ema_yes) - mean(pmda_yes)), 2),
    both = as.integer(both),
    ema_only = as.integer(ema_only),
    pmda_only = as.integer(pmda_only),
    neither = as.integer(neither),
    exact_mcnemar_p = safe_num(p_mc)
  )
}

paired_auth_contrasts <- list(
  yr_1 = paired_mcnemar_horizon(1),
  yr_3 = paired_mcnemar_horizon(3),
  yr_5 = paired_mcnemar_horizon(5),
  overall_cutoff = paired_mcnemar_horizon(Inf)
)

# ==============================================================================
# 2. DISJOINT NON-OVERLAPPING DRUG-LEVEL CLUSTER BOOTSTRAP FOR BOXED WARNINGS
# ==============================================================================
set.seed(20261225)
B_boot <- 10000

orig_bw_vec <- df$fda_has_bw
n_orig_bw <- sum(orig_bw_vec)
orig_wilson <- wilson_ci(n_orig_bw, nrow(df))

per_nme_spl <- fromJSON(file.path(add_dir, "openfda_spl_per_nme_26.json"))
gen_clusters <- fromJSON(file.path(add_dir, "openfda_spl_generic_clusters.json"))

per_nme_spl <- per_nme_spl[match(df$brand, per_nme_spl$brand), ]
stopifnot(all(per_nme_spl$brand == df$brand))

# Bootstrap A: 26-NME drug-level cluster bootstrap (equal-weight originator vs within-cohort copy-weighted SPLs)
boot_orig_rate <- numeric(B_boot)
boot_within_cw <- numeric(B_boot)
boot_within_diff <- numeric(B_boot)
for (b in seq_len(B_boot)) {
  ii <- sample.int(nrow(df), nrow(df), replace = TRUE)
  r_orig <- mean(orig_bw_vec[ii])
  r_cw   <- sum(per_nme_spl$spl_bw[ii]) / sum(per_nme_spl$spl_total[ii])
  boot_orig_rate[b] <- r_orig
  boot_within_cw[b] <- r_cw
  boot_within_diff[b] <- r_cw - r_orig
}
obs_within_cw <- sum(per_nme_spl$spl_bw) / sum(per_nme_spl$spl_total)
obs_orig_rate <- mean(orig_bw_vec)
p_within_boot <- min(1.0, 2 * min(mean(boot_within_diff >= 0), mean(boot_within_diff <= 0)))

# Partition the 82 openFDA generic_name facets (426/914 = 46.6% raw SPL coverage) STRICTLY into:
#   - overlapping cohort active-moiety facets (excluded from non-cohort comparator!)
#   - strictly disjoint non-cohort breast-cancer substance clusters (n = 53, 342 SPLs, 196 BW)
tot_df <- gen_clusters$total_facets
bw_map <- setNames(gen_clusters$bw_facets$count, gen_clusters$bw_facets$term)
tot_df$bw_count <- ifelse(tot_df$term %in% names(bw_map), as.numeric(bw_map[tot_df$term]), 0)
inns_upper <- toupper(trimws(df$inn))
first_tokens <- vapply(strsplit(inns_upper, " "), function(v) v[1], character(1))

is_overlap_facet <- vapply(toupper(trimws(tot_df$term)), function(tm) {
  any(vapply(seq_along(inns_upper), function(k) {
    inn <- inns_upper[k]
    tok <- first_tokens[k]
    (tm == inn) || grepl(inn, tm, fixed = TRUE) || grepl(tm, inn, fixed = TRUE) ||
      (nchar(tok) >= 6 && grepl(tok, tm, fixed = TRUE))
  }, logical(1)))
}, logical(1))

disjoint_df <- tot_df[!is_overlap_facet, ]
overlap_df  <- tot_df[is_overlap_facet, ]

n_disjoint <- nrow(disjoint_df)
obs_disjoint_tot <- sum(disjoint_df$count)
obs_disjoint_bw  <- sum(disjoint_df$bw_count)
obs_disjoint_rate <- obs_disjoint_bw / obs_disjoint_tot

# Valid DISJOINT two-sample cluster bootstrap (26 originator cohort drugs vs 53 strictly non-cohort substance clusters)
# Evaluates BOTH copy-weighted SPL prevalence (196/342) AND equal-weight / single-SPL-per-substance prevalence (29/53)
disjoint_df$bw_rate <- disjoint_df$bw_count / disjoint_df$count
disjoint_df$any_bw  <- ifelse(disjoint_df$bw_count > 0, 1L, 0L)
obs_disjoint_eq_rate <- mean(disjoint_df$bw_rate)
n_disjoint_any_bw <- sum(disjoint_df$any_bw)
n_disjoint_mixed_bw <- sum(disjoint_df$bw_rate > 0 & disjoint_df$bw_rate < 1)

boot_disjoint_rate <- numeric(B_boot)
boot_disjoint_diff <- numeric(B_boot)
boot_disjoint_eq_rate <- numeric(B_boot)
boot_disjoint_eq_diff <- numeric(B_boot)
for (b in seq_len(B_boot)) {
  jj <- sample.int(n_disjoint, n_disjoint, replace = TRUE)
  r_non <- sum(disjoint_df$bw_count[jj]) / sum(disjoint_df$count[jj])
  r_non_eq <- mean(disjoint_df$bw_rate[jj])
  boot_disjoint_rate[b] <- r_non
  boot_disjoint_diff[b] <- r_non - boot_orig_rate[b]
  boot_disjoint_eq_rate[b] <- r_non_eq
  boot_disjoint_eq_diff[b] <- r_non_eq - boot_orig_rate[b]
}
p_disjoint_vs_orig <- min(1.0, 2 * min(mean(boot_disjoint_diff >= 0), mean(boot_disjoint_diff <= 0)))
p_disjoint_eq_vs_orig <- min(1.0, 2 * min(mean(boot_disjoint_eq_diff >= 0), mean(boot_disjoint_eq_diff <= 0)))
ft_single_spl_sub <- fisher.test(matrix(c(n_orig_bw, nrow(df) - n_orig_bw,
                                          n_disjoint_any_bw, n_disjoint - n_disjoint_any_bw), nrow = 2, byrow = TRUE))

raw_corpus_rate <- 547 / 914
boot_raw_minus_orig <- raw_corpus_rate - boot_orig_rate
p_raw_vs_orig_boot <- min(1.0, 2 * min(mean(boot_raw_minus_orig >= 0), mean(boot_raw_minus_orig <= 0)))

spl_cluster_bootstrap <- list(
  bootstrap_replicates = B_boot,
  seed = 20261225L,
  originator_26_nmes = list(
    bw_n = as.integer(n_orig_bw),
    total_n = as.integer(nrow(df)),
    pct = orig_wilson$pct,
    wilson_ci_lo_pct = orig_wilson$ci_lo_pct,
    wilson_ci_hi_pct = orig_wilson$ci_hi_pct,
    cluster_boot_ci_lo_pct = round(100 * as.numeric(quantile(boot_orig_rate, 0.025)), 2),
    cluster_boot_ci_hi_pct = round(100 * as.numeric(quantile(boot_orig_rate, 0.975)), 2)
  ),
  within_26_nmes_copy_weighted = list(
    spl_bw_n = as.integer(sum(per_nme_spl$spl_bw)),
    spl_total_n = as.integer(sum(per_nme_spl$spl_total)),
    pct = round(100 * obs_within_cw, 2),
    cluster_boot_ci_lo_pct = round(100 * as.numeric(quantile(boot_within_cw, 0.025)), 2),
    cluster_boot_ci_hi_pct = round(100 * as.numeric(quantile(boot_within_cw, 0.975)), 2),
    diff_vs_orig_pp = round(100 * (obs_within_cw - obs_orig_rate), 2),
    diff_ci_lo_pp = round(100 * as.numeric(quantile(boot_within_diff, 0.025)), 2),
    diff_ci_hi_pp = round(100 * as.numeric(quantile(boot_within_diff, 0.975)), 2),
    cluster_boot_p = round(p_within_boot, 4)
  ),
  raw_openfda_breast_corpus = list(
    spl_bw_n = 547L,
    spl_total_n = 914L,
    pct = round(100 * raw_corpus_rate, 2),
    indexed_82_facets_spl_total = as.integer(sum(tot_df$count)),
    indexed_82_facets_coverage_pct = round(100 * sum(tot_df$count) / 914, 1),
    unindexed_raw_spls = as.integer(914L - sum(tot_df$count)),
    raw_difference_pp = round(100 * (raw_corpus_rate - obs_orig_rate), 2),
    boot_diff_ci_lo_pp = round(100 * as.numeric(quantile(boot_raw_minus_orig, 0.025)), 2),
    boot_diff_ci_hi_pp = round(100 * as.numeric(quantile(boot_raw_minus_orig, 0.975)), 2),
    boot_vs_fixed_corpus_p = round(p_raw_vs_orig_boot, 4)
  ),
  disjoint_non_cohort_substance_clusters = list(
    n_clusters_disjoint = as.integer(n_disjoint),
    n_clusters_overlapping_excluded = as.integer(nrow(overlap_df)),
    spl_bw_n = as.integer(obs_disjoint_bw),
    spl_total_n = as.integer(obs_disjoint_tot),
    pct = round(100 * obs_disjoint_rate, 2),
    cluster_boot_ci_lo_pct = round(100 * as.numeric(quantile(boot_disjoint_rate, 0.025)), 2),
    cluster_boot_ci_hi_pct = round(100 * as.numeric(quantile(boot_disjoint_rate, 0.975)), 2),
    diff_vs_orig_pp = round(100 * (obs_disjoint_rate - obs_orig_rate), 2),
    diff_ci_lo_pp = round(100 * as.numeric(quantile(boot_disjoint_diff, 0.025)), 2),
    diff_ci_hi_pp = round(100 * as.numeric(quantile(boot_disjoint_diff, 0.975)), 2),
    disjoint_two_sample_cluster_boot_p = round(p_disjoint_vs_orig, 4)
  ),
  disjoint_non_cohort_equal_weight_53 = list(
    n_clusters_disjoint = as.integer(n_disjoint),
    n_substances_with_bw = as.integer(n_disjoint_any_bw),
    n_mixed_within_cluster = as.integer(n_disjoint_mixed_bw),
    equal_weight_mean_pct = round(100 * obs_disjoint_eq_rate, 2),
    single_spl_per_substance_pct = round(100 * n_disjoint_any_bw / n_disjoint, 2),
    cluster_boot_ci_lo_pct = round(100 * as.numeric(quantile(boot_disjoint_eq_rate, 0.025)), 2),
    cluster_boot_ci_hi_pct = round(100 * as.numeric(quantile(boot_disjoint_eq_rate, 0.975)), 2),
    diff_vs_orig_pp = round(100 * (obs_disjoint_eq_rate - obs_orig_rate), 2),
    diff_ci_lo_pp = round(100 * as.numeric(quantile(boot_disjoint_eq_diff, 0.025)), 2),
    diff_ci_hi_pp = round(100 * as.numeric(quantile(boot_disjoint_eq_diff, 0.975)), 2),
    two_sample_boot_p = round(p_disjoint_eq_vs_orig, 4),
    exact_fisher_p = round(safe_num(ft_single_spl_sub$p.value), 4)
  )
)

# ==============================================================================
# 2B. DAILYMED VS EMA SMPC REVISION VELOCITY (RAW, AGE-PARTIAL, & ANNUALIZED)
# ==============================================================================
d24_rev <- df[df$ema_authorized == 1, ]
censor_dt_rev <- as.Date("2026-12-13")
d24_rev$us_age_yr <- as.numeric(censor_dt_rev - as.Date(d24_rev$fda_orig_date)) / 365.25
d24_rev$eu_age_yr <- as.numeric(censor_dt_rev - as.Date(d24_rev$ema_ma_date)) / 365.25
d24_rev$us_ver_per_yr <- d24_rev$dailymed_n_versions / d24_rev$us_age_yr
d24_rev$eu_rev_per_yr <- d24_rev$ema_revision_num / d24_rev$eu_age_yr

sp_rev_raw  <- suppressWarnings(cor.test(d24_rev$dailymed_n_versions, d24_rev$ema_revision_num, method = "spearman", exact = FALSE))
sp_rev_rate <- suppressWarnings(cor.test(d24_rev$us_ver_per_yr, d24_rev$eu_rev_per_yr, method = "spearman", exact = FALSE))

# Partial Spearman correlation controlling for US initial approval age (k=1) and both US & EU approval ages (k=2)
partial_spearman <- function(x, y, Z) {
  rx <- rank(x); ry <- rank(y)
  rZ <- apply(as.matrix(Z), 2, rank)
  ex <- resid(lm(rx ~ rZ))
  ey <- resid(lm(ry ~ rZ))
  r  <- cor(ex, ey)
  df_p <- length(x) - 2L - ncol(rZ)
  t_val <- r * sqrt(df_p / max(1e-12, 1 - r^2))
  p_val <- 2 * pt(-abs(t_val), df = df_p)
  list(rho = round(as.numeric(r), 4), df = as.integer(df_p), p = safe_num(p_val))
}
ps_us_age   <- partial_spearman(d24_rev$dailymed_n_versions, d24_rev$ema_revision_num, d24_rev$us_age_yr)
ps_both_age <- partial_spearman(d24_rev$dailymed_n_versions, d24_rev$ema_revision_num, cbind(d24_rev$us_age_yr, d24_rev$eu_age_yr))

label_revision_velocity_sens <- list(
  n_ema_coauth = as.integer(nrow(d24_rev)),
  raw_spearman_rho = round(as.numeric(sp_rev_raw$estimate), 4),
  raw_spearman_p = safe_num(sp_rev_raw$p.value),
  partial_spearman_adj_us_age = ps_us_age,
  partial_spearman_adj_us_eu_age = ps_both_age,
  annualized_rate_spearman_rho = round(as.numeric(sp_rev_rate$estimate), 4),
  annualized_rate_spearman_p = safe_num(sp_rev_rate$p.value),
  median_us_versions_per_yr = round(median(d24_rev$us_ver_per_yr), 2),
  iqr_us_versions_per_yr = round(as.numeric(quantile(d24_rev$us_ver_per_yr, c(0.25, 0.75))), 2),
  median_eu_revisions_per_yr = round(median(d24_rev$eu_rev_per_yr), 2),
  iqr_eu_revisions_per_yr = round(as.numeric(quantile(d24_rev$eu_rev_per_yr, c(0.25, 0.75))), 2)
)

# ==============================================================================
# 3. FDA LABELING VS ADMINISTRATIVE CMC NEGATIVE CONTROL COX PH (ZERO pmax!)
# ==============================================================================
stopifnot(all(df$fda_time_to_first_lab_days > 0))
stopifnot(all(df$fda_time_to_first_cmc_days > 0))

df$is_accel    <- ifelse(df$initial_bc_pathway == "Accelerated", 1, 0)
df$is_priority <- ifelse(df$fda_orig_priority == "PRIORITY", 1, 0)
df$is_modern   <- ifelse(df$era == "2016-2025", 1, 0)
df$is_biologic <- ifelse(df$modality == "Biologic/mAb/ADC", 1, 0)

cox_lab_uni_acc <- coxph(Surv(fda_time_to_first_lab_days / 365.25, fda_has_lab_suppl) ~ is_accel, data = df)
cox_lab_uni_pri <- coxph(Surv(fda_time_to_first_lab_days / 365.25, fda_has_lab_suppl) ~ is_priority, data = df)
cox_lab_mv      <- coxph(Surv(fda_time_to_first_lab_days / 365.25, fda_has_lab_suppl) ~ is_priority + is_modern + is_biologic, data = df)
cox_lab_mv_acc  <- coxph(Surv(fda_time_to_first_lab_days / 365.25, fda_has_lab_suppl) ~ is_accel + is_modern + is_biologic, data = df)
cox_lab_mv_acc_era <- coxph(Surv(fda_time_to_first_lab_days / 365.25, fda_has_lab_suppl) ~ is_accel + is_modern, data = df)
cox_lab_reg     <- coxph(Surv(fda_time_to_first_lab_days / 365.25, fda_has_lab_suppl) ~ is_priority + is_modern, data = df[df$is_accel == 0, ])
cox_lab_bf      <- coxph(Surv(fda_time_to_first_lab_days / 365.25, fda_has_lab_suppl) ~ is_priority + is_modern, data = df[df$is_breast_first == 1, ])

cox_cmc_uni_pri <- coxph(Surv(fda_time_to_first_cmc_days / 365.25, fda_has_cmc_suppl) ~ is_priority, data = df)
cox_cmc_mv      <- coxph(Surv(fda_time_to_first_cmc_days / 365.25, fda_has_cmc_suppl) ~ is_priority + is_modern + is_biologic, data = df)

km_lab <- survfit(Surv(fda_time_to_first_lab_days / 365.25, fda_has_lab_suppl) ~ 1, data = df)
km_cmc <- survfit(Surv(fda_time_to_first_cmc_days / 365.25, fda_has_cmc_suppl) ~ 1, data = df)

lab_cmc_df <- data.frame(
  drug = rep(df$brand, 2),
  is_bf = rep(df$is_breast_first, 2),
  time = c(df$fda_time_to_first_lab_days / 365.25, df$fda_time_to_first_cmc_days / 365.25),
  event = c(df$fda_has_lab_suppl, df$fda_has_cmc_suppl),
  is_labeling = c(rep(1, nrow(df)), rep(0, nrow(df)))
)
cox_lab_vs_cmc_clust    <- coxph(Surv(time, event) ~ is_labeling, data = lab_cmc_df, cluster = drug)
cox_lab_vs_cmc_clust_bf <- coxph(Surv(time, event) ~ is_labeling, data = lab_cmc_df[lab_cmc_df$is_bf == 1, ], cluster = drug)
lr_strat_lab_cmc        <- survdiff(Surv(time, event) ~ is_labeling + strata(drug), data = lab_cmc_df)

# ==============================================================================
# 4. DATED LABEL-CLAUSE RESTRICTIVENESS SYMMETRY (ACTIVE n=22 vs EVER n=24)
# ==============================================================================
disc_active22 <- disc[disc$ema_authorized == 1 & disc$fda_bc_revoked == 0, ]
disc_ever24   <- disc[disc$ema_authorized == 1, ]
stopifnot(nrow(disc_active22) == 22, nrow(disc_ever24) == 24)

run_mc <- function(sub_d) {
  ne <- sum(sub_d$ema_more_restrictive == 1, na.rm = TRUE)
  nf <- sum(sub_d$fda_more_restrictive == 1, na.rm = TRUE)
  p  <- if ((ne + nf) > 0) binom.test(ne, ne + nf, p = 0.5)$p.value else 1.0
  list(n_denom = as.integer(nrow(sub_d)), n_ema_stricter = as.integer(ne), n_fda_stricter = as.integer(nf), exact_p = safe_num(p))
}

mc_b1_active22 <- run_mc(disc_active22[disc_active22$tier_b1_synchronous_clause == 1, ])
# Core biomarker/prior-line sensitivity excluding sex-wording-only CDK4/6 splits (KISQALI, IBRANCE)
mc_b1_core_excl_sex <- run_mc(disc_active22[disc_active22$tier_b1_synchronous_clause == 1 & !(disc_active22$brand %in% c("KISQALI", "IBRANCE")), ])
mc_all_active22 <- run_mc(disc_active22)
mc_ever24 <- run_mc(disc_ever24)

# ==============================================================================
# 5. STRICT-DATE PURIFIED POSTMARKETING COMPETING-RISK AUDIT (ZERO CENSOR_DATE EVENTS!)
# ==============================================================================
pmr_prim <- pmr[pmr$cohort_inclusion_status == "Initiated_StrictCD", ]
stopifnot(nrow(pmr_prim) > 450)
stopifnot(all(pmr_prim$strict_followup_days > 0))
stopifnot(all(pmr_prim$status != "WITHDRAWN"))
stopifnot(all(pmr_prim$event_date_used_censor_fallback == 0))

cif_at_t <- function(ci_obj, times = c(2, 3, 5, 7)) {
  tp <- timepoints(ci_obj, times = times)
  est <- tp$est; var <- tp$var
  res <- list()
  for (rn in rownames(est)) {
    row_list <- list()
    for (j in seq_along(times)) {
      v <- est[rn, j]; se <- sqrt(var[rn, j])
      row_list[[paste0("yr_", times[j])]] <- list(
        cif = safe_num(round(v, 4)),
        pct = safe_num(round(100 * v, 2)),
        ci_lo_pct = safe_num(round(100 * max(0, v - 1.96 * se), 2)),
        ci_hi_pct = safe_num(round(100 * min(1, v + 1.96 * se), 2))
      )
    }
    res[[rn]] <- row_list
  }
  res
}

extract_crr <- function(fit) {
  sm <- summary(fit)
  out <- list(n = as.integer(fit$n), loglik = safe_num(fit$loglik), terms = list())
  for (rn in rownames(sm$coef)) {
    out$terms[[rn]] <- list(
      shr = safe_num(sm$coef[rn, "exp(coef)"]),
      ci_lo = safe_num(sm$conf.int[rn, "2.5%"]),
      ci_hi = safe_num(sm$conf.int[rn, "97.5%"]),
      p = safe_num(sm$coef[rn, "p-value"]),
      z = safe_num(sm$coef[rn, "z"])
    )
  }
  out
}

prep_pmr_covs <- function(d) {
  d$cat_confirmatory <- ifelse(d$study_category == "Confirmatory_Phase3", 1, 0)
  d$cat_safety       <- ifelse(d$study_category == "Phase4_Safety_PV", 1, 0)
  d$cat_pk           <- ifelse(d$study_category == "Clinical_Pharm_PK", 1, 0)
  d$cat_asian        <- ifelse(d$study_category == "EastAsian_Bridging", 1, 0)
  d$is_accel         <- ifelse(d$initial_bc_pathway == "Accelerated", 1, 0)
  d$is_modern_study  <- ifelse(d$start_year >= 2016, 1, 0)
  d$is_originator_sp <- d$is_originator_sponsor
  d
}

pmr_prim <- prep_pmr_covs(pmr_prim)

ci_overall <- cuminc(ftime = pmr_prim$strict_followup_years, fstatus = pmr_prim$strict_cr_status)
ci_by_cat  <- cuminc(ftime = pmr_prim$strict_followup_years, fstatus = pmr_prim$strict_cr_status, group = pmr_prim$study_category)
ci_by_path <- cuminc(ftime = pmr_prim$strict_followup_years, fstatus = pmr_prim$strict_cr_status, group = pmr_prim$initial_bc_pathway)

cov_cols_comp <- c("cat_confirmatory", "cat_safety", "cat_pk", "cat_asian", "is_accel", "is_modern_study", "is_originator_sp")
crr_comp <- crr(ftime = pmr_prim$strict_followup_years, fstatus = pmr_prim$strict_cr_status,
                cov1 = as.matrix(pmr_prim[, cov_cols_comp]), failcode = 1, cencode = 0)

cov_cols_term <- cov_cols_comp
if (sum(pmr_prim$strict_cr_status == 2 & pmr_prim$cat_pk == 1) == 0) cov_cols_term <- setdiff(cov_cols_term, "cat_pk")
if (sum(pmr_prim$strict_cr_status == 2 & pmr_prim$cat_asian == 1) == 0) cov_cols_term <- setdiff(cov_cols_term, "cat_asian")
crr_term <- crr(ftime = pmr_prim$strict_followup_years, fstatus = pmr_prim$strict_cr_status,
                cov1 = as.matrix(pmr_prim[, cov_cols_term]), failcode = 2, cencode = 0)

# Sensitivity: Termination Fine-Gray EXCLUDING East-Asian Bridging (clean pure Phase I/II reference!)
pmr_no_asian <- pmr_prim[pmr_prim$cat_asian == 0, ]
cov_cols_term_no_asian <- setdiff(cov_cols_term, "cat_asian")
crr_term_no_asian <- crr(ftime = pmr_no_asian$strict_followup_years, fstatus = pmr_no_asian$strict_cr_status,
                         cov1 = as.matrix(pmr_no_asian[, cov_cols_term_no_asian]), failcode = 2, cencode = 0)

# Subgroups & strict-date sensitivities
pmr_reg  <- pmr_prim[pmr_prim$is_accel == 0, ]
crr_comp_reg <- crr(ftime = pmr_reg$strict_followup_years, fstatus = pmr_reg$strict_cr_status,
                    cov1 = as.matrix(pmr_reg[, c("cat_confirmatory", "cat_safety", "cat_pk", "cat_asian", "is_modern_study", "is_originator_sp")]),
                    failcode = 1, cencode = 0)

pmr_orig <- pmr_prim[pmr_prim$is_originator_sp == 1, ]
crr_comp_orig <- crr(ftime = pmr_orig$strict_followup_years, fstatus = pmr_orig$strict_cr_status,
                     cov1 = as.matrix(pmr_orig[, c("cat_confirmatory", "cat_safety", "cat_pk", "cat_asian", "is_accel", "is_modern_study")]),
                     failcode = 1, cencode = 0)

# Sensitivity A: Exclude NOT_YET_RECRUITING
pmr_accrual <- pmr_prim[pmr_prim$status != "NOT_YET_RECRUITING", ]
ci_accrual  <- cuminc(ftime = pmr_accrual$strict_followup_years, fstatus = pmr_accrual$strict_cr_status)
crr_comp_accrual <- crr(ftime = pmr_accrual$strict_followup_years, fstatus = pmr_accrual$strict_cr_status,
                        cov1 = as.matrix(pmr_accrual[, cov_cols_comp]), failcode = 1, cencode = 0)

# Sensitivity B: Retain COMPLETED trials with primary_completion_date (excluding uninitiated WITHDRAWN and rows lacking both CD and PCD)
pmr_pcd <- prep_pmr_covs(pmr[pmr$pcd_sens_cr_status >= 0, ])
stopifnot(all(pmr_pcd$pcd_sens_followup_years > 0))
ci_pcd  <- cuminc(ftime = pmr_pcd$pcd_sens_followup_years, fstatus = pmr_pcd$pcd_sens_cr_status)
crr_comp_pcd <- crr(ftime = pmr_pcd$pcd_sens_followup_years, fstatus = pmr_pcd$pcd_sens_cr_status,
                    cov1 = as.matrix(pmr_pcd[, cov_cols_comp]), failcode = 1, cencode = 0)

# Cause-specific Cox (unclustered + drug-clustered robust SE sensitivity!)
cox_pmr_comp <- coxph(Surv(strict_followup_years, strict_cr_status == 1) ~ cat_confirmatory + cat_safety + cat_pk + cat_asian + is_accel + is_modern_study + is_originator_sp, data = pmr_prim)
cox_pmr_comp_clust <- coxph(Surv(strict_followup_years, strict_cr_status == 1) ~ cat_confirmatory + cat_safety + cat_pk + cat_asian + is_accel + is_modern_study + is_originator_sp, data = pmr_prim, cluster = brand)
cox_pmr_term <- coxph(Surv(strict_followup_years, strict_cr_status == 2) ~ cat_confirmatory + cat_safety + cat_pk + cat_asian + is_accel + is_modern_study + is_originator_sp, data = pmr_prim)
cox_pmr_term_clust <- coxph(Surv(strict_followup_years, strict_cr_status == 2) ~ cat_confirmatory + cat_safety + cat_pk + cat_asian + is_accel + is_modern_study + is_originator_sp, data = pmr_prim, cluster = brand)

# 2,000-Replicate Whole-Drug-Cluster Bootstrap for Fine-Gray Competing Risks (failcode = 1)
# Accounts for within-drug trial correlation (top 8 drugs = 62.1% of trials)
unique_brands <- sort(unique(pmr_prim$brand))
n_drug_clusters <- length(unique_brands)
brand_rows <- split(seq_len(nrow(pmr_prim)), pmr_prim$brand)
B_fg <- 2000L
set.seed(20261229)
fg_boot_mat <- matrix(NA_real_, nrow = B_fg, ncol = length(cov_cols_comp))
colnames(fg_boot_mat) <- cov_cols_comp
for (b in seq_len(B_fg)) {
  samp_b <- sample(unique_brands, n_drug_clusters, replace = TRUE)
  idx_b  <- unlist(brand_rows[samp_b], use.names = FALSE)
  db     <- pmr_prim[idx_b, ]
  # Require variation in every covariate and at least 1 event per domain indicator
  X_b <- as.matrix(db[, cov_cols_comp])
  if (any(colSums(X_b == 1) == 0) || any(colSums(X_b[db$strict_cr_status == 1, , drop = FALSE] == 1) == 0)) next
  fit_b <- tryCatch(
    suppressWarnings(crr(ftime = db$strict_followup_years, fstatus = db$strict_cr_status,
                         cov1 = X_b, failcode = 1, cencode = 0)),
    error = function(e) NULL
  )
  if (!is.null(fit_b) && isTRUE(fit_b$converged) && all(is.finite(fit_b$coef)) && all(abs(fit_b$coef) < 15)) {
    fg_boot_mat[b, ] <- fit_b$coef
  }
}
valid_b <- complete.cases(fg_boot_mat)
fg_boot_valid <- fg_boot_mat[valid_b, , drop = FALSE]
n_fg_boot_converged <- nrow(fg_boot_valid)

summarize_fg_boot <- function(point_coefs, boot_mat, n_conv, n_clust) {
  terms_out <- list()
  for (cn in names(point_coefs)) {
    bvec <- boot_mat[, cn]
    b_se <- sd(bvec)
    pt_b <- as.numeric(point_coefs[cn])
    terms_out[[cn]] <- list(
      shr = safe_num(exp(pt_b)),
      boot_ci_lo = safe_num(exp(as.numeric(quantile(bvec, 0.025)))),
      boot_ci_hi = safe_num(exp(as.numeric(quantile(bvec, 0.975)))),
      boot_se_log = safe_num(b_se),
      boot_wald_p = safe_num(2 * pnorm(-abs(pt_b / b_se))),
      boot_pct_p = safe_num(min(1.0, 2 * min(mean(bvec >= 0), mean(bvec <= 0))))
    )
  }
  list(
    n_replicates_requested = as.integer(B_fg),
    n_replicates_converged = as.integer(n_conv),
    n_drug_clusters = as.integer(n_clust),
    seed = 20261229L,
    terms = terms_out
  )
}

fg_boot_summary <- summarize_fg_boot(crr_comp$coef, fg_boot_valid, n_fg_boot_converged, n_drug_clusters)

# Exact algebraic transform of the SAME 2,000 drug-cluster bootstrap replicates to Confirmatory Phase III reference:
# log_sHR(k vs Ph3) = beta_k - beta_confirmatory; log_sHR(Ph12 vs Ph3) = -beta_confirmatory
fg_boot_ref_ph3_mat <- cbind(
  cat_ph12   = -fg_boot_valid[, "cat_confirmatory"],
  cat_safety =  fg_boot_valid[, "cat_safety"] - fg_boot_valid[, "cat_confirmatory"],
  cat_pk     =  fg_boot_valid[, "cat_pk"]     - fg_boot_valid[, "cat_confirmatory"],
  cat_asian  =  fg_boot_valid[, "cat_asian"]  - fg_boot_valid[, "cat_confirmatory"],
  is_accel   =  fg_boot_valid[, "is_accel"],
  is_modern_study  = fg_boot_valid[, "is_modern_study"],
  is_originator_sp = fg_boot_valid[, "is_originator_sp"]
)
pt_ref_ph3 <- c(
  cat_ph12   = -crr_comp$coef["cat_confirmatory"],
  cat_safety =  crr_comp$coef["cat_safety"] - crr_comp$coef["cat_confirmatory"],
  cat_pk     =  crr_comp$coef["cat_pk"]     - crr_comp$coef["cat_confirmatory"],
  cat_asian  =  crr_comp$coef["cat_asian"]  - crr_comp$coef["cat_confirmatory"],
  is_accel   =  crr_comp$coef["is_accel"],
  is_modern_study  = crr_comp$coef["is_modern_study"],
  is_originator_sp = crr_comp$coef["is_originator_sp"]
)
names(pt_ref_ph3) <- colnames(fg_boot_ref_ph3_mat)
fg_boot_ref_ph3_summary <- summarize_fg_boot(pt_ref_ph3, fg_boot_ref_ph3_mat, n_fg_boot_converged, n_drug_clusters)

# Sensitivity C: Explicit Phase 4 Sensitivity (verify 16/16 primary Phase4_Safety_PV are explicit PHASE4 + reclassify 1 PHASE4 PK trial -> n=17)
is_expl_ph4 <- grepl("PHASE4", as.character(pmr_prim$phases))
n_ph4_pv_total <- sum(pmr_prim$study_category == "Phase4_Safety_PV")
n_ph4_pv_expl  <- sum(pmr_prim$study_category == "Phase4_Safety_PV" & is_expl_ph4)
pmr_expl_ph4 <- pmr_prim
pmr_expl_ph4$study_category_expl <- ifelse(is_expl_ph4, "Explicit_Phase4", pmr_expl_ph4$study_category)
pmr_expl_ph4$cat_safety_expl <- ifelse(pmr_expl_ph4$study_category_expl == "Explicit_Phase4", 1, 0)
pmr_expl_ph4$cat_pk_expl     <- ifelse(pmr_expl_ph4$study_category_expl == "Clinical_Pharm_PK", 1, 0)
ci_expl_ph4 <- cuminc(ftime = pmr_expl_ph4$strict_followup_years, fstatus = pmr_expl_ph4$strict_cr_status,
                      group = pmr_expl_ph4$study_category_expl)
crr_comp_expl_ph4 <- crr(
  ftime = pmr_expl_ph4$strict_followup_years, fstatus = pmr_expl_ph4$strict_cr_status,
  cov1 = as.matrix(pmr_expl_ph4[, c("cat_confirmatory", "cat_safety_expl", "cat_pk_expl", "cat_asian", "is_accel", "is_modern_study", "is_originator_sp")]),
  failcode = 1, cencode = 0
)
sens_explicit_ph4 <- list(
  primary_phase4_safety_total = as.integer(n_ph4_pv_total),
  primary_phase4_safety_explicit_tag_n = as.integer(n_ph4_pv_expl),
  all_explicit_phase4_n = as.integer(sum(is_expl_ph4)),
  reclassified_from_pk_n = as.integer(sum(is_expl_ph4 & pmr_prim$study_category == "Clinical_Pharm_PK")),
  cif_explicit_phase4_5yr_comp_pct = cif_at_t(ci_expl_ph4, c(5))$`Explicit_Phase4 1`$yr_5$pct,
  cif_explicit_phase4_5yr_term_pct = cif_at_t(ci_expl_ph4, c(5))$`Explicit_Phase4 2`$yr_5$pct,
  fine_gray_completed = extract_crr(crr_comp_expl_ph4)
)

# Direct Fine-Gray contrasts with Confirmatory Phase III as reference & Fine-Gray proportionality check (cov2 * log(t+0.1))
X_pmr_mat <- as.matrix(pmr_prim[, cov_cols_comp])
X_ref_ph3 <- cbind(
  cat_ph12   = ifelse(pmr_prim$study_category == "Phase1_2_Signal_Expansion", 1, 0),
  cat_safety = pmr_prim$cat_safety,
  cat_pk     = pmr_prim$cat_pk,
  cat_asian  = pmr_prim$cat_asian,
  is_accel   = pmr_prim$is_accel,
  is_modern_study = pmr_prim$is_modern_study,
  is_originator_sp = pmr_prim$is_originator_sp
)
crr_comp_ref_ph3 <- crr(ftime = pmr_prim$strict_followup_years, fstatus = pmr_prim$strict_cr_status,
                        cov1 = X_ref_ph3, failcode = 1, cencode = 0)

fg_ph_logt <- list()
for (col_nm in colnames(X_pmr_mat)) {
  fg_tv <- crr(ftime = pmr_prim$strict_followup_years, fstatus = pmr_prim$strict_cr_status,
               cov1 = X_pmr_mat, cov2 = X_pmr_mat[, col_nm, drop = FALSE],
               tf = function(t) log(t + 0.1), failcode = 1, cencode = 0)
  stv <- summary(fg_tv)$coef
  rn <- tail(rownames(stv), 1)
  fg_ph_logt[[col_nm]] <- list(
    coef = safe_num(stv[rn, "coef"]),
    p = safe_num(stv[rn, "p-value"])
  )
}

# ==============================================================================
# 6. CLINICALTRIALS.GOV RESULTS POSTING TRANSPARENCY (EVENTUAL + TIMELY <=365d!)
#    WITH DRUG-CLUSTERED ROBUST SEs (sandwich::vcovCL) & STRICT-CD 365d SENSITIVITY
# ==============================================================================
run_cfr42 <- function(sub_df, lag_col = "results_lag_days") {
  lag_vals <- suppressWarnings(as.numeric(sub_df[[lag_col]]))
  sub_df$posted_le_365 <- ifelse(sub_df$has_results == 1 & !is.na(lag_vals) & lag_vals <= 365, 1, 0)
  sub_df$posted_gt_365 <- ifelse(sub_df$has_results == 1 & !is.na(lag_vals) & lag_vals > 365, 1, 0)
  posted_lags <- lag_vals[sub_df$has_results == 1 & !is.na(lag_vals)]

  el_ph1  <- sub_df[sub_df$phase_tier == "Phase1_FDAAA_Exempt", ]
  el_ph24 <- sub_df[sub_df$phase_tier == "Phase2_4_FDAAA_Covered", ]
  us_ph1  <- el_ph1[el_ph1$is_us_site == 1, ]
  us_ph24 <- el_ph24[el_ph24$is_us_site == 1, ]

  ft_ph1_vs_ph24  <- fisher.test(matrix(c(sum(el_ph1$has_results), nrow(el_ph1) - sum(el_ph1$has_results),
                                          sum(el_ph24$has_results), nrow(el_ph24) - sum(el_ph24$has_results)), nrow = 2, byrow = TRUE))
  ft_us_ph1_vs_24 <- fisher.test(matrix(c(sum(us_ph1$has_results), nrow(us_ph1) - sum(us_ph1$has_results),
                                          sum(us_ph24$has_results), nrow(us_ph24) - sum(us_ph24$has_results)), nrow = 2, byrow = TRUE))

  orig24 <- el_ph24[el_ph24$is_originator_sp == 1, ]; ext24 <- el_ph24[el_ph24$is_originator_sp == 0, ]
  ft_orig_ph24 <- fisher.test(matrix(c(sum(orig24$has_results), nrow(orig24) - sum(orig24$has_results),
                                       sum(ext24$has_results), nrow(ext24) - sum(ext24$has_results)), nrow = 2, byrow = TRUE))
  ft_orig_ph24_timely <- fisher.test(matrix(c(sum(orig24$posted_le_365), nrow(orig24) - sum(orig24$posted_le_365),
                                              sum(ext24$posted_le_365), nrow(ext24) - sum(ext24$posted_le_365)), nrow = 2, byrow = TRUE))

  orig_us24 <- us_ph24[us_ph24$is_originator_sp == 1, ]; ext_us24 <- us_ph24[us_ph24$is_originator_sp == 0, ]
  ft_orig_us24 <- fisher.test(matrix(c(sum(orig_us24$has_results), nrow(orig_us24) - sum(orig_us24$has_results),
                                       sum(ext_us24$has_results), nrow(ext_us24) - sum(ext_us24$has_results)), nrow = 2, byrow = TRUE))
  ft_orig_us24_timely <- fisher.test(matrix(c(sum(orig_us24$posted_le_365), nrow(orig_us24) - sum(orig_us24$posted_le_365),
                                              sum(ext_us24$posted_le_365), nrow(ext_us24) - sum(ext_us24$posted_le_365)), nrow = 2, byrow = TRUE))

  sub_df$is_ph1_exempt <- ifelse(sub_df$phase_tier == "Phase1_FDAAA_Exempt", 1, 0)
  # Explicitly exclude phase = Not Applicable (NCT04736576) from Phase 1 vs Phase 2-4 model (strict n = 207)
  sub_df_ph <- sub_df[sub_df$phase_tier %in% c("Phase1_FDAAA_Exempt", "Phase2_4_FDAAA_Covered"), ]
  glm_all  <- glm(has_results ~ is_ph1_exempt + cat_confirmatory + cat_safety + cat_pk + cat_asian + is_accel + is_modern_study + is_originator_sp,
                  data = sub_df_ph, family = binomial())
  glm_all_incl_na <- glm(has_results ~ is_ph1_exempt + cat_confirmatory + cat_safety + cat_pk + cat_asian + is_accel + is_modern_study + is_originator_sp,
                         data = sub_df, family = binomial())
  glm_ph24 <- glm(has_results ~ cat_confirmatory + cat_safety + cat_asian + is_accel + is_modern_study + is_originator_sp,
                  data = el_ph24, family = binomial())

  # Parsimonious drug-clustered bivariable/low-df logistic regressions for Timely Posting <=365 d (20/208 events)
  glm_timely_ph1      <- glm(posted_le_365 ~ is_ph1_exempt, data = sub_df_ph, family = binomial())
  glm_timely_ph1_orig <- glm(posted_le_365 ~ is_ph1_exempt + is_originator_sp, data = sub_df_ph, family = binomial())
  glm_timely_us_all   <- glm(posted_le_365 ~ is_us_site, data = sub_df, family = binomial())
  glm_timely_ph24_orig <- glm(posted_le_365 ~ is_originator_sp, data = el_ph24, family = binomial())
  glm_timely_ph24_us   <- glm(posted_le_365 ~ is_us_site, data = el_ph24, family = binomial())

  # Follow-up-adjusted & fixed common-horizon (730 d, 1095 d) Phase 2-4 sponsor sensitivities
  censor_dt <- as.Date("2026-12-13")
  ref_dt_24 <- ifelse(el_ph24$primary_completion_date != "", el_ph24$primary_completion_date, el_ph24$completion_date)
  el_ph24$fu_post_pcd_yr <- as.numeric(censor_dt - as.Date(ref_dt_24)) / 365.25
  el_ph24$lag_num <- suppressWarnings(as.numeric(el_ph24[[lag_col]]))
  mw_fu_24 <- wilcox.test(fu_post_pcd_yr ~ is_originator_sp, data = el_ph24)
  glm_ph24_fu <- glm(has_results ~ cat_confirmatory + cat_safety + cat_asian + is_accel + is_modern_study + is_originator_sp + fu_post_pcd_yr,
                     data = el_ph24, family = binomial())
  horizons_out <- list()
  for (H in c(730, 1095)) {
    subH <- el_ph24[el_ph24$fu_post_pcd_yr * 365.25 >= H, ]
    subH$posted_H <- ifelse(subH$has_results == 1 & !is.na(subH$lag_num) & subH$lag_num <= H, 1, 0)
    oH <- subH[subH$is_originator_sp == 1, ]; eH <- subH[subH$is_originator_sp == 0, ]
    ftH <- fisher.test(matrix(c(sum(oH$posted_H), nrow(oH) - sum(oH$posted_H), sum(eH$posted_H), nrow(eH) - sum(eH$posted_H)), nrow = 2, byrow = TRUE))
    horizons_out[[paste0("d", H)]] <- list(
      n = as.integer(nrow(subH)),
      orig_n = as.integer(nrow(oH)), orig_posted = as.integer(sum(oH$posted_H)), orig_pct = round(100 * mean(oH$posted_H), 1),
      ext_n = as.integer(nrow(eH)), ext_posted = as.integer(sum(eH$posted_H)), ext_pct = round(100 * mean(eH$posted_H), 1),
      fisher_p = safe_num(ftH$p.value)
    )
  }

  # Domain-level eventual + timely <=365d breakdown (reconciling cleanly to all 20 timely trials)
  by_cat_post <- list()
  for (cat_nm in sort(unique(sub_df$study_category))) {
    sc <- sub_df[sub_df$study_category == cat_nm, ]
    sc_p1 <- sc[sc$phase_tier == "Phase1_FDAAA_Exempt", ]
    sc_p24 <- sc[sc$phase_tier == "Phase2_4_FDAAA_Covered", ]
    by_cat_post[[cat_nm]] <- list(
      eligible = as.integer(nrow(sc)),
      ever_posted = as.integer(sum(sc$has_results)),
      ever_pct = round(100 * mean(sc$has_results), 1),
      timely_le365 = as.integer(sum(sc$posted_le_365)),
      timely_pct = round(100 * mean(sc$posted_le_365), 1),
      ph1_n = as.integer(nrow(sc_p1)), ph1_ever = as.integer(sum(sc_p1$has_results)), ph1_timely = as.integer(sum(sc_p1$posted_le_365)),
      ph24_n = as.integer(nrow(sc_p24)), ph24_ever = as.integer(sum(sc_p24$has_results)), ph24_timely = as.integer(sum(sc_p24$posted_le_365))
    )
  }

  extract_glm <- function(g, dat) {
    sm <- summary(g)
    ci <- suppressMessages(confint.default(g))
    vc_cl <- tryCatch(vcovCL(g, cluster = dat$brand, type = "HC1"), error = function(e) NULL)
    ct_cl <- if (!is.null(vc_cl)) coeftest(g, vcov. = vc_cl) else NULL
    out <- list()
    for (rn in rownames(sm$coefficients)) {
      if (rn == "(Intercept)") next
      cl_se <- if (!is.null(ct_cl) && rn %in% rownames(ct_cl)) safe_num(ct_cl[rn, "Std. Error"]) else NULL
      cl_p  <- if (!is.null(ct_cl) && rn %in% rownames(ct_cl)) safe_num(ct_cl[rn, "Pr(>|z|)"]) else NULL
      b_hat <- sm$coefficients[rn, "Estimate"]
      out[[rn]] <- list(
        or = safe_num(exp(b_hat)),
        ci_lo = safe_num(exp(ci[rn, 1])),
        ci_hi = safe_num(exp(ci[rn, 2])),
        p = safe_num(sm$coefficients[rn, "Pr(>|z|)"]),
        cluster_ci_lo = if (!is.null(cl_se)) safe_num(exp(b_hat - 1.959964 * cl_se)) else NULL,
        cluster_ci_hi = if (!is.null(cl_se)) safe_num(exp(b_hat + 1.959964 * cl_se)) else NULL,
        cluster_p = cl_p
      )
    }
    out
  }

  list(
    lag_column_used = lag_col,
    n_eligible_all = as.integer(nrow(sub_df)),
    n_posted_all = as.integer(sum(sub_df$has_results)),
    rate_all_pct = round(100 * mean(sub_df$has_results), 1),
    n_timely_le365_all = as.integer(sum(sub_df$posted_le_365)),
    rate_timely_le365_all_pct = round(100 * mean(sub_df$posted_le_365), 1),
    n_late_gt365_all = as.integer(sum(sub_df$posted_gt_365)),
    pct_posted_that_were_late = round(100 * sum(sub_df$posted_gt_365) / max(1, sum(sub_df$has_results)), 1),
    median_posting_lag_days = if (length(posted_lags) > 0) round(median(posted_lags), 1) else NULL,
    n_observational_na = as.integer(sum(sub_df$phase_tier == "Observational_NA")),
    phase1_exempt = list(n = as.integer(nrow(el_ph1)), posted = as.integer(sum(el_ph1$has_results)), pct = round(100 * mean(el_ph1$has_results), 1), timely_le365 = as.integer(sum(el_ph1$posted_le_365)), timely_pct = round(100 * mean(el_ph1$posted_le_365), 1)),
    phase2_4_covered = list(n = as.integer(nrow(el_ph24)), posted = as.integer(sum(el_ph24$has_results)), pct = round(100 * mean(el_ph24$has_results), 1), timely_le365 = as.integer(sum(el_ph24$posted_le_365)), timely_pct = round(100 * mean(el_ph24$posted_le_365), 1)),
    fisher_ph1_vs_ph24 = list(or = safe_num(ft_ph1_vs_ph24$estimate), ci_lo = safe_num(ft_ph1_vs_ph24$conf.int[1]), ci_hi = safe_num(ft_ph1_vs_ph24$conf.int[2]), p = safe_num(ft_ph1_vs_ph24$p.value)),
    us_phase1_exempt = list(n = as.integer(nrow(us_ph1)), posted = as.integer(sum(us_ph1$has_results)), pct = round(100 * mean(us_ph1$has_results), 1), timely_le365 = as.integer(sum(us_ph1$posted_le_365)), timely_pct = round(100 * mean(us_ph1$posted_le_365), 1)),
    us_phase2_4_acts = list(n = as.integer(nrow(us_ph24)), posted = as.integer(sum(us_ph24$has_results)), pct = round(100 * mean(us_ph24$has_results), 1), timely_le365 = as.integer(sum(us_ph24$posted_le_365)), timely_pct = round(100 * mean(us_ph24$posted_le_365), 1)),
    fisher_us_ph1_vs_24 = list(or = safe_num(ft_us_ph1_vs_24$estimate), p = safe_num(ft_us_ph1_vs_24$p.value)),
    ph24_originator = list(n = as.integer(nrow(orig24)), posted = as.integer(sum(orig24$has_results)), pct = round(100 * mean(orig24$has_results), 1), timely_le365 = as.integer(sum(orig24$posted_le_365)), timely_pct = round(100 * mean(orig24$posted_le_365), 1)),
    ph24_external = list(n = as.integer(nrow(ext24)), posted = as.integer(sum(ext24$has_results)), pct = round(100 * mean(ext24$has_results), 1), timely_le365 = as.integer(sum(ext24$posted_le_365)), timely_pct = round(100 * mean(ext24$posted_le_365), 1)),
    fisher_ph24_orig_vs_ext = list(or = safe_num(ft_orig_ph24$estimate), ci_lo = safe_num(ft_orig_ph24$conf.int[1]), ci_hi = safe_num(ft_orig_ph24$conf.int[2]), p = safe_num(ft_orig_ph24$p.value)),
    fisher_ph24_orig_vs_ext_timely = list(or = safe_num(ft_orig_ph24_timely$estimate), p = safe_num(ft_orig_ph24_timely$p.value)),
    us_acts_originator = list(n = as.integer(nrow(orig_us24)), posted = as.integer(sum(orig_us24$has_results)), pct = round(100 * mean(orig_us24$has_results), 1), timely_le365 = as.integer(sum(orig_us24$posted_le_365)), timely_pct = round(100 * mean(orig_us24$posted_le_365), 1)),
    us_acts_external = list(n = as.integer(nrow(ext_us24)), posted = as.integer(sum(ext_us24$has_results)), pct = round(100 * mean(ext_us24$has_results), 1), timely_le365 = as.integer(sum(ext_us24$posted_le_365)), timely_pct = round(100 * mean(ext_us24$posted_le_365), 1)),
    fisher_us_acts_orig_vs_ext = list(or = safe_num(ft_orig_us24$estimate), p = safe_num(ft_orig_us24$p.value)),
    fisher_us_acts_orig_vs_ext_timely = list(or = safe_num(ft_orig_us24_timely$estimate), p = safe_num(ft_orig_us24_timely$p.value)),
    n_glm_all_phase_classified = as.integer(nrow(sub_df_ph)),
    logistic_all_adj_phase1 = extract_glm(glm_all, sub_df_ph),
    logistic_all_adj_phase1_incl_na = extract_glm(glm_all_incl_na, sub_df),
    logistic_ph24_covered = extract_glm(glm_ph24, el_ph24),
    logistic_timely_le365_parsimonious = list(
      ph1_univar_n207 = extract_glm(glm_timely_ph1, sub_df_ph),
      ph1_plus_orig_n207 = extract_glm(glm_timely_ph1_orig, sub_df_ph),
      us_site_univar_all = extract_glm(glm_timely_us_all, sub_df),
      ph24_orig_univar = extract_glm(glm_timely_ph24_orig, el_ph24),
      ph24_us_univar = extract_glm(glm_timely_ph24_us, el_ph24)
    ),
    by_category_posting = by_cat_post,
    ph24_sponsor_common_horizon = list(
      median_fu_orig_yr = round(median(el_ph24$fu_post_pcd_yr[el_ph24$is_originator_sp == 1]), 2),
      median_fu_ext_yr = round(median(el_ph24$fu_post_pcd_yr[el_ph24$is_originator_sp == 0]), 2),
      mw_fu_p = safe_num(mw_fu_24$p.value),
      logistic_ph24_fu_adjusted = extract_glm(glm_ph24_fu, el_ph24),
      fixed_horizons = horizons_out
    )
  )
}

cfr42_pcd_clock <- run_cfr42(pmr_pcd[pmr_pcd$eligible_results_posting == 1, ], lag_col = "results_lag_days")
cfr42_strict_578_pcd_clock <- run_cfr42(pmr_prim[pmr_prim$eligible_results_posting == 1, ], lag_col = "results_lag_days")
cfr42_cd_denom_pcd_clock <- run_cfr42(pmr_prim[pmr_prim$eligible_results_posting_strict_cd == 1, ], lag_col = "results_lag_days")
cfr42_true_cd_clock <- run_cfr42(pmr_prim[pmr_prim$eligible_results_posting_strict_cd == 1, ], lag_col = "results_lag_days_cd")

out <- list(
  r_version = R.version.string,
  version_tag = "2026.12",
  signed_paired_lags = list(
    ema_vs_fda_bc = ema_vs_fda,
    pmda_vs_fda_bc = pmda_vs_fda,
    pmda_vs_ema_bc = pmda_vs_ema,
    pre_fda_share_full26 = list(ema = pre_fda_ema_full, pmda = pre_fda_pmda_full),
    ema_era_compression = list(n_leg = length(ema_leg), med_leg = median(ema_leg), n_mod = length(ema_mod), med_mod = median(ema_mod), p = safe_num(mw_ema_era$p.value), hl_shift_days = round(safe_num(mw_ema_era$estimate), 2)),
    pmda_era_compression = list(n_leg = length(pmda_leg), med_leg = median(pmda_leg), n_mod = length(pmda_mod), med_mod = median(pmda_mod), p = safe_num(mw_pmda_era$p.value), hl_shift_days = round(safe_num(mw_pmda_era$estimate), 2)),
    ema_breast_first_only = ema_bf,
    pmda_breast_first_only = pmda_bf,
    ema_regular_only = ema_reg,
    pmda_regular_only = pmda_reg,
    ema_initial_nme_dates = ema_init,
    pmda_initial_nme_dates = pmda_init
  ),
  cumulative_authorization_unclamped = list(
    ema_censor_date = "2026-12-13",
    pmda_censor_date = "2026-02-19",
    ema = cum_ema,
    pmda = cum_pmda,
    paired_mcnemar_ema_vs_pmda = paired_auth_contrasts
  ),
  spl_cluster_bootstrap = spl_cluster_bootstrap,
  label_revision_velocity_sensitivity = label_revision_velocity_sens,
  cox_labeling_vs_cmc = list(
    labeling_uni_accel = extract_cox(cox_lab_uni_acc),
    labeling_uni_priority = extract_cox(cox_lab_uni_pri),
    labeling_mv_priority = extract_cox(cox_lab_mv),
    labeling_mv_accel = extract_cox(cox_lab_mv_acc),
    labeling_mv_accel_era_only = extract_cox(cox_lab_mv_acc_era),
    labeling_regular_only = extract_cox(cox_lab_reg),
    labeling_breast_first = extract_cox(cox_lab_bf),
    cmc_negctrl_uni_priority = extract_cox(cox_cmc_uni_pri),
    cmc_negctrl_mv = extract_cox(cox_cmc_mv),
    km_labeling_median_yr = safe_num(summary(km_lab)$table["median"]),
    km_cmc_median_yr = safe_num(summary(km_cmc)$table["median"]),
    clustered_cox_lab_vs_cmc = extract_cox(cox_lab_vs_cmc_clust)$terms$is_labeling,
    clustered_cox_lab_vs_cmc_breast_first = extract_cox(cox_lab_vs_cmc_clust_bf)$terms$is_labeling,
    stratified_logrank_lab_vs_cmc_chisq = safe_num(lr_strat_lab_cmc$chisq),
    stratified_logrank_lab_vs_cmc_p = safe_num(1 - pchisq(lr_strat_lab_cmc$chisq, df = 1))
  ),
  mcnemar_dated_label_restrictiveness = list(
    tier_b1_active_22 = mc_b1_active22,
    tier_b1_core_excl_sex_only = mc_b1_core_excl_sex,
    all_active_22 = mc_all_active22,
    all_ever_24 = mc_ever24
  ),
  pmr_competing_risk_strict = list(
    primary_n = as.integer(nrow(pmr_prim)),
    primary_n_completed = as.integer(sum(pmr_prim$strict_cr_status == 1)),
    primary_n_terminated = as.integer(sum(pmr_prim$strict_cr_status == 2)),
    primary_n_censored_ongoing = as.integer(sum(pmr_prim$strict_cr_status == 0)),
    cif_overall = cif_at_t(ci_overall, c(2, 3, 5, 7)),
    cif_by_category = cif_at_t(ci_by_cat, c(2, 3, 5, 7)),
    gray_test_by_category_comp_p = safe_num(ci_by_cat$Tests["1", "pv"]),
    gray_test_by_category_term_p = safe_num(ci_by_cat$Tests["2", "pv"]),
    cif_by_pathway = cif_at_t(ci_by_path, c(2, 3, 5, 7)),
    gray_test_by_pathway_comp_p = safe_num(ci_by_path$Tests["1", "pv"]),
    gray_test_by_pathway_term_p = safe_num(ci_by_path$Tests["2", "pv"]),
    fine_gray_completed = extract_crr(crr_comp),
    fine_gray_completed_drug_cluster_boot_2000 = fg_boot_summary,
    fine_gray_completed_ref_ph3 = extract_crr(crr_comp_ref_ph3),
    fine_gray_completed_ref_ph3_drug_cluster_boot_2000 = fg_boot_ref_ph3_summary,
    fine_gray_proportionality_logt = fg_ph_logt,
    sensitivity_explicit_phase4 = sens_explicit_ph4,
    fine_gray_terminated = extract_crr(crr_term),
    fine_gray_terminated_excl_bridging = extract_crr(crr_term_no_asian),
    fine_gray_completed_regular_only = extract_crr(crr_comp_reg),
    fine_gray_completed_originator_only = extract_crr(crr_comp_orig),
    cox_cs_completed = extract_cox(cox_pmr_comp),
    cox_cs_completed_drug_clustered = extract_cox(cox_pmr_comp_clust),
    cox_cs_terminated = extract_cox(cox_pmr_term),
    cox_cs_terminated_drug_clustered = extract_cox(cox_pmr_term_clust),
    sensitivity_accrual_initiated = list(
      n = as.integer(nrow(pmr_accrual)),
      cif_overall = cif_at_t(ci_accrual, c(2, 3, 5, 7)),
      fine_gray_completed = extract_crr(crr_comp_accrual)
    ),
    sensitivity_pcd_retained = list(
      n = as.integer(nrow(pmr_pcd)),
      cif_overall = cif_at_t(ci_pcd, c(2, 3, 5, 7)),
      fine_gray_completed = extract_crr(crr_comp_pcd)
    ),
    cfr42_transparency = cfr42_pcd_clock,
    cfr42_transparency_strict_578_pcd_clock = cfr42_strict_578_pcd_clock,
    cfr42_transparency_cd_denom_pcd_clock = cfr42_cd_denom_pcd_clock,
    cfr42_transparency_true_cd_clock = cfr42_true_cd_clock,
    cfr42_transparency_strict_cd_clock = cfr42_true_cd_clock
  )
)

writeLines(toJSON(out, auto_unbox = TRUE, pretty = TRUE, digits = 6, null = "null"), file.path(res_dir, "r_b20_exact_stats.json"))
if (!dir.exists(ver_dir)) dir.create(ver_dir, recursive = TRUE)
capture.output(sessionInfo(), file = file.path(ver_dir, "r_session_info.txt"))
cat(sprintf(
  "R verification OK: EMA HL=%+.2fd (exact=%s, p=%.6f), PMDA HL=%+.2fd (exact=%s, p=%.6f), Disjoint53=%+.2fpp (p=%.4f), B1_active=%d:%d (p=%.5f), StrictN=%d (5yr Comp=%.2f%%), 42CFR_PCD=%d/%d (timely<=365d=%d/%d), CD_denom_PCD=%d/%d, True_CD=%d/%d\n",
  ema_vs_fda$hl_median_days, ema_vs_fda$wilcoxon_exact_used, ema_vs_fda$wilcoxon_p,
  pmda_vs_fda$hl_median_days, pmda_vs_fda$wilcoxon_exact_used, pmda_vs_fda$wilcoxon_p,
  spl_cluster_bootstrap$disjoint_non_cohort_substance_clusters$diff_vs_orig_pp,
  spl_cluster_bootstrap$disjoint_non_cohort_substance_clusters$disjoint_two_sample_cluster_boot_p,
  mc_b1_active22$n_ema_stricter, mc_b1_active22$n_fda_stricter, mc_b1_active22$exact_p,
  nrow(pmr_prim), ci_overall_5yr <- out$pmr_competing_risk_strict$cif_overall$`1 1`$yr_5$pct,
  cfr42_pcd_clock$n_posted_all, cfr42_pcd_clock$n_eligible_all,
  cfr42_pcd_clock$n_timely_le365_all, cfr42_pcd_clock$n_eligible_all,
  cfr42_cd_denom_pcd_clock$n_timely_le365_all, cfr42_cd_denom_pcd_clock$n_eligible_all,
  cfr42_true_cd_clock$n_timely_le365_all, cfr42_true_cd_clock$n_eligible_all
))
