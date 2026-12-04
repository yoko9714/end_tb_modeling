
rm(list = ls())

#----------set your directory---------- #
directory <- " "
#----------set your directory---------- #
home <- directory
setwd(home)
dir.create("output/data", recursive = TRUE, showWarnings = FALSE)
dir.create("output/figure", recursive = TRUE, showWarnings = FALSE)
source("model_function_npi.R")


output_whe <- TRUE

# ---- Intervention blocks to simulate (model_base always runs) ----
run_sim_acf <- TRUE
run_sim_acf100 <- TRUE
run_sim_tpt <- TRUE
run_sim_vac <- TRUE
run_sim_combo <- TRUE
# Figure S20: Baseline + B_All1 (monthly ACF detection = 1); uses model_function_acf_permonth.R
run_sim_acf_B_All1 <- TRUE
n_run <- 100
output_name <- "100run"

library(dplyr)

# End TB targets: read locally (not via model_function_npi.R globals)
incidence_target <- read.csv("input/target/incidence")
mortality_target <- read.csv("input/target/mortality")
incidence_2015 <- incidence_target$value[as.numeric(as.character(incidence_target$year)) == 2015][1]
mortality_2015 <- mortality_target$value[as.numeric(as.character(mortality_target$year)) %in% c(2015) ][1]
incidence_2030_target <- incidence_2015 * 0.2
incidence_2035_target <- incidence_2015 * 0.1
incidence_2050_target <- 0.1
mortality_2030_target <- mortality_2015 * 0.1
mortality_2035_target <- mortality_2015 * 0.05

start_time <- proc.time()




oldunfixed <- readRDS("input/parameters.rdata")
newunfixed <- oldunfixed  # fixed parameter set

# acf_detection: array dim c(nyears, 4, 101) = model_time x (snsc, snc, spsc, spc) x model_age
# model_intervention horizon: year 1 = 1950 ... 151 = 2100; ACF active from model year 77 (2026)
# Coverage fraction acf_range scales monthly detection rates in each screening scenario.
acf_range <- 0.2 # primary ACF arm (e.g. 20%)
acf_range_100 <- 1.0
nyears_intervention <- 151L  # matches model_intervention (1950-2100)
acf_year_lo <- 77L
acf_year_hi <- nyears_intervention

build_acf_scenario_para_list <- function(acf_range_val) {
  acf_treatment <- c(0.9, 0.9, 0.9, 0.9)  # snsc, snc, spsc, spc
  ny <- nyears_intervention
  y_acf <- acf_year_lo:acf_year_hi

  # generic / unused template (kept for acf_para_zero treatment reference)
  acf_d0 <- array(0, dim = c(ny, 4L, 101L))
  acf_d0[y_acf, 1:4, ] <- acf_range_val * 0.6 / (12 * 6)
  acf_para_template <- list(
    acf_detection = acf_d0,
    acf_treatment = acf_treatment
  )

  # scenario 1: 所有65+老年人胸片+症状平行筛查
  acf_d <- array(0, dim = c(ny, 4L, 101L))
  acf_d[y_acf, 1:4, 66:101] <- acf_range_val * 0.51 / (12 * 6)
  acf_para_scenario_1 <- list(acf_detection = acf_d, acf_treatment = acf_treatment)

  # scenario 2: 15岁以上一般人群症状筛查
  acf_d <- array(0, dim = c(ny, 4L, 101L))
  v2 <- acf_range_val * c(0, 0.69, 0, 0.69) / (12 * 6)
  acf_d[y_acf, 1, 16:101] <- v2[1]
  acf_d[y_acf, 2, 16:101] <- v2[2]
  acf_d[y_acf, 3, 16:101] <- v2[3]
  acf_d[y_acf, 4, 16:101] <- v2[4]
  acf_para_scenario_2 <- list(acf_detection = acf_d, acf_treatment = acf_treatment)

  # scenario 3: 动员15岁以上一般人群提供痰液，进行痰涂片镜检
  acf_d <- array(0, dim = c(ny, 4L, 101L))
  v3 <- acf_range_val * c(0, 0, 0.05, 0.05) / (12 * 6)
  acf_d[y_acf, 1, 16:101] <- v3[1]
  acf_d[y_acf, 2, 16:101] <- v3[2]
  acf_d[y_acf, 3, 16:101] <- v3[3]
  acf_d[y_acf, 4, 16:101] <- v3[4]
  acf_para_scenario_3 <- list(acf_detection = acf_d, acf_treatment = acf_treatment)

  # scenario 4: 对15岁以上人群进行痰Xpert MTB/RIF筛查
  acf_d <- array(0, dim = c(ny, 4L, 101L))
  v4 <- acf_range_val * c(0.41, 0.41, 0.67, 0.67) / (12 * 6)
  acf_d[y_acf, 1, 16:101] <- v4[1]
  acf_d[y_acf, 2, 16:101] <- v4[2]
  acf_d[y_acf, 3, 16:101] <- v4[3]
  acf_d[y_acf, 4, 16:101] <- v4[4]
  acf_para_scenario_4 <- list(acf_detection = acf_d, acf_treatment = acf_treatment)

  # scenario 5: 使用计算机辅助读片对15岁以上人群进行胸片筛查
  acf_d <- array(0, dim = c(ny, 4L, 101L))
  v5 <- acf_range_val * c(0.64, 0.64, 0.83, 0.83) / (12 * 6)
  acf_d[y_acf, 1, 16:101] <- v5[1]
  acf_d[y_acf, 2, 16:101] <- v5[2]
  acf_d[y_acf, 3, 16:101] <- v5[3]
  acf_d[y_acf, 4, 16:101] <- v5[4]
  acf_para_scenario_5 <- list(acf_detection = acf_d, acf_treatment = acf_treatment)

  # scenario 6: 采用舌拭子结核核酸检测对15岁以上人群进行筛查
  acf_d <- array(0, dim = c(ny, 4L, 101L))
  v6 <- acf_range_val * c(0.20, 0.37, 0.20, 0.37) / (12 * 6)
  acf_d[y_acf, 1, 16:101] <- v6[1]
  acf_d[y_acf, 2, 16:101] <- v6[2]
  acf_d[y_acf, 3, 16:101] <- v6[3]
  acf_d[y_acf, 4, 16:101] <- v6[4]
  acf_para_scenario_6 <- list(acf_detection = acf_d, acf_treatment = acf_treatment)

  list(
    template = acf_para_template,
    scenarios = list(
      acf_para_scenario_1,
      acf_para_scenario_2,
      acf_para_scenario_3,
      acf_para_scenario_4,
      acf_para_scenario_5,
      acf_para_scenario_6
    )
  )
}

acf_built <- build_acf_scenario_para_list(acf_range)
acf_para <- acf_built$template
acf_scenario_para_list <- acf_built$scenarios

# No ACF (for TPT-only / vaccination-only runs via model_intervention)
acf_para_zero <- list(
  acf_detection = array(0, dim = c(nyears_intervention, 4L, 101L)),
  acf_treatment = acf_para$acf_treatment
)

# ACF screening scenarios for model_intervention (TPT and vac off); baseline = model_base only
acf_scenario_model_labels <- c(
  "S1: 65+ CXR + symptoms",
  "S2: 15+ symptom screen",
  "S3: sputum smear",
  "S4: Xpert MTB/RIF",
  "S5: CAD-assisted CXR",
  "S6: tongue swab NAAT"
)
n_acf_sc <- length(acf_scenario_para_list)

# Separate parameter set for 100% ACF coverage (same S1-S6 definitions)
acf100_scenario_para_list <- build_acf_scenario_para_list(acf_range_100)$scenarios

# ---- Initialize TPT and vaccination parameters for model_intervention ----
# Dimensions: year 1 = 1950 ... 151 = 2100; year 82 = 2031; age 1-15 = 0-14y, 16-65 = 15-64y, 66-101 = 65+
# Non-combo CSV summaries report through calendar 2050 only (see clip_to_report_year).
nyears <- nyears_intervention
agegroups <- 101
calendar_year_hi_report <- 2050L
calendar_year_hi_combo <- 2100L
clip_to_report_year <- function(df, hi = calendar_year_hi_report) {
  if (is.null(df) || !is.data.frame(df) || !"year" %in% names(df)) {
    return(df)
  }
  df[as.integer(df$year) <= as.integer(hi), , drop = FALSE]
}
vac_i_protection_year <- 10
vac_d_protection_year <- 10

# No intervention: all rates 0 (for baseline comparison in model_tpt_vac)
tpt_para_zero <- list(
  tpt_rate = matrix(0, nrow = nyears, ncol = agegroups),
  theta_t  = 0.5,
  w_t1     = (1/3)/12,
  w_t2     = (1/5)/12
)
vac_para_v_i_zero <- list(
  v_i     = matrix(0, nrow = nyears, ncol = agegroups),
  w_i     = matrix((1/vac_i_protection_year) / 12, nrow = nyears, ncol = agegroups),
  theta_i = 0.5,
  theta_r = 0
)
vac_para_v_d_zero <- list(
  v_d     = matrix(0, nrow = nyears, ncol = agegroups),
  theta_d = 0.5,
  w_d1    = (1 / (vac_d_protection_year - 2)) / 12,
  w_d2    = (1 / vac_d_protection_year) / 12
)

# ---- TPT scenarios: annual initiation (fraction per year) from model row 82 (calendar 2031); monthly = annual/12
tpt_theta_t <- 0.5
tpt_w_t1 <- (1/3) / 12
tpt_w_t2 <- (1/5) / 12
# Age-specific annual TPT rates (edit here); applied from model year index 82 onward
tpt_annual_0_14 <- 0.00
# Three scenarios: annual rate for 15-64 y and for 65+ y (vectors must have same length)
tpt_annual_15_64_by_scenario <- c(0.05, 0.10, 0.15)
tpt_annual_65plus_by_scenario <- c(0.05, 0.10, 0.15)

make_tpt_para <- function(ann_0_14, ann_15_64, ann_65p) {
  tp <- matrix(0, nrow = nyears, ncol = agegroups)
  tp[82:nyears, 1:15] <- ann_0_14 / 12
  tp[82:nyears, 16:65] <- ann_15_64 / 12
  tp[82:nyears, 66:agegroups] <- ann_65p / 12
  list(tpt_rate = tp, theta_t = tpt_theta_t, w_t1 = tpt_w_t1, w_t2 = tpt_w_t2)
}

n_tpt_sc <- length(tpt_annual_15_64_by_scenario)
stopifnot(length(tpt_annual_65plus_by_scenario) == n_tpt_sc)
tpt_scenario_para_list <- lapply(seq_len(n_tpt_sc), function(i) {
  make_tpt_para(tpt_annual_0_14, tpt_annual_15_64_by_scenario[i], tpt_annual_65plus_by_scenario[i])
})
tpt_scenario_model_labels <- vapply(seq_len(n_tpt_sc), function(i) {
  sprintf(
    "TPT %g%%/y (15-64), %g%%/y (65+)",
    100 * tpt_annual_15_64_by_scenario[i],
    100 * tpt_annual_65plus_by_scenario[i]
  )
}, character(1))

# ---- Vaccination scenarios: annual coverage (fraction per year) from row 82 (2031); monthly = annual/12
# Each run simulates v_i-only arms (v_d rates = 0) and v_d-only arms (v_i rates = 0), same scenario indices.
# Edit vectors below (same length); v_i and v_d annual rates can differ by scenario index between arms.
vac_annual_0_14_v_i <- 0.00
vac_annual_0_14_v_d <- 0.00
vac_annual_15_64_v_i_by_scenario <- c(0.05, 0.10, 0.15)
vac_annual_65plus_v_i_by_scenario <- c(0.05, 0.10, 0.15)
vac_annual_15_64_v_d_by_scenario <- c(0.05, 0.10, 0.15)
vac_annual_65plus_v_d_by_scenario <- c(0.05, 0.10, 0.15)

make_vac_scenario_para <- function(
    ann_0_14_v_i,
    ann_15_64_v_i,
    ann_65p_v_i,
    ann_0_14_v_d,
    ann_15_64_v_d,
    ann_65p_v_d
) {
  vac_para_v_i <- list(
    v_i     = matrix(0, nrow = nyears, ncol = agegroups),
    w_i     = matrix((1 / vac_i_protection_year) / 12, nrow = nyears, ncol = agegroups),
    theta_i = 0.5,
    theta_r = 0
  )
  vac_para_v_d <- list(
    v_d     = matrix(0, nrow = nyears, ncol = agegroups),
    theta_d = 0.5,
    w_d1    = (1 / (vac_d_protection_year - 2)) / 12,
    w_d2    = (1 / vac_d_protection_year) / 12
  )
  vac_para_v_i$v_i[82:nyears, 1:15] <- ann_0_14_v_i / 12
  vac_para_v_i$v_i[82:nyears, 16:65] <- ann_15_64_v_i / 12
  vac_para_v_i$v_i[82:nyears, 66:agegroups] <- ann_65p_v_i / 12
  vac_para_v_d$v_d[82:nyears, 1:15] <- ann_0_14_v_d / 12
  vac_para_v_d$v_d[82:nyears, 16:65] <- ann_15_64_v_d / 12
  vac_para_v_d$v_d[82:nyears, 66:agegroups] <- ann_65p_v_d / 12
  list(vac_para_v_i = vac_para_v_i, vac_para_v_d = vac_para_v_d)
}

n_vac_sc <- length(vac_annual_15_64_v_i_by_scenario)
stopifnot(
  length(vac_annual_65plus_v_i_by_scenario) == n_vac_sc,
  length(vac_annual_15_64_v_d_by_scenario) == n_vac_sc,
  length(vac_annual_65plus_v_d_by_scenario) == n_vac_sc
)
# v_i scenarios: non-zero v_i, v_d rates identically zero. v_d scenarios: v_i zero, non-zero v_d.
vac_scenario_bundle_v_i_list <- lapply(seq_len(n_vac_sc), function(i) {
  make_vac_scenario_para(
    vac_annual_0_14_v_i,
    vac_annual_15_64_v_i_by_scenario[i],
    vac_annual_65plus_v_i_by_scenario[i],
    0, 0, 0
  )
})
vac_scenario_bundle_v_d_list <- lapply(seq_len(n_vac_sc), function(i) {
  make_vac_scenario_para(
    0, 0, 0,
    vac_annual_0_14_v_d,
    vac_annual_15_64_v_d_by_scenario[i],
    vac_annual_65plus_v_d_by_scenario[i]
  )
})

vac_v_i_scenario_model_labels <- vapply(seq_len(n_vac_sc), function(i) {
  sprintf(
    "v_i only: %g%%/y (15-64), %g%%/y (65+); v_d = 0",
    100 * vac_annual_15_64_v_i_by_scenario[i],
    100 * vac_annual_65plus_v_i_by_scenario[i]
  )
}, character(1))
vac_v_d_scenario_model_labels <- vapply(seq_len(n_vac_sc), function(i) {
  sprintf(
    "v_d only: %g%%/y (15-64), %g%%/y (65+); v_i = 0",
    100 * vac_annual_15_64_v_d_by_scenario[i],
    100 * vac_annual_65plus_v_d_by_scenario[i]
  )
}, character(1))

# Combined interventions: fixed ACF S5 + each TPT x each vaccination (v_i and v_d at same intensity)
acf_combo_idx <- 5L
acf_combo_para <- acf_scenario_para_list[[acf_combo_idx]]
vac_scenario_bundle_combo_list <- lapply(seq_len(n_vac_sc), function(i) {
  make_vac_scenario_para(
    vac_annual_0_14_v_i,
    vac_annual_15_64_v_i_by_scenario[i],
    vac_annual_65plus_v_i_by_scenario[i],
    vac_annual_0_14_v_d,
    vac_annual_15_64_v_d_by_scenario[i],
    vac_annual_65plus_v_d_by_scenario[i]
  )
})
vac_combo_short_labels <- sprintf(
  "v_i/v_d %g%%/y (15-64)",
  100 * vac_annual_15_64_v_i_by_scenario
)
combo_grid <- expand.grid(
  kt = seq_len(n_tpt_sc),
  kv = seq_len(n_vac_sc),
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
)
n_combo <- nrow(combo_grid)
combo_scenario_model_labels <- vapply(seq_len(n_combo), function(ic) {
  kt <- combo_grid$kt[ic]
  kv <- combo_grid$kv[ic]
  paste0(
    "S5+",
    tpt_scenario_model_labels[kt],
    "+",
    vac_combo_short_labels[kv]
  )
}, character(1))

# Repeat each simulation n_run times and compute quantiles

list_incidence_base <- list()
list_incidence_acf_sc <- replicate(n_acf_sc, list(), simplify = FALSE)
list_incidence_acf100_sc <- replicate(n_acf_sc, list(), simplify = FALSE)
list_mortality_base <- list()
list_mortality_acf_sc <- replicate(n_acf_sc, list(), simplify = FALSE)
list_mortality_acf100_sc <- replicate(n_acf_sc, list(), simplify = FALSE)
list_incidence_tpt_sc <- replicate(n_tpt_sc, list(), simplify = FALSE)
list_mortality_tpt_sc <- replicate(n_tpt_sc, list(), simplify = FALSE)
list_incidence_vac_v_i_sc <- replicate(n_vac_sc, list(), simplify = FALSE)
list_mortality_vac_v_i_sc <- replicate(n_vac_sc, list(), simplify = FALSE)
list_incidence_vac_v_d_sc <- replicate(n_vac_sc, list(), simplify = FALSE)
list_mortality_vac_v_d_sc <- replicate(n_vac_sc, list(), simplify = FALSE)
list_subclinical_base <- list()
list_subclinical_acf_sc <- replicate(n_acf_sc, list(), simplify = FALSE)
list_subclinical_acf100_sc <- replicate(n_acf_sc, list(), simplify = FALSE)
list_subclinical_tpt_sc <- replicate(n_tpt_sc, list(), simplify = FALSE)
list_subclinical_vac_v_i_sc <- replicate(n_vac_sc, list(), simplify = FALSE)
list_subclinical_vac_v_d_sc <- replicate(n_vac_sc, list(), simplify = FALSE)
list_inc_dist_acf_sc <- replicate(n_acf_sc, list(), simplify = FALSE)
list_inc_dist_acf100_sc <- replicate(n_acf_sc, list(), simplify = FALSE)
list_inc_dist_tpt_sc <- replicate(n_tpt_sc, list(), simplify = FALSE)
list_inc_dist_vac_v_i_sc <- replicate(n_vac_sc, list(), simplify = FALSE)
list_inc_dist_vac_v_d_sc <- replicate(n_vac_sc, list(), simplify = FALSE)
# Pathway distributions (model_intervention [[4]] incidence / [[6]] mortality):
# Baseline + S5(+100%) + TPT/vac hi
list_inc_dist_base <- vector("list", n_run)
list_mort_dist_base <- vector("list", n_run)
list_mort_dist_s5 <- vector("list", n_run)
list_mort_dist_s5_100 <- vector("list", n_run)
list_mort_dist_tpt <- vector("list", n_run)
list_mort_dist_vac_v_i <- vector("list", n_run)
list_mort_dist_vac_v_d <- vector("list", n_run)
cross_count_acf_idx <- acf_combo_idx
cross_count_tpt_idx <- n_tpt_sc
cross_count_vac_idx <- n_vac_sc
run_zero_int_for_mort_dist <- isTRUE(run_sim_acf) || isTRUE(run_sim_tpt) || isTRUE(run_sim_vac)

# Attach calendar year / run to model_function year_subclinical_proportion
# model_base: [[1]] incidence, [[2]] mortality, [[3]] yearly subclinical
# model_intervention: [[1]] incidence, [[2]] mortality, [[3]] compartments,
# [[4]] inc dist, [[5]] yearly subclinical, [[6]] mort dist
prepare_subclinical_run <- function(sc_df, run_id) {
  out <- sc_df
  if (!"year" %in% names(out)) {
    stop("year_subclinical_proportion missing year column; re-source model_function.R with yearly output.")
  }
  # Prefer age over legacy age_group if both present
  if (!"age" %in% names(out) && "age_group" %in% names(out)) {
    out$age <- out$age_group
  }
  out$year <- as.integer(out$year) + 1950L
  out$run <- run_id
  keep_cols <- c("year", "type", "age", "proportion", "run")
  if ("number" %in% names(out)) {
    keep_cols <- c("year", "type", "age", "proportion", "number", "run")
  }
  out[, keep_cols, drop = FALSE]
}

prepare_pathway_dist_run <- function(dist_df, run_id) {
  out <- dist_df
  out$year <- as.integer(out$year) + 1950L
  out$run <- run_id
  clip_to_report_year(out)
}

n_sims_per_run <- 1L +
  (if (run_zero_int_for_mort_dist) 1L else 0L) +
  (if (run_sim_acf) n_acf_sc else 0L) +
  (if (run_sim_acf100) n_acf_sc else 0L) +
  (if (run_sim_tpt) n_tpt_sc else 0L) +
  (if (run_sim_vac) 2L * n_vac_sc else 0L)
n_sim_total <- n_run * n_sims_per_run
cat(
  sprintf(
    "Running stochastic simulations: %d runs x %d model calls per run = %d total\n",
    n_run, n_sims_per_run, n_sim_total
  )
)
if (run_sim_acf) {
  cat(sprintf("  ACF primary coverage acf_range = %g (%d scenarios)\n", acf_range, n_acf_sc))
}
if (run_sim_acf100) {
  cat(sprintf("  ACF 100%% coverage acf_range = %g (%d scenarios)\n", acf_range_100, n_acf_sc))
}
sim_pb <- utils::txtProgressBar(min = 0, max = n_sim_total, style = 3)
sim_pb_step <- 0L
tick_sim_progress <- function() {
  sim_pb_step <<- sim_pb_step + 1L
  utils::setTxtProgressBar(sim_pb, sim_pb_step)
}

for (r in 1:n_run) {
  simu_result <- model_base(newunfixed, c(1:7), 1)
  tick_sim_progress()
  if (run_zero_int_for_mort_dist) {
    simu_zero <- model_intervention(
      newunfixed,
      acf_para_zero,
      tpt_para_zero,
      vac_para_v_i_zero,
      vac_para_v_d_zero,
      c(1:7),
      1
    )
    list_inc_dist_base[[r]] <- prepare_pathway_dist_run(simu_zero[[4]], r)
    list_mort_dist_base[[r]] <- prepare_pathway_dist_run(simu_zero[[6]], r)
    tick_sim_progress()
  }
  if (run_sim_acf) {
    for (k in seq_len(n_acf_sc)) {
      simu_acf_k <- model_intervention(
        newunfixed,
        acf_scenario_para_list[[k]],
        tpt_para_zero,
        vac_para_v_i_zero,
        vac_para_v_d_zero,
        c(1:7),
        1
      )
      inc_acf_k <- simu_acf_k[[1]]
      inc_acf_k$year <- inc_acf_k$year + 1950
      inc_acf_k$run <- r
      list_incidence_acf_sc[[k]][[r]] <- clip_to_report_year(inc_acf_k)
      mort_acf_k <- simu_acf_k[[2]]
      mort_acf_k$year <- mort_acf_k$year + 1950
      mort_acf_k$run <- r
      list_mortality_acf_sc[[k]][[r]] <- clip_to_report_year(mort_acf_k)
      inc_dist_acf_k <- simu_acf_k[[4]]
      inc_dist_acf_k$year <- inc_dist_acf_k$year + 1950L
      inc_dist_acf_k$run <- r
      list_inc_dist_acf_sc[[k]][[r]] <- clip_to_report_year(inc_dist_acf_k)
      sc_acf_k <- clip_to_report_year(prepare_subclinical_run(simu_acf_k[[5]], r))
      list_subclinical_acf_sc[[k]][[r]] <- sc_acf_k
      if (k == cross_count_acf_idx) {
        list_mort_dist_s5[[r]] <- prepare_pathway_dist_run(simu_acf_k[[6]], r)
      }
      tick_sim_progress()
    }
  }
  if (run_sim_acf100) {
    for (k in seq_len(n_acf_sc)) {
      simu_acf100_k <- model_intervention(
        newunfixed,
        acf100_scenario_para_list[[k]],
        tpt_para_zero,
        vac_para_v_i_zero,
        vac_para_v_d_zero,
        c(1:7),
        1
      )
      inc_acf100_k <- simu_acf100_k[[1]]
      inc_acf100_k$year <- inc_acf100_k$year + 1950
      inc_acf100_k$run <- r
      list_incidence_acf100_sc[[k]][[r]] <- clip_to_report_year(inc_acf100_k)
      mort_acf100_k <- simu_acf100_k[[2]]
      mort_acf100_k$year <- mort_acf100_k$year + 1950
      mort_acf100_k$run <- r
      list_mortality_acf100_sc[[k]][[r]] <- clip_to_report_year(mort_acf100_k)
      inc_dist_acf100_k <- simu_acf100_k[[4]]
      inc_dist_acf100_k$year <- inc_dist_acf100_k$year + 1950L
      inc_dist_acf100_k$run <- r
      list_inc_dist_acf100_sc[[k]][[r]] <- clip_to_report_year(inc_dist_acf100_k)
      sc_acf100_k <- clip_to_report_year(prepare_subclinical_run(simu_acf100_k[[5]], r))
      list_subclinical_acf100_sc[[k]][[r]] <- sc_acf100_k
      if (k == cross_count_acf_idx) {
        list_mort_dist_s5_100[[r]] <- prepare_pathway_dist_run(simu_acf100_k[[6]], r)
      }
      tick_sim_progress()
    }
  }
  if (run_sim_tpt) {
    for (kt in seq_len(n_tpt_sc)) {
      simu_result_tpt <- model_intervention(
        newunfixed,
        acf_para_zero,
        tpt_scenario_para_list[[kt]],
        vac_para_v_i_zero,
        vac_para_v_d_zero,
        c(1:7),
        1
      )
      inc_tpt <- simu_result_tpt[[1]]
      inc_tpt$year <- inc_tpt$year + 1950
      inc_tpt$run <- r
      list_incidence_tpt_sc[[kt]][[r]] <- clip_to_report_year(inc_tpt)
      mort_tpt <- simu_result_tpt[[2]]
      mort_tpt$year <- mort_tpt$year + 1950
      mort_tpt$run <- r
      list_mortality_tpt_sc[[kt]][[r]] <- clip_to_report_year(mort_tpt)
      inc_dist_tpt <- simu_result_tpt[[4]]
      inc_dist_tpt$year <- inc_dist_tpt$year + 1950L
      inc_dist_tpt$run <- r
      list_inc_dist_tpt_sc[[kt]][[r]] <- clip_to_report_year(inc_dist_tpt)
      sc_tpt <- clip_to_report_year(prepare_subclinical_run(simu_result_tpt[[5]], r))
      list_subclinical_tpt_sc[[kt]][[r]] <- sc_tpt
      if (kt == cross_count_tpt_idx) {
        list_mort_dist_tpt[[r]] <- prepare_pathway_dist_run(simu_result_tpt[[6]], r)
      }
      tick_sim_progress()
    }
  }
  if (run_sim_vac) {
    for (kv in seq_len(n_vac_sc)) {
      vb_i <- vac_scenario_bundle_v_i_list[[kv]]
      simu_v_i <- model_intervention(
        newunfixed,
        acf_para_zero,
        tpt_para_zero,
        vb_i$vac_para_v_i,
        vb_i$vac_para_v_d,
        c(1:7),
        1
      )
      inc_vi <- simu_v_i[[1]]
      inc_vi$year <- inc_vi$year + 1950
      inc_vi$run <- r
      list_incidence_vac_v_i_sc[[kv]][[r]] <- clip_to_report_year(inc_vi)
      mort_vi <- simu_v_i[[2]]
      mort_vi$year <- mort_vi$year + 1950
      mort_vi$run <- r
      list_mortality_vac_v_i_sc[[kv]][[r]] <- clip_to_report_year(mort_vi)
      inc_dist_vi <- simu_v_i[[4]]
      inc_dist_vi$year <- inc_dist_vi$year + 1950L
      inc_dist_vi$run <- r
      list_inc_dist_vac_v_i_sc[[kv]][[r]] <- clip_to_report_year(inc_dist_vi)
      sc_vi <- clip_to_report_year(prepare_subclinical_run(simu_v_i[[5]], r))
      list_subclinical_vac_v_i_sc[[kv]][[r]] <- sc_vi
      if (kv == cross_count_vac_idx) {
        list_mort_dist_vac_v_i[[r]] <- prepare_pathway_dist_run(simu_v_i[[6]], r)
      }
      tick_sim_progress()

      vb_d <- vac_scenario_bundle_v_d_list[[kv]]
      simu_v_d <- model_intervention(
        newunfixed,
        acf_para_zero,
        tpt_para_zero,
        vb_d$vac_para_v_i,
        vb_d$vac_para_v_d,
        c(1:7),
        1
      )
      inc_vd <- simu_v_d[[1]]
      inc_vd$year <- inc_vd$year + 1950
      inc_vd$run <- r
      list_incidence_vac_v_d_sc[[kv]][[r]] <- clip_to_report_year(inc_vd)
      mort_vd <- simu_v_d[[2]]
      mort_vd$year <- mort_vd$year + 1950
      mort_vd$run <- r
      list_mortality_vac_v_d_sc[[kv]][[r]] <- clip_to_report_year(mort_vd)
      inc_dist_vd <- simu_v_d[[4]]
      inc_dist_vd$year <- inc_dist_vd$year + 1950L
      inc_dist_vd$run <- r
      list_inc_dist_vac_v_d_sc[[kv]][[r]] <- clip_to_report_year(inc_dist_vd)
      sc_vd <- clip_to_report_year(prepare_subclinical_run(simu_v_d[[5]], r))
      list_subclinical_vac_v_d_sc[[kv]][[r]] <- sc_vd
      if (kv == cross_count_vac_idx) {
        list_mort_dist_vac_v_d[[r]] <- prepare_pathway_dist_run(simu_v_d[[6]], r)
      }
      tick_sim_progress()
    }
  }
  # Incidence
  inc_base <- simu_result[[1]]
  inc_base$year <- inc_base$year + 1950
  inc_base$run <- r
  list_incidence_base[[r]] <- inc_base
  # Mortality
  mort_base <- simu_result[[2]]
  mort_base$year <- mort_base$year + 1950
  mort_base$run <- r
  list_mortality_base[[r]] <- mort_base
  # Subclinical proportion
  list_subclinical_base[[r]] <- prepare_subclinical_run(simu_result[[3]], r)
}
close(sim_pb)
cat("\nStochastic simulations complete.\n")

# ---- Combined simulations: ACF S5 + TPT + vaccination (all TPT x Vac combinations) ----
# Combo horizon follows model_intervention to 2100. The combo baseline uses
# model_intervention with all interventions off (same structure / demography padding).
list_incidence_combo <- vector("list", n_combo)
list_mortality_combo <- vector("list", n_combo)
list_subclinical_combo <- vector("list", n_combo)
list_incidence_combo_base <- vector("list", n_run)
list_mortality_combo_base <- vector("list", n_run)
list_subclinical_combo_base <- vector("list", n_run)
for (ic in seq_len(n_combo)) {
  list_incidence_combo[[ic]] <- vector("list", n_run)
  list_mortality_combo[[ic]] <- vector("list", n_run)
  list_subclinical_combo[[ic]] <- vector("list", n_run)
}

if (run_sim_combo) {
  n_combo_total <- n_run * (n_combo + 1L)
  cat(
    sprintf(
      "Running combination simulations (ACF S5 + TPT + vac) to %d: %d runs x (%d combos + 1 zero-int baseline) = %d total\n",
      calendar_year_hi_combo, n_run, n_combo, n_combo_total
    )
  )
  combo_pb <- utils::txtProgressBar(min = 0, max = n_combo_total, style = 3)
  combo_pb_step <- 0L
  for (r in seq_len(n_run)) {
    simu_combo_base <- model_intervention(
      newunfixed,
      acf_para_zero,
      tpt_para_zero,
      vac_para_v_i_zero,
      vac_para_v_d_zero,
      c(1:7),
      1
    )
    inc_cb <- simu_combo_base[[1]]
    inc_cb$year <- inc_cb$year + 1950
    inc_cb$run <- r
    list_incidence_combo_base[[r]] <- clip_to_report_year(inc_cb, calendar_year_hi_combo)
    mort_cb <- simu_combo_base[[2]]
    mort_cb$year <- mort_cb$year + 1950
    mort_cb$run <- r
    list_mortality_combo_base[[r]] <- clip_to_report_year(mort_cb, calendar_year_hi_combo)
    list_subclinical_combo_base[[r]] <- clip_to_report_year(
      prepare_subclinical_run(simu_combo_base[[5]], r),
      calendar_year_hi_combo
    )
    combo_pb_step <- combo_pb_step + 1L
    utils::setTxtProgressBar(combo_pb, combo_pb_step)

    for (ic in seq_len(n_combo)) {
      kt <- combo_grid$kt[ic]
      kv <- combo_grid$kv[ic]
      vac_bundle <- vac_scenario_bundle_combo_list[[kv]]
      simu_combo <- model_intervention(
        newunfixed,
        acf_combo_para,
        tpt_scenario_para_list[[kt]],
        vac_bundle$vac_para_v_i,
        vac_bundle$vac_para_v_d,
        c(1:7),
        1
      )
      inc_combo <- simu_combo[[1]]
      inc_combo$year <- inc_combo$year + 1950
      inc_combo$run <- r
      list_incidence_combo[[ic]][[r]] <- clip_to_report_year(inc_combo, calendar_year_hi_combo)
      mort_combo <- simu_combo[[2]]
      mort_combo$year <- mort_combo$year + 1950
      mort_combo$run <- r
      list_mortality_combo[[ic]][[r]] <- clip_to_report_year(mort_combo, calendar_year_hi_combo)
      list_subclinical_combo[[ic]][[r]] <- clip_to_report_year(
        prepare_subclinical_run(simu_combo[[5]], r),
        calendar_year_hi_combo
      )
      combo_pb_step <- combo_pb_step + 1L
      utils::setTxtProgressBar(combo_pb, combo_pb_step)
    }
  }
  close(combo_pb)
  cat("\nCombination simulations complete.\n")
}

# Bind runs and compute 2.5%, 50%, 97.5% by year and model
incidence_base_all <- bind_rows(list_incidence_base)
incidence_base_quant <- incidence_base_all %>%
  group_by(year) %>%
  summarise(
    q025 = quantile(incidence_rate, probs = 0.025),
    q50  = quantile(incidence_rate, probs = 0.5),
    q975 = quantile(incidence_rate, probs = 0.975),
    .groups = "drop"
  ) %>%
  mutate(model = "model_base")

mortality_base_all <- bind_rows(list_mortality_base)
mortality_base_quant <- mortality_base_all %>%
  group_by(year) %>%
  summarise(
    q025 = quantile(mortality_rate, probs = 0.025),
    q50  = quantile(mortality_rate, probs = 0.5),
    q975 = quantile(mortality_rate, probs = 0.975),
    .groups = "drop"
  ) %>%
  mutate(model = "model_base")

empty_subclinical_quant <- function() {
  dplyr::tibble(
    year = double(),
    type = character(),
    age = character(),
    q025 = double(),
    q50 = double(),
    q975 = double(),
    model = character()
  )
}

summarise_subclinical_runs <- function(list_run_dfs, scenario_label) {
  if (length(list_run_dfs) == 0L) {
    return(empty_subclinical_quant())
  }
  dplyr::bind_rows(list_run_dfs) %>%
    dplyr::group_by(.data$year, .data$type, .data$age) %>%
    dplyr::summarise(
      q025 = stats::quantile(.data$proportion, probs = 0.025, na.rm = TRUE),
      q50 = stats::quantile(.data$proportion, probs = 0.5, na.rm = TRUE),
      q975 = stats::quantile(.data$proportion, probs = 0.975, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::mutate(model = scenario_label)
}

summarise_subclinical_by_sc <- function(list_sc, scenario_labels) {
  n_sc <- length(list_sc)
  if (n_sc == 0L) {
    return(empty_subclinical_quant())
  }
  dplyr::bind_rows(lapply(seq_len(n_sc), function(k) {
    summarise_subclinical_runs(list_sc[[k]], scenario_labels[k])
  }))
}

subclinical_base_quant <- summarise_subclinical_runs(list_subclinical_base, "model_base")

empty_rate_quant <- function() {
  dplyr::tibble(
    year = double(),
    q025 = double(),
    q50 = double(),
    q975 = double(),
    model = character()
  )
}

empty_reduction_quant <- function() {
  dplyr::tibble(
    period = character(),
    model = character(),
    q025 = double(),
    q50 = double(),
    q975 = double()
  )
}

summarise_incidence_dist_by_sc <- function(list_inc_dist_sc, scenario_labels) {
  n_sc <- length(list_inc_dist_sc)
  inc_dist_quant_by_sc <- vector("list", n_sc)
  for (k in seq_len(n_sc)) {
    inc_dist_quant_by_sc[[k]] <- bind_rows(list_inc_dist_sc[[k]]) %>%
      dplyr::group_by(.data$year, .data$pathway) %>%
      dplyr::summarise(
        number_q025 = stats::quantile(.data$number, probs = 0.025, na.rm = TRUE),
        number_q50 = stats::quantile(.data$number, probs = 0.5, na.rm = TRUE),
        number_q975 = stats::quantile(.data$number, probs = 0.975, na.rm = TRUE),
        percent_q025 = stats::quantile(.data$percent, probs = 0.025, na.rm = TRUE),
        percent_q50 = stats::quantile(.data$percent, probs = 0.5, na.rm = TRUE),
        percent_q975 = stats::quantile(.data$percent, probs = 0.975, na.rm = TRUE),
        .groups = "drop"
      ) %>%
      dplyr::mutate(
        model = scenario_labels[k],
        calendar_year = as.integer(.data$year)
      )
  }
  dplyr::bind_rows(inc_dist_quant_by_sc)
}

save_incidence_dist_outputs <- function(
    inc_dist_multi,
    file_tag,
    output_name,
    output_whe,
    file_stem = "incidence_distribution") {
  if (!isTRUE(output_whe) || nrow(inc_dist_multi) == 0L) {
    return(invisible(NULL))
  }
  csv_path <- paste0(
    "output/data/", file_stem, "_", file_tag, "_", output_name, ".csv"
  )
  utils::write.csv(
    inc_dist_multi,
    csv_path,
    row.names = FALSE,
    fileEncoding = "UTF-8"
  )
  cat(file_stem, " CSV saved (", file_tag, ").\n", sep = "")
  invisible(inc_dist_multi)
}

# Remap TPT/vaccine latent and recovered pathways onto Lf / Ls / R, then
# rebuild share and count of incident cases by source (all / Ieptb / Isnsc).
incidence_source_group_map <- function(from_raw) {
  dplyr::case_when(
    from_raw %in% c("Lf", "Lfp1", "Lfp2", "Lfv1", "Lfv2") ~ "Lf",
    from_raw %in% c("Ls", "Lsp", "Lsv") ~ "Ls",
    from_raw %in% c("R", "Rv") ~ "R",
    TRUE ~ NA_character_
  )
}

collapse_incidence_source_from_dist <- function(inc_dist_df, dest = c("all", "Ieptb", "Isnsc")) {
  dest <- match.arg(dest)
  if (is.null(inc_dist_df) || !is.data.frame(inc_dist_df) || nrow(inc_dist_df) == 0L) {
    return(dplyr::tibble())
  }
  yr_col <- if ("calendar_year" %in% names(inc_dist_df)) "calendar_year" else "year"
  out <- inc_dist_df %>%
    dplyr::mutate(
      calendar_year = as.integer(.data[[yr_col]]),
      from_raw = sub("_to_.*$", "", .data$pathway),
      to_raw = sub("^.*_to_", "", .data$pathway),
      source = incidence_source_group_map(.data$from_raw)
    ) %>%
    dplyr::filter(!is.na(.data$source))
  if (dest != "all") {
    out <- dplyr::filter(out, .data$to_raw == dest)
  }
  out %>%
    dplyr::group_by(.data$calendar_year, .data$model, .data$source) %>%
    dplyr::summarise(
      number_q50 = sum(.data$number_q50, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::group_by(.data$calendar_year, .data$model) %>%
    dplyr::mutate(tot_q50 = sum(.data$number_q50, na.rm = TRUE)) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(
      percent_q50 = dplyr::if_else(
        .data$tot_q50 > 0,
        .data$number_q50 / .data$tot_q50,
        0
      ),
      source = factor(.data$source, levels = c("Lf", "Ls", "R")),
      dest = dest
    ) %>%
    dplyr::select(-"tot_q50")
}

order_incidence_source_models <- function(model_labels) {
  model_labels <- unique(as.character(model_labels))
  s_num <- suppressWarnings(as.integer(sub("^S([0-9]+).*", "\\1", model_labels)))
  cov_num <- suppressWarnings(as.integer(sub("^.*?([0-9]+)%.*", "\\1", model_labels)))
  is_base <- grepl("^Baseline$", model_labels, ignore.case = TRUE)
  key_s <- ifelse(!is.na(s_num), s_num, 99L)
  key_cov <- ifelse(is.na(s_num), cov_num, 0L)
  key_cov[is.na(key_cov)] <- 0L
  model_labels[order(!is_base, key_s, key_cov, model_labels)]
}

save_incidence_source_dual_plots <- function(
    inc_dist_csv_path,
    file_tag,
    output_name,
    output_whe,
    dest_specs = list(
      all = list(dest = "all", stem = "all", title_prefix = "All incident TB")
    )) {
  if (!isTRUE(output_whe)) {
    return(invisible(NULL))
  }
  if (!file.exists(inc_dist_csv_path)) {
    warning("Incidence-distribution CSV not found: ", inc_dist_csv_path)
    return(invisible(NULL))
  }
  inc_dist_df <- utils::read.csv(inc_dist_csv_path, stringsAsFactors = FALSE)
  if (nrow(inc_dist_df) == 0L) {
    warning("Incidence-distribution CSV empty: ", inc_dist_csv_path)
    return(invisible(NULL))
  }
  models <- order_incidence_source_models(inc_dist_df$model)
  dest_specs <- unname(dest_specs)
  collapsed_parts <- list()
  for (mod in models) {
    df_mod <- inc_dist_df[as.character(inc_dist_df$model) == mod, , drop = FALSE]
    for (spec in dest_specs) {
      collapsed <- collapse_incidence_source_from_dist(df_mod, dest = spec$dest)
      if (nrow(collapsed) > 0L) {
        collapsed_parts[[length(collapsed_parts) + 1L]] <- collapsed
      }
    }
  }
  if (length(collapsed_parts) > 0L) {
    csv_path <- paste0(
      "output/data/incidence_source_LfLsR_", file_tag, "_", output_name, ".csv"
    )
    utils::write.csv(
      dplyr::bind_rows(collapsed_parts),
      csv_path,
      row.names = FALSE,
      fileEncoding = "UTF-8"
    )
    cat("Saved ", csv_path, "\n", sep = "")
  }
  invisible(NULL)
}

summarise_annual_count <- function(list_dfs, count_col, model_label) {
  list_dfs <- list_dfs[!vapply(list_dfs, is.null, logical(1L))]
  if (length(list_dfs) == 0L) {
    return(dplyr::tibble())
  }
  dplyr::bind_rows(list_dfs) %>%
    dplyr::group_by(.data$year) %>%
    dplyr::summarise(
      q025 = stats::quantile(.data[[count_col]], probs = 0.025, na.rm = TRUE),
      q50 = stats::quantile(.data[[count_col]], probs = 0.5, na.rm = TRUE),
      q975 = stats::quantile(.data[[count_col]], probs = 0.975, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::mutate(model = model_label)
}

if (run_sim_acf) {
  incidence_acf_quant_by_sc <- vector("list", n_acf_sc)
  for (k in seq_len(n_acf_sc)) {
    incidence_acf_quant_by_sc[[k]] <- bind_rows(list_incidence_acf_sc[[k]]) %>%
      group_by(year) %>%
      summarise(
        q025 = quantile(incidence_rate, probs = 0.025),
        q50  = quantile(incidence_rate, probs = 0.5),
        q975 = quantile(incidence_rate, probs = 0.975),
        .groups = "drop"
      ) %>%
      mutate(model = acf_scenario_model_labels[k])
  }
  incidence_acf_multi <- bind_rows(incidence_acf_quant_by_sc)

  acf_plot_model_levels <- c("Baseline", acf_scenario_model_labels)

  incidence_quant <- bind_rows(
    incidence_base_quant %>% mutate(model = "Baseline"),
    incidence_acf_multi
  ) %>%
    mutate(model = factor(model, levels = acf_plot_model_levels))

  mortality_acf_quant_by_sc <- vector("list", n_acf_sc)
  for (k in seq_len(n_acf_sc)) {
    mortality_acf_quant_by_sc[[k]] <- bind_rows(list_mortality_acf_sc[[k]]) %>%
      group_by(year) %>%
      summarise(
        q025 = quantile(mortality_rate, probs = 0.025),
        q50  = quantile(mortality_rate, probs = 0.5),
        q975 = quantile(mortality_rate, probs = 0.975),
        .groups = "drop"
      ) %>%
      mutate(model = acf_scenario_model_labels[k])
  }
  mortality_acf_multi <- bind_rows(mortality_acf_quant_by_sc)

  mortality_quant <- bind_rows(
    mortality_base_quant %>% mutate(model = "Baseline"),
    mortality_acf_multi
  ) %>%
    mutate(model = factor(model, levels = acf_plot_model_levels))

  subclinical_acf_multi <- summarise_subclinical_by_sc(
    list_subclinical_acf_sc,
    acf_scenario_model_labels
  )
  subclinical_quant <- bind_rows(
    subclinical_base_quant %>% mutate(model = "Baseline"),
    subclinical_acf_multi
  ) %>%
    mutate(model = factor(model, levels = acf_plot_model_levels))

} else {
  incidence_acf_quant_by_sc <- vector("list", 0L)
  incidence_acf_multi <- empty_rate_quant()
  acf_plot_model_levels <- "Baseline"
  incidence_quant <- incidence_base_quant %>%
    mutate(model = factor("Baseline", levels = acf_plot_model_levels))

  mortality_acf_quant_by_sc <- vector("list", 0L)
  mortality_acf_multi <- empty_rate_quant()
  mortality_quant <- mortality_base_quant %>%
    mutate(model = factor("Baseline", levels = acf_plot_model_levels))
  subclinical_acf_multi <- empty_subclinical_quant()
  subclinical_quant <- subclinical_base_quant %>%
    mutate(model = factor("Baseline", levels = acf_plot_model_levels))
}

# ACF 100% coverage quantiles (parallel to primary acf_range arm)
if (run_sim_acf100) {
  incidence_acf100_quant_by_sc <- vector("list", n_acf_sc)
  for (k in seq_len(n_acf_sc)) {
    incidence_acf100_quant_by_sc[[k]] <- bind_rows(list_incidence_acf100_sc[[k]]) %>%
      group_by(year) %>%
      summarise(
        q025 = quantile(incidence_rate, probs = 0.025),
        q50  = quantile(incidence_rate, probs = 0.5),
        q975 = quantile(incidence_rate, probs = 0.975),
        .groups = "drop"
      ) %>%
      mutate(model = acf_scenario_model_labels[k])
  }
  incidence_acf100_multi <- bind_rows(incidence_acf100_quant_by_sc)
  acf100_plot_model_levels <- c("Baseline", acf_scenario_model_labels)
  incidence_acf100_quant <- bind_rows(
    incidence_base_quant %>% mutate(model = "Baseline"),
    incidence_acf100_multi
  ) %>%
    mutate(model = factor(model, levels = acf100_plot_model_levels))

  mortality_acf100_quant_by_sc <- vector("list", n_acf_sc)
  for (k in seq_len(n_acf_sc)) {
    mortality_acf100_quant_by_sc[[k]] <- bind_rows(list_mortality_acf100_sc[[k]]) %>%
      group_by(year) %>%
      summarise(
        q025 = quantile(mortality_rate, probs = 0.025),
        q50  = quantile(mortality_rate, probs = 0.5),
        q975 = quantile(mortality_rate, probs = 0.975),
        .groups = "drop"
      ) %>%
      mutate(model = acf_scenario_model_labels[k])
  }
  mortality_acf100_multi <- bind_rows(mortality_acf100_quant_by_sc)
  mortality_acf100_quant <- bind_rows(
    mortality_base_quant %>% mutate(model = "Baseline"),
    mortality_acf100_multi
  ) %>%
    mutate(model = factor(model, levels = acf100_plot_model_levels))

  subclinical_acf100_multi <- summarise_subclinical_by_sc(
    list_subclinical_acf100_sc,
    acf_scenario_model_labels
  )
  subclinical_acf100_quant <- bind_rows(
    subclinical_base_quant %>% mutate(model = "Baseline"),
    subclinical_acf100_multi
  ) %>%
    mutate(model = factor(model, levels = acf100_plot_model_levels))

} else {
  incidence_acf100_quant_by_sc <- vector("list", 0L)
  incidence_acf100_multi <- empty_rate_quant()
  acf100_plot_model_levels <- "Baseline"
  incidence_acf100_quant <- incidence_base_quant %>%
    mutate(model = factor("Baseline", levels = acf100_plot_model_levels))
  mortality_acf100_quant_by_sc <- vector("list", 0L)
  mortality_acf100_multi <- empty_rate_quant()
  mortality_acf100_quant <- mortality_base_quant %>%
    mutate(model = factor("Baseline", levels = acf100_plot_model_levels))
  subclinical_acf100_multi <- empty_subclinical_quant()
  subclinical_acf100_quant <- subclinical_base_quant %>%
    mutate(model = factor("Baseline", levels = acf100_plot_model_levels))
}

# TPT and vaccination quantiles for CSV outputs
if (run_sim_tpt) {
  incidence_tpt_quant_by_sc <- vector("list", n_tpt_sc)
  for (kt in seq_len(n_tpt_sc)) {
    incidence_tpt_quant_by_sc[[kt]] <- bind_rows(list_incidence_tpt_sc[[kt]]) %>%
      group_by(year) %>%
      summarise(
        q025 = quantile(incidence_rate, probs = 0.025),
        q50 = quantile(incidence_rate, probs = 0.5),
        q975 = quantile(incidence_rate, probs = 0.975),
        .groups = "drop"
      ) %>%
      mutate(model = tpt_scenario_model_labels[kt])
  }
  incidence_tpt_multi <- bind_rows(incidence_tpt_quant_by_sc)

  mortality_tpt_quant_by_sc <- vector("list", n_tpt_sc)
  for (kt in seq_len(n_tpt_sc)) {
    mortality_tpt_quant_by_sc[[kt]] <- bind_rows(list_mortality_tpt_sc[[kt]]) %>%
      group_by(year) %>%
      summarise(
        q025 = quantile(mortality_rate, probs = 0.025),
        q50 = quantile(mortality_rate, probs = 0.5),
        q975 = quantile(mortality_rate, probs = 0.975),
        .groups = "drop"
      ) %>%
      mutate(model = tpt_scenario_model_labels[kt])
  }
  mortality_tpt_multi <- bind_rows(mortality_tpt_quant_by_sc)

  subclinical_tpt_multi <- summarise_subclinical_by_sc(
    list_subclinical_tpt_sc,
    tpt_scenario_model_labels
  )

  tpt_plot_model_levels <- c("Baseline", tpt_scenario_model_labels)
} else {
  incidence_tpt_quant_by_sc <- vector("list", 0L)
  incidence_tpt_multi <- empty_rate_quant()
  mortality_tpt_quant_by_sc <- vector("list", 0L)
  mortality_tpt_multi <- empty_rate_quant()
  subclinical_tpt_multi <- empty_subclinical_quant()
  tpt_plot_model_levels <- "Baseline"
}

if (run_sim_vac) {
  incidence_vac_v_i_quant_by_sc <- vector("list", n_vac_sc)
  for (kv in seq_len(n_vac_sc)) {
    incidence_vac_v_i_quant_by_sc[[kv]] <- bind_rows(list_incidence_vac_v_i_sc[[kv]]) %>%
      group_by(year) %>%
      summarise(
        q025 = quantile(incidence_rate, probs = 0.025),
        q50 = quantile(incidence_rate, probs = 0.5),
        q975 = quantile(incidence_rate, probs = 0.975),
        .groups = "drop"
      ) %>%
      mutate(model = vac_v_i_scenario_model_labels[kv])
  }
  incidence_vac_v_i_multi <- bind_rows(incidence_vac_v_i_quant_by_sc)

  incidence_vac_v_d_quant_by_sc <- vector("list", n_vac_sc)
  for (kv in seq_len(n_vac_sc)) {
    incidence_vac_v_d_quant_by_sc[[kv]] <- bind_rows(list_incidence_vac_v_d_sc[[kv]]) %>%
      group_by(year) %>%
      summarise(
        q025 = quantile(incidence_rate, probs = 0.025),
        q50 = quantile(incidence_rate, probs = 0.5),
        q975 = quantile(incidence_rate, probs = 0.975),
        .groups = "drop"
      ) %>%
      mutate(model = vac_v_d_scenario_model_labels[kv])
  }
  incidence_vac_v_d_multi <- bind_rows(incidence_vac_v_d_quant_by_sc)

  mortality_vac_v_i_quant_by_sc <- vector("list", n_vac_sc)
  for (kv in seq_len(n_vac_sc)) {
    mortality_vac_v_i_quant_by_sc[[kv]] <- bind_rows(list_mortality_vac_v_i_sc[[kv]]) %>%
      group_by(year) %>%
      summarise(
        q025 = quantile(mortality_rate, probs = 0.025),
        q50 = quantile(mortality_rate, probs = 0.5),
        q975 = quantile(mortality_rate, probs = 0.975),
        .groups = "drop"
      ) %>%
      mutate(model = vac_v_i_scenario_model_labels[kv])
  }
  mortality_vac_v_i_multi <- bind_rows(mortality_vac_v_i_quant_by_sc)

  mortality_vac_v_d_quant_by_sc <- vector("list", n_vac_sc)
  for (kv in seq_len(n_vac_sc)) {
    mortality_vac_v_d_quant_by_sc[[kv]] <- bind_rows(list_mortality_vac_v_d_sc[[kv]]) %>%
      group_by(year) %>%
      summarise(
        q025 = quantile(mortality_rate, probs = 0.025),
        q50 = quantile(mortality_rate, probs = 0.5),
        q975 = quantile(mortality_rate, probs = 0.975),
        .groups = "drop"
      ) %>%
      mutate(model = vac_v_d_scenario_model_labels[kv])
  }
  mortality_vac_v_d_multi <- bind_rows(mortality_vac_v_d_quant_by_sc)

  subclinical_vac_v_i_multi <- summarise_subclinical_by_sc(
    list_subclinical_vac_v_i_sc,
    vac_v_i_scenario_model_labels
  )
  subclinical_vac_v_d_multi <- summarise_subclinical_by_sc(
    list_subclinical_vac_v_d_sc,
    vac_v_d_scenario_model_labels
  )

  vac_v_i_plot_model_levels <- c("Baseline", vac_v_i_scenario_model_labels)
  vac_v_d_plot_model_levels <- c("Baseline", vac_v_d_scenario_model_labels)
} else {
  incidence_vac_v_i_quant_by_sc <- vector("list", 0L)
  incidence_vac_v_i_multi <- empty_rate_quant()
  incidence_vac_v_d_quant_by_sc <- vector("list", 0L)
  incidence_vac_v_d_multi <- empty_rate_quant()
  mortality_vac_v_i_quant_by_sc <- vector("list", 0L)
  mortality_vac_v_i_multi <- empty_rate_quant()
  mortality_vac_v_d_quant_by_sc <- vector("list", 0L)
  mortality_vac_v_d_multi <- empty_rate_quant()
  subclinical_vac_v_i_multi <- empty_subclinical_quant()
  subclinical_vac_v_d_multi <- empty_subclinical_quant()
  vac_v_i_plot_model_levels <- "Baseline"
  vac_v_d_plot_model_levels <- "Baseline"
}

# ---- Cumulative new cases and TB deaths (2015 to 2030 / 2035 / 2050) ----
cumulate_start_year <- 2015L
cumulate_end_years <- c(2030L, 2035L, 2050L)
# Combo reduction summaries also report 2075 and 2100 (model_intervention horizon)
combo_cumulate_end_years <- c(2030L, 2035L, 2050L, 2075L, 2100L)

summarise_cumulative_counts <- function(list_run_dfs, count_col, scenario_label) {
  if (length(list_run_dfs) == 0L) {
    return(dplyr::tibble())
  }
  all_runs <- dplyr::bind_rows(list_run_dfs)
  if (!count_col %in% names(all_runs)) {
    stop(
      "Column ", count_col, " not found in simulation output. ",
      "Re-source model_function.R (incidence_number / mortality_number required)."
    )
  }
  dplyr::bind_rows(lapply(cumulate_end_years, function(end_yr) {
    run_cum <- all_runs %>%
      dplyr::filter(.data$year >= cumulate_start_year, .data$year <= end_yr) %>%
      dplyr::group_by(.data$run) %>%
      dplyr::summarise(
        cumulative = sum(.data[[count_col]], na.rm = TRUE),
        .groups = "drop"
      )
    dplyr::tibble(
      period = paste0(cumulate_start_year, "-", end_yr),
      model = scenario_label,
      q025 = stats::quantile(run_cum$cumulative, probs = 0.025, na.rm = TRUE),
      q50 = stats::quantile(run_cum$cumulative, probs = 0.5, na.rm = TRUE),
      q975 = stats::quantile(run_cum$cumulative, probs = 0.975, na.rm = TRUE)
    )
  }))
}

summarise_cumulative_for_scenarios <- function(list_sc, labels, count_col) {
  if (length(list_sc) == 0L) {
    return(dplyr::tibble())
  }
  dplyr::bind_rows(Map(
    function(runs, lab) summarise_cumulative_counts(runs, count_col, lab),
    list_sc,
    labels
  ))
}

summarise_cumulative_averted <- function(list_base_dfs, list_int_dfs, count_col, scenario_label) {
  if (length(list_base_dfs) == 0L || length(list_int_dfs) == 0L) {
    return(dplyr::tibble())
  }
  base_all <- dplyr::bind_rows(list_base_dfs)
  int_all <- dplyr::bind_rows(list_int_dfs)
  if (!count_col %in% names(base_all) || !count_col %in% names(int_all)) {
    stop(
      "Column ", count_col, " not found in simulation output. ",
      "Re-source model_function.R (incidence_number / mortality_number required)."
    )
  }
  dplyr::bind_rows(lapply(cumulate_end_years, function(end_yr) {
    base_cum <- base_all %>%
      dplyr::filter(.data$year >= cumulate_start_year, .data$year <= end_yr) %>%
      dplyr::group_by(.data$run) %>%
      dplyr::summarise(
        baseline_cum = sum(.data[[count_col]], na.rm = TRUE),
        .groups = "drop"
      )
    int_cum <- int_all %>%
      dplyr::filter(.data$year >= cumulate_start_year, .data$year <= end_yr) %>%
      dplyr::group_by(.data$run) %>%
      dplyr::summarise(
        intervention_cum = sum(.data[[count_col]], na.rm = TRUE),
        .groups = "drop"
      )
    averted_by_run <- dplyr::inner_join(base_cum, int_cum, by = "run") %>%
      dplyr::mutate(averted = .data$baseline_cum - .data$intervention_cum)
    dplyr::tibble(
      period = paste0(cumulate_start_year, "-", end_yr),
      model = scenario_label,
      q025 = stats::quantile(averted_by_run$averted, probs = 0.025, na.rm = TRUE),
      q50 = stats::quantile(averted_by_run$averted, probs = 0.5, na.rm = TRUE),
      q975 = stats::quantile(averted_by_run$averted, probs = 0.975, na.rm = TRUE)
    )
  }))
}

summarise_cumulative_averted_for_scenarios <- function(list_base_dfs, list_sc, labels, count_col) {
  if (length(list_sc) == 0L) {
    return(dplyr::tibble())
  }
  dplyr::bind_rows(Map(
    function(runs, lab) summarise_cumulative_averted(list_base_dfs, runs, count_col, lab),
    list_sc,
    labels
  ))
}

# Reduction % = relative change in annual rate from 2015 to end year (per scenario, per run):
# 100 * (rate_end - rate_2015) / rate_2015  (incidence_rate or mortality_rate, per 100 000)
summarise_rate_reduction_pct <- function(
    list_run_dfs,
    rate_col,
    scenario_label,
    end_years = cumulate_end_years
) {
  list_run_dfs <- list_run_dfs[!vapply(list_run_dfs, is.null, logical(1L))]
  if (length(list_run_dfs) == 0L) {
    return(empty_reduction_quant())
  }
  all_runs <- dplyr::bind_rows(list_run_dfs)
  if (nrow(all_runs) == 0L) {
    return(empty_reduction_quant())
  }
  if (!rate_col %in% names(all_runs)) {
    stop(
      "Column ", rate_col, " not found in simulation output. ",
      "Expected incidence_rate or mortality_rate by calendar year."
    )
  }
  yr_start <- cumulate_start_year
  dplyr::bind_rows(lapply(end_years, function(end_yr) {
    rates_by_run <- all_runs %>%
      dplyr::filter(.data$year %in% c(yr_start, end_yr)) %>%
      dplyr::group_by(.data$run, .data$year) %>%
      dplyr::summarise(
        rate = mean(.data[[rate_col]], na.rm = TRUE),
        .groups = "drop"
      )
    rate_start <- rates_by_run %>%
      dplyr::filter(.data$year == yr_start) %>%
      dplyr::select(.data$run, rate_start = .data$rate)
    rate_end <- rates_by_run %>%
      dplyr::filter(.data$year == end_yr) %>%
      dplyr::select(.data$run, rate_end = .data$rate)
    reduction_pct_by_run <- dplyr::inner_join(rate_start, rate_end, by = "run") %>%
      dplyr::mutate(
        reduction_pct = ifelse(
          is.finite(.data$rate_start) &
            .data$rate_start > 0 &
            is.finite(.data$rate_end),
          100 * (.data$rate_end - .data$rate_start) / .data$rate_start,
          NA_real_
        )
      )
    dplyr::tibble(
      period = paste0(yr_start, "-", end_yr),
      model = scenario_label,
      q025 = stats::quantile(
        reduction_pct_by_run$reduction_pct,
        probs = 0.025,
        na.rm = TRUE
      ),
      q50 = stats::quantile(
        reduction_pct_by_run$reduction_pct,
        probs = 0.5,
        na.rm = TRUE
      ),
      q975 = stats::quantile(
        reduction_pct_by_run$reduction_pct,
        probs = 0.975,
        na.rm = TRUE
      )
    )
  }))
}

summarise_rate_reduction_pct_for_scenarios <- function(
    list_sc,
    labels,
    rate_col,
    end_years = cumulate_end_years
) {
  if (length(list_sc) == 0L) {
    return(empty_reduction_quant())
  }
  dplyr::bind_rows(Map(
    function(runs, lab) summarise_rate_reduction_pct(runs, rate_col, lab, end_years = end_years),
    list_sc,
    labels
  ))
}

cumulative_incidence_all <- dplyr::bind_rows(
  summarise_cumulative_counts(list_incidence_base, "incidence_number", "Baseline"),
  if (run_sim_acf) {
    summarise_cumulative_for_scenarios(
      list_incidence_acf_sc, acf_scenario_model_labels, "incidence_number"
    )
  } else {
    dplyr::tibble()
  },
  if (run_sim_acf100) {
    summarise_cumulative_for_scenarios(
      list_incidence_acf100_sc,
      paste0(acf_scenario_model_labels, " (ACF 100%)"),
      "incidence_number"
    )
  } else {
    dplyr::tibble()
  },
  if (run_sim_tpt) {
    summarise_cumulative_for_scenarios(
      list_incidence_tpt_sc, tpt_scenario_model_labels, "incidence_number"
    )
  } else {
    dplyr::tibble()
  },
  if (run_sim_vac) {
    dplyr::bind_rows(
      summarise_cumulative_for_scenarios(
        list_incidence_vac_v_i_sc, vac_v_i_scenario_model_labels, "incidence_number"
      ),
      summarise_cumulative_for_scenarios(
        list_incidence_vac_v_d_sc, vac_v_d_scenario_model_labels, "incidence_number"
      )
    )
  } else {
    dplyr::tibble()
  }
)

cumulative_mortality_all <- dplyr::bind_rows(
  summarise_cumulative_counts(list_mortality_base, "mortality_number", "Baseline"),
  if (run_sim_acf) {
    summarise_cumulative_for_scenarios(
      list_mortality_acf_sc, acf_scenario_model_labels, "mortality_number"
    )
  } else {
    dplyr::tibble()
  },
  if (run_sim_acf100) {
    summarise_cumulative_for_scenarios(
      list_mortality_acf100_sc,
      paste0(acf_scenario_model_labels, " (ACF 100%)"),
      "mortality_number"
    )
  } else {
    dplyr::tibble()
  },
  if (run_sim_tpt) {
    summarise_cumulative_for_scenarios(
      list_mortality_tpt_sc, tpt_scenario_model_labels, "mortality_number"
    )
  } else {
    dplyr::tibble()
  },
  if (run_sim_vac) {
    dplyr::bind_rows(
      summarise_cumulative_for_scenarios(
        list_mortality_vac_v_i_sc, vac_v_i_scenario_model_labels, "mortality_number"
      ),
      summarise_cumulative_for_scenarios(
        list_mortality_vac_v_d_sc, vac_v_d_scenario_model_labels, "mortality_number"
      )
    )
  } else {
    dplyr::tibble()
  }
)

cumulative_incidence_averted_all <- dplyr::bind_rows(
  if (run_sim_acf) {
    summarise_cumulative_averted_for_scenarios(
      list_incidence_base,
      list_incidence_acf_sc,
      acf_scenario_model_labels,
      "incidence_number"
    )
  } else {
    dplyr::tibble()
  },
  if (run_sim_acf100) {
    summarise_cumulative_averted_for_scenarios(
      list_incidence_base,
      list_incidence_acf100_sc,
      paste0(acf_scenario_model_labels, " (ACF 100%)"),
      "incidence_number"
    )
  } else {
    dplyr::tibble()
  },
  if (run_sim_tpt) {
    summarise_cumulative_averted_for_scenarios(
      list_incidence_base,
      list_incidence_tpt_sc,
      tpt_scenario_model_labels,
      "incidence_number"
    )
  } else {
    dplyr::tibble()
  },
  if (run_sim_vac) {
    dplyr::bind_rows(
      summarise_cumulative_averted_for_scenarios(
        list_incidence_base,
        list_incidence_vac_v_i_sc,
        vac_v_i_scenario_model_labels,
        "incidence_number"
      ),
      summarise_cumulative_averted_for_scenarios(
        list_incidence_base,
        list_incidence_vac_v_d_sc,
        vac_v_d_scenario_model_labels,
        "incidence_number"
      )
    )
  } else {
    dplyr::tibble()
  }
)

cumulative_mortality_averted_all <- dplyr::bind_rows(
  if (run_sim_acf) {
    summarise_cumulative_averted_for_scenarios(
      list_mortality_base,
      list_mortality_acf_sc,
      acf_scenario_model_labels,
      "mortality_number"
    )
  } else {
    dplyr::tibble()
  },
  if (run_sim_acf100) {
    summarise_cumulative_averted_for_scenarios(
      list_mortality_base,
      list_mortality_acf100_sc,
      paste0(acf_scenario_model_labels, " (ACF 100%)"),
      "mortality_number"
    )
  } else {
    dplyr::tibble()
  },
  if (run_sim_tpt) {
    summarise_cumulative_averted_for_scenarios(
      list_mortality_base,
      list_mortality_tpt_sc,
      tpt_scenario_model_labels,
      "mortality_number"
    )
  } else {
    dplyr::tibble()
  },
  if (run_sim_vac) {
    dplyr::bind_rows(
      summarise_cumulative_averted_for_scenarios(
        list_mortality_base,
        list_mortality_vac_v_i_sc,
        vac_v_i_scenario_model_labels,
        "mortality_number"
      ),
      summarise_cumulative_averted_for_scenarios(
        list_mortality_base,
        list_mortality_vac_v_d_sc,
        vac_v_d_scenario_model_labels,
        "mortality_number"
      )
    )
  } else {
    dplyr::tibble()
  }
)

reduction_percent_incidence_all <- dplyr::bind_rows(
  summarise_rate_reduction_pct(list_incidence_base, "incidence_rate", "Baseline"),
  if (run_sim_acf) {
    summarise_rate_reduction_pct_for_scenarios(
      list_incidence_acf_sc,
      acf_scenario_model_labels,
      "incidence_rate"
    )
  } else {
    empty_reduction_quant()
  },
  if (run_sim_acf100) {
    summarise_rate_reduction_pct_for_scenarios(
      list_incidence_acf100_sc,
      paste0(acf_scenario_model_labels, " (ACF 100%)"),
      "incidence_rate"
    )
  } else {
    empty_reduction_quant()
  },
  if (run_sim_tpt) {
    summarise_rate_reduction_pct_for_scenarios(
      list_incidence_tpt_sc,
      tpt_scenario_model_labels,
      "incidence_rate"
    )
  } else {
    empty_reduction_quant()
  },
  if (run_sim_vac) {
    dplyr::bind_rows(
      summarise_rate_reduction_pct_for_scenarios(
        list_incidence_vac_v_i_sc,
        vac_v_i_scenario_model_labels,
        "incidence_rate"
      ),
      summarise_rate_reduction_pct_for_scenarios(
        list_incidence_vac_v_d_sc,
        vac_v_d_scenario_model_labels,
        "incidence_rate"
      )
    )
  } else {
    empty_reduction_quant()
  }
)
if (!"period" %in% names(reduction_percent_incidence_all)) {
  reduction_percent_incidence_all <- empty_reduction_quant()
}

reduction_percent_mortality_all <- dplyr::bind_rows(
  summarise_rate_reduction_pct(list_mortality_base, "mortality_rate", "Baseline"),
  if (run_sim_acf) {
    summarise_rate_reduction_pct_for_scenarios(
      list_mortality_acf_sc,
      acf_scenario_model_labels,
      "mortality_rate"
    )
  } else {
    empty_reduction_quant()
  },
  if (run_sim_acf100) {
    summarise_rate_reduction_pct_for_scenarios(
      list_mortality_acf100_sc,
      paste0(acf_scenario_model_labels, " (ACF 100%)"),
      "mortality_rate"
    )
  } else {
    empty_reduction_quant()
  },
  if (run_sim_tpt) {
    summarise_rate_reduction_pct_for_scenarios(
      list_mortality_tpt_sc,
      tpt_scenario_model_labels,
      "mortality_rate"
    )
  } else {
    empty_reduction_quant()
  },
  if (run_sim_vac) {
    dplyr::bind_rows(
      summarise_rate_reduction_pct_for_scenarios(
        list_mortality_vac_v_i_sc,
        vac_v_i_scenario_model_labels,
        "mortality_rate"
      ),
      summarise_rate_reduction_pct_for_scenarios(
        list_mortality_vac_v_d_sc,
        vac_v_d_scenario_model_labels,
        "mortality_rate"
      )
    )
  } else {
    empty_reduction_quant()
  }
)
if (!"period" %in% names(reduction_percent_mortality_all)) {
  reduction_percent_mortality_all <- empty_reduction_quant()
}

reduction_percent_all <- dplyr::bind_rows(
  reduction_percent_incidence_all %>%
    dplyr::mutate(outcome = "TB incidence"),
  reduction_percent_mortality_all %>%
    dplyr::mutate(outcome = "TB mortality")
)
if (nrow(reduction_percent_all) == 0L) {
  reduction_percent_all <- empty_reduction_quant() %>%
    dplyr::mutate(outcome = character())
} else {
  reduction_percent_all <- reduction_percent_all %>%
    dplyr::select(outcome, period, model, q025, q50, q975)
}

# ---- ACF S5 + TPT + vaccination combination summaries ----
incidence_combo_quant_by_sc <- vector("list", n_combo)
mortality_combo_quant_by_sc <- vector("list", n_combo)
incidence_combo_multi <- dplyr::tibble()
mortality_combo_multi <- dplyr::tibble()
incidence_combo_base_quant <- dplyr::tibble()
mortality_combo_base_quant <- dplyr::tibble()
reduction_combo_incidence <- dplyr::tibble()
reduction_combo_mortality <- dplyr::tibble()

if (run_sim_combo) {
  incidence_combo_base_quant <- dplyr::bind_rows(list_incidence_combo_base) %>%
    dplyr::group_by(.data$year) %>%
    dplyr::summarise(
      q025 = stats::quantile(.data$incidence_rate, probs = 0.025, na.rm = TRUE),
      q50 = stats::quantile(.data$incidence_rate, probs = 0.5, na.rm = TRUE),
      q975 = stats::quantile(.data$incidence_rate, probs = 0.975, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::mutate(model = "Baseline")
  mortality_combo_base_quant <- dplyr::bind_rows(list_mortality_combo_base) %>%
    dplyr::group_by(.data$year) %>%
    dplyr::summarise(
      q025 = stats::quantile(.data$mortality_rate, probs = 0.025, na.rm = TRUE),
      q50 = stats::quantile(.data$mortality_rate, probs = 0.5, na.rm = TRUE),
      q975 = stats::quantile(.data$mortality_rate, probs = 0.975, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::mutate(model = "Baseline")

  for (ic in seq_len(n_combo)) {
    incidence_combo_quant_by_sc[[ic]] <- dplyr::bind_rows(list_incidence_combo[[ic]]) %>%
      dplyr::group_by(.data$year) %>%
      dplyr::summarise(
        q025 = stats::quantile(.data$incidence_rate, probs = 0.025, na.rm = TRUE),
        q50 = stats::quantile(.data$incidence_rate, probs = 0.5, na.rm = TRUE),
        q975 = stats::quantile(.data$incidence_rate, probs = 0.975, na.rm = TRUE),
        .groups = "drop"
      ) %>%
      dplyr::mutate(model = combo_scenario_model_labels[ic])
    mortality_combo_quant_by_sc[[ic]] <- dplyr::bind_rows(list_mortality_combo[[ic]]) %>%
      dplyr::group_by(.data$year) %>%
      dplyr::summarise(
        q025 = stats::quantile(.data$mortality_rate, probs = 0.025, na.rm = TRUE),
        q50 = stats::quantile(.data$mortality_rate, probs = 0.5, na.rm = TRUE),
        q975 = stats::quantile(.data$mortality_rate, probs = 0.975, na.rm = TRUE),
        .groups = "drop"
      ) %>%
      dplyr::mutate(model = combo_scenario_model_labels[ic])
  }
  incidence_combo_multi <- dplyr::bind_rows(incidence_combo_quant_by_sc)
  mortality_combo_multi <- dplyr::bind_rows(mortality_combo_quant_by_sc)
  reduction_combo_incidence <- dplyr::bind_rows(lapply(seq_len(n_combo), function(ic) {
    summarise_rate_reduction_pct(
      list_incidence_combo[[ic]],
      "incidence_rate",
      combo_scenario_model_labels[ic],
      end_years = combo_cumulate_end_years
    ) %>%
      dplyr::mutate(
        tpt_idx = combo_grid$kt[ic],
        vac_idx = combo_grid$kv[ic],
        tpt_label = tpt_scenario_model_labels[combo_grid$kt[ic]],
        vac_label = vac_combo_short_labels[combo_grid$kv[ic]]
      )
  }))
  reduction_combo_mortality <- dplyr::bind_rows(lapply(seq_len(n_combo), function(ic) {
    summarise_rate_reduction_pct(
      list_mortality_combo[[ic]],
      "mortality_rate",
      combo_scenario_model_labels[ic],
      end_years = combo_cumulate_end_years
    ) %>%
      dplyr::mutate(
        tpt_idx = combo_grid$kt[ic],
        vac_idx = combo_grid$kv[ic],
        tpt_label = tpt_scenario_model_labels[combo_grid$kt[ic]],
        vac_label = vac_combo_short_labels[combo_grid$kv[ic]]
      )
  }))
  combo_reduction_all <- dplyr::bind_rows(
    reduction_combo_incidence %>% dplyr::mutate(outcome = "TB incidence"),
    reduction_combo_mortality %>% dplyr::mutate(outcome = "TB mortality")
  )
} else {
  combo_reduction_all <- dplyr::tibble()
}

# ---- Cross arms: annual counts + incidence/mortality pathway distributions ----
# Arms: Baseline + S5 ACF (primary or 100%) + highest TPT + highest v_i + highest v_d
save_cross_count_and_pathway_plots <- function(
    acf_coverage_label,
    file_tag,
    list_inc_acf_arm,
    list_mort_acf_arm,
    list_inc_dist_acf_arm,
    list_mort_dist_acf_arm,
    use_acf_arm) {
  if (!isTRUE(output_whe)) {
    return(invisible(NULL))
  }
  label_base <- "Baseline"
  label_s5 <- paste0(
    acf_scenario_model_labels[cross_count_acf_idx],
    " (", acf_coverage_label, ")"
  )
  label_tpt <- if (n_tpt_sc > 0L) tpt_scenario_model_labels[cross_count_tpt_idx] else NA_character_
  label_vi <- if (n_vac_sc > 0L) vac_v_i_scenario_model_labels[cross_count_vac_idx] else NA_character_
  label_vd <- if (n_vac_sc > 0L) vac_v_d_scenario_model_labels[cross_count_vac_idx] else NA_character_
  levels_cross <- c(
    label_base,
    if (isTRUE(use_acf_arm)) label_s5,
    if (run_sim_tpt) label_tpt,
    if (run_sim_vac) label_vi,
    if (run_sim_vac) label_vd
  )
  levels_cross <- levels_cross[!is.na(levels_cross)]
  if (length(levels_cross) <= 1L) {
    return(invisible(NULL))
  }

  count_inc_parts <- list(summarise_annual_count(list_incidence_base, "incidence_number", label_base))
  count_mort_parts <- list(summarise_annual_count(list_mortality_base, "mortality_number", label_base))
  if (isTRUE(use_acf_arm)) {
    count_inc_parts[[length(count_inc_parts) + 1L]] <- summarise_annual_count(
      list_inc_acf_arm, "incidence_number", label_s5
    )
    count_mort_parts[[length(count_mort_parts) + 1L]] <- summarise_annual_count(
      list_mort_acf_arm, "mortality_number", label_s5
    )
  }
  if (run_sim_tpt) {
    count_inc_parts[[length(count_inc_parts) + 1L]] <- summarise_annual_count(
      list_incidence_tpt_sc[[cross_count_tpt_idx]], "incidence_number", label_tpt
    )
    count_mort_parts[[length(count_mort_parts) + 1L]] <- summarise_annual_count(
      list_mortality_tpt_sc[[cross_count_tpt_idx]], "mortality_number", label_tpt
    )
  }
  if (run_sim_vac) {
    count_inc_parts[[length(count_inc_parts) + 1L]] <- summarise_annual_count(
      list_incidence_vac_v_i_sc[[cross_count_vac_idx]], "incidence_number", label_vi
    )
    count_mort_parts[[length(count_mort_parts) + 1L]] <- summarise_annual_count(
      list_mortality_vac_v_i_sc[[cross_count_vac_idx]], "mortality_number", label_vi
    )
    count_inc_parts[[length(count_inc_parts) + 1L]] <- summarise_annual_count(
      list_incidence_vac_v_d_sc[[cross_count_vac_idx]], "incidence_number", label_vd
    )
    count_mort_parts[[length(count_mort_parts) + 1L]] <- summarise_annual_count(
      list_mortality_vac_v_d_sc[[cross_count_vac_idx]], "mortality_number", label_vd
    )
  }
  count_compare_df <- dplyr::bind_rows(
    dplyr::bind_rows(count_inc_parts) %>% dplyr::mutate(outcome = "Incident TB cases"),
    dplyr::bind_rows(count_mort_parts) %>% dplyr::mutate(outcome = "TB deaths")
  ) %>%
    dplyr::mutate(
      model = factor(.data$model, levels = levels_cross),
      outcome = factor(.data$outcome, levels = c("Incident TB cases", "TB deaths"))
    )
  utils::write.csv(
    count_compare_df,
    paste0("output/data/annual_incidence_mortality_counts_", file_tag, "_", output_name, ".csv"),
    row.names = FALSE,
    fileEncoding = "UTF-8"
  )
  cat("Annual incidence/mortality count CSV saved (", file_tag, ").\n", sep = "")

  if (!identical(file_tag, "cross_acf100")) {
    return(invisible(NULL))
  }

  inc_list <- list()
  inc_labels <- character()
  if (run_zero_int_for_mort_dist && length(list_inc_dist_base) > 0L) {
    inc_list[[length(inc_list) + 1L]] <- list_inc_dist_base
    inc_labels <- c(inc_labels, label_base)
  }
  if (isTRUE(use_acf_arm) && length(list_inc_dist_acf_arm) > 0L) {
    inc_list[[length(inc_list) + 1L]] <- list_inc_dist_acf_arm
    inc_labels <- c(inc_labels, label_s5)
  }
  if (run_sim_tpt) {
    inc_list[[length(inc_list) + 1L]] <- list_inc_dist_tpt_sc[[cross_count_tpt_idx]]
    inc_labels <- c(inc_labels, label_tpt)
  }
  if (run_sim_vac) {
    inc_list[[length(inc_list) + 1L]] <- list_inc_dist_vac_v_i_sc[[cross_count_vac_idx]]
    inc_labels <- c(inc_labels, label_vi)
    inc_list[[length(inc_list) + 1L]] <- list_inc_dist_vac_v_d_sc[[cross_count_vac_idx]]
    inc_labels <- c(inc_labels, label_vd)
  }
  if (length(inc_list) > 0L) {
    save_incidence_dist_outputs(
      summarise_incidence_dist_by_sc(inc_list, inc_labels),
      file_tag,
      output_name,
      output_whe,
      file_stem = "incidence_distribution"
    )
  }

  mort_list <- list()
  mort_labels <- character()
  if (run_zero_int_for_mort_dist && length(list_mort_dist_base) > 0L) {
    mort_list[[length(mort_list) + 1L]] <- list_mort_dist_base
    mort_labels <- c(mort_labels, label_base)
  }
  if (isTRUE(use_acf_arm) && length(list_mort_dist_acf_arm) > 0L) {
    mort_list[[length(mort_list) + 1L]] <- list_mort_dist_acf_arm
    mort_labels <- c(mort_labels, label_s5)
  }
  if (run_sim_tpt && length(list_mort_dist_tpt) > 0L) {
    mort_list[[length(mort_list) + 1L]] <- list_mort_dist_tpt
    mort_labels <- c(mort_labels, label_tpt)
  }
  if (run_sim_vac && length(list_mort_dist_vac_v_i) > 0L) {
    mort_list[[length(mort_list) + 1L]] <- list_mort_dist_vac_v_i
    mort_labels <- c(mort_labels, label_vi)
  }
  if (run_sim_vac && length(list_mort_dist_vac_v_d) > 0L) {
    mort_list[[length(mort_list) + 1L]] <- list_mort_dist_vac_v_d
    mort_labels <- c(mort_labels, label_vd)
  }
  if (length(mort_list) > 0L) {
    save_incidence_dist_outputs(
      summarise_incidence_dist_by_sc(mort_list, mort_labels),
      file_tag,
      output_name,
      output_whe,
      file_stem = "mortality_distribution"
    )
  }
  invisible(NULL)
}

# Primary ACF coverage (acf_range)
if (run_sim_acf || run_sim_tpt || run_sim_vac) {
  save_cross_count_and_pathway_plots(
    acf_coverage_label = paste0("ACF ", round(100 * acf_range), "%"),
    file_tag = "cross",
    list_inc_acf_arm = if (run_sim_acf) list_incidence_acf_sc[[cross_count_acf_idx]] else list(),
    list_mort_acf_arm = if (run_sim_acf) list_mortality_acf_sc[[cross_count_acf_idx]] else list(),
    list_inc_dist_acf_arm = if (run_sim_acf) list_inc_dist_acf_sc[[cross_count_acf_idx]] else list(),
    list_mort_dist_acf_arm = if (run_sim_acf) list_mort_dist_s5 else list(),
    use_acf_arm = isTRUE(run_sim_acf)
  )
}

# Extra set with S5 at 100% ACF coverage
if (run_sim_acf100 || run_sim_tpt || run_sim_vac) {
  save_cross_count_and_pathway_plots(
    acf_coverage_label = "ACF 100%",
    file_tag = "cross_acf100",
    list_inc_acf_arm = if (run_sim_acf100) list_incidence_acf100_sc[[cross_count_acf_idx]] else list(),
    list_mort_acf_arm = if (run_sim_acf100) list_mortality_acf100_sc[[cross_count_acf_idx]] else list(),
    list_inc_dist_acf_arm = if (run_sim_acf100) list_inc_dist_acf100_sc[[cross_count_acf_idx]] else list(),
    list_mort_dist_acf_arm = if (run_sim_acf100) list_mort_dist_s5_100 else list(),
    use_acf_arm = isTRUE(run_sim_acf100)
  )
}

if (output_whe) {
  # ---- CSV inputs consumed by plot_allResult*.R ----
  plot_data_pfx <- paste0("output/data/plot_data_", output_name, "_")
  save_plot_df <- function(obj, stem) {
    df <- as.data.frame(obj)
    if ("model" %in% names(df) && is.factor(df$model)) {
      df$model <- as.character(df$model)
    }
    utils::write.csv(
      df,
      paste0(plot_data_pfx, stem, ".csv"),
      row.names = FALSE,
      fileEncoding = "UTF-8"
    )
  }

  save_plot_df(cumulative_incidence_averted_all, "cumulative_incidence_cases_averted")
  save_plot_df(cumulative_mortality_averted_all, "cumulative_tb_deaths_averted")
  save_plot_df(reduction_percent_all, "reduction_percent_burden")

  if (run_sim_combo) {
    save_plot_df(incidence_combo_base_quant, "combo_S5_incidence_baseline")
    save_plot_df(mortality_combo_base_quant, "combo_S5_mortality_baseline")
    save_plot_df(incidence_combo_multi, "combo_S5_incidence_by_combination")
    save_plot_df(mortality_combo_multi, "combo_S5_mortality_by_combination")
    save_plot_df(combo_reduction_all, "combo_S5_reduction_percent")
  }
  if (run_sim_acf) {
    save_plot_df(incidence_quant, "incidence_acf_by_scenario")
    save_plot_df(mortality_quant, "mortality_acf_by_scenario")
    save_plot_df(subclinical_quant, "subclinical_acf_by_scenario")
  }
  if (run_sim_acf100) {
    save_plot_df(incidence_acf100_quant, "incidence_acf100_by_scenario")
    save_plot_df(mortality_acf100_quant, "mortality_acf100_by_scenario")
    save_plot_df(subclinical_acf100_quant, "subclinical_acf100_by_scenario")
    save_plot_df(
      summarise_cumulative_averted_for_scenarios(
        list_incidence_base,
        list_incidence_acf100_sc,
        acf_scenario_model_labels,
        "incidence_number"
      ),
      "cumulative_incidence_cases_averted_acf100"
    )
    save_plot_df(
      summarise_cumulative_averted_for_scenarios(
        list_mortality_base,
        list_mortality_acf100_sc,
        acf_scenario_model_labels,
        "mortality_number"
      ),
      "cumulative_tb_deaths_averted_acf100"
    )
    save_plot_df(
      dplyr::bind_rows(
        summarise_rate_reduction_pct(list_incidence_base, "incidence_rate", "Baseline") %>%
          dplyr::mutate(outcome = "TB incidence"),
        summarise_rate_reduction_pct_for_scenarios(
          list_incidence_acf100_sc, acf_scenario_model_labels, "incidence_rate"
        ) %>%
          dplyr::mutate(outcome = "TB incidence"),
        summarise_rate_reduction_pct(list_mortality_base, "mortality_rate", "Baseline") %>%
          dplyr::mutate(outcome = "TB mortality"),
        summarise_rate_reduction_pct_for_scenarios(
          list_mortality_acf100_sc, acf_scenario_model_labels, "mortality_rate"
        ) %>%
          dplyr::mutate(outcome = "TB mortality")
      ) %>%
        dplyr::select(outcome, period, model, q025, q50, q975),
      "reduction_percent_burden_acf100"
    )
  }
  if (run_sim_tpt) {
    incidence_tpt_out <- dplyr::bind_rows(
      incidence_base_quant %>% dplyr::mutate(model = "Baseline"),
      incidence_tpt_multi
    ) %>%
      dplyr::mutate(model = factor(.data$model, levels = tpt_plot_model_levels))
    mortality_tpt_out <- dplyr::bind_rows(
      mortality_base_quant %>% dplyr::mutate(model = "Baseline"),
      mortality_tpt_multi
    ) %>%
      dplyr::mutate(model = factor(.data$model, levels = tpt_plot_model_levels))
    subclinical_tpt_out <- dplyr::bind_rows(
      subclinical_base_quant %>% dplyr::mutate(model = "Baseline"),
      subclinical_tpt_multi
    ) %>%
      dplyr::mutate(model = factor(.data$model, levels = tpt_plot_model_levels))
    save_plot_df(incidence_tpt_out, "incidence_tpt_vs_baseline")
    save_plot_df(mortality_tpt_out, "mortality_tpt_vs_baseline")
    save_plot_df(subclinical_tpt_out, "subclinical_tpt_vs_baseline")
  }
  if (run_sim_vac) {
    incidence_vac_v_i_out <- dplyr::bind_rows(
      incidence_base_quant %>% dplyr::mutate(model = "Baseline"),
      incidence_vac_v_i_multi
    ) %>%
      dplyr::mutate(model = factor(.data$model, levels = vac_v_i_plot_model_levels))
    mortality_vac_v_i_out <- dplyr::bind_rows(
      mortality_base_quant %>% dplyr::mutate(model = "Baseline"),
      mortality_vac_v_i_multi
    ) %>%
      dplyr::mutate(model = factor(.data$model, levels = vac_v_i_plot_model_levels))
    subclinical_vac_v_i_out <- dplyr::bind_rows(
      subclinical_base_quant %>% dplyr::mutate(model = "Baseline"),
      subclinical_vac_v_i_multi
    ) %>%
      dplyr::mutate(model = factor(.data$model, levels = vac_v_i_plot_model_levels))
    incidence_vac_v_d_out <- dplyr::bind_rows(
      incidence_base_quant %>% dplyr::mutate(model = "Baseline"),
      incidence_vac_v_d_multi
    ) %>%
      dplyr::mutate(model = factor(.data$model, levels = vac_v_d_plot_model_levels))
    mortality_vac_v_d_out <- dplyr::bind_rows(
      mortality_base_quant %>% dplyr::mutate(model = "Baseline"),
      mortality_vac_v_d_multi
    ) %>%
      dplyr::mutate(model = factor(.data$model, levels = vac_v_d_plot_model_levels))
    subclinical_vac_v_d_out <- dplyr::bind_rows(
      subclinical_base_quant %>% dplyr::mutate(model = "Baseline"),
      subclinical_vac_v_d_multi
    ) %>%
      dplyr::mutate(model = factor(.data$model, levels = vac_v_d_plot_model_levels))
    save_plot_df(incidence_vac_v_i_out, "incidence_vac_v_i_vs_baseline")
    save_plot_df(mortality_vac_v_i_out, "mortality_vac_v_i_vs_baseline")
    save_plot_df(subclinical_vac_v_i_out, "subclinical_vac_v_i_vs_baseline")
    save_plot_df(incidence_vac_v_d_out, "incidence_vac_v_d_vs_baseline")
    save_plot_df(mortality_vac_v_d_out, "mortality_vac_v_d_vs_baseline")
    save_plot_df(subclinical_vac_v_d_out, "subclinical_vac_v_d_vs_baseline")
  }

  plot_constants <- data.frame(
    n_run = n_run,
    output_name = output_name,
    run_sim_acf = run_sim_acf,
    run_sim_acf100 = run_sim_acf100,
    acf_range = acf_range,
    acf_range_100 = acf_range_100,
    run_sim_tpt = run_sim_tpt,
    run_sim_vac = run_sim_vac,
    run_sim_combo = run_sim_combo,
    run_sim_acf_B_All1 = run_sim_acf_B_All1,
    n_combo = n_combo,
    x_year_lo = 1980,
    x_year_hi = 2050,
    combo_x_year_hi = calendar_year_hi_combo,
    nyears_intervention = nyears_intervention,
    incidence_y_max = 180,
    mortality_y_max = 15,
    incidence_2030_target = incidence_2030_target,
    incidence_2035_target = incidence_2035_target,
    incidence_2050_target = incidence_2050_target,
    mortality_2030_target = mortality_2030_target,
    mortality_2035_target = mortality_2035_target,
    stringsAsFactors = FALSE
  )
  utils::write.csv(
    plot_constants,
    paste0(plot_data_pfx, "plot_constants.csv"),
    row.names = FALSE,
    fileEncoding = "UTF-8"
  )
  cat("Plot-data CSVs written with prefix ", plot_data_pfx, "\n", sep = "")
}

# ---- Incident cases by source (Lf / Ls / R), cross ACF100 only ----
if (isTRUE(output_whe)) {
  save_incidence_source_dual_plots(
    paste0(
      "output/data/incidence_distribution_cross_acf100_",
      output_name,
      ".csv"
    ),
    "cross_acf100",
    output_name,
    output_whe
  )
}

# ---- Figure S20: Baseline + B_All1 monthly ACF (subclinical proportion CSV only) ----
# Requires model_function_acf_permonth.R (year x month x stratum x age). Baseline
# subclinical reuses list_subclinical_base from model_function_npi.R (same model_base).
if (isTRUE(run_sim_acf_B_All1)) {
  cat("Figure S20: sourcing monthly ACF engine and running B_All1...\n")
  source("model_function_acf_permonth.R")

  acf_d_B <- array(0, dim = c(nyears_intervention, 12L, 4L, 101L))
  acf_d_B[acf_year_lo:acf_year_hi, 1:12, 1:4, 16:101] <- 1.0
  acf_para_B_All1 <- list(
    acf_detection = acf_d_B,
    acf_treatment = c(0.9, 0.9, 0.9, 0.9)
  )

  list_subclinical_B_All1 <- vector("list", n_run)
  sim_pb_B <- utils::txtProgressBar(min = 0, max = n_run, style = 3)
  for (r in seq_len(n_run)) {
    sim_B <- model_intervention(
      newunfixed,
      acf_para_B_All1,
      tpt_para_zero,
      vac_para_v_i_zero,
      vac_para_v_d_zero,
      c(1:7),
      1
    )
    list_subclinical_B_All1[[r]] <- clip_to_report_year(
      prepare_subclinical_run(sim_B[[5]], r)
    )
    utils::setTxtProgressBar(sim_pb_B, r)
  }
  close(sim_pb_B)

  subclinical_B_All1_out <- dplyr::bind_rows(
    summarise_subclinical_runs(list_subclinical_base, "Baseline"),
    summarise_subclinical_runs(list_subclinical_B_All1, "B_All1")
  )
  out_csv_B_All1 <- "output/data/subclinical_proportion_acf_100permonth_test_B_All1.csv"
  if (isTRUE(output_whe)) {
    utils::write.csv(
      subclinical_B_All1_out,
      out_csv_B_All1,
      row.names = FALSE,
      fileEncoding = "UTF-8"
    )
    cat("Wrote ", out_csv_B_All1, " (Figure S20)\n", sep = "")
  }
}

end_time <- proc.time()
end_time - start_time

