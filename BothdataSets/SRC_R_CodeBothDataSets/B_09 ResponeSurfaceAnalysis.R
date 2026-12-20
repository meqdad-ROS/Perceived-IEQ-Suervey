# =============================================================================
# Response Surface Methodology (RSM) & Response Surface Analysis (RSA)
# Indoor Environmental Quality (IEQ) Sensitivity & Performance Dataset
# =============================================================================
# Features:
#   - Safe package checks & namespace-clean execution (avoids MASS/dplyr masking)
#   - Defensive CSV path resolution, column validation, & missing-data audit
#   - Model-specific complete-case handling (prevents unnecessary listwise loss)
#   - Exact coded.data() + rsm(SO) models verified against explicit lm() models
#   - Canonical analysis, bounding-box & convex-hull extrapolation checks,
#     plus multi-start constrained optimization within observed data bounds
#   - Steepest ascent & descent ridge analysis (with original-scale decoding)
#   - Analytical OLS, HC3 heteroscedasticity-robust, & 2,000-rep bootstrap RSA
#     congruence/incongruence tests (a1, a2, a3, a4)
#   - Assumption tests (Shapiro-Wilk, Breusch-Pagan, Durbin-Watson), outlier
#     audit (Cook's D, studentized residuals), linear & full-model VIF
#   - Robust regression (MASS::rlm) comparison for all 3 models
#   - Exports 13 tables/reports + .rds workspace + 300 DPI PNG & PDF figures
# =============================================================================

# =============================================================================
# SECTION 0: Configuration & Package Verification
# =============================================================================

set.seed(2026)

BASE_DIR <- "/home/meqdad/Dropbox/Code packages/Research result-Sreejt-Meqdad/Analysis/analysis with sreajeth"

INPUT_CANDIDATES <- c(
  "BothdataSets/Source_DataSets_/BothDataSetsfull-Cleaned-Cleaned.csv",
  file.path(BASE_DIR, "BothdataSets/Source_DataSets_/BothDataSetsfull-Cleaned-Cleaned.csv"),
  file.path(BASE_DIR, "BothdataSets/Exploratory Factor Analysis/group_cfa_factors_input_data.csv")
)

OUTPUT_DIR <- file.path(BASE_DIR, "BothdataSets/Results")
TABLE_DIR  <- file.path(OUTPUT_DIR, "tables")
PLOT_DIR   <- file.path(OUTPUT_DIR, "plots")

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TABLE_DIR,  recursive = TRUE, showWarnings = FALSE)
dir.create(PLOT_DIR,   recursive = TRUE, showWarnings = FALSE)

N_BOOT       <- 2000L
RIDGE_DISTS  <- seq(0, 2.0, by = 0.25)
ALPHA        <- 0.05
SAVE_PDF     <- TRUE
PNG_DPI      <- 300

# Verify required packages (does not attach MASS or car globally to prevent masking)
required_pkgs <- c(
  "rsm", "ggplot2", "dplyr", "tidyr", "viridis",
  "lmtest", "car", "MASS", "sandwich", "gridExtra"
)

missing_pkgs <- required_pkgs[!vapply(
  required_pkgs, requireNamespace, logical(1), quietly = TRUE
)]

if (length(missing_pkgs) > 0) {
  stop(
    "Missing required R package(s): ", paste(missing_pkgs, collapse = ", "), "\n",
    "Run: install.packages(c(",
    paste(sprintf('"%s"', missing_pkgs), collapse = ", "), "))"
  )
}

suppressPackageStartupMessages({
  library(rsm)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(viridis)
  library(lmtest)
  library(sandwich)
  library(gridExtra)
})

# =============================================================================
# SECTION 1: Utility & Helper Functions
# =============================================================================

# Adjusted Fisher-Pearson skewness (G1)
calc_skewness <- function(x) {
  x <- x[is.finite(x)]
  n <- length(x)
  if (n < 3) return(NA_real_)
  s <- stats::sd(x)
  if (!is.finite(s) || s == 0) return(NA_real_)
  sum(((x - mean(x)) / s)^3) * (n / ((n - 1) * (n - 2)))
}

# Adjusted excess kurtosis (G2)
calc_excess_kurtosis <- function(x) {
  x <- x[is.finite(x)]
  n <- length(x)
  if (n < 4) return(NA_real_)
  s <- stats::sd(x)
  if (!is.finite(s) || s == 0) return(NA_real_)
  ((n * (n + 1)) / ((n - 1) * (n - 2) * (n - 3))) * sum(((x - mean(x)) / s)^4) -
    (3 * (n - 1)^2) / ((n - 2) * (n - 3))
}

# Safe ray-casting point-in-polygon check for 2D convex hull containment
point_in_poly <- function(px, py, vx, vy) {
  n <- length(vx)
  if (n < 3 || !is.finite(px) || !is.finite(py)) return(FALSE)
  inside <- FALSE
  j <- n
  for (i in seq_len(n)) {
    yi_gt <- (vy[i] > py)
    yj_gt <- (vy[j] > py)
    if (yi_gt != yj_gt) {
      x_int <- (vx[j] - vx[i]) * (py - vy[i]) / (vy[j] - vy[i]) + vx[i]
      if (px < x_int) inside <- !inside
    }
    j <- i
  }
  inside
}

# Format literal coding formula cleanly for rsm::coded.data()
fmt_coding <- function(lhs, col_name, center, scale_val) {
  if (center >= 0) {
    stats::as.formula(
      sprintf("%s ~ (%s - %.10f) / %.10f", lhs, col_name, center, scale_val),
      env = globalenv()
    )
  } else {
    stats::as.formula(
      sprintf("%s ~ (%s + %.10f) / %.10f", lhs, col_name, abs(center), scale_val),
      env = globalenv()
    )
  }
}

# Save ggplot2 object as 300 DPI PNG (+ optional vector PDF)
save_gg <- function(plot_obj, filename_base, width_in, height_in) {
  ggplot2::ggsave(
    filename = file.path(PLOT_DIR, paste0(filename_base, ".png")),
    plot     = plot_obj,
    width    = width_in,
    height   = height_in,
    dpi      = PNG_DPI,
    bg       = "white"
  )
  if (SAVE_PDF) {
    ggplot2::ggsave(
      filename = file.path(PLOT_DIR, paste0(filename_base, ".pdf")),
      plot     = plot_obj,
      width    = width_in,
      height   = height_in,
      bg       = "white"
    )
  }
}

# Save base-R graphics expression as 300 DPI PNG (+ optional vector PDF)
save_base <- function(draw_fn, filename_base, width_in, height_in) {
  # PNG
  png_path <- file.path(PLOT_DIR, paste0(filename_base, ".png"))
  grDevices::png(filename = png_path, width = width_in, height = height_in,
                 units = "in", res = PNG_DPI, bg = "white")
  png_dev <- grDevices::dev.cur()
  tryCatch(
    draw_fn(),
    finally = {
      if (png_dev %in% grDevices::dev.list()) grDevices::dev.off(png_dev)
    }
  )
  
  # PDF
  if (SAVE_PDF) {
    pdf_path <- file.path(PLOT_DIR, paste0(filename_base, ".pdf"))
    grDevices::pdf(file = pdf_path, width = width_in, height = height_in, bg = "white")
    pdf_dev <- grDevices::dev.cur()
    tryCatch(
      draw_fn(),
      finally = {
        if (pdf_dev %in% grDevices::dev.list()) grDevices::dev.off(pdf_dev)
      }
    )
  }
}

# Extract clean steepest ascent/descent ridge path decoded to original units
extract_ridge <- function(rsm_mod, dists, descent, m1, s1, m2, s2, rx1, rx2, model_id, y_label) {
  raw <- tryCatch(
    rsm::steepest(rsm_mod, dist = dists, descent = descent),
    error = function(e) NULL
  )
  if (is.null(raw) || nrow(raw) == 0) return(NULL)
  
  df <- as.data.frame(raw)
  # Strip rsm's visual separator column "|" if present
  keep <- intersect(c("dist", "x1", "x2", "yhat"), names(df))
  if (!all(c("dist", "x1", "x2", "yhat") %in% keep)) return(NULL)
  
  df <- df[, keep, drop = FALSE]
  df$dist    <- as.numeric(df$dist)
  df$x1      <- as.numeric(df$x1)
  df$x2      <- as.numeric(df$x2)
  df$yhat    <- as.numeric(df$yhat)
  df$x1_orig <- df$x1 * s1 + m1
  df$x2_orig <- df$x2 * s2 + m2
  df$inside_bbox <- (df$x1 >= rx1[1] & df$x1 <= rx1[2] &
                       df$x2 >= rx2[1] & df$x2 <= rx2[2])
  df$direction <- if (descent) "Steepest Descent (Min)" else "Steepest Ascent (Max)"
  df$model_id  <- model_id
  df$outcome   <- y_label
  df[, c("model_id", "outcome", "direction", "dist",
         "x1", "x2", "x1_orig", "x2_orig", "yhat", "inside_bbox")]
}

# Run full RSM + RSA analysis pipeline for one 2-factor second-order model
analyze_rsm_model <- function(raw_df, spec, n_boot = N_BOOT, ridge_dists = RIDGE_DISTS) {
  x1_col <- spec$x1_col
  x2_col <- spec$x2_col
  y_col  <- spec$y_col
  
  # Model-specific complete cases (avoids deleting rows for unrelated NAs)
  df_mod <- raw_df[
    stats::complete.cases(raw_df[, c(x1_col, x2_col, y_col)]),
    c(x1_col, x2_col, y_col),
    drop = FALSE
  ]
  n_obs <- nrow(df_mod)
  if (n_obs < 10) {
    stop(spec$id, ": Insufficient complete observations (n = ", n_obs, ").")
  }
  
  m1 <- mean(df_mod[[x1_col]])
  s1 <- stats::sd(df_mod[[x1_col]])
  m2 <- mean(df_mod[[x2_col]])
  s2 <- stats::sd(df_mod[[x2_col]])
  my <- mean(df_mod[[y_col]])
  sy <- stats::sd(df_mod[[y_col]])
  
  if (any(!is.finite(c(s1, s2, sy))) || any(c(s1, s2, sy) <= 0)) {
    stop(spec$id, ": Zero or invalid SD detected in predictors or outcome.")
  }
  
  # Create coded dataset with literal numeric centering/scaling
  cd <- rsm::coded.data(
    df_mod,
    formulas = list(
      fmt_coding("x1", x1_col, m1, s1),
      fmt_coding("x2", x2_col, m2, s2)
    )
  )
  
  # Native rsm() second-order model (used for canonical, steepest, persp, LOF)
  rsm_mod <- rsm::rsm(
    stats::as.formula(paste0(y_col, " ~ SO(x1, x2)"), env = globalenv()),
    data = cd
  )
  rsm_sum <- summary(rsm_mod)
  
  # Mathematically equivalent explicit lm() models (clean names, VIF, HC3, boot)
  df_eq <- data.frame(
    y     = as.numeric(df_mod[[y_col]]),
    x1    = as.numeric(cd$x1),
    x2    = as.numeric(cd$x2),
    x1_x2 = as.numeric(cd$x1) * as.numeric(cd$x2),
    x1_sq = as.numeric(cd$x1)^2,
    x2_sq = as.numeric(cd$x2)^2
  )
  lm_fo <- stats::lm(y ~ x1 + x2, data = df_eq)
  lm_so <- stats::lm(y ~ x1 + x2 + x1_x2 + x1_sq + x2_sq, data = df_eq)
  
  # Verify exact numerical equivalence between rsm() and explicit lm()
  max_diff <- max(abs(stats::fitted(rsm_mod) - stats::fitted(lm_so)))
  if (max_diff > 1e-7) {
    warning(spec$id, ": fitted value mismatch between rsm() and lm(): ", max_diff)
  }
  
  # Model fit & incremental FO -> SO comparison
  so_sum   <- summary(lm_so)
  fo_sum   <- summary(lm_fo)
  f_stat   <- so_sum$fstatistic
  model_p  <- stats::pf(f_stat[1], f_stat[2], f_stat[3], lower.tail = FALSE)
  df_resid <- stats::df.residual(lm_so)
  rmse     <- sqrt(mean(stats::residuals(lm_so)^2))
  cohen_f2 <- so_sum$r.squared / (1 - so_sum$r.squared)
  
  fo_so_cmp <- stats::anova(lm_fo, lm_so)
  delta_r2  <- so_sum$r.squared - fo_sum$r.squared
  delta_f   <- as.numeric(fo_so_cmp$F[2])
  delta_p   <- as.numeric(fo_so_cmp$`Pr(>F)`[2])
  delta_f2  <- delta_r2 / (1 - so_sum$r.squared)
  
  fit_tbl <- data.frame(
    model_id    = spec$id,
    predictors  = paste(spec$x1_label, "+", spec$x2_label),
    outcome     = spec$y_label,
    n           = n_obs,
    x1_mean     = m1, x1_sd = s1,
    x2_mean     = m2, x2_sd = s2,
    y_mean      = my, y_sd  = sy,
    r2_fo       = fo_sum$r.squared,
    r2_so       = so_sum$r.squared,
    adj_r2_so   = so_sum$adj.r.squared,
    f_stat      = unname(f_stat[1]),
    df1         = unname(f_stat[2]),
    df2         = unname(f_stat[3]),
    p_value     = unname(model_p),
    rse         = so_sum$sigma,
    rmse        = rmse,
    cohen_f2    = cohen_f2,
    aic         = stats::AIC(lm_so),
    bic         = stats::BIC(lm_so),
    delta_r2_quad = delta_r2,
    delta_f_quad  = delta_f,
    delta_p_quad  = delta_p,
    delta_f2_quad = delta_f2,
    stringsAsFactors = FALSE
  )
  
  # Coefficient table: OLS + HC3 robust SEs + 95% CIs + standardized effect (b / SD_y)
  ols_mat <- so_sum$coefficients
  ci_ols  <- stats::confint(lm_so, level = 1 - ALPHA)
  v_hc3   <- sandwich::vcovHC(lm_so, type = "HC3")
  hc3_mat <- lmtest::coeftest(lm_so, vcov. = v_hc3)
  t_crit  <- stats::qt(1 - ALPHA / 2, df = df_resid)
  
  term_labels <- c(
    "(Intercept)" = "Intercept",
    "x1"          = paste0("x1: ", spec$x1_label),
    "x2"          = paste0("x2: ", spec$x2_label),
    "x1_x2"       = "x1:x2 (Interaction)",
    "x1_sq"       = paste0("x1^2 (", spec$x1_label, "^2)"),
    "x2_sq"       = paste0("x2^2 (", spec$x2_label, "^2)")
  )
  
  coef_tbl <- data.frame(
    model_id    = spec$id,
    outcome     = spec$y_label,
    term        = rownames(ols_mat),
    term_label  = unname(term_labels[rownames(ols_mat)]),
    estimate    = ols_mat[, "Estimate"],
    ols_se      = ols_mat[, "Std. Error"],
    ols_t       = ols_mat[, "t value"],
    ols_p       = ols_mat[, "Pr(>|t|)"],
    ci95_low    = ci_ols[, 1],
    ci95_high   = ci_ols[, 2],
    hc3_se      = hc3_mat[, "Std. Error"],
    hc3_t       = hc3_mat[, "t value"],
    hc3_p       = hc3_mat[, "Pr(>|t|)"],
    hc3_ci_low  = ols_mat[, "Estimate"] - t_crit * hc3_mat[, "Std. Error"],
    hc3_ci_high = ols_mat[, "Estimate"] + t_crit * hc3_mat[, "Std. Error"],
    # Note: for coded linear terms (SD=1), b/SD(y) is standardized Beta.
    # For quadratic/interaction terms, it is partially standardized (SD y per unit term).
    b_div_sd_y  = ols_mat[, "Estimate"] / sy,
    is_quadratic = rownames(ols_mat) %in% c("x1_x2", "x1_sq", "x2_sq"),
    stringsAsFactors = FALSE,
    row.names = NULL
  )
  
  # RSA congruence/incongruence parameters (a1, a2, a3, a4)
  # Parameter order in lm_so: (Intercept), x1, x2, x1_x2, x1_sq, x2_sq
  L <- rbind(
    a1_LOC_slope     = c(0,  1,  1,  0,  0,  0),
    a2_LOC_curvature = c(0,  0,  0,  1,  1,  1),
    a3_LOI_slope     = c(0,  1, -1,  0,  0,  0),
    a4_LOI_curvature = c(0,  0,  0, -1,  1,  1)
  )
  beta_hat <- stats::coef(lm_so)
  v_ols    <- stats::vcov(lm_so)
  
  rsa_est    <- as.numeric(L %*% beta_hat)
  rsa_se_ols <- sqrt(diag(L %*% v_ols %*% t(L)))
  rsa_t_ols  <- rsa_est / rsa_se_ols
  rsa_p_ols  <- 2 * stats::pt(-abs(rsa_t_ols), df = df_resid)
  
  rsa_se_hc3 <- sqrt(diag(L %*% v_hc3 %*% t(L)))
  rsa_t_hc3  <- rsa_est / rsa_se_hc3
  rsa_p_hc3  <- 2 * stats::pt(-abs(rsa_t_hc3), df = df_resid)
  
  # Non-parametric pairs bootstrap (2,000 resamples) for robust RSA CIs
  X_mat <- stats::model.matrix(lm_so)
  y_vec <- df_eq$y
  boot_mat <- t(replicate(n_boot, {
    idx <- sample.int(n_obs, n_obs, replace = TRUE)
    b   <- stats::lm.fit(X_mat[idx, , drop = FALSE], y_vec[idx])$coefficients
    if (length(b) != ncol(L) || any(!is.finite(b))) return(rep(NA_real_, nrow(L)))
    as.numeric(L %*% b)
  }))
  boot_ci <- apply(boot_mat, 2, stats::quantile, probs = c(0.025, 0.975), na.rm = TRUE)
  
  rsa_tbl <- data.frame(
    model_id    = spec$id,
    outcome     = spec$y_label,
    parameter   = rownames(L),
    formula     = c("b1 + b2", "b4 + b5 + b3", "b1 - b2", "b4 + b5 - b3"),
    estimate    = rsa_est,
    ols_se      = rsa_se_ols,
    ols_t       = rsa_t_ols,
    ols_p       = rsa_p_ols,
    ols_ci_low  = rsa_est - t_crit * rsa_se_ols,
    ols_ci_high = rsa_est + t_crit * rsa_se_ols,
    hc3_se      = rsa_se_hc3,
    hc3_t       = rsa_t_hc3,
    hc3_p       = rsa_p_hc3,
    hc3_ci_low  = rsa_est - t_crit * rsa_se_hc3,
    hc3_ci_high = rsa_est + t_crit * rsa_se_hc3,
    boot_ci_low  = unname(boot_ci[1, ]),
    boot_ci_high = unname(boot_ci[2, ]),
    stringsAsFactors = FALSE,
    row.names = NULL
  )
  
  # Canonical analysis, containment checks & bounded optimization
  canon <- tryCatch(rsm::canonical(rsm_mod), error = function(e) NULL)
  rx1   <- range(df_eq$x1, na.rm = TRUE)
  rx2   <- range(df_eq$x2, na.rm = TRUE)
  hull_idx <- grDevices::chull(df_eq$x1, df_eq$x2)
  hull_x1  <- df_eq$x1[hull_idx]
  hull_x2  <- df_eq$x2[hull_idx]
  
  xs_valid <- !is.null(canon) && !is.null(canon$xs) && all(is.finite(canon$xs))
  xs1 <- if (xs_valid) as.numeric(canon$xs[1]) else NA_real_
  xs2 <- if (xs_valid) as.numeric(canon$xs[2]) else NA_real_
  ev  <- if (!is.null(canon) && !is.null(canon$eigen$values)) as.numeric(canon$eigen$values) else c(NA_real_, NA_real_)
  
  surf_type <- if (any(!is.finite(ev))) {
    "Undetermined"
  } else {
    tol <- 1e-6 * max(1, max(abs(ev)))
    if (all(ev < -tol)) {
      "Maximum"
    } else if (all(ev > tol)) {
      "Minimum"
    } else if (any(ev > tol) && any(ev < -tol)) {
      "Saddle point"
    } else {
      "Ridge / Flat (near-zero eigenvalue)"
    }
  }
  
  inside_bbox <- xs_valid && (xs1 >= rx1[1] && xs1 <= rx1[2] && xs2 >= rx2[1] && xs2 <= rx2[2])
  inside_hull <- xs_valid && point_in_poly(xs1, xs2, hull_x1, hull_x2)
  
  yhat_xs <- yhat_xs_lwr <- yhat_xs_upr <- NA_real_
  if (xs_valid) {
    nd_xs <- data.frame(x1 = xs1, x2 = xs2, x1_x2 = xs1 * xs2, x1_sq = xs1^2, x2_sq = xs2^2)
    pr_xs <- stats::predict(lm_so, newdata = nd_xs, interval = "confidence", level = 1 - ALPHA)
    yhat_xs     <- as.numeric(pr_xs[1, "fit"])
    yhat_xs_lwr <- as.numeric(pr_xs[1, "lwr"])
    yhat_xs_upr <- as.numeric(pr_xs[1, "upr"])
  }
  
  # Multi-start constrained optimization within observed bounding box
  pred_fn <- function(par) {
    nd <- data.frame(
      x1 = par[1], x2 = par[2],
      x1_x2 = par[1] * par[2], x1_sq = par[1]^2, x2_sq = par[2]^2
    )
    as.numeric(stats::predict(lm_so, newdata = nd))
  }
  starts <- list(
    c(0, 0),
    c(rx1[1], rx2[1]), c(rx1[1], rx2[2]),
    c(rx1[2], rx2[1]), c(rx1[2], rx2[2])
  )
  max_runs <- lapply(starts, function(st) {
    stats::optim(st, pred_fn, method = "L-BFGS-B",
                 lower = c(rx1[1], rx2[1]), upper = c(rx1[2], rx2[2]),
                 control = list(fnscale = -1))
  })
  min_runs <- lapply(starts, function(st) {
    stats::optim(st, pred_fn, method = "L-BFGS-B",
                 lower = c(rx1[1], rx2[1]), upper = c(rx1[2], rx2[2]))
  })
  best_max <- max_runs[[which.max(vapply(max_runs, `[[`, numeric(1), "value"))]]
  best_min <- min_runs[[which.min(vapply(min_runs, `[[`, numeric(1), "value"))]]
  
  opt_tbl <- data.frame(
    model_id         = spec$id,
    outcome          = spec$y_label,
    surface_type     = surf_type,
    eigenvalue_1     = ev[1],
    eigenvalue_2     = ev[2],
    xs_x1_coded      = xs1,
    xs_x2_coded      = xs2,
    xs_x1_orig       = if (xs_valid) xs1 * s1 + m1 else NA_real_,
    xs_x2_orig       = if (xs_valid) xs2 * s2 + m2 else NA_real_,
    yhat_at_xs       = yhat_xs,
    yhat_xs_ci_low   = yhat_xs_lwr,
    yhat_xs_ci_high  = yhat_xs_upr,
    xs_inside_bbox   = inside_bbox,
    xs_inside_hull   = inside_hull,
    obs_x1_min_coded = rx1[1], obs_x1_max_coded = rx1[2],
    obs_x2_min_coded = rx2[1], obs_x2_max_coded = rx2[2],
    bbox_max_x1_orig = best_max$par[1] * s1 + m1,
    bbox_max_x2_orig = best_max$par[2] * s2 + m2,
    bbox_max_yhat    = best_max$value,
    bbox_min_x1_orig = best_min$par[1] * s1 + m1,
    bbox_min_x2_orig = best_min$par[2] * s2 + m2,
    bbox_min_yhat    = best_min$value,
    stringsAsFactors = FALSE
  )
  
  # Ridge analyses (ascent & descent)
  ridge_asc  <- extract_ridge(rsm_mod, ridge_dists, FALSE, m1, s1, m2, s2, rx1, rx2, spec$id, spec$y_label)
  ridge_desc <- extract_ridge(rsm_mod, ridge_dists, TRUE,  m1, s1, m2, s2, rx1, rx2, spec$id, spec$y_label)
  ridge_tbl  <- dplyr::bind_rows(ridge_asc, ridge_desc)
  
  # Assumption diagnostics & influential points
  resid_so <- stats::residuals(lm_so)
  sw_test  <- if (n_obs >= 3 && n_obs <= 5000) stats::shapiro.test(resid_so) else NULL
  bp_test  <- lmtest::bptest(lm_so)
  dw_test  <- lmtest::dwtest(lm_so)
  cooks_d  <- stats::cooks.distance(lm_so)
  rstud    <- stats::rstudent(lm_so)
  
  diag_tbl <- data.frame(
    model_id         = spec$id,
    outcome          = spec$y_label,
    n                = n_obs,
    shapiro_W        = if (!is.null(sw_test)) unname(sw_test$statistic) else NA_real_,
    shapiro_p        = if (!is.null(sw_test)) sw_test$p.value else NA_real_,
    resid_skewness   = calc_skewness(resid_so),
    resid_ex_kurtosis = calc_excess_kurtosis(resid_so),
    bp_stat          = unname(bp_test$statistic),
    bp_df            = unname(bp_test$parameter),
    bp_p             = bp_test$p.value,
    dw_stat          = unname(dw_test$statistic),
    dw_p             = dw_test$p.value,
    n_outliers_rstud3 = sum(abs(rstud) > 3, na.rm = TRUE),
    n_cooks_gt_4_n    = sum(cooks_d > (4 / n_obs), na.rm = TRUE),
    max_cooks_d       = max(cooks_d, na.rm = TRUE),
    normality_met     = if (!is.null(sw_test)) sw_test$p.value >= ALPHA else NA,
    homoscedastic_met = bp_test$p.value >= ALPHA,
    stringsAsFactors  = FALSE
  )
  
  # Multicollinearity (VIF) for BOTH linear-only and full quadratic models
  vif_fo <- car::vif(lm_fo)
  vif_so <- car::vif(lm_so)
  vif_tbl <- dplyr::bind_rows(
    data.frame(model_id = spec$id, outcome = spec$y_label,
               model_spec = "Linear (FO)", term = names(vif_fo),
               vif = as.numeric(vif_fo), stringsAsFactors = FALSE),
    data.frame(model_id = spec$id, outcome = spec$y_label,
               model_spec = "Quadratic (SO)", term = names(vif_so),
               vif = as.numeric(vif_so), stringsAsFactors = FALSE)
  )
  
  # Robust regression (MASS::rlm) comparison for full second-order model
  rlm_fit <- tryCatch(
    MASS::rlm(y ~ x1 + x2 + x1_x2 + x1_sq + x2_sq, data = df_eq, method = "MM", maxit = 100),
    error = function(e) {
      MASS::rlm(y ~ x1 + x2 + x1_x2 + x1_sq + x2_sq, data = df_eq, method = "M", maxit = 100)
    }
  )
  rlm_mat <- summary(rlm_fit)$coefficients
  rlm_p   <- 2 * stats::pt(-abs(rlm_mat[, "t value"]), df = stats::df.residual(rlm_fit))
  
  robust_tbl <- data.frame(
    model_id    = spec$id,
    outcome     = spec$y_label,
    rlm_method  = rlm_fit$call$method,
    term        = rownames(rlm_mat),
    ols_est     = ols_mat[rownames(rlm_mat), "Estimate"],
    ols_p       = ols_mat[rownames(rlm_mat), "Pr(>|t|)"],
    hc3_p       = hc3_mat[rownames(rlm_mat), "Pr(>|t|)"],
    rlm_est     = rlm_mat[, "Value"],
    rlm_se      = rlm_mat[, "Std. Error"],
    rlm_t       = rlm_mat[, "t value"],
    rlm_p_approx = rlm_p,
    est_diff_pct = ifelse(abs(ols_mat[rownames(rlm_mat), "Estimate"]) > 1e-8,
                          100 * (rlm_mat[, "Value"] - ols_mat[rownames(rlm_mat), "Estimate"]) /
                            abs(ols_mat[rownames(rlm_mat), "Estimate"]),
                          NA_real_),
    stringsAsFactors = FALSE,
    row.names = NULL
  )
  
  # Sequential ANOVA table (rsm decomposition: FO, TWI, PQ, Lack-of-Fit)
  rsm_anova_tbl <- as.data.frame(stats::anova(rsm_mod))
  rsm_anova_tbl$term     <- rownames(rsm_anova_tbl)
  rsm_anova_tbl$model_id <- spec$id
  rsm_anova_tbl$outcome  <- spec$y_label
  rownames(rsm_anova_tbl) <- NULL
  
  list(
    spec          = spec,
    df_eq         = df_eq,
    m1 = m1, s1 = s1, m2 = m2, s2 = s2, my = my, sy = sy,
    rx1 = rx1, rx2 = rx2,
    rsm_mod       = rsm_mod,
    rsm_sum       = rsm_sum,
    lm_fo         = lm_fo,
    lm_so         = lm_so,
    rlm_fit       = rlm_fit,
    canon         = canon,
    fit_tbl       = fit_tbl,
    coef_tbl      = coef_tbl,
    rsa_tbl       = rsa_tbl,
    opt_tbl       = opt_tbl,
    ridge_tbl     = ridge_tbl,
    diag_tbl      = diag_tbl,
    vif_tbl       = vif_tbl,
    robust_tbl    = robust_tbl,
    rsm_anova_tbl = rsm_anova_tbl
  )
}

# =============================================================================
# SECTION 2: Load Data, Validate Schema & Audit Missingness
# =============================================================================

input_path <- INPUT_CANDIDATES[file.exists(INPUT_CANDIDATES)][1]
if (is.na(input_path)) {
  stop(
    "Could not locate BothDataSetsfull-Cleaned-Cleaned.csv. Checked:\n  - ",
    paste(INPUT_CANDIDATES, collapse = "\n  - ")
  )
}

data_raw <- utils::read.csv(input_path, stringsAsFactors = FALSE, check.names = TRUE)
names(data_raw) <- gsub("\\.", "_", names(data_raw))

sensitivity_cols <- c("AQ_sensitivity", "TC_sensitivity", "SQ_sensitivity", "LQ_sensitivity")
performance_cols <- c("Performance_under_AQ", "Performance_under_TC",
                      "Performance_under_LQ", "Performance_under_SQ")
effect_cols      <- c("Effect___LQ", "Effect___SQ", "Effect___AQ", "Effect___TC")
core_cols        <- c(sensitivity_cols, performance_cols, effect_cols)

missing_cols <- setdiff(core_cols, names(data_raw))
if (length(missing_cols) > 0) {
  stop(
    "Missing expected column(s): ", paste(missing_cols, collapse = ", "), "\n",
    "Available cleaned column names:\n  ", paste(names(data_raw), collapse = ", ")
  )
}

# Coerce core columns to numeric & track coercion-induced NAs explicitly
data_num <- data_raw
audit_rows <- lapply(core_cols, function(col) {
  orig_vec <- data_raw[[col]]
  orig_na  <- sum(is.na(orig_vec) | trimws(as.character(orig_vec)) == "")
  num_vec  <- suppressWarnings(as.numeric(orig_vec))
  data_num[[col]] <<- num_vec
  total_na <- sum(is.na(num_vec))
  data.frame(
    variable      = col,
    total_rows    = nrow(data_raw),
    valid_n       = sum(!is.na(num_vec)),
    orig_missing  = orig_na,
    coerced_to_na = max(0L, total_na - orig_na),
    total_missing = total_na,
    pct_missing   = round(100 * total_na / nrow(data_raw), 2),
    stringsAsFactors = FALSE
  )
})
missing_audit <- dplyr::bind_rows(audit_rows)

# Comprehensive parametric + non-parametric descriptive statistics
desc_rows <- lapply(core_cols, function(col) {
  x <- data_num[[col]]
  x_ok <- x[is.finite(x)]
  data.frame(
    variable     = col,
    n            = length(x_ok),
    missing      = sum(!is.finite(x)),
    mean         = mean(x_ok),
    sd           = stats::sd(x_ok),
    median       = stats::median(x_ok),
    iqr          = stats::IQR(x_ok),
    min          = min(x_ok),
    max          = max(x_ok),
    skewness     = calc_skewness(x_ok),
    ex_kurtosis  = calc_excess_kurtosis(x_ok),
    stringsAsFactors = FALSE
  )
})
desc_tbl <- dplyr::bind_rows(desc_rows)

# Correlation matrices (Spearman recommended for ordinal/skewed IEQ ratings + Pearson)
cor_spearman <- stats::cor(data_num[, core_cols], use = "pairwise.complete.obs", method = "spearman")
cor_pearson  <- stats::cor(data_num[, core_cols], use = "pairwise.complete.obs", method = "pearson")

# =============================================================================
# SECTION 3: Define & Execute RSM/RSA Models
# =============================================================================

model_specs <- list(
  Model1 = list(
    id       = "Model1",
    x1_col   = "AQ_sensitivity", x1_label = "AQ Sensitivity",
    x2_col   = "TC_sensitivity", x2_label = "TC Sensitivity",
    y_col    = "Performance_under_AQ", y_label = "Performance under AQ"
  ),
  Model2 = list(
    id       = "Model2",
    x1_col   = "SQ_sensitivity", x1_label = "SQ Sensitivity",
    x2_col   = "LQ_sensitivity", x2_label = "LQ Sensitivity",
    y_col    = "Performance_under_LQ", y_label = "Performance under LQ"
  ),
  Model3 = list(
    id       = "Model3",
    x1_col   = "AQ_sensitivity", x1_label = "AQ Sensitivity",
    x2_col   = "TC_sensitivity", x2_label = "TC Sensitivity",
    y_col    = "Effect___AQ", y_label = "Effect on AQ"
  )
)

results <- lapply(model_specs, function(sp) analyze_rsm_model(data_num, sp))
names(results) <- names(model_specs)

# Aggregate master output tables
all_fit    <- dplyr::bind_rows(lapply(results, `[[`, "fit_tbl"))
all_coefs  <- dplyr::bind_rows(lapply(results, `[[`, "coef_tbl"))
all_rsa    <- dplyr::bind_rows(lapply(results, `[[`, "rsa_tbl"))
all_opt    <- dplyr::bind_rows(lapply(results, `[[`, "opt_tbl"))
all_ridge  <- dplyr::bind_rows(lapply(results, `[[`, "ridge_tbl"))
all_diag   <- dplyr::bind_rows(lapply(results, `[[`, "diag_tbl"))
all_vif    <- dplyr::bind_rows(lapply(results, `[[`, "vif_tbl"))
all_robust <- dplyr::bind_rows(lapply(results, `[[`, "robust_tbl"))
all_anova  <- dplyr::bind_rows(lapply(results, `[[`, "rsm_anova_tbl"))

# =============================================================================
# SECTION 4: Export Statistical Tables & Console Report
# =============================================================================

utils::write.csv(missing_audit, file.path(TABLE_DIR, "01_missing_data_audit.csv"), row.names = FALSE)
utils::write.csv(desc_tbl,      file.path(TABLE_DIR, "02_descriptive_statistics.csv"), row.names = FALSE)
utils::write.csv(round(cor_spearman, 4), file.path(TABLE_DIR, "03a_correlation_matrix_spearman.csv"))
utils::write.csv(round(cor_pearson,  4), file.path(TABLE_DIR, "03b_correlation_matrix_pearson.csv"))
utils::write.csv(all_fit,       file.path(TABLE_DIR, "04_rsm_model_fit_summary.csv"), row.names = FALSE)
utils::write.csv(all_coefs,     file.path(TABLE_DIR, "05_rsm_coefficients_and_effect_sizes.csv"), row.names = FALSE)
utils::write.csv(all_anova,     file.path(TABLE_DIR, "06_rsm_sequential_anova_lof.csv"), row.names = FALSE)
utils::write.csv(all_rsa,       file.path(TABLE_DIR, "07_rsa_congruence_incongruence.csv"), row.names = FALSE)
utils::write.csv(all_opt,       file.path(TABLE_DIR, "08_canonical_and_optimization.csv"), row.names = FALSE)
utils::write.csv(all_ridge,     file.path(TABLE_DIR, "09_ridge_analysis_all_models.csv"), row.names = FALSE)
utils::write.csv(all_diag,      file.path(TABLE_DIR, "10_assumption_diagnostics_and_outliers.csv"), row.names = FALSE)
utils::write.csv(all_vif,       file.path(TABLE_DIR, "11_multicollinearity_vif.csv"), row.names = FALSE)
utils::write.csv(all_robust,    file.path(TABLE_DIR, "12_robust_rlm_comparison.csv"), row.names = FALSE)

# Write comprehensive plain-text report
report_path <- file.path(OUTPUT_DIR, "13_full_analysis_report.txt")
{
  sink(report_path)
  on.exit(if (sink.number() > 0) sink(), add = TRUE)
  
  cat("=============================================================================\n")
  cat("RESPONSE SURFACE METHODOLOGY (RSM) & RSA FULL ANALYSIS REPORT\n")
  cat("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n")
  cat("Input File:", input_path, "\n")
  cat("Raw Dimensions:", nrow(data_raw), "rows x", ncol(data_raw), "columns\n")
  cat("Bootstrap Resamples:", N_BOOT, "| Alpha:", ALPHA, "| Seed: 2026\n")
  cat("=============================================================================\n\n")
  
  cat("--- 1. MISSING DATA AUDIT ---\n")
  print(missing_audit, row.names = FALSE)
  
  cat("\n--- 2. DESCRIPTIVE STATISTICS (ALL CORE VARIABLES) ---\n")
  print(dplyr::mutate(desc_tbl, dplyr::across(where(is.numeric), ~ round(.x, 3))), row.names = FALSE)
  
  cat("\n--- 3. MODEL FIT & INCREMENTAL QUADRATIC TEST (FO -> SO) ---\n")
  print(dplyr::mutate(all_fit, dplyr::across(where(is.numeric), ~ round(.x, 4))), row.names = FALSE)
  
  for (nm in names(results)) {
    r <- results[[nm]]
    cat("\n=============================================================================\n")
    cat(nm, ": ", r$spec$x1_label, " & ", r$spec$x2_label, " -> ", r$spec$y_label,
        " (n = ", r$fit_tbl$n, ")\n", sep = "")
    cat("=============================================================================\n")
    cat("\n[Native rsm() Summary - includes Canonical Analysis & Lack-of-Fit if replicated]\n")
    print(r$rsm_sum)
    
    cat("\n[OLS + HC3 Coefficients & Effect Sizes (b / SD_y)]\n")
    print(dplyr::mutate(r$coef_tbl[, -c(1, 2)],
                        dplyr::across(where(is.numeric), ~ round(.x, 4))), row.names = FALSE)
    
    cat("\n[RSA Congruence / Incongruence Parameters (OLS, HC3, & Bootstrap 95% CI)]\n")
    print(dplyr::mutate(r$rsa_tbl[, -c(1, 2)],
                        dplyr::across(where(is.numeric), ~ round(.x, 4))), row.names = FALSE)
    
    cat("\n[Stationary Point & Bounded Optimization]\n")
    print(dplyr::mutate(r$opt_tbl[, -c(1, 2)],
                        dplyr::across(where(is.numeric), ~ round(.x, 4))), row.names = FALSE)
    if (!isTRUE(r$opt_tbl$xs_inside_bbox)) {
      cat("  NOTE: Stationary point lies OUTSIDE observed data range (extrapolation warning).\n")
      cat("        Interpret constrained bounding-box optimum rather than stationary point.\n")
    } else if (!isTRUE(r$opt_tbl$xs_inside_hull)) {
      cat("  NOTE: Stationary point is inside bounding box but outside bivariate convex hull.\n")
    }
    
    cat("\n[Assumption Diagnostics & Influential Observations]\n")
    print(dplyr::mutate(r$diag_tbl[, -c(1, 2)],
                        dplyr::across(where(is.numeric), ~ round(.x, 4))), row.names = FALSE)
    if (!isTRUE(r$diag_tbl$homoscedastic_met)) {
      cat("  NOTE: Breusch-Pagan p < .05 -> Prioritize HC3 robust SEs & Bootstrap CIs.\n")
    }
    if (!isTRUE(r$diag_tbl$normality_met)) {
      cat("  NOTE: Shapiro-Wilk p < .05 -> Check Q-Q plot, skewness/kurtosis, & rlm/bootstrap.\n")
    }
    
    cat("\n[Multicollinearity (VIF)]\n")
    print(dplyr::mutate(r$vif_tbl[, -c(1, 2)], vif = round(vif, 3)), row.names = FALSE)
    
    cat("\n[Robust Regression Comparison (MASS::rlm)]\n")
    print(dplyr::mutate(r$robust_tbl[, -c(1, 2)],
                        dplyr::across(where(is.numeric), ~ round(.x, 4))), row.names = FALSE)
    
    cat("\n[Ridge Analysis (Steepest Ascent & Descent)]\n")
    if (!is.null(r$ridge_tbl) && nrow(r$ridge_tbl) > 0) {
      print(dplyr::mutate(r$ridge_tbl[, -c(1, 2)],
                          dplyr::across(where(is.numeric), ~ round(.x, 4))), row.names = FALSE)
    } else {
      cat("  Steepest ridge path could not be computed for this surface.\n")
    }
  }
  
  cat("\n=============================================================================\n")
  cat("SESSION INFO\n")
  cat("=============================================================================\n")
  print(utils::sessionInfo())
  sink()
}

# Save R session workspace object for fast downstream re-plotting
saveRDS(
  list(
    results       = results,
    missing_audit = missing_audit,
    desc_tbl      = desc_tbl,
    cor_spearman  = cor_spearman,
    cor_pearson   = cor_pearson,
    all_fit       = all_fit,
    all_coefs     = all_coefs,
    all_rsa       = all_rsa,
    all_opt       = all_opt,
    all_ridge     = all_ridge,
    all_diag      = all_diag,
    all_vif       = all_vif,
    all_robust    = all_robust
  ),
  file = file.path(OUTPUT_DIR, "rsm_analysis_workspace.rds")
)

# =============================================================================
# SECTION 5: Publication-Grade Visualizations
# =============================================================================

pub_theme <- ggplot2::theme_minimal(base_size = 10.5) +
  ggplot2::theme(
    plot.title    = ggplot2::element_text(face = "bold", size = 11.5),
    plot.subtitle = ggplot2::element_text(size = 8.6, color = "grey30"),
    panel.grid.minor = ggplot2::element_blank(),
    legend.title  = ggplot2::element_text(face = "bold", size = 8.8),
    strip.text    = ggplot2::element_text(face = "bold")
  )

# --- Figure 1: Spearman Correlation Heatmap ---
cor_long <- as.data.frame(as.table(cor_spearman))
names(cor_long) <- c("Var1", "Var2", "rho")
cor_long$Var1 <- factor(cor_long$Var1, levels = core_cols)
cor_long$Var2 <- factor(cor_long$Var2, levels = rev(core_cols))

p_cor <- ggplot2::ggplot(cor_long, ggplot2::aes(x = Var1, y = Var2, fill = rho)) +
  ggplot2::geom_tile(color = "white", linewidth = 0.4) +
  ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", rho)), size = 2.8,
                     color = ifelse(abs(cor_long$rho) > 0.55, "white", "grey15")) +
  ggplot2::scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                                midpoint = 0, limits = c(-1, 1), name = "Spearman\nrho") +
  ggplot2::labs(
    title    = "Spearman Correlation Matrix of IEQ Sensitivity, Performance, and Effect Variables",
    subtitle = "Pairwise complete observations; suited to discrete/non-normal rating distributions",
    x = NULL, y = NULL
  ) +
  pub_theme +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 35, hjust = 1, size = 8.5),
                 axis.text.y = ggplot2::element_text(size = 8.5))

save_gg(p_cor, "Fig01_Spearman_Correlation_Heatmap", width_in = 9.5, height_in = 7.5)

# --- Figure 2: ggplot2 Response Surface Contour Plots (Individual + Combined) ---
build_contour_gg <- function(r) {
  grid_df <- expand.grid(
    x1 = seq(r$rx1[1], r$rx1[2], length.out = 120),
    x2 = seq(r$rx2[1], r$rx2[2], length.out = 120)
  )
  grid_df$x1_x2 <- grid_df$x1 * grid_df$x2
  grid_df$x1_sq <- grid_df$x1^2
  grid_df$x2_sq <- grid_df$x2^2
  grid_df$yhat  <- as.numeric(stats::predict(r$lm_so, newdata = grid_df))
  
  obs_df <- r$df_eq[, c("x1", "x2")]
  st_tag <- if (isTRUE(r$opt_tbl$xs_inside_bbox)) {
    sprintf("%s inside range (%.2f, %.2f)", r$opt_tbl$surface_type,
            r$opt_tbl$xs_x1_coded, r$opt_tbl$xs_x2_coded)
  } else if (is.finite(r$opt_tbl$xs_x1_coded)) {
    sprintf("%s OUTSIDE range (%.2f, %.2f)", r$opt_tbl$surface_type,
            r$opt_tbl$xs_x1_coded, r$opt_tbl$xs_x2_coded)
  } else {
    r$opt_tbl$surface_type
  }
  
  p <- ggplot2::ggplot() +
    ggplot2::geom_raster(data = grid_df, ggplot2::aes(x = x1, y = x2, fill = yhat), interpolate = TRUE) +
    ggplot2::geom_contour(data = grid_df, ggplot2::aes(x = x1, y = x2, z = yhat),
                          color = "white", alpha = 0.55, linewidth = 0.35, bins = 10) +
    ggplot2::geom_point(data = obs_df, ggplot2::aes(x = x1, y = x2),
                        position = ggplot2::position_jitter(width = 0.04, height = 0.04, seed = 2026),
                        color = "black", alpha = 0.22, size = 0.85, inherit.aes = FALSE) +
    ggplot2::geom_abline(slope = 1,  intercept = 0, linetype = "dashed", color = "white", linewidth = 0.55) +
    ggplot2::geom_abline(slope = -1, intercept = 0, linetype = "dotted", color = "#FEE08B", linewidth = 0.6) +
    viridis::scale_fill_viridis(option = "viridis", name = "Pred. y") +
    ggplot2::coord_cartesian(xlim = r$rx1, ylim = r$rx2) +
    ggplot2::labs(
      title    = paste0(r$spec$id, ": ", r$spec$y_label),
      subtitle = sprintf("R^2 = %.3f | Adj R^2 = %.3f | p = %.3g | %s\nDashed = LOC (x1=x2) | Dotted = LOI (x1=-x2)",
                         r$fit_tbl$r2_so, r$fit_tbl$adj_r2_so, r$fit_tbl$p_value, st_tag),
      x = paste0(r$spec$x1_label, " (coded z)"),
      y = paste0(r$spec$x2_label, " (coded z)")
    ) +
    pub_theme
  
  # Add steepest ascent ridge path if inside plot range
  if (!is.null(r$ridge_tbl) && nrow(r$ridge_tbl) > 0) {
    r_asc <- r$ridge_tbl[r$ridge_tbl$direction == "Steepest Ascent (Max)" & r$ridge_tbl$inside_bbox, , drop = FALSE]
    if (nrow(r_asc) >= 2) {
      p <- p +
        ggplot2::geom_path(data = r_asc, ggplot2::aes(x = x1, y = x2),
                           color = "#FF4D4D", linewidth = 0.9,
                           arrow = ggplot2::arrow(length = ggplot2::unit(0.14, "cm"), type = "closed"))
    }
  }
  
  # Plot stationary point only when inside the observed range
  if (isTRUE(r$opt_tbl$xs_inside_bbox)) {
    p <- p + ggplot2::geom_point(
      data = data.frame(x1 = r$opt_tbl$xs_x1_coded, x2 = r$opt_tbl$xs_x2_coded),
      ggplot2::aes(x = x1, y = x2),
      shape = 8, size = 3.8, stroke = 1.2, color = "#FF2E2E"
    )
  }
  p
}

contour_plots <- lapply(results, build_contour_gg)
for (i in seq_along(contour_plots)) {
  nm <- names(contour_plots)[i]
  save_gg(contour_plots[[i]], paste0("Fig02", letters[i], "_Contour_", nm), width_in = 6.2, height_in = 5.2)
}
save_gg(
  gridExtra::arrangeGrob(grobs = contour_plots, ncol = 3),
  "Fig02_Contour_Combined_3Models", width_in = 16.5, height_in = 5.4
)

# --- Figure 3: 3D Perspective Plots (rsm::persp, viridis + floor contours) ---
draw_persp_one <- function(r) {
  graphics::persp(
    r$rsm_mod, ~ x1 + x2,
    col       = viridis::viridis(40),
    contours  = list(z = "bottom", col = "grey30"),
    theta     = 38,
    phi       = 24,
    ticktype  = "detailed",
    nticks    = 5,
    cex.axis  = 0.72,
    cex.lab   = 0.85,
    xlabs     = c(paste0(r$spec$x1_label, " (z)"),
                  paste0(r$spec$x2_label, " (z)")),
    zlab      = r$spec$y_label,
    main      = paste0(r$spec$id, ": ", r$spec$y_label)
  )
}

for (i in seq_along(results)) {
  nm <- names(results)[i]
  r  <- results[[nm]]
  save_base(function() {
    op <- graphics::par(mar = c(1.5, 1.5, 2.5, 1.0))
    on.exit(graphics::par(op), add = TRUE)
    draw_persp_one(r)
  }, paste0("Fig03", letters[i], "_3D_Persp_", nm), width_in = 7.0, height_in = 5.8)
}

save_base(function() {
  op <- graphics::par(mfrow = c(1, 3), mar = c(1.0, 1.0, 2.5, 0.8), oma = c(0, 0, 2.0, 0))
  on.exit(graphics::par(op), add = TRUE)
  for (r in results) draw_persp_one(r)
  graphics::mtext("3D Response Surface Perspective Plots (All Models)",
                  outer = TRUE, cex = 1.25, font = 2, line = 0.2)
}, "Fig03_3D_Persp_Combined_3Models", width_in = 15.0, height_in = 5.2)

# --- Figure 4: RSA Slice Plots Along LOC (x1 = x2) & LOI (x1 = -x2) ---
build_rsa_slice_gg <- function(r) {
  loc_lo <- max(r$rx1[1], r$rx2[1])
  loc_hi <- min(r$rx1[2], r$rx2[2])
  loi_lo <- max(r$rx1[1], -r$rx2[2])
  loi_hi <- min(r$rx1[2], -r$rx2[1])
  
  parts <- list()
  if (loc_lo < loc_hi) {
    s <- seq(loc_lo, loc_hi, length.out = 100)
    nd <- data.frame(x1 = s, x2 = s, x1_x2 = s * s, x1_sq = s^2, x2_sq = s^2)
    pr <- stats::predict(r$lm_so, newdata = nd, interval = "confidence", level = 1 - ALPHA)
    parts$LOC <- data.frame(line = "LOC (x1 = x2)", s = s,
                            fit = pr[, "fit"], lwr = pr[, "lwr"], upr = pr[, "upr"])
  }
  if (loi_lo < loi_hi) {
    s <- seq(loi_lo, loi_hi, length.out = 100)
    nd <- data.frame(x1 = s, x2 = -s, x1_x2 = -s * s, x1_sq = s^2, x2_sq = s^2)
    pr <- stats::predict(r$lm_so, newdata = nd, interval = "confidence", level = 1 - ALPHA)
    parts$LOI <- data.frame(line = "LOI (x1 = -x2)", s = s,
                            fit = pr[, "fit"], lwr = pr[, "lwr"], upr = pr[, "upr"])
  }
  slice_df <- dplyr::bind_rows(parts)
  rt <- r$rsa_tbl
  sub_txt <- sprintf("LOC: a1=%.2f (p=%.3g), a2=%.2f (p=%.3g) | LOI: a3=%.2f (p=%.3g), a4=%.2f (p=%.3g)",
                     rt$estimate[1], rt$hc3_p[1], rt$estimate[2], rt$hc3_p[2],
                     rt$estimate[3], rt$hc3_p[3], rt$estimate[4], rt$hc3_p[4])
  
  ggplot2::ggplot(slice_df, ggplot2::aes(x = s, y = fit, color = line, fill = line)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = lwr, ymax = upr), alpha = 0.18, color = NA) +
    ggplot2::geom_line(linewidth = 0.95) +
    ggplot2::scale_color_manual(values = c("LOC (x1 = x2)" = "#1B7837", "LOI (x1 = -x2)" = "#762A83"), name = NULL) +
    ggplot2::scale_fill_manual(values  = c("LOC (x1 = x2)" = "#1B7837", "LOI (x1 = -x2)" = "#762A83"), name = NULL) +
    ggplot2::labs(
      title    = paste0(r$spec$id, ": RSA Cross-Sections (", r$spec$y_label, ")"),
      subtitle = paste0(sub_txt, "\n(HC3 p-values shown; ribbons = OLS 95% CI)"),
      x = "Coded Predictor Position (s)",
      y = paste0("Predicted ", r$spec$y_label)
    ) +
    pub_theme +
    ggplot2::theme(legend.position = "bottom")
}

slice_plots <- lapply(results, build_rsa_slice_gg)
save_gg(
  gridExtra::arrangeGrob(grobs = slice_plots, ncol = 3),
  "Fig04_RSA_LOC_LOI_Slices_3Models", width_in = 16.5, height_in = 5.0
)

# --- Figure 5: Ridge Analysis Paths (Predicted Response vs. Radius) ---
if (!is.null(all_ridge) && nrow(all_ridge) > 0) {
  p_ridge <- ggplot2::ggplot(
    all_ridge,
    ggplot2::aes(x = dist, y = yhat, color = direction, linetype = inside_bbox)
  ) +
    ggplot2::geom_line(linewidth = 0.9) +
    ggplot2::geom_point(ggplot2::aes(shape = inside_bbox), size = 2.1) +
    ggplot2::facet_wrap(~ paste0(model_id, ": ", outcome), scales = "free_y", ncol = 3) +
    ggplot2::scale_color_manual(values = c("Steepest Ascent (Max)" = "#D73027",
                                           "Steepest Descent (Min)" = "#4575B4"), name = "Ridge Path") +
    ggplot2::scale_linetype_manual(values = c("TRUE" = "solid", "FALSE" = "dashed"), name = "Inside Range") +
    ggplot2::scale_shape_manual(values = c("TRUE" = 16, "FALSE" = 1), name = "Inside Range") +
    ggplot2::labs(
      title    = "Steepest Ascent and Descent Ridge Profiles",
      subtitle = "Hollow points / dashed segments lie outside the observed bounding box",
      x = "Coded Distance from Origin (SD units)",
      y = "Predicted Response (y-hat)"
    ) +
    pub_theme +
    ggplot2::theme(legend.position = "bottom")
  
  save_gg(p_ridge, "Fig05_Ridge_Paths_All_Models", width_in = 14.5, height_in = 4.8)
}

# --- Figure 6: Residual Diagnostic Plots (2x2) for ALL 3 Models ---
for (i in seq_along(results)) {
  nm <- names(results)[i]
  r  <- results[[nm]]
  save_base(function() {
    op <- graphics::par(mfrow = c(2, 2), oma = c(0, 0, 2.5, 0), mar = c(4.2, 4.2, 2.5, 1.5))
    on.exit(graphics::par(op), add = TRUE)
    plot(r$lm_so, which = c(1, 2, 3, 5), ask = FALSE)
    graphics::mtext(
      sprintf("%s Diagnostics: %s (Shapiro p=%.3g, BP p=%.3g)",
              nm, r$spec$y_label, r$diag_tbl$shapiro_p, r$diag_tbl$bp_p),
      outer = TRUE, cex = 1.15, font = 2, line = 0.4
    )
  }, paste0("Fig06", letters[i], "_Diagnostics_", nm), width_in = 9.0, height_in = 7.8)
}

# --- Figure 7: Coefficient Forest Plot (OLS vs HC3 95% CIs, Intercept Excluded) ---
coef_plot_df <- all_coefs %>%
  dplyr::filter(term != "(Intercept)") %>%
  dplyr::mutate(
    panel = paste0(model_id, ": ", outcome),
    term_short = factor(term, levels = rev(c("x1", "x2", "x1_x2", "x1_sq", "x2_sq")),
                        labels = rev(c("x1 (Linear)", "x2 (Linear)", "x1:x2 (Interaction)",
                                       "x1^2 (Quadratic)", "x2^2 (Quadratic)")))
  )

ci_long <- dplyr::bind_rows(
  coef_plot_df %>% dplyr::transmute(panel, term_short, estimate, low = ci95_low, high = ci95_high, SE_Type = "OLS 95% CI"),
  coef_plot_df %>% dplyr::transmute(panel, term_short, estimate, low = hc3_ci_low, high = hc3_ci_high, SE_Type = "HC3 Robust 95% CI")
)

p_forest <- ggplot2::ggplot(
  ci_long,
  ggplot2::aes(x = estimate, y = term_short, color = SE_Type)
) +
  ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "grey45") +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = low, xmax = high),
                          height = 0.22, position = ggplot2::position_dodge(width = 0.45), linewidth = 0.7) +
  ggplot2::geom_point(position = ggplot2::position_dodge(width = 0.45), size = 2.1) +
  ggplot2::facet_wrap(~ panel, scales = "free_x", ncol = 3) +
  ggplot2::scale_color_manual(values = c("OLS 95% CI" = "#2B83BA", "HC3 Robust 95% CI" = "#D7191C"), name = NULL) +
  ggplot2::labs(
    title    = "Coded Second-Order Regression Coefficients (OLS vs. HC3 Robust 95% CIs)",
    subtitle = "Intercept omitted for scale clarity; intervals crossing 0 are non-significant at alpha = .05",
    x = "Unstandardized Coded Coefficient (b)",
    y = NULL
  ) +
  pub_theme +
  ggplot2::theme(legend.position = "bottom")

save_gg(p_forest, "Fig07_Coefficient_Forest_Plot_OLS_vs_HC3", width_in = 14.5, height_in = 4.6)

# =============================================================================
# SECTION 6: Clean Console Completion Summary
# =============================================================================

cat("\n=============================================================================\n")
cat("RSM / RSA ANALYSIS COMPLETE\n")
cat("=============================================================================\n")
cat("Output Directory :", OUTPUT_DIR, "\n")
cat("Tables Saved     :", length(list.files(TABLE_DIR)), "files in /tables/\n")
cat("Plots Saved      :", length(list.files(PLOT_DIR)),  "files in /plots/ (PNG + PDF)\n")
cat("Full Text Report :", report_path, "\n")
cat("Saved Workspace  :", file.path(OUTPUT_DIR, "rsm_analysis_workspace.rds"), "\n\n")
cat("Quick Model Fit Overview:\n")
print(all_fit[, c("model_id", "outcome", "n", "r2_so", "adj_r2_so",
                  "p_value", "cohen_f2", "delta_r2_quad", "delta_p_quad")],
      row.names = FALSE)