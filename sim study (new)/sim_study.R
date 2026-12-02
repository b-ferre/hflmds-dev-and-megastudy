###############################################################################
## sim_study.R (v2) -- comparative recovery study for hflmds()
##
## Question: how do the NEW and OLD fitting methodologies (the two parameter
## sets from your micro-study script) compare, with and without centering,
## when the true B(s, t) is known?
##
##   fit configurations (4):  {new, old} x {uncentered, centered}
##   ground truths (3):       A = rain-fed two-reservoir catchment
##                            B = snow-influenced catchment with a delayed
##                                melt lobe (a deliberately hard tail)
##                            C = short lag
##   scenarios (6):           see SCENARIOS below
##   replicates:              8 per (truth, scenario)
##
## One SLURM task = one (truth, scenario, replicate, centered?) combination.
## It simulates ONE dataset (its seed does not depend on `center`, so the
## centered and uncentered tasks see the identical data) and fits NEW and OLD
## to it, exactly like your micro-study driver does. 2 x 6 x 8 x 2 = 192 tasks.
##
## Needs:  ./hflmds.R   and   ./sim_rainfall.rds (n_years x 365 matrix)
##
##   Rscript sim_study.R              all tasks serially, then summarise
##   sbatch --array=1-192 job.sh      job.sh runs:  Rscript sim_study.R
##                                    (SLURM_ARRAY_TASK_ID picks the task;
##                                     finished tasks are skipped on re-run)
##   Rscript sim_study.R summarise    tables, csv and plots from sim_results/
##   Rscript sim_study.R truths       sim_truth_betas.pdf (plot of each truth)
##   Rscript sim_study.R example A 1  example figure: truth A, scenario 1
##
## Interactive:  source("sim_study.R")  does NOT auto-run main().
##
## I could not run R in my sandbox. Do a dry run first: set CFG$n_reps <- 1,
## run task 1 (SLURM_ARRAY_TASK_ID=1 Rscript sim_study.R) and eyeball the
## "sanity" line and the per-method result line.
###############################################################################

CFG <- list(
  hflmds_file = "../model code/hflmds.R",
  rain_file   = "./sim_rainfall.rds",
  out_dir     = "./sim_results",
  m = 364, max_lag = 150,
  phi = c(0.5, 0.3),               # TRUE AR(2) coefficients (stationary)
  n_reps = 8,
  base_seed = 20261130,
  mode = "inferential"             # fit on all data; we score B, not forecasts
)

## ---- the two methodologies, copied from your micro-study script -----------
FIT_COMMON <- list(
  verbose = TRUE, ar_lim_stat = 0.05, ar_lim_practical = 0.15,
  max_ar_to_check = 3, n_grid = 9, n_gp = 30,
  w_h_range = c(-20, 30), w_v_range = c(-20, 30),
  q_range = c(0, 1), remove_na_rows = TRUE
)
FIT_METHODS <- list(
  new = list(
    hp_datasplit = c(0.875, 0.125), d_v_diff = 2, k_folds_hp = 8,
    use_hp_prior = TRUE, nq1 = 250, nq2 = 0, k_folds_dvec = 8,
    grp_norm_method = 2, dvec_datasplit = c(0.875, 0.125),
    dvec_selection_method = "standard_err"
  ),
  old = list(
    hp_datasplit = c(0.75, 0.25), d_v_diff = 1, k_folds_hp = 1,
    use_hp_prior = FALSE, nq1 = 100, nq2 = 400, k_folds_dvec = 1,
    grp_norm_method = 1, dvec_datasplit = NULL,
    dvec_selection_method = "elbow"
  )
)

## ---- scenarios (shared by both truths) -----------------------------------
##   n_years  : NA = all years in sim_rainfall.rds; otherwise a random
##              contiguous block of this many years per replicate
##   nsr      : noise-to-signal VARIANCE ratio, var(e) / var(B * x)
##   hetero   : noise sd grows with the signal (hflmds assumes homoscedastic
##              innovations, so this is a misspecification test)
##   baseflow : add a seasonal offset to y that is NOT driven by rainfall.
##              Uncentered fits have no intercept and must absorb it into B;
##              centered fits remove it exactly.
SCENARIOS <- data.frame(
  id       = 1:6,
  label    = c("baseline", "noisy", "short record", "heteroscedastic",
               "seasonal baseflow", "short + noisy"),
  n_years  = c(NA, NA, 10, NA, NA, 10),
  nsr      = c(0.3, 0.8, 0.3, 0.3, 0.3, 0.8),
  hetero   = c(FALSE, FALSE, FALSE, TRUE, FALSE, FALSE),
  baseflow = c(FALSE, FALSE, FALSE, FALSE, TRUE, FALSE),
  stringsAsFactors = FALSE
)

## task table: center varies fastest so paired tasks are neighbours
TASKS <- expand.grid(center = c(FALSE, TRUE), rep = seq_len(CFG$n_reps),
                     scenario = SCENARIOS$id, truth = c("C"),   ## FIXME: this is where we decide which ground truths are tested
                     stringsAsFactors = FALSE)
TASKS <- TASKS[, c("truth", "scenario", "rep", "center")]

###############################################################################
## ground truths
###############################################################################

## Both truths: every day's kernel is cut where 98.5% of its mass has arrived
## (so the TRUE dvec is known exactly), tapered over its last `taper` lags and
## rescaled so that sum_s B(s, t) equals that day's runoff coefficient.
##
## A: rain-fed. Runoff coefficient 0.10 (dry) -> 0.60 (wet); a quickflow gamma
##    plus a slow-store gamma that is slower when dry. Support 32-96 lags.
## B: snow-influenced. Runoff coefficient 0.15 -> 0.50, peaking in mid-Feb. In
##    the cold season a flashy quickflow part (70% -> 25%), a delayed
##    snowmelt lobe (gamma, mean 25 -> 60 days) and a slow store. The melt
##    lobe is a SECOND MODE in the tail: it is the case where a "first dip
##    below q" rule (grp_norm_method 2) and a cumulative-tail rule
##    (grp_norm_method 1) can disagree. Support 77-113 lags.
make_truth <- function(kind = c("A", "B", "C"), m = CFG$m, max_lag = CFG$max_lag,
                       taper = 8, mass_cut = 0.985) {

  if (kind == "C") {
    return(make_truth_flashy())
  }

  kind <- match.arg(kind)
  n_days <- m + 1L
  days <- seq_len(n_days)
  s <- 0:(max_lag - 1L)
  w_taper <- 0.5 * (1 + cos(pi * seq_len(taper) / (taper + 1)))  # decreasing

  if (kind == "A") {
    wet <- (1 + cos(2 * pi * (days - 15) / n_days)) / 2
    runoff_coef <- 0.10 + 0.50 * wet
    fast_frac   <- 0.30 + 0.40 * wet
    fast_scale  <- 0.8 + 0.7 * wet
    slow_delay  <- 12 + 18 * (1 - wet)
    kfun <- function(t) {
      f <- dgamma(s + 0.5, shape = 2,   scale = fast_scale[t])
      g <- dgamma(s + 0.5, shape = 1.5, scale = slow_delay[t] / 1.5)
      fast_frac[t] * f / sum(f) + (1 - fast_frac[t]) * g / sum(g)
    }
    label <- "A: rain-fed two-reservoir catchment"
  } else {
    cold <- (1 + cos(2 * pi * (days - 45) / n_days)) / 2
    runoff_coef <- 0.15 + 0.35 * cold
    fast <- 0.70 - 0.45 * cold
    slow <- 0.10
    melt <- 1 - fast - slow
    melt_mean <- 25 + 35 * cold
    kfun <- function(t) {
      f  <- dgamma(s + 0.5, shape = 2,   scale = 1.0)
      mm <- dgamma(s + 0.5, shape = 8,   scale = melt_mean[t] / 8)
      g  <- dgamma(s + 0.5, shape = 1.5, scale = 45 / 1.5)
      fast[t] * f / sum(f) + melt[t] * mm / sum(mm) + slow * g / sum(g)
    }
    label <- "B: snow-influenced catchment with a delayed melt lobe"
  }

  B <- matrix(0, max_lag, n_days)
  dtrue <- integer(n_days)
  for (t in days) {
    k <- kfun(t)
    d <- which(cumsum(k) >= mass_cut)[1]
    d <- min(max(d, 20L), max_lag - taper - 1L)
    v <- k[seq_len(d)]
    idx <- (d - taper + 1L):d
    v[idx] <- v[idx] * w_taper
    B[seq_len(d), t] <- runoff_coef[t] * v / sum(v)
    dtrue[t] <- d
  }
  stopifnot(all(B >= 0), isTRUE(all.equal(colSums(B), runoff_coef)),
            all(dtrue >= 20L), all(dtrue < max_lag))
  list(kind = kind, label = label, B = B, dtrue = dtrue,
       runoff_coef = runoff_coef)
}

make_truth_flashy <- function(m = CFG$m, max_lag = CFG$max_lag, taper = 2,
                              mass_cut = 0.985, d_min = 3L) {
  n_days <- m + 1L
  days <- seq_len(n_days)
  s <- 0:(max_lag - 1L)
  w_taper <- 0.5 * (1 + cos(pi * seq_len(taper) / (taper + 1)))  # decreasing

  wet <- (1 + cos(2 * pi * (days - 15) / n_days)) / 2
  runoff_coef <- 0.08 + 0.42 * wet
  slow_frac   <- 0.25 - 0.13 * wet      # 0.25 dry -> 0.12 wet
  slow_scale  <- 2.0  - 1.0  * wet      # dry recession slower
  kfun <- function(t) {
    f <- dgamma(s + 0.5, shape = 1.5, scale = 0.7)
    g <- dgamma(s + 0.5, shape = 2,   scale = slow_scale[t])
    (1 - slow_frac[t]) * f / sum(f) + slow_frac[t] * g / sum(g)
  }

  B <- matrix(0, max_lag, n_days)
  dtrue <- integer(n_days)
  for (t in days) {
    k <- kfun(t)
    d <- which(cumsum(k) >= mass_cut)[1]
    d <- min(max(d, d_min), max_lag - taper - 1L)
    v <- k[seq_len(d)]
    idx <- (d - taper + 1L):d
    v[idx] <- v[idx] * w_taper
    B[seq_len(d), t] <- runoff_coef[t] * v / sum(v)
    dtrue[t] <- d
  }
  stopifnot(all(B >= 0), isTRUE(all.equal(colSums(B), runoff_coef)),
            all(dtrue >= d_min), all(dtrue <= 30L))
  list(kind = "C", label = "C: flashy catchment (quickflow, support 5-10 lags)",
       B = B, dtrue = dtrue, runoff_coef = runoff_coef)
}

###############################################################################
## simulation
###############################################################################

## y_t = sum_{s=0}^{max_lag-1} B(s, day(t)) * x_{t-s}
simulate_signal <- function(x, B, m, max_lag) {
  n <- length(x)
  day <- ((seq_len(n) - 1L) %% (m + 1L)) + 1L
  sig <- numeric(n)
  for (s in 0:(max_lag - 1L)) {
    idx <- (s + 1L):n
    sig[idx] <- sig[idx] + B[s + 1L, day[idx]] * x[idx - s]
  }
  sig
}

deseason <- function(v, m) {
  mat <- matrix(v, ncol = m + 1L, byrow = TRUE)
  as.vector(t(sweep(mat, 2, colMeans(mat), "-")))
}

simulate_dataset <- function(scn, rain, truth) {
  m <- CFG$m; max_lag <- CFG$max_lag; cyc <- m + 1L
  if (!is.na(scn$n_years)) {
    stopifnot(scn$n_years <= nrow(rain))
    start <- sample.int(nrow(rain) - scn$n_years + 1L, 1L)
    rain <- rain[start:(start + scn$n_years - 1L), , drop = FALSE]
  }
  x <- as.vector(t(rain))                       # year-major; entry 1 = day 1
  n <- length(x)
  day <- ((seq_len(n) - 1L) %% cyc) + 1L

  ## one year of pre-history (the block's last year, circularly) so that the
  ## first max_lag - 1 days of y are fully convolved, as real flow would be
  x_ext <- c(rain[nrow(rain), ], x)
  sig <- simulate_signal(x_ext, truth$B, m, max_lag)[cyc + seq_len(n)]
  valid <- max_lag:n

  ## unit-variance AR(2) noise scaled to the requested noise-to-signal ratio
  u <- as.numeric(stats::arima.sim(model = list(ar = CFG$phi), n = n,
                                   n.start = 500))
  u <- u / stats::sd(u)
  sd_e <- sqrt(scn$nsr * stats::var(sig[valid]))
  h <- 1
  if (scn$hetero) {
    h <- sqrt(0.3 + sig / mean(sig[valid]))
    h <- h / sqrt(mean(h[valid]^2))
  }
  e <- sd_e * h * u

  base <- if (scn$baseflow) {
    mean(sig[valid]) * (1 + 0.6 * cos(2 * pi * (day - 200) / cyc))
  } else 0

  list(x = x, y = sig + base + e, signal = sig, noise = e, n_years = n / cyc)
}

###############################################################################
## scoring against the truth
###############################################################################

METRIC_NAMES <- c(
  ## kernel recovery
  "rel_l2_B", "cor_B", "runoff_coef_rmse", "runoff_coef_bias",
  "runoff_coef_cor", "centroid_mae",
  ## support (dvec) recovery
  "dvec_bias", "dvec_mae", "mass_beyond_dvec", "false_support_frac",
  "false_mass_frac", "n_params_hat", "n_params_true",
  ## prediction of the NOISE-FREE signal from the estimated kernel alone,
  ## on a scale that does not depend on the centering choice
  "r2_signal_raw", "r2_signal_anom",
  ## hyperparameter search diagnostics
  "wh_sel", "wv_sel", "wh_best", "wv_best",
  "sel_edge_lo", "sel_edge_hi", "best_edge_any"
)

centroid <- function(M) {
  M <- pmax(M, 0)
  tot <- colSums(M)
  ifelse(tot > 0, colSums(M * (seq_len(nrow(M)) - 1)) / tot, NA_real_)
}

r2_score <- function(pred, obs) {
  1 - sum((pred - obs)^2) / sum((obs - mean(obs))^2)
}

score_fit <- function(fit, truth, dat) {
  m <- CFG$m; max_lag <- CFG$max_lag
  out <- setNames(rep(NA_real_, length(METRIC_NAMES)), METRIC_NAMES)

  Bhat <- matrix(fit$pred_beta, nrow = max_lag)
  B <- truth$B
  stopifnot(identical(dim(Bhat), dim(B)))

  out["rel_l2_B"] <- sqrt(sum((Bhat - B)^2) / sum(B^2))
  out["cor_B"] <- suppressWarnings(stats::cor(as.vector(Bhat), as.vector(B)))
  rc_hat <- colSums(Bhat); rc <- truth$runoff_coef
  out["runoff_coef_rmse"] <- sqrt(mean((rc_hat - rc)^2))
  out["runoff_coef_bias"] <- mean(rc_hat - rc)
  out["runoff_coef_cor"] <- suppressWarnings(stats::cor(rc_hat, rc))
  out["centroid_mae"] <- mean(abs(centroid(Bhat) - centroid(B)), na.rm = TRUE)

  inner <- fit$all_model_fits[[as.character(fit$pred_ars)]]
  dhat <- inner$dvec_fit_info$final_dvec
  dtrue <- truth$dtrue
  out["dvec_bias"] <- mean(dhat - dtrue)
  out["dvec_mae"] <- mean(abs(dhat - dtrue))
  beyond_hat  <- row(B) > rep(dhat, each = max_lag)   # lags the fit discards
  beyond_true <- row(B) > rep(dtrue, each = max_lag)  # lags with no true mass
  out["mass_beyond_dvec"] <- sum(B[beyond_hat]) / sum(B)
  out["false_support_frac"] <- sum(pmax(dhat - dtrue, 0)) / sum(dhat)
  out["false_mass_frac"] <- sum(abs(Bhat[beyond_true])) / sum(abs(Bhat))
  out["n_params_hat"] <- sum(dhat)
  out["n_params_true"] <- sum(dtrue)

  ## B applied to the raw rain vs. the raw noise-free signal, and B applied to
  ## rain anomalies vs. signal anomalies (both are determined by B alone, so
  ## they are comparable between centered and uncentered fits)
  pr <- calculate_yhat(bvec = fit$pred_beta, x = dat$x, y = dat$signal,
                       first_day_index = 1, m = m, max_lag = max_lag, ars = 0,
                       remove_na_rows = FALSE)
  out["r2_signal_raw"] <- r2_score(pr$y_hat, pr$y_true)
  pa <- calculate_yhat(bvec = fit$pred_beta, x = deseason(dat$x, m),
                       y = deseason(dat$signal, m), first_day_index = 1,
                       m = m, max_lag = max_lag, ars = 0,
                       remove_na_rows = FALSE)
  out["r2_signal_anom"] <- r2_score(pa$y_hat, pa$y_true)

  ## hyperparameter diagnostics (final search); never lose the other metrics
  ## if the object layout differs from what I expect
  tryCatch({
    hp <- inner$final_hp_fit_info
    step_h <- diff(FIT_COMMON$w_h_range) / (FIT_COMMON$n_grid - 1)
    step_v <- diff(FIT_COMMON$w_v_range) / (FIT_COMMON$n_grid - 1)
    rh <- FIT_COMMON$w_h_range; rv <- FIT_COMMON$w_v_range
    wh <- hp$hyperparameters$w_h; wv <- hp$hyperparameters$w_v
    sdf <- hp$search_dataframe
    bi <- hp$selection$best_idx
    out["wh_sel"] <- wh; out["wv_sel"] <- wv
    out["wh_best"] <- sdf$w_h[bi]; out["wv_best"] <- sdf$w_v[bi]
    out["sel_edge_lo"] <- as.numeric((wh - rh[1] <= step_h) ||
                                       (wv - rv[1] <= step_v))
    out["sel_edge_hi"] <- as.numeric((rh[2] - wh <= step_h) ||
                                       (rv[2] - wv <= step_v))
    out["best_edge_any"] <- as.numeric(
      (sdf$w_h[bi] - rh[1] <= step_h) || (rh[2] - sdf$w_h[bi] <= step_h) ||
        (sdf$w_v[bi] - rv[1] <= step_v) || (rv[2] - sdf$w_v[bi] <= step_v))
  }, error = function(e) NULL)
  out
}

###############################################################################
## one task
###############################################################################

load_rain <- function() {
  rain <- readRDS(CFG$rain_file)
  if (is.data.frame(rain)) rain <- as.matrix(rain)
  stopifnot(is.matrix(rain), is.numeric(rain), ncol(rain) == CFG$m + 1L)
  if (anyNA(rain)) {
    warning("sim_rainfall.rds has ", sum(is.na(rain)),
            " missing values; setting them to 0 for the simulation.")
    rain[is.na(rain)] <- 0
  }
  if (any(rain < 0)) stop("negative rainfall in sim_rainfall.rds")
  rain
}

task_file <- function(truth, scenario, rep_id, center) {
  file.path(CFG$out_dir, sprintf("sim_%s_s%02d_r%03d_%s.rds", truth, scenario,
                                 rep_id, if (center) "cen" else "unc"))
}

fit_one <- function(method, dat, center, seed) {
  set.seed(seed)
  args <- c(list(x = dat$x, y = dat$y, center = center, mode = CFG$mode,
                 m = CFG$m, max_lag = CFG$max_lag),
            FIT_COMMON, FIT_METHODS[[method]])
  t_fit <- system.time(
    fit <- tryCatch(do.call(hflmds, args), error = function(e) e)
  )[["elapsed"]]
  list(fit = fit, runtime_s = t_fit)
}

run_task <- function(truth_id, scenario_id, rep_id, center, rain, truths) {
  out_file <- task_file(truth_id, scenario_id, rep_id, center)
  if (file.exists(out_file)) {
    message("skipping (already done): ", out_file)
    return(invisible(NULL))
  }
  scn <- SCENARIOS[SCENARIOS$id == scenario_id, ]
  truth <- truths[[truth_id]]

  ## data seed is independent of `center`: paired datasets
  seed <- CFG$base_seed + 100000L * match(truth_id, c("A", "B", "C")) +
    1000L * scenario_id + rep_id
  set.seed(seed)
  dat <- simulate_dataset(scn, rain, truth)

  valid <- CFG$max_lag:length(dat$x)
  cat(sprintf(paste0("[truth %s s%d r%d %s] %s | years=%g | ",
                     "var(e)/var(signal)=%.2f | rain min/mean/max=%.1f/%.1f/%.1f\n"),
              truth_id, scenario_id, rep_id, if (center) "centered" else "uncentered",
              scn$label, dat$n_years,
              var(dat$noise[valid]) / var(dat$signal[valid]),
              min(dat$x), mean(dat$x), max(dat$x)))

  rows <- list(); fits <- list()
  for (method in names(FIT_METHODS)) {
    res <- fit_one(method, dat, center, seed)
    row <- data.frame(truth = truth_id, scenario = scenario_id,
                      label = scn$label, rep = rep_id, center = center,
                      method = method, seed = seed, runtime_s = res$runtime_s,
                      status = "ok", ars_hat = NA_integer_, whitened = NA,
                      stringsAsFactors = FALSE)
    metrics <- setNames(rep(NA_real_, length(METRIC_NAMES)), METRIC_NAMES)
    Bhat <- dhat <- NULL
    if (inherits(res$fit, "error")) {
      row$status <- paste("fit error:", conditionMessage(res$fit))
    } else {
      sc <- tryCatch(score_fit(res$fit, truth, dat), error = function(e) e)
      if (inherits(sc, "error")) {
        row$status <- paste("scoring error:", conditionMessage(sc))
      } else {
        metrics <- sc
      }
      row$ars_hat <- res$fit$pred_ars
      row$whitened <- isTRUE(res$fit$whiteness_stats$whitened)
      Bhat <- res$fit$pred_beta
      dhat <- res$fit$all_model_fits[[as.character(res$fit$pred_ars)]]$dvec_fit_info$final_dvec
    }
    rows[[method]] <- cbind(row, as.data.frame(as.list(metrics)))
    fits[[method]] <- list(Bhat = Bhat, dhat = dhat)
    cat(sprintf("  %-3s -> %s | AR(%s) | rel_l2_B %s | n_params %s (true %d) | %ds\n",
                method, row$status, row$ars_hat,
                format(signif(metrics[["rel_l2_B"]], 3)),
                format(metrics[["n_params_hat"]]), sum(truth$dtrue),
                round(res$runtime_s)))
  }

  dir.create(CFG$out_dir, showWarnings = FALSE, recursive = TRUE)
  saveRDS(list(rows = do.call(rbind, rows), fits = fits), out_file)
  invisible(NULL)
}

###############################################################################
## aggregation
###############################################################################

read_sim_results <- function(out_dir = CFG$out_dir) {
  files <- list.files(out_dir, "^sim_[ABC]_s[0-9]+_r[0-9]+_(unc|cen)\\.rds$",
                      full.names = TRUE)
  if (length(files) == 0L) stop("no result files in ", out_dir)
  lapply(files, readRDS)
}

config_label <- function(method, center) {
  paste(method, ifelse(center, "centered", "uncentered"))
}

KEY_METRICS <- c("rel_l2_B", "runoff_coef_bias", "centroid_mae", "dvec_bias",
                 "mass_beyond_dvec", "false_mass_frac", "n_params_hat",
                 "r2_signal_raw", "r2_signal_anom")

summarise_sim <- function(out_dir = CFG$out_dir, plots = TRUE) {
  res <- read_sim_results(out_dir)
  rows <- do.call(rbind, lapply(res, `[[`, "rows"))
  rows$config <- config_label(rows$method, rows$center)
  rownames(rows) <- NULL
  utils::write.csv(rows, file.path(out_dir, "sim_metrics.csv"), row.names = FALSE)

  cat("\n== per-configuration medians (ok fits only) ==\n")
  ok <- rows[rows$status == "ok", ]
  key <- interaction(ok$truth, ok$scenario, ok$config, drop = TRUE, sep = "|")
  summ <- do.call(rbind, lapply(split(ok, key), function(d) {
    data.frame(truth = d$truth[1], scenario = d$scenario[1],
               label = d$label[1], config = d$config[1],
               n_ok = nrow(d),
               frac_ar2 = mean(d$ars_hat == length(CFG$phi)),
               frac_white = mean(d$whitened),
               as.list(sapply(d[, KEY_METRICS, drop = FALSE], stats::median,
                              na.rm = TRUE)),
               n_true = d$n_params_true[1],
               sel_edge_hi = mean(d$sel_edge_hi, na.rm = TRUE),
               best_edge = mean(d$best_edge_any, na.rm = TRUE),
               runtime_med_s = stats::median(d$runtime_s))
  }))
  rownames(summ) <- NULL
  summ <- summ[order(summ$truth, summ$scenario, summ$config), ]
  options(width = 200)
  print(format(summ, digits = 3), row.names = FALSE)
  utils::write.csv(summ, file.path(out_dir, "sim_summary_by_config.csv"),
                   row.names = FALSE)

  failed <- rows[rows$status != "ok", ]
  if (nrow(failed) > 0L) {
    cat("\n== failed fits (", nrow(failed), ") ==\n", sep = "")
    print(failed[, c("truth", "scenario", "rep", "config", "status")],
          row.names = FALSE)
  }

  ## paired comparison NEW vs OLD on the same dataset and same centering.
  ## diff = new - old, so for the error metrics NEGATIVE means new is better.
  cat("\n== paired new - old (same dataset, same centering) ==\n")
  pk <- c("rel_l2_B", "mass_beyond_dvec", "n_params_hat", "false_mass_frac")
  nw <- rows[rows$method == "new" & rows$status == "ok", ]
  od <- rows[rows$method == "old" & rows$status == "ok", ]
  pr <- merge(nw, od, by = c("truth", "scenario", "label", "rep", "center"),
              suffixes = c(".new", ".old"))
  if (nrow(pr) > 0L) {
    pkey <- interaction(pr$truth, pr$scenario, pr$center, drop = TRUE, sep = "|")
    paired <- do.call(rbind, lapply(split(pr, pkey), function(d) {
      out <- data.frame(truth = d$truth[1], scenario = d$scenario[1],
                        label = d$label[1],
                        centered = d$center[1], n_pairs = nrow(d))
      for (k in pk) {
        dif <- d[[paste0(k, ".new")]] - d[[paste0(k, ".old")]]
        out[[paste0("med_diff_", k)]] <- stats::median(dif, na.rm = TRUE)
        if (k == "rel_l2_B") {
          out[["new_wins_rel_l2_B"]] <- mean(dif < 0, na.rm = TRUE)
        }
      }
      out
    }))
    rownames(paired) <- NULL
    paired <- paired[order(paired$truth, paired$scenario, paired$centered), ]
    print(format(paired, digits = 3), row.names = FALSE)
    utils::write.csv(paired, file.path(out_dir, "sim_paired_new_minus_old.csv"),
                     row.names = FALSE)
  }

  cat("\nwrote sim_metrics.csv, sim_summary_by_config.csv and",
      "sim_paired_new_minus_old.csv to", out_dir, "\n",
      "Reading guide: rel_l2_B = relative error of the whole kernel (lower is",
      "better); mass_beyond_dvec = share of TRUE kernel mass the fitted dvec",
      "discards; false_mass_frac = share of the ESTIMATE's mass outside the",
      "true support; r2_signal_* = R2 of the noise-free signal predicted by",
      "the estimated B (raw rain / rain anomalies).\n")
  if (plots) plot_sim_summary(rows, file.path(out_dir, "sim_summary.pdf"))
  invisible(rows)
}

###############################################################################
## plots
###############################################################################

CONFIG_COL <- c("new uncentered" = "#1F6FD1", "new centered" = "#9CC3EE",
                "old uncentered" = "#E8710A", "old centered" = "#F7B777")
CONFIG_ORDER <- names(CONFIG_COL)

## one page per truth: boxplots of key metrics by scenario, 4 configs each
plot_sim_summary <- function(rows, file) {
  ok <- rows[rows$status == "ok", ]
  panels <- list(
    c("rel_l2_B", "relative L2 error of B (lower = better)"),
    c("dvec_bias", "mean(dvec_hat - dvec_true), lags"),
    c("mass_beyond_dvec", "true mass cut off by fitted dvec"),
    c("r2_signal_anom", "R2 of signal anomalies from B")
  )
  grDevices::pdf(file, width = 15, height = 9)
  on.exit(grDevices::dev.off(), add = TRUE)
  for (tr in sort(unique(ok$truth))) {
    op <- par(mfrow = c(2, 2), mar = c(7, 4.5, 3, 1), oma = c(0, 0, 2.5, 0))
    for (p in panels) {
      lst <- list(); at <- numeric(0); cols <- character(0)
      for (sc in SCENARIOS$id) {
        for (ci in seq_along(CONFIG_ORDER)) {
          d <- ok[ok$truth == tr & ok$scenario == sc &
                    ok$config == CONFIG_ORDER[ci], ]
          v <- d[[p[1]]]
          lst[[length(lst) + 1L]] <- if (length(v) == 0L) NA_real_ else v
          at <- c(at, (sc - 1) * 5 + ci)
          cols <- c(cols, CONFIG_COL[ci])
        }
      }
      boxplot(lst, at = at, col = cols, xaxt = "n", xlab = "", ylab = p[2],
              main = p[1], outline = TRUE, pch = 16, cex = 0.6, border = "grey30")
      axis(1, at = (SCENARIOS$id - 1) * 5 + 2.5, labels = SCENARIOS$label,
           las = 2, tick = FALSE, cex.axis = 0.9)
      if (p[1] == "dvec_bias") abline(h = 0, lty = 2)
      if (p[1] == "r2_signal_anom") abline(h = 1, lty = 3)
    }
    legend("bottomleft", legend = CONFIG_ORDER, fill = CONFIG_COL, bty = "n",
           cex = 0.85, horiz = FALSE)
    mtext(sprintf("Truth %s | medians and spread over replicates",
                  tr), outer = TRUE, font = 2)
    par(op)
  }
  invisible(file)
}

## image of one kernel matrix; sqrt scale so the tail is visible
.kernel_image <- function(M, lag_show, zmax, main, dtrue = NULL, dhat = NULL,
                          signed = FALSE) {
  days <- seq_len(ncol(M))
  if (signed) {
    z <- M[seq_len(lag_show), ]
    pal <- grDevices::hcl.colors(65, "Blue-Red 3")
    zl <- c(-1, 1) * zmax
  } else {
    z <- sqrt(pmax(M[seq_len(lag_show), ], 0))
    pal <- rev(grDevices::hcl.colors(64, "Blues 3"))
    zl <- c(0, sqrt(zmax))
  }
  image(x = days, y = 0:(lag_show - 1), z = t(z), zlim = zl, col = pal,
        xlab = "day of year", ylab = "lag s (days)", main = main)
  if (!is.null(dtrue)) lines(days, dtrue - 1, lty = 2)
  if (!is.null(dhat)) lines(days, dhat - 1, lty = 3, col = "darkgreen", lwd = 1.5)
}

## the simulated ground truths: heat map (sqrt colour scale), kernel slices,
## runoff coefficient and retained lags
plot_truths <- function(file = "sim_truth_betas.pdf") {
  grDevices::pdf(file, width = 17, height = 4.8)
  on.exit(grDevices::dev.off(), add = TRUE)
  cols <- c("#1F6FD1", "#E8710A", "#12A58A")
  slice_days <- c(15, 105, 196)
  for (kind in c("A", "B", "C")) {
    tr <- make_truth(kind)
    lag_show <- min(CFG$max_lag, max(tr$dtrue) + 15L)
    op <- par(mfrow = c(1, 4), mar = c(4, 4, 3, 1), oma = c(0, 0, 2, 0))
    .kernel_image(tr$B, lag_show, max(tr$B), "B(s, t), sqrt colour scale",
                  dtrue = tr$dtrue)
    ymax <- if (kind == "A") max(tr$B[, slice_days]) else 0.016
    matplot(0:(lag_show - 1), tr$B[seq_len(lag_show), slice_days], type = "l",
            lty = 1, lwd = 2, col = cols, ylim = c(0, ymax),
            xlab = "lag s (days)", ylab = "B(s, t)", main = "kernel slices")
    legend("topright", paste("day", slice_days), col = cols, lty = 1, lwd = 2,
           bty = "n")
    plot(tr$runoff_coef, type = "l", lwd = 2, col = cols[1],
         xlab = "day of year", ylab = "sum_s B(s, t)",
         main = "runoff coefficient")
    plot(tr$dtrue, type = "s", lwd = 2, col = cols[2], xlab = "day of year",
         ylab = "retained lags", main = "true d_t")
    mtext(tr$label, outer = TRUE, font = 2)
    par(op)
  }
  invisible(file)
}

## Truth vs. the four estimates for ONE paired dataset (the replicate whose
## mean kernel error over the four fits is the median).
plot_sim_example <- function(truth_id = "A", scenario = 1, out_dir = CFG$out_dir,
                             file = sprintf("sim_example_%s_s%02d.pdf",
                                            truth_id, scenario)) {
  res <- read_sim_results(out_dir)
  res <- Filter(function(r) {
    r$rows$truth[1] == truth_id && r$rows$scenario[1] == scenario &&
      all(r$rows$status == "ok")
  }, res)
  if (length(res) == 0L) stop("no successful replicates for that truth/scenario")
  reps <- vapply(res, function(r) r$rows$rep[1], numeric(1))
  keep <- reps %in% as.numeric(names(which(table(reps) == 2L)))
  res <- res[keep]; reps <- reps[keep]
  if (length(res) == 0L) stop("no replicate has both centered and uncentered fits")
  err <- vapply(split(seq_along(res), reps), function(ix) {
    mean(unlist(lapply(res[ix], function(r) r$rows$rel_l2_B)))
  }, numeric(1))
  rep_pick <- as.numeric(names(err))[order(err)[ceiling(length(err) / 2)]]
  sel <- res[reps == rep_pick]

  ## collect the four estimates
  est <- list()
  for (r in sel) {
    cen <- r$rows$center[1]
    for (meth in names(r$fits)) {
      est[[config_label(meth, cen)]] <- list(
        Bhat = matrix(r$fits[[meth]]$Bhat, nrow = CFG$max_lag),
        dhat = r$fits[[meth]]$dhat,
        err = r$rows$rel_l2_B[r$rows$method == meth])
    }
  }
  est <- est[intersect(CONFIG_ORDER, names(est))]

  tr <- make_truth(truth_id)
  B <- tr$B; days <- seq_len(CFG$m + 1L)
  lag_show <- min(CFG$max_lag, max(tr$dtrue) + 20L)
  zmax <- max(B)
  scn <- SCENARIOS[SCENARIOS$id == scenario, ]
  hdr <- sprintf("truth %s, scenario %d (%s), replicate %d (median error across the 4 fits)",
                 truth_id, scenario, scn$label, rep_pick)

  grDevices::pdf(file, width = 15, height = 9)
  on.exit(grDevices::dev.off(), add = TRUE)

  ## page 1: heat maps. row 1 = uncentered, row 2 = centered
  op <- par(mfrow = c(2, 3), mar = c(4, 4, 3, 1), oma = c(0, 0, 2.5, 0))
  .kernel_image(B, lag_show, zmax, "truth", dtrue = tr$dtrue)
  for (nm in c("new uncentered", "old uncentered")) {
    e <- est[[nm]]
    .kernel_image(e$Bhat, lag_show, zmax,
                  sprintf("%s (rel L2 %.2f)", nm, e$err), dtrue = tr$dtrue,
                  dhat = e$dhat)
  }
  plot.new()
  text(0.5, 0.5, paste("dashed: true d_t\ndotted green: fitted d_t\n",
                       "same sqrt colour scale in all panels"), cex = 1.1)
  for (nm in c("new centered", "old centered")) {
    e <- est[[nm]]
    .kernel_image(e$Bhat, lag_show, zmax,
                  sprintf("%s (rel L2 %.2f)", nm, e$err), dtrue = tr$dtrue,
                  dhat = e$dhat)
  }
  mtext(hdr, outer = TRUE, font = 2)
  par(op)

  ## page 2: errors (estimate - truth), signed, common scale
  op <- par(mfrow = c(2, 2), mar = c(4, 4, 3, 1), oma = c(0, 0, 2.5, 0))
  dmax <- max(vapply(est, function(e) max(abs(e$Bhat - B)), numeric(1)))
  for (nm in CONFIG_ORDER) {
    .kernel_image(est[[nm]]$Bhat - B, lag_show, dmax,
                  paste(nm, ": estimate - truth"), dtrue = tr$dtrue,
                  dhat = est[[nm]]$dhat, signed = TRUE)
  }
  mtext(paste(hdr, "| blue = underestimate, red = overestimate"),
        outer = TRUE, font = 2)
  par(op)

  ## page 3: seasonal summaries; truth black, new = blue, old = orange,
  ## solid = uncentered, dashed = centered
  lcol <- c("black", "#1F6FD1", "#1F6FD1", "#E8710A", "#E8710A")
  llty <- c(1, 1, 2, 1, 2)
  lnm <- c("truth", CONFIG_ORDER[c(1, 2, 3, 4)])
  op <- par(mfrow = c(2, 2), mar = c(4, 4, 3, 1), oma = c(0, 0, 2.5, 0))
  matplot(days, cbind(tr$runoff_coef, sapply(est, function(e) colSums(e$Bhat))),
          type = "l", lty = llty, col = lcol, lwd = 1.6, xlab = "day of year",
          ylab = "sum_s B(s, t)", main = "runoff coefficient")
  legend("topright", lnm, col = lcol, lty = llty, bty = "n", cex = 0.8)
  matplot(days, cbind(tr$dtrue, sapply(est, function(e) e$dhat)), type = "s",
          lty = llty, col = lcol, lwd = 1.6, xlab = "day of year",
          ylab = "retained lags", main = "d_t")
  matplot(days, cbind(centroid(B), sapply(est, function(e) centroid(e$Bhat))),
          type = "l", lty = llty, col = lcol, lwd = 1.6, xlab = "day of year",
          ylab = "mean lag (days)", main = "kernel centroid")
  matplot(days, sapply(est, function(e) {
    colSums(B * (row(B) > rep(e$dhat, each = CFG$max_lag)))
  }), type = "l", lty = llty[-1], col = lcol[-1], lwd = 1.6,
  xlab = "day of year", ylab = "true mass beyond fitted d_t",
  main = "true mass the fitted d_t discards")
  mtext(hdr, outer = TRUE, font = 2)
  par(op)

  ## page 4: kernel slices
  op <- par(mfrow = c(2, 2), mar = c(4, 4, 3, 1), oma = c(0, 0, 2.5, 0))
  for (d in c(15, 105, 196, 288)) {
    matplot(0:(lag_show - 1),
            cbind(B[seq_len(lag_show), d],
                  sapply(est, function(e) e$Bhat[seq_len(lag_show), d])),
            type = "l", lty = llty, col = lcol, lwd = 1.6, xlab = "lag s",
            ylab = "B(s, t)", main = paste("day", d))
  }
  mtext(paste(hdr, "| kernel slices"), outer = TRUE, font = 2)
  par(op)
  invisible(file)
}

###############################################################################
## main
###############################################################################

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) >= 1L && args[1] == "truths") {
    plot_truths(); cat("wrote sim_truth_betas.pdf\n"); return(invisible())
  }
  if (length(args) >= 1L && args[1] == "summarise") {
    summarise_sim(); return(invisible())
  }
  if (length(args) >= 3L && args[1] == "example") {
    cat("wrote", plot_sim_example(args[2], as.integer(args[3])), "\n")
    return(invisible())
  }

  source(CFG$hflmds_file)
  rain <- load_rain()
  truths <- list(A = make_truth("A"), B = make_truth("B"), C = make_truth("C"))
  for (k in names(truths)) {
    cat(sprintf("truth %s: runoff coefficient %.2f-%.2f, true dvec %d-%d lags\n",
                k, min(truths[[k]]$runoff_coef), max(truths[[k]]$runoff_coef),
                min(truths[[k]]$dtrue), max(truths[[k]]$dtrue)))
  }
  cat("total tasks:", nrow(TASKS), "(use --array=1-", nrow(TASKS), ")\n", sep = "")
  slurm_id <- Sys.getenv("SLURM_ARRAY_TASK_ID", "")
  todo <- if (nzchar(slurm_id)) as.integer(slurm_id) else seq_len(nrow(TASKS))
  if (anyNA(todo) || any(todo < 1L | todo > nrow(TASKS))) {
    stop("task index outside 1..", nrow(TASKS))
  }
  for (i in todo) {
    run_task(TASKS$truth[i], TASKS$scenario[i], TASKS$rep[i], TASKS$center[i],
             rain, truths)
  }
  if (!nzchar(slurm_id)) summarise_sim()
}

if (sys.nframe() == 0L) main()
