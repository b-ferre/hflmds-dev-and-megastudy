###############################################################################
## sim_study.R -- recovery study for hflmds()
##
## Truth: a day-of-year-varying, two-reservoir (quickflow + slow store) kernel
## B(s, t) driven by REAL rainfall, plus AR(2) noise. For each (scenario,
## replicate) the script simulates y, fits hflmds() exactly as you would a real
## catchment, and scores the fit against the known truth.
##
## Needs:   ./hflmds.R   and   ./sim_rainfall.rds  (n_years x 365 matrix, mm/day)
##
## Run everything serially:         Rscript sim_study.R
## One task per SLURM array index:  sbatch --array=1-N sim_study_job.sh
##     (N is printed at start-up; task i = one scenario/replicate, resumable:
##      a finished task's output file is skipped on re-run)
## Summaries / plots after the runs finish (interactive R):
##     source("sim_study.R"); summarise_sim(); plot_sim_example(scenario = 1)
##
## NOT run by me (no R in my sandbox) -- do a one-replicate dry run first
## (set n_reps = 1 and scenarios = 1) and eyeball the "sanity" printout.
###############################################################################

CFG <- list(
  hflmds_file = "../hflmds.R",
  rain_file   = "./sim_rainfall.rds",
  out_dir     = "./sim_results",
  m = 364, max_lag = 150,            # 365-day cycle, 150 lags (hflmds defaults)
  phi = c(0.5, 0.3),                 # TRUE AR(2) coefficients (stationary)
  n_reps = 5, ## FIXME: increase this
  base_seed = 20261130,
  ## arguments passed to hflmds(); EDIT THESE TO MATCH YOUR PRODUCTION SETTINGS.
  ## (x, y, center, m and max_lag are supplied by the script.)
  fit_args = list(
    verbose = FALSE, mode = "inferential", max_ar_to_check = 6,
    n_grid = 13, n_gp = 25, w_h_range = c(-20, 30), w_v_range = c(-20, 30),
    hp_datasplit = c(0.875, 0.125), k_folds_hp = 8, use_hp_prior = TRUE,
    d_v_diff = 1,
    nq1 = 100, nq2 = 0, q_range = c(0, 1),
    dvec_datasplit = c(0.875, 0.125), k_folds_dvec = 8,
    dvec_selection_method = "standard_err", grp_norm_method = 1,
    remove_na_rows = TRUE
  )
)

## One row per scenario.
##   n_years : NA = use all years of sim_rainfall.rds; otherwise a random
##             contiguous block of this many years per replicate
##   nsr     : noise-to-signal VARIANCE ratio, var(e) / var(B * x)
##   hetero  : TRUE = noise sd grows with the signal (a misspecification test:
##             hflmds assumes homoscedastic innovations)
##   center  : TRUE = add a seasonal baseflow offset and fit with center = TRUE
SCENARIOS <- data.frame(
  id     = 1:6,
  label  = c("baseline", "noisy", "short record", "heteroscedastic",
             "centered + baseflow", "short + noisy"),
  n_years = c(NA, NA, 10, NA, NA, 10),
  nsr    = c(0.5, 2.0, 0.5, 0.5, 0.5, 2.0),
  hetero = c(FALSE, FALSE, FALSE, TRUE, FALSE, FALSE),
  center = c(FALSE, FALSE, FALSE, FALSE, TRUE, FALSE),
  stringsAsFactors = FALSE
)

###############################################################################
## ground truth
###############################################################################

## Two-reservoir kernel with smooth seasonality (wettest day = `peak_day`):
##  * runoff coefficient sum_s B(s, t) goes 0.10 (driest) -> 0.60 (wettest)
##  * quickflow fraction and speed grow when wet (saturated, responsive)
##  * the slow store's delay is longer when dry (groundwater-dominated)
## Each day's kernel is truncated where 98.5% of its mass has arrived (so the
## TRUE dvec is known), tapered over its last `taper` lags, and rescaled so the
## runoff coefficient is exact.
make_truth <- function(m = CFG$m, max_lag = CFG$max_lag, peak_day = 15,
                       taper = 8, mass_cut = 0.985) {
  n_days <- m + 1L
  days <- seq_len(n_days)
  s <- 0:(max_lag - 1L)
  wet <- (1 + cos(2 * pi * (days - peak_day) / n_days)) / 2
  runoff_coef <- 0.10 + 0.50 * wet
  fast_frac   <- 0.30 + 0.40 * wet
  fast_scale  <- 0.8 + 0.7 * wet                 # gamma(2) scale, in days
  slow_delay  <- 12 + 18 * (1 - wet)             # mean delay of the slow store

  B <- matrix(0, max_lag, n_days)
  dtrue <- integer(n_days)
  w_taper <- 0.5 * (1 + cos(pi * seq_len(taper) / (taper + 1)))   # decreasing
  for (t in days) {
    f <- dgamma(s + 0.5, shape = 2,   scale = fast_scale[t])
    g <- dgamma(s + 0.5, shape = 1.5, scale = slow_delay[t] / 1.5)
    k <- fast_frac[t] * f / sum(f) + (1 - fast_frac[t]) * g / sum(g)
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
  list(B = B, dtrue = dtrue, runoff_coef = runoff_coef)
}

## y_t = sum_{s=0}^{max_lag-1} B(s, day(t)) * x_{t-s}   (rain before the record = 0;
## hflmds never uses targets before index max_lag, so this only touches y values
## it ignores)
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

simulate_dataset <- function(scn, rain, truth) {
  m <- CFG$m; max_lag <- CFG$max_lag
  if (!is.na(scn$n_years)) {
    stopifnot(scn$n_years <= nrow(rain))
    start <- sample.int(nrow(rain) - scn$n_years + 1L, 1L)
    rain <- rain[start:(start + scn$n_years - 1L), , drop = FALSE]
  }
  x <- as.vector(t(rain))                       # year-major; entry 1 = day 1
  n <- length(x)
  day <- ((seq_len(n) - 1L) %% (m + 1L)) + 1L
  valid <- max_lag:n

  sig <- simulate_signal(x, truth$B, m, max_lag)

  ## unit-variance AR(2) noise, scaled to the requested noise-to-signal ratio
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

  ## seasonal baseflow offset (removed again by center = TRUE)
  base <- if (scn$center) {
    mean(sig[valid]) * (1 + 0.6 * cos(2 * pi * (day - 200) / (m + 1)))
  } else 0

  list(x = x, y = sig + base + e, signal = sig, noise = e,
       n_years = n / (m + 1L))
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
  "n_params_hat", "n_params_true",
  ## prediction
  "r2_signal", "r2_obs", "r2_obs_oracle",
  ## search diagnostics
  "wh_sel", "wv_sel", "wh_best", "wv_best",
  "sel_edge_lo", "sel_edge_hi", "best_edge_any"
)

deseason <- function(v, m) {
  mat <- matrix(v, ncol = m + 1L, byrow = TRUE)
  as.vector(t(sweep(mat, 2, colMeans(mat), "-")))
}

centroid <- function(M) {
  M <- pmax(M, 0)
  tot <- colSums(M)
  ifelse(tot > 0, colSums(M * (seq_len(nrow(M)) - 1)) / tot, NA_real_)
}

score_fit <- function(fit, truth, dat, scn) {
  m <- CFG$m; max_lag <- CFG$max_lag
  out <- setNames(rep(NA_real_, length(METRIC_NAMES)), METRIC_NAMES)

  Bhat <- matrix(fit$pred_beta, nrow = max_lag)
  B <- truth$B
  stopifnot(identical(dim(Bhat), dim(B)))

  out["rel_l2_B"] <- sqrt(sum((Bhat - B)^2) / sum(B^2))
  out["cor_B"] <- stats::cor(as.vector(Bhat), as.vector(B))
  rc_hat <- colSums(Bhat); rc <- truth$runoff_coef
  out["runoff_coef_rmse"] <- sqrt(mean((rc_hat - rc)^2))
  out["runoff_coef_bias"] <- mean(rc_hat - rc)
  out["runoff_coef_cor"] <- stats::cor(rc_hat, rc)
  out["centroid_mae"] <- mean(abs(centroid(Bhat) - centroid(B)), na.rm = TRUE)

  inner <- fit$all_model_fits[[as.character(fit$pred_ars)]]
  dhat <- inner$dvec_fit_info$final_dvec
  dtrue <- truth$dtrue
  out["dvec_bias"] <- mean(dhat - dtrue)
  out["dvec_mae"] <- mean(abs(dhat - dtrue))
  beyond <- row(B) > rep(dhat, each = max_lag)       # lags cut off by the fit
  out["mass_beyond_dvec"] <- sum(B[beyond]) / sum(B)  # true mass the fit discards
  out["false_support_frac"] <- sum(pmax(dhat - dtrue, 0)) / sum(dhat)
  out["n_params_hat"] <- sum(dhat)
  out["n_params_true"] <- sum(dtrue)

  ## prediction of the NOISE-FREE signal (and of the noisy series) from the
  ## estimated kernel alone, i.e. what the beta-only raw_scores measure
  xe <- if (scn$center) deseason(dat$x, m) else dat$x
  se <- if (scn$center) deseason(dat$signal, m) else dat$signal
  ye <- if (scn$center) deseason(dat$y, m) else dat$y
  pr <- calculate_yhat(bvec = fit$pred_beta, x = xe, y = se,
                       first_day_index = 1, m = m, max_lag = max_lag, ars = 0,
                       remove_na_rows = FALSE)
  r2 <- function(pred, obs) 1 - sum((pred - obs)^2) / sum((obs - mean(obs))^2)
  y_obs <- ye[max_lag:length(ye)]
  out["r2_signal"] <- r2(pr$y_hat, pr$y_true)
  out["r2_obs"] <- r2(pr$y_hat, y_obs)
  out["r2_obs_oracle"] <- r2(pr$y_true, y_obs)        # ceiling set by the noise

  ## hyperparameter diagnostics (final search)
  hp <- inner$final_hp_fit_info
  fa <- CFG$fit_args
  step_h <- diff(fa$w_h_range) / (fa$n_grid - 1)
  step_v <- diff(fa$w_v_range) / (fa$n_grid - 1)
  wh <- hp$hyperparameters$w_h; wv <- hp$hyperparameters$w_v
  sdf <- hp$search_dataframe
  bi <- hp$selection$best_idx
  out["wh_sel"] <- wh; out["wv_sel"] <- wv
  out["wh_best"] <- sdf$w_h[bi]; out["wv_best"] <- sdf$w_v[bi]
  out["sel_edge_lo"] <- as.numeric((wh - fa$w_h_range[1] <= step_h) ||
                                     (wv - fa$w_v_range[1] <= step_v))
  out["sel_edge_hi"] <- as.numeric((fa$w_h_range[2] - wh <= step_h) ||
                                     (fa$w_v_range[2] - wv <= step_v))
  out["best_edge_any"] <- as.numeric(
    (sdf$w_h[bi] - fa$w_h_range[1] <= step_h) ||
      (fa$w_h_range[2] - sdf$w_h[bi] <= step_h) ||
      (sdf$w_v[bi] - fa$w_v_range[1] <= step_v) ||
      (fa$w_v_range[2] - sdf$w_v[bi] <= step_v))
  out
}

###############################################################################
## one task = one (scenario, replicate)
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

run_task <- function(scenario_id, rep, rain, truth) {
  scn <- SCENARIOS[SCENARIOS$id == scenario_id, ]
  out_file <- file.path(CFG$out_dir, sprintf("sim_s%02d_r%03d.rds", scenario_id, rep))
  if (file.exists(out_file)) {
    message("skipping (already done): ", out_file)
    return(invisible(NULL))
  }
  seed <- CFG$base_seed + 1000L * scenario_id + rep
  set.seed(seed)
  dat <- simulate_dataset(scn, rain, truth)

  ## sanity printout so a dry run can be eyeballed
  valid <- CFG$max_lag:length(dat$x)
  cat(sprintf(paste0("[s%d r%d] %s | years=%g | var(e)/var(signal)=%.2f | ",
                     "R2(signal -> y)=%.3f | min/mean/max rain=%.1f/%.1f/%.1f\n"),
              scenario_id, rep, scn$label, dat$n_years,
              var(dat$noise[valid]) / var(dat$signal[valid]),
              1 - var(dat$noise[valid]) / var(dat$y[valid]),
              min(dat$x), mean(dat$x), max(dat$x)))

  set.seed(seed)                                 # same seed for the fit itself
  t_fit <- system.time({
    fit <- tryCatch(
      do.call(hflmds, c(list(x = dat$x, y = dat$y, center = scn$center,
                             m = CFG$m, max_lag = CFG$max_lag), CFG$fit_args)),
      error = function(e) e)
  })[["elapsed"]]

  row <- data.frame(scenario = scenario_id, label = scn$label, rep = rep,
                    seed = seed, runtime_s = t_fit, status = "ok",
                    ars_hat = NA_integer_, whitened = NA,
                    stringsAsFactors = FALSE)
  metrics <- setNames(rep(NA_real_, length(METRIC_NAMES)), METRIC_NAMES)
  Bhat <- dhat <- NULL
  if (inherits(fit, "error")) {
    row$status <- paste("fit error:", conditionMessage(fit))
  } else {
    sc <- tryCatch(score_fit(fit, truth, dat, scn), error = function(e) e)
    if (inherits(sc, "error")) {
      row$status <- paste("scoring error:", conditionMessage(sc))
    } else {
      metrics <- sc
    }
    row$ars_hat <- fit$pred_ars
    row$whitened <- isTRUE(fit$whiteness_stats$whitened)
    Bhat <- fit$pred_beta
    dhat <- fit$all_model_fits[[as.character(fit$pred_ars)]]$dvec_fit_info$final_dvec
  }
  row <- cbind(row, as.data.frame(as.list(metrics)))

  dir.create(CFG$out_dir, showWarnings = FALSE, recursive = TRUE)
  saveRDS(list(row = row, Bhat = Bhat, dhat = dhat), out_file)
  cat("  -> ", row$status, "; AR order", row$ars_hat, "; rel_l2_B",
      signif(metrics[["rel_l2_B"]], 3), "; ", round(t_fit), "s\n")
  invisible(row)
}

###############################################################################
## aggregation and plots (run after the tasks finish)
###############################################################################

read_sim_results <- function(out_dir = CFG$out_dir) {
  files <- list.files(out_dir, "^sim_s[0-9]+_r[0-9]+\\.rds$", full.names = TRUE)
  if (length(files) == 0L) stop("no result files in ", out_dir)
  lapply(files, readRDS)
}

summarise_sim <- function(out_dir = CFG$out_dir) {
  res <- read_sim_results(out_dir)
  rows <- do.call(rbind, lapply(res, `[[`, "row"))
  utils::write.csv(rows, file.path(out_dir, "sim_metrics.csv"), row.names = FALSE)

  key <- c("rel_l2_B", "runoff_coef_bias", "centroid_mae", "dvec_bias",
           "mass_beyond_dvec", "r2_signal", "r2_obs", "r2_obs_oracle")
  summ <- do.call(rbind, lapply(split(rows, rows$scenario), function(d) {
    ok <- d$status == "ok"
    c(n = nrow(d), n_failed = sum(!ok),
      frac_ar2 = mean(d$ars_hat[ok] == length(CFG$phi)),
      frac_whitened = mean(d$whitened[ok]),
      sapply(d[ok, key, drop = FALSE], stats::median, na.rm = TRUE),
      sel_edge_hi = mean(d$sel_edge_hi[ok]), sel_edge_lo = mean(d$sel_edge_lo[ok]),
      best_edge = mean(d$best_edge_any[ok]), runtime_med_s = stats::median(d$runtime_s))
  }))
  rownames(summ) <- SCENARIOS$label[match(rownames(summ), SCENARIOS$id)]
  print(round(summ, 3))
  cat("\nwrote", file.path(out_dir, "sim_metrics.csv"), "\n",
      "Reading guide: rel_l2_B ~ relative error of the whole kernel; ",
      "mass_beyond_dvec = share of TRUE kernel mass the fitted dvec cuts off; ",
      "r2_signal should approach 1, r2_obs should approach r2_obs_oracle.\n")
  invisible(rows)
}

## truth vs. estimate for the replicate with the median kernel error
plot_sim_example <- function(scenario = 1, out_dir = CFG$out_dir,
                             file = sprintf("sim_example_s%02d.pdf", scenario)) {
  res <- Filter(function(r) r$row$scenario == scenario && r$row$status == "ok",
                read_sim_results(out_dir))
  if (length(res) == 0L) stop("no successful replicates for scenario ", scenario)
  err <- vapply(res, function(r) r$row$rel_l2_B, numeric(1))
  r <- res[[order(err)[ceiling(length(err) / 2)]]]
  truth <- make_truth()
  max_lag <- CFG$max_lag; m <- CFG$m
  B <- truth$B; Bhat <- matrix(r$Bhat, nrow = max_lag)
  zl <- max(abs(c(B, Bhat))) * c(-1, 1)
  pal <- grDevices::hcl.colors(64, "Blue-Red 3")
  lag_show <- min(max_lag, max(truth$dtrue) + 20L)
  days <- seq_len(m + 1L)
  hdr <- sprintf("scenario %d (%s), replicate %d: rel L2 error %.3f, AR(%d)",
                 scenario, r$row$label, r$row$rep, r$row$rel_l2_B, r$row$ars_hat)

  grDevices::pdf(file, width = 14, height = 9)
  on.exit(grDevices::dev.off(), add = TRUE)

  op <- par(mfrow = c(1, 3), mar = c(4, 4, 3, 1), oma = c(0, 0, 2, 0))
  for (nm in c("truth", "estimate", "estimate - truth")) {
    M <- switch(nm, truth = B, estimate = Bhat, `estimate - truth` = Bhat - B)
    image(x = days, y = 0:(lag_show - 1), z = t(M[seq_len(lag_show), ]),
          zlim = zl, col = pal, xlab = "day of year", ylab = "lag s", main = nm)
    lines(days, truth$dtrue - 1, lty = 2)               # true support edge
    lines(days, r$dhat - 1, lty = 3, col = "darkgreen")  # fitted support edge
  }
  mtext(paste(hdr, "  (dashed: true dvec, dotted green: fitted dvec)"),
        outer = TRUE, font = 2)
  par(op)

  op <- par(mfrow = c(2, 2), mar = c(4, 4, 3, 1), oma = c(0, 0, 2, 0))
  matplot(days, cbind(truth$runoff_coef, colSums(Bhat)), type = "l", lty = 1,
          col = c("black", "red"), xlab = "day of year",
          ylab = "sum_s B(s, t)", main = "runoff coefficient")
  legend("topright", c("truth", "estimate"), col = c("black", "red"), lty = 1, bty = "n")
  matplot(days, cbind(truth$dtrue, r$dhat), type = "l", lty = 1,
          col = c("black", "red"), xlab = "day of year", ylab = "retained lags",
          main = "dvec")
  matplot(days, cbind(centroid(B), centroid(Bhat)), type = "l", lty = 1,
          col = c("black", "red"), xlab = "day of year", ylab = "mean lag (days)",
          main = "kernel centroid")
  plot(days, colSums(B * (row(B) > rep(r$dhat, each = max_lag))), type = "l",
       xlab = "day of year", ylab = "true mass beyond fitted dvec",
       main = "mass the fitted dvec discards")
  par(op)

  op <- par(mfrow = c(2, 2), mar = c(4, 4, 3, 1), oma = c(0, 0, 2, 0))
  for (d in c(15, 105, 196, 288)) {
    matplot(0:(lag_show - 1), cbind(B[seq_len(lag_show), d], Bhat[seq_len(lag_show), d]),
            type = "l", lty = 1, col = c("black", "red"), xlab = "lag s",
            ylab = "B(s, t)", main = paste("day", d))
  }
  mtext("kernel slices: truth (black) vs estimate (red)", outer = TRUE, font = 2)
  par(op)
  invisible(file)
}

###############################################################################
## main
###############################################################################
main <- function() {
  source(CFG$hflmds_file)
  rain <- load_rain()
  truth <- make_truth()
  cat(sprintf("truth: runoff coefficient %.2f-%.2f, true dvec %d-%d lags\n",
              min(truth$runoff_coef), max(truth$runoff_coef),
              min(truth$dtrue), max(truth$dtrue)))
  tasks <- expand.grid(scenario = SCENARIOS$id, rep = seq_len(CFG$n_reps))
  cat("total tasks:", nrow(tasks), "(use --array=1-", nrow(tasks), ")\n", sep = "")
  slurm_id <- Sys.getenv("SLURM_ARRAY_TASK_ID", "")
  todo <- if (nzchar(slurm_id)) as.integer(slurm_id) else seq_len(nrow(tasks))
  for (i in todo) run_task(tasks$scenario[i], tasks$rep[i], rain, truth)
  if (!nzchar(slurm_id)) summarise_sim()
}

if (sys.nframe() == 0L) main()
