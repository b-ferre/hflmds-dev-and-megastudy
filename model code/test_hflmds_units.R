## Unit tests for get_keep_coef() and build_model_cv_folds() (+ the design-matrix
## alignment they rely on). Base R only (no testthat).
##
## Run from the folder that holds hflmds.R:
##     Rscript test_hflmds_units.R
## or, to point at another copy of the model file:
##     HFLMDS_FILE=/path/to/hflmds.R Rscript test_hflmds_units.R
## Exits with status 1 if any check fails.
##
## NOTE: written without being able to execute R. The expected values for the
## hand-worked examples were derived by hand and cross-checked with an
## independent re-implementation; if a hand-worked check fails, first suspect a
## transcription error in the expectation, then the model code.

source(Sys.getenv("HFLMDS_FILE", "hflmds.R"))

## ------------------------------ tiny harness --------------------------------
.res <- new.env()
.res$n_pass <- 0L
.res$failed <- character(0)

check <- function(cond, label) {
  if (isTRUE(cond)) {
    .res$n_pass <- .res$n_pass + 1L
  } else {
    .res$failed <- c(.res$failed, label)
    cat("  FAIL:", label, "\n")
  }
  invisible(NULL)
}

check_equal <- function(got, want, label) {
  ok <- isTRUE(all.equal(as.numeric(got), as.numeric(want), tolerance = 1e-10)) &&
    length(got) == length(want)
  if (!ok) {
    cat("  got :", utils::head(as.numeric(got), 40), "\n")
    cat("  want:", utils::head(as.numeric(want), 40), "\n")
  }
  check(ok, label)
}

check_error <- function(expr, pattern, label) {
  msg <- tryCatch({ force(expr); NA_character_ },
                  error = function(e) conditionMessage(e))
  check(!is.na(msg) && grepl(pattern, msg), paste0(label, " [error matching '",
                                                    pattern, "']"))
}

section <- function(name) cat("\n==", name, "==\n")

###############################################################################
## PART A: get_keep_coef
###############################################################################
section("get_keep_coef: hand-worked cases")

## A1. NULL dvec, no AR: every B(s, t) column is kept
check_equal(get_keep_coef(NULL, m = 4, max_lag = 5, ars = 0), seq_len(25),
            "A1 NULL dvec, ars = 0 keeps everything")

## A2. NULL dvec with AR: widened mask saturates at max_lag + ars lags per day,
## plus the ars AR columns at the end
check_equal(get_keep_coef(NULL, m = 4, max_lag = 5, ars = 2), seq_len(5 * 7 + 2),
            "A2 NULL dvec, ars = 2 keeps everything")

## A3. no AR: kept columns are exactly the first dvec[t] of each day's block
check_equal(get_keep_coef(c(2, 0, 3, 1, 5), m = 4, max_lag = 5, ars = 0),
            c(1, 2, 11, 12, 13, 16, 21:25),
            "A3 ars = 0, dvec with a zero day")

## A4. AR(1): day t also keeps up to d_{t-1} + 1 lags
## dvec = (3,0,0,0,0), l = 6: day 1 -> 3 lags, day 2 -> 3 + 1 = 4 lags
check_equal(get_keep_coef(c(3, 0, 0, 0, 0), m = 4, max_lag = 5, ars = 1),
            c(1:3, 7:10, 31),
            "A4 ars = 1 widening into the next day")

## A5. AR(2) with wrap-around: d_5 = 2 widens day 1 (by 1) and day 2 (by 2)
## dvec = (0,0,0,0,2), l = 7: day 1 -> 3, day 2 -> 4, day 5 -> 2
check_equal(get_keep_coef(c(0, 0, 0, 0, 2), m = 4, max_lag = 5, ars = 2),
            c(1:3, 8:11, 29:30, 36:37),
            "A5 ars = 2 widening wraps from the last day to the first days")

section("get_keep_coef: structural properties on random dvecs")
set.seed(101)
m_t <- 11; ml_t <- 9
for (ars_t in 0:3) {
  for (rep_i in 1:25) {
    dv <- sample(0:ml_t, m_t + 1, replace = TRUE)
    keep <- get_keep_coef(dv, m_t, ml_t, ars_t)
    l_t <- ml_t + ars_t
    ncol_t <- (m_t + 1) * l_t + ars_t
    lab <- sprintf("(ars=%d, rep=%d)", ars_t, rep_i)

    check(!is.unsorted(keep, strictly = TRUE), paste("A6 strictly increasing", lab))
    check(all(keep >= 1 & keep <= ncol_t), paste("A6 within matrix columns", lab))
    check(all((ncol_t - ars_t + seq_len(ars_t)) %in% keep),
          paste("A6 AR columns always kept", lab))

    ## per-day kept set is a prefix 1..n_t that covers dvec[t]
    day_cols <- keep[keep <= (m_t + 1) * l_t]
    day_of <- ((day_cols - 1) %/% l_t) + 1
    lag_of <- ((day_cols - 1) %% l_t) + 1
    n_keep <- tabulate(day_of, nbins = m_t + 1)
    prefix_ok <- all(vapply(seq_len(m_t + 1), function(t) {
      lags <- lag_of[day_of == t]
      length(lags) == 0L || identical(as.integer(lags), seq_len(n_keep[t]))
    }, logical(1)))
    check(prefix_ok, paste("A6 kept lags form a prefix on every day", lab))
    check(all(n_keep >= dv), paste("A6 mask covers dvec", lab))

    ## independent brute-force oracle for the same rule
    oracle_n <- vapply(seq_len(m_t + 1), function(t) {
      top <- dv[t]
      for (i in seq_len(ars_t)) {
        tt <- ((t - 1 - i) %% (m_t + 1)) + 1
        if (dv[tt] >= 1) top <- max(top, dv[tt] + i)
      }
      min(top, l_t)
    }, numeric(1))
    check(identical(as.numeric(n_keep), oracle_n), paste("A6 matches oracle", lab))
  }
}

section("get_keep_coef: mask covers the support of b = B - sum(phi_i * shifted B)")
## b(k, t) = B(k, t) - sum_i phi_i * B(k - i, t - i), k = 1..max_lag + ars
## (the relation encoded in get_conv_mtx). With B supported on k <= dvec[t],
## every nonzero b must lie inside the mask, and (generically) the highest
## nonzero lag of b on each day must equal the number of columns kept.
b_from_B <- function(B, phi, m, max_lag, ars) {
  n_days <- m + 1L
  L <- max_lag + ars
  b <- matrix(0, L, n_days)
  for (t in seq_len(n_days)) {
    for (k in seq_len(L)) {
      val <- if (k <= max_lag) B[k, t] else 0
      for (i in seq_len(ars)) {
        kk <- k - i
        if (kk >= 1L && kk <= max_lag) {
          tt <- ((t - 1L - i) %% n_days) + 1L
          val <- val - phi[i] * B[kk, tt]
        }
      }
      b[k, t] <- val
    }
  }
  b
}

set.seed(202)
for (ars_t in 0:3) {
  for (rep_i in 1:20) {
    dv <- sample(0:ml_t, m_t + 1, replace = TRUE)
    B <- matrix(0, ml_t, m_t + 1)
    for (t in seq_len(m_t + 1)) if (dv[t] > 0) B[seq_len(dv[t]), t] <- rnorm(dv[t])
    phi <- if (ars_t > 0) runif(ars_t, 0.1, 0.4) * sample(c(-1, 1), ars_t, TRUE) else numeric(0)
    b <- b_from_B(B, phi, m_t, ml_t, ars_t)
    keep <- get_keep_coef(dv, m_t, ml_t, ars_t)
    l_t <- ml_t + ars_t
    lab <- sprintf("(ars=%d, rep=%d)", ars_t, rep_i)

    nz_idx <- which(abs(as.vector(b)) > 1e-12)       # column-major: (t-1)*l + k
    check(all(nz_idx %in% keep), paste("A7 supp(b) inside mask", lab))

    top_nz <- apply(b, 2, function(col) {
      w <- which(abs(col) > 1e-12)
      if (length(w) == 0L) 0L else max(w)
    })
    day_cols <- keep[keep <= (m_t + 1) * l_t]
    n_keep <- tabulate(((day_cols - 1) %/% l_t) + 1, nbins = m_t + 1)
    check(identical(as.numeric(top_nz), as.numeric(n_keep)),
          paste("A7 highest nonzero lag of b == columns kept per day", lab))
  }
}

###############################################################################
## PART B: build_model_cv_folds (+ design-matrix alignment)
###############################################################################
set.seed(303)
m_f <- 9; ml_f <- 5; ars_f <- 2
n_f <- 200                               # 20 cycles of length m_f + 1
x_f <- rnorm(n_f); y_f <- rnorm(n_f)
L_f <- ml_f + ars_f
val_times_f <- ml_f:n_f                  # eligible validation target times
train_times_f <- L_f:n_f                 # eligible training target times

mk_folds <- function(x = x_f, y = y_f, ars = ars_f, ds = c(0.875, 0.125), k = 8,
                     rm_na = TRUE) {
  build_model_cv_folds(x, y, m_f, ml_f, ars, ds, k, rm_na)
}

section("fold builder: in-sample (datasplit = NULL)")
f0 <- mk_folds(ds = NULL, k = 1)
check(length(f0) == 1L, "B1 one fold when datasplit is NULL")
check_equal(f0[[1]]$train_indices, train_times_f, "B1 trains on every eligible target")
check_equal(f0[[1]]$val_indices, val_times_f, "B1 validates on every eligible target")
check(nrow(f0[[1]]$train_mat) == length(train_times_f) &&
        nrow(f0[[1]]$val_mat) == length(val_times_f),
      "B1 matrix row counts match index counts")

section("fold builder: disjoint default folds (val frac 0.125, k = 8)")
## n_targets = 196, n_val = floor(0.125 * 196) = 24, block starts (positions in
## val_times) 173, 149, ..., 5  -> exactly 8 disjoint blocks
f8 <- mk_folds(k = 8)
check(length(f8) == 8L, "B2 eight folds")
va8 <- lapply(f8, `[[`, "val_assigned_indices")
check(all(vapply(va8, length, 1L) == 24L), "B2 every block has 24 targets")
check(!anyDuplicated(unlist(va8)), "B2 validation blocks are pairwise disjoint")
check_equal(sort(unlist(va8)), 9:200, "B2 blocks tile times 9..200")
check_equal(va8[[1]], 177:200, "B2 fold 1 is the final block")
check_equal(va8[[2]], 153:176, "B2 fold 2 is the block before it")

section("fold builder: train/validation separation and AR boundary rule")
for (i in seq_along(f8)) {
  fd <- f8[[i]]
  check(!any(fd$train_indices %in% fd$val_assigned_indices),
        sprintf("B3 fold %d: no training target inside its validation block", i))
  check(all(fd$val_indices %in% fd$val_assigned_indices),
        sprintf("B3 fold %d: validated targets come from its block", i))
  ## AR regressors of any training row must come from non-held-out times
  leak <- vapply(seq_len(ars_f), function(l) {
    any((fd$train_indices - l) %in% fd$val_assigned_indices)
  }, logical(1))
  check(!any(leak), sprintf("B3 fold %d: no held-out y used as an AR regressor", i))
}
## boundary targets just after an interior block are dropped (ars = 2 of them)
check(all(f8[[1]]$counts["training_boundary"] == 0), "B4 fold 1 has no boundary drop")
check(all(vapply(f8[2:8], function(fd) fd$counts[["training_boundary"]], 1) == ars_f),
      "B4 interior folds drop exactly `ars` boundary targets")
check(!any(c(177, 178) %in% f8[[2]]$train_indices) && 179 %in% f8[[2]]$train_indices,
      "B4 fold 2 drops times 177, 178 but keeps 179")

section("fold builder: matrix rows line up with their time indices")
## independent re-derivation of single design rows (first_day_index = 1)
row_check <- function(fd, which_rows, label) {
  ok_tr <- ok_va <- TRUE
  for (r in which_rows) {
    ## training row: x lags 0..L-1 in the day block, then y lags 1..ars
    t <- fd$train_indices[r]
    day <- ((t - 1) %% (m_f + 1)) + 1
    want <- numeric((m_f + 1) * L_f + ars_f)
    want[(day - 1) * L_f + seq_len(L_f)] <- x_f[t - (0:(L_f - 1))]
    want[(m_f + 1) * L_f + seq_len(ars_f)] <- y_f[t - seq_len(ars_f)]
    ok_tr <- ok_tr && isTRUE(all.equal(as.numeric(fd$train_mat[r, ]), want))
    ok_tr <- ok_tr && isTRUE(all.equal(fd$train_y[r], y_f[t]))
  }
  for (r in intersect(which_rows, seq_along(fd$val_indices))) {
    ## validation row: x lags 0..max_lag-1 in the day block, no AR columns
    t <- fd$val_indices[r]
    day <- ((t - 1) %% (m_f + 1)) + 1
    want <- numeric((m_f + 1) * ml_f)
    want[(day - 1) * ml_f + seq_len(ml_f)] <- x_f[t - (0:(ml_f - 1))]
    ok_va <- ok_va && isTRUE(all.equal(as.numeric(fd$val_mat[r, ]), want))
    ok_va <- ok_va && isTRUE(all.equal(fd$val_y_trunc[r], y_f[t]))
  }
  check(ok_tr, paste("B5 training rows match hand-built rows,", label))
  check(ok_va, paste("B5 validation rows match hand-built rows,", label))
}
row_check(f8[[1]], c(1, 17, 90, nrow(f8[[1]]$train_mat)), "fold 1")
row_check(f8[[3]], c(1, 40, 120, nrow(f8[[3]]$train_mat)), "fold 3")
row_check(f8[[8]], c(1, 5, 60, nrow(f8[[8]]$train_mat)), "fold 8")
row_check(f0[[1]], c(1, 77, nrow(f0[[1]]$train_mat)), "in-sample fold")

section("fold builder: extra folds beyond the disjoint blocks")
set.seed(7); f10a <- mk_folds(k = 10)
set.seed(7); f10b <- mk_folds(k = 10)
check(length(f10a) == 10L, "B6 ten folds requested -> ten returned")
check(identical(lapply(f10a, `[[`, "val_assigned_indices"),
                lapply(f10b, `[[`, "val_assigned_indices")),
      "B6 same seed reproduces the random blocks")
check(all(vapply(f10a[9:10], function(fd) length(fd$val_assigned_indices), 1L) == 24L),
      "B6 random blocks have the same length as the disjoint ones")
check(all(unlist(lapply(f10a, `[[`, "val_assigned_indices")) %in% val_times_f),
      "B6 every assigned time is an eligible validation target")
check(identical(lapply(f10a[1:8], `[[`, "val_assigned_indices"), va8),
      "B6 the first eight folds are unaffected by the seed")

section("fold builder: missing data")
y_na <- y_f; x_na <- x_f
t0 <- 100; t1 <- 50
y_na[t0] <- NA; x_na[t1] <- NA
check_error(mk_folds(x_na, y_na, ds = NULL, k = 1, rm_na = FALSE),
            "nonfinite", "B7 NA with remove_na_rows = FALSE errors")
fn <- mk_folds(x_na, y_na, ds = NULL, k = 1, rm_na = TRUE)[[1]]
## y NA at t0: training loses t0 .. t0 + ars (AR columns); validation loses t0
## x NA at t1: training loses t1 .. t1 + L - 1; validation loses t1 .. t1 + max_lag - 1
lost_tr <- c(t0:(t0 + ars_f), t1:(t1 + L_f - 1))
lost_va <- c(t0, t1:(t1 + ml_f - 1))
check(!any(lost_tr %in% fn$train_indices), "B7 training excludes every row touching an NA")
check_equal(sort(setdiff(train_times_f, lost_tr)), fn$train_indices,
            "B7 training keeps all other rows")
check(!any(lost_va %in% fn$val_indices), "B7 validation excludes NA rows")
check((t0 + 1) %in% fn$val_indices,
      "B7 validation does not need y history (t0 + 1 stays)")
check_equal(sort(setdiff(val_times_f, lost_va)), fn$val_indices,
            "B7 validation keeps all other rows")
check(fn$counts[["training_missing"]] == length(lost_tr) &&
        fn$counts[["validation_missing"]] == length(lost_va),
      "B7 counts report the dropped rows")
check(all(is.finite(fn$train_mat@x)) && all(is.finite(fn$val_mat@x)) &&
        all(is.finite(fn$train_y)) && all(is.finite(fn$val_y_trunc)),
      "B7 no nonfinite values survive in the returned matrices/targets")
## also runs with real folds
fnk <- mk_folds(x_na, y_na, k = 8, rm_na = TRUE)
check(length(fnk) == 8L &&
        all(vapply(fnk, function(fd) all(is.finite(fd$train_mat@x)), logical(1))),
      "B7 NA handling works inside a k-fold split")

section("fold builder: input validation")
check_error(mk_folds(k = 0), ".", "B8 k = 0 rejected")
check_error(mk_folds(k = 2.5), ".", "B8 non-integer k rejected")
check_error(mk_folds(ds = c(0.5, 0.6)), ".", "B8 datasplit not summing to 1 rejected")
check_error(mk_folds(ds = c(0, 1)), ".", "B8 zero training fraction rejected")
check_error(mk_folds(ds = c(0.9999, 0.0001), k = 2), "holdout|leave",
            "B8 holdout too small to contain a target rejected")
check_error(build_model_cv_folds(x_f, y_f[-1], m_f, ml_f, ars_f, NULL, 1, TRUE),
            ".", "B8 x/y length mismatch rejected")

###############################################################################
cat("\n==================== summary ====================\n")
cat(sprintf("passed: %d   failed: %d\n", .res$n_pass, length(.res$failed)))
if (length(.res$failed) > 0L) {
  cat("failed checks:\n", paste0("  - ", .res$failed, collapse = "\n"), "\n")
  if (!interactive()) quit(status = 1L)
}
