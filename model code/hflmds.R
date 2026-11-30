library(Matrix)
library(GPfit)
library(hydroGOF)

### helper for making flexible use of parallelism
#' when n_cores > 1, we use fork-based parallelism as on the compute canada
#' fir cluster, but when n_cores = 1 (i.e. we are running locally), we default
#' to serial application
#' @param x is the list to apply the function to
#' @param fun is the function to apply to each element of the list
#' @param n_cores is the number of cores available for parallelised computation
parallel_lapply <- function(x, fun, n_cores) {
  n_cores <- as.integer(n_cores)
  if (length(n_cores) != 1L || is.na(n_cores) || n_cores < 1L) n_cores <- 1L
  n_cores <- max(1L, min(n_cores, length(x)))
  if (n_cores == 1L || .Platform$OS.type == "windows") {
    lapply(x, fun)
  } else {
    parallel::mclapply(x, fun, mc.cores = n_cores, mc.preschedule = TRUE)
  }
}

### check if set of arcfs are stationary  #####
#'
#' @param phi is the set of AR coefficients to test
#' @param tolerance is the tolerance for near-one values
#'
#' @return a boolean indicating whether the roots of the
#' characteristic polynomial of the given AR coefficients
#' all lie within the unit circle (i.e. the corresponding
#' AR process is stationary)
is_stationary <- function(phi, tolerance = 1e-6) {
  if (length(phi) == 0L) {
    return(TRUE)
  }

  roots <- polyroot(c(1, -phi))
  all(is.finite(Mod(roots))) &&
    all(Mod(roots) > 1 + tolerance)
}

### get design matrix #############
##
## build a design matrix X from x (and y, if autocorrelated error
## whitening is being used) which is masked by dvec and constructed
## such that Xb ~ y
##
###################################
#'
#' @param x is the flattened time series of covariate values
#' @param y is the flattened time series of target values
#' @param first_day_index is the day of the year index (in 1:365) of the first
#' entry in the provided x and y time series, used to order the columns of the
#' design matrix accordingly
#'
#' @param m is the length of the cycle which t is indexed to minus 1
#' @param max_lag is the number of effective lags s to consider (starting at 0)
#' @param ars is the degree of the ar process used to model the residuals;
#' ars = 0 indicates that no autocorrelated residual correction is being used
#'
#' @param remove_na_rows boolean which dictates whether the returned design
#' matrix should be trimmed to disinclude any rows where either the target
#' or covariates are NA
#'
#' @return a list containing design_matrix, a matrix built from lagged values of
#' x (and y if ars !=0) and masked according to dvec, and a truncated y vector
#' such that design matrix %*% bvec ~ y
get_design_matrix <- function(x, y, first_day_index,
                              m, max_lag, ars,
                              remove_na_rows) {

  if (length(x) != length(y) || length(y) < max_lag + ars) {
    stop("x and y must have equal lengths and enough observations for the lags.")                                                               ## nolint
  }

  ## lags vary from 0 to ars + (max_lag - 1), so the first y we can predict is
  ## at the index ars + max_lag
  target_vec <- y[(max_lag + ars) : length(y)]
  nrow <- length(target_vec)

  ## first, build the first (max_lag + ars) * (m + 1) columns using x values
  ncol_x <- (max_lag + ars) * (m + 1)
  i_x <- sapply(seq_len(nrow), function(q) rep(q, (max_lag + ars)))
  j_x <- sapply(seq_len(nrow), function(q) {
    qstar <- (((q - 1) + (max_lag + ars) + (first_day_index - 1) - 1) %% (m + 1)) + 1                                                           ## nolint
    seq(from = ((((max_lag + ars) * (qstar - 1))) %% ncol_x) + 1,
        to = ((((max_lag + ars) * (qstar)) - 1) %% ncol_x) + 1,
        by = 1)
  })
  x_x <- sapply(seq_len(nrow), function(q) {
    c(rev(x[q:(q + (max_lag + ars) - 1)]))
  })

  ## then, if ars > 0, build additional y columns and append them
  i_y <- c()
  j_y <- c()
  x_y <- c()
  ncol_y <- ars
  if (ars > 0) {
    i_y <- sapply(seq_len(nrow), function(q) rep(q, ncol_y))
    j_y <- rep(seq(from = ncol_x + 1, to = ncol_x + ars, by = 1), nrow)
    x_y <- sapply(seq_len(nrow), function(q) {
      rev(y[(max_lag + q - 1):(max_lag + q + ars - 2)])
    })
  }

  mat <- sparseMatrix(
    i = c(i_x, i_y),
    j = c(j_x, j_y),
    x = c(x_x, x_y),
    dims = c(nrow, ncol_x + ncol_y)
  )
  if (remove_na_rows) {
    bad_x <- is.na(x_x) | !is.finite(x_x)
    bad_y <- if (ars > 0) is.na(x_y) | !is.finite(x_y) else logical(0)

    na_mat_rows <- unique(c(i_x[bad_x], i_y[bad_y]))
    na_target_rows <- which(!is.finite(target_vec))

    comb_na_rows <- union(na_mat_rows, na_target_rows)
    rows_to_keep <- setdiff(seq_len(nrow), comb_na_rows)

    mat <- mat[rows_to_keep, , drop = FALSE]
    target_vec <- target_vec[rows_to_keep]
  }

  list(design_matrix = mat, y_trunc = target_vec)
}

### get regularization matrices ###
##
## bvec :
##   - [(M + 1) * (max_lags + ars)] irf parameters indexed primarily by
##   increasing s and secondarily by increasing t
##   - ars ar coefficients tacked on to the end
##
## D_h : applies first difference penalty on the t axis of the irf parameters
## and does so cyclically as the final day of the year should be similar to
## the first day of the year
##
## D_v : applies first or second derivative Tikhonov-Phillips regularization
## along the s axis of the irf-related parameters
##
###################################
#'
#' @param m is the length of the cycle which t is indexed to minus 1
#' @param max_lag is the number of effective lags s to consider (starting at 0)
#' @param ars is the degree of the ar process used to model the residuals;
#' ars = 0 indicates that no autocorrelated residual correction is being used
#' @param d_v_diff is a number (either 1 or 2) representing which
#' differences should be penalized along the lag axis. 1, 2 correspond to the
#' first and second differences, respectively
#'
#' @returns d_h and d_v - the day-wise and lag-wise regularization matrices
get_regularization_mats <- function(m, max_lag, ars, d_v_diff) {

  ## build d_h
  nrow_h <- (m + 1) * (max_lag + ars)
  ncol_h <- ((m + 1) * (max_lag + ars)) + ars
  i_h <- as.vector(sapply(seq_len(nrow_h), function(q) rep(q, 2)))
  j_h <- as.vector(sapply(seq_len(nrow_h), function(q) {
    c(
      as.integer(q),
      as.integer((max_lag + ars + q - 1) %% (ncol_h - ars)) + 1
    )
  }))
  x_h <- as.vector(sapply(seq_len(nrow_h), function(q) c(-1, 1)))
  d_h <- sparseMatrix(i = i_h, j = j_h, x = x_h, dims = c(nrow_h, ncol_h))

  ## build d_v (2nd diff)
  if (d_v_diff == 2) {
    num_interior_lags <- (max_lag + ars - 2)
    nrow_v <- num_interior_lags * (m + 1)
    ncol_v <- ((m + 1) * (max_lag + ars)) + ars ## 0-pad for AR terms
    i_v <- as.vector(sapply(seq_len(nrow_v), function(q) rep(q, 3)))
    j_v <- as.vector(sapply(seq_len(nrow_v), function(q) {
      qstar <- ((q - 1) %% num_interior_lags) + 1
      block_idx <- as.integer(ceiling(q / num_interior_lags))
      start_idx <- ((block_idx - 1) * (max_lag + ars)) + qstar
      c(start_idx,
        start_idx + 1,
        start_idx + 2
      )
    }))
    x_v <- as.vector(sapply(seq_len(nrow_v), function(q) c(1, -2, 1)))
    d_v <- sparseMatrix(i = i_v, j = j_v, x = x_v, dims = c(nrow_v, ncol_v))
  } else {
    stopifnot(d_v_diff == 1)
    num_interior_lags <- (max_lag + ars - 1)
    nrow_v <- (num_interior_lags + 1) * (m + 1)
    ncol_v <- ((m + 1) * (max_lag + ars)) + ars ## 0-pad for AR terms
    i_v <- as.vector(unlist(sapply(seq_len(nrow_v), function(q) {
      if ((q %% (num_interior_lags + 1)) == 0) rep(q, 1) else rep(q, 2)
    })))
    j_v <- as.vector(unlist(sapply(seq_len(nrow_v), function(q) {
      if ((q %% (num_interior_lags + 1)) == 0) c(q) else c(q, q + 1)
    })))
    x_v <- as.vector(unlist(sapply(seq_len(nrow_v), function(q) {
      if ((q %% (num_interior_lags + 1)) == 0) c(1) else c(-1, 1)
    })))
    d_v <- sparseMatrix(i = i_v, j = j_v, x = x_v, dims = c(nrow_v, ncol_v))
  }

  ## return list of regularization matrices
  list(d_h = d_h, d_v = d_v)
}

### get a fit mask from dvec ######
##
## under convolution, B(s, t) != 0 implies that b(U_t, t) != 0
## where U_t = max(d_t − 1, maxᵢ(d_{t−i} + i − 1))
##
###################################
#' TODO: document
get_keep_coef <- function(dvec, m, max_lag, ars) {
  if (is.null(dvec)) dvec <- rep(max_lag, m + 1L)

  n_days <- m + 1L
  l <- max_lag + ars
  n_keep <- vapply(seq_len(n_days), function(t) {
    top <- dvec[t]
    for (i in seq_len(ars)) {
      d_prev <- dvec[((t - 1L - i) %% n_days) + 1L]
      if (d_prev >= 1) top <- max(top, d_prev + i)
    }
    min(top, l)
  }, numeric(1))
  c(unlist(Map(function(t, n) (t - 1L) * l + seq_len(n),
               seq_len(n_days), n_keep)),
    n_days * l + seq_len(ars))
}

### perform a model fit ###########
##
## find the optimal set of b coefficients that satisfy:
## min_b (||Xb - y|| + w_h||D_h*b|| + w_v||D_v*b||)
## where X is a design matrix built from x and dvec (and y, if
## autocorrelated error whitening is being used)
##
###################################
#'
#' @param m is the length of the cycle which t is indexed to minus 1
#' @param max_lag is the number of effective lags s to consider (starting at 0)
#' @param ars is the degree of the ar process used to model the residuals;
#' ars = 0 indicates that no autocorrelated residual correction is being used
#'
#' @param w_h is the logarithm of the hyperparameter that tunes day-wise
#' smoothness regularization
#' @param w_v is the logarithm of the hyperparameter that tunes lag-wise
#' smoothness regularization
#'
#' @param x is the flattened time series of covariate values to train on
#' @param y is the flattened time series of target values to train on
#' @param first_day_index is the day of the year index (in 1:365) of the first
#' entry in the provided x and y time series, used to order the columns of the
#' design matrix accordingly
#'
#' @param dvec if provided, corresponds to the sequence of lags after which the
#' covariate is assumed to have no effect on the target variable and zeroed out
#'
#' @param remove_na_rows is a boolean indicating whether any row of the design
#' matrix/target vector with non-finite entries should be trimmed before the
#' linear system is solved
#'
#' @return a vector b which minimizes:
#'       ||Zb - y|| + exp(w_h)||D_hb|| + exp(w_v)||D_vb||
#' where Z is a design matrix composed of x (and potentially y) values
perform_fit <- function(m, max_lag, ars, w_h, w_v,
                        x, y, first_day_index, dvec,
                        remove_na_rows, d_v_diff) {

  ## get regularization matrices
  regmats <- get_regularization_mats(m = m, max_lag = max_lag,
                                     ars = ars, d_v_diff = d_v_diff)
  d_h <- regmats$d_h
  d_v <- regmats$d_v

  fit_mats <- get_design_matrix(x = x, y = y,
                                first_day_index = first_day_index,
                                m = m, max_lag = max_lag,
                                ars = ars, remove_na_rows = remove_na_rows)
  design_mat <- fit_mats$design_matrix
  y_trunc <- fit_mats$y_trunc

  # [Z.T @ Z + exp(w_h) * D_h.T @ D_h + exp(w_v) * D_v.T @ D_v] @ b = Z.T @ y
  lhs <- crossprod(design_mat) +
    exp(w_h) * crossprod(d_h) +
    exp(w_v) * crossprod(d_v)
  rhs <- crossprod(design_mat, y_trunc)

  ## fit all non-zeroed B(s, t) indices
  keep <- get_keep_coef(dvec = dvec, m = m, max_lag = max_lag, ars = ars)
  fit <- numeric(ncol(design_mat))
  fit[keep] <- Matrix::solve(lhs[keep, keep, drop = FALSE], rhs[keep])
  fit
}

### predict y_hat given x and b/B coeffs ##
##
## generate a prediction of y_hat given x
## DO NOT prune out NA predictions as this
## destroys the continuity of yhat which
## breaks residual calculation
##
###################################
#'
#' @param bvec is either a flat vec of Beta(s, t) parameters indexed primarily
#' by increasing lag and secondarily by increasing day OR a sequence of b
#' parameters that consist of (max_lag + ars) beta-esque parameters for each
#' day of the cycle and ars autoregressive coefficients at the end
#'
#' @param m is the length of the cycle which t is indexed to minus 1
#' @param max_lag is the number of effective lags s to consider (starting at 0)
#' @param ars is the degree of the ar process used to model the residuals;
#' ars = 0 indicates that no autocorrelated residual correction is being used
#'
#' @param x is the flattened time series of covariate values to test on
#' @param y is the flattened time series of target values to test on
#' @param first_day_index is the day of the year index (in 1:365) of the first
#' entry in the provided x and y time series, used to order the columns of the
#' design matrix accordingly
#'
#' @param dvec if provided, corresponds to the sequence of lags after which the
#' covariate is assumed to have no effect on the target variable and zeroed out
#'
#' @param remove_na_rows is a boolean indicating whether any row of the design
#' matrix/target vector with non-finite entries should be trimmed before the
#' linear system is solved
#'
#' @return a list of y_hat (predictions generated using bvec) and y_true
calculate_yhat <- function(bvec, x, y,
                           first_day_index,
                           m, max_lag, ars,
                           remove_na_rows) {
  if (remove_na_rows) {
    warning("running calculate_yhat with remove_na_rows = TRUE can return
    a prediction vector that has had its temporal structure disturbed.")
  }

  design <- get_design_matrix(x = x, y = y,
                              first_day_index = first_day_index,
                              m = m, max_lag = max_lag,
                              ars = ars,
                              remove_na_rows = remove_na_rows)
  design_mat <- design$design_matrix
  true_y <- design$y_trunc

  pred_y <- as.numeric(design_mat %*% bvec)

  list(y_hat = pred_y, y_true = true_y)
}

### calculate KGE GOF of given model ##
##
## calculate the predictive r2 of a set of b/beta coefficients
## when using x (and maybe y) to predict y
##
###################################
#'
#' @param bvec is either a flat vec of Beta(s, t) parameters indexed primarily
#' by increasing lag and secondarily by increasing day OR a sequence of b
#' parameters that consist of (max_lag + ars) beta-esque parameters for each
#' day of the cycle and ars autoregressive coefficients at the end
#'
#' @param m is the length of the cycle which t is indexed to minus 1
#' @param max_lag is the number of effective lags s to consider (starting at 0)
#' @param ars is the degree of the ar process used to model the residuals;
#' ars = 0 indicates that no autocorrelated residual correction is being used
#'
#' @param x is the flattened time series of covariate values to test on
#' @param y is the flattened time series of target values to test on of the same
#' length as the eventual yhat estimate
#' @param first_day_index is the day of the year index (in 1:365) of the first
#' entry in the provided x and y time series, used to order the columns of the
#' design matrix accordingly
#'
#' @param dvec if provided, corresponds to the sequence of lags after which the
#' covariate is assumed to have no effect on the target variable and zeroed out
#'
#' @param remove_na_rows is a boolean indicating whether any row of the design
#' matrix/target vector with non-finite entries should be trimmed before the
#' linear system is solved
calculate_predictive_kge <- function(bvec, x, y,
                                     first_day_index,
                                     m, max_lag, ars,
                                     remove_na_rows) {
  ## build design matrix and y_trunc
  fit_mats <- get_design_matrix(x = x, y = y,
                                first_day_index = first_day_index,
                                m = m, max_lag = max_lag, ars = ars,
                                remove_na_rows = remove_na_rows)

  pred_y <- as.numeric(fit_mats$design_matrix %*% bvec)
  y_trunc <- fit_mats$y_trunc

  KGE(sim = as.numeric(pred_y), obs = as.numeric(y_trunc))
}

### calculate r2 GOF of given model ##
##
## calculate the predictive r2 of a set of b/beta coefficients
## when using x (and maybe y) to predict y
##
###################################
#'
#' @param bvec is either a flat vec of Beta(s, t) parameters indexed primarily
#' by increasing lag and secondarily by increasing day OR a sequence of b
#' parameters that consist of (max_lag + ars) beta-esque parameters for each
#' day of the cycle and ars autoregressive coefficients at the end
#'
#' @param m is the length of the cycle which t is indexed to minus 1
#' @param max_lag is the number of effective lags s to consider (starting at 0)
#' @param ars is the degree of the ar process used to model the residuals;
#' ars = 0 indicates that no autocorrelated residual correction is being used
#'
#' @param x is the flattened time series of covariate values to test on
#' @param y is the flattened time series of target values to test on of the same
#' length as the eventual yhat estimate
#' @param first_day_index is the day of the year index (in 1:365) of the first
#' entry in the provided x and y time series, used to order the columns of the
#' design matrix accordingly
#'
#' @param dvec if provided, corresponds to the sequence of lags after which the
#' covariate is assumed to have no effect on the target variable and zeroed out
#'
#' @param remove_na_rows is a boolean indicating whether any row of the design
#' matrix/target vector with non-finite entries should be trimmed before the
#' linear system is solved
calculate_predictive_r2 <- function(bvec, x, y,
                                    first_day_index,
                                    m, max_lag, ars,
                                    remove_na_rows) {
  ## build design matrix and y_trunc
  fit_mats <- get_design_matrix(x = x, y = y,
                                first_day_index = first_day_index,
                                m = m, max_lag = max_lag, ars = ars,
                                remove_na_rows = remove_na_rows)

  pred_y <- as.numeric(fit_mats$design_matrix %*% bvec)
  y_trunc <- fit_mats$y_trunc

  1 - (sum((pred_y - y_trunc) ** 2) / sum((y_trunc - mean(y_trunc)) ** 2))
}

### get beta convolution matrix #
##
## build a matrix M such that Mbeta = b
##
###################################
#'
#' @param m is the length of the cycle which t is indexed to minus 1
#' @param max_lag is the number of effective lags s to consider (starting at 0)
#' @param arcfs are the actual estimated ar coefficients used for deconvolution
#'
#' @return a matrix M such that M*beta = b
get_conv_mtx <- function(arcfs, m, max_lag) {
  ars <- length(arcfs)

  if (ars <= 0) return(sparseMatrix(
    i = seq_len(max_lag * (m + 1)),
    j = seq_len(max_lag * (m + 1)),
    x = rep(1, (max_lag * (m + 1)))
  ))

  max_elements <- (max_lag * (m + 1)) + (max_lag * (m + 1) * ars)
  row_idx <- integer(max_elements)
  col_idx <- integer(max_elements)
  vals <- numeric(max_elements)
  counter <- 1

  for (k in 1:max_lag) {
    for (d in 1:(m + 1)) {
      row_idx[counter] <- (k - 1) * (m + 1) + d
      col_idx[counter] <- (k - 1) * (m + 1) + d
      vals[counter] <- 1
      counter <- counter + 1
    }
  }

  if (max_lag > 1) {
    for (k in 2:max_lag) {
      for (i in 1:min(k - 1, ars)) {
        row_base <- (k - 1) * (m + 1)
        col_base <- (k - 1 - i) * (m + 1)
        for (d in 1:(m + 1)) {
          row_idx[counter] <- row_base + d
          c_day <- (d - 1 - i) %% (m + 1) + 1
          col_idx[counter] <- col_base + c_day
          vals[counter] <- -arcfs[i]
          counter <- counter + 1
        }
      }
    }
  }

  actual_len <- counter - 1
  m_matrix <- sparseMatrix(i = row_idx[1:actual_len],
                           j = col_idx[1:actual_len],
                           x = vals[1:actual_len],
                           dims = c(max_lag * (m + 1), max_lag * (m + 1)))
  m_matrix
}

### deconvolve b to beta ##########
##
## deconvolve the provided vector of estimated b coefficients into the
## implicit B(s, t) coefficients they represent by solving M %*% beta = b
##
###################################
#'
#' @param bvec is a flattened vector of b coefficients representing
#' convolutions of underlying B(s, t) coefficients with AR coeffs
#' @param m is the length of the cycle which t is indexed to minus 1
#' @param max_lag is the number of effective lags s to consider (starting at 0)
#' @param ars is a positive integer representing the degree of the ar
#' process used to model the residuals
#'
#' @return a list of pred_beta (the IRF coeffs) and pred_phi (the AR coeffs)
deconvolve_b_to_beta <- function(bvec, m, max_lag, ars) {

  a <- tail(bvec, ars)
  b_trunc <- head(bvec, -ars)
  b_blocks <- matrix(b_trunc, nrow = max_lag + ars, ncol = m + 1)
  b_core <- b_blocks[1:max_lag, , drop = FALSE]
  b_core_vec <- as.vector(t(b_core))
  m_matrix <- get_conv_mtx(arcfs = a, m = m, max_lag = max_lag)
  beta_vec <- as.vector(Matrix::solve(m_matrix, b_core_vec))
  beta_matrix <- matrix(beta_vec, nrow = max_lag, ncol = m + 1, byrow = TRUE)
  beta_vec <- as.vector(beta_matrix)

  list(pred_beta = beta_vec, pred_phi = a)
}

### SAFELY decode beta from b #####
##
## deconvolve the provided vector of estimated b coefficients into the
## implicit B(s, t) coefficients they represent by solving M %*% beta = b
## after checking stationarity of estimated phi coefficients. Then, if
## provided dvec is not null, re-enforce mask (for each day t, set all
## coefficients B(s, t) such that s > dvec[t] to 0)
## Throws an error if phi is nonstationary.
##
###################################
#'
#' @param bvec is a flattened vector of b coefficients representing
#' convolutions of underlying B(s, t) coefficients with AR coeffs
#' @param m is the length of the cycle which t is indexed to minus 1
#' @param max_lag is the number of effective lags s to consider (starting at 0)
#' @param ars is a positive integer representing the degree of the ar
#' process used to model the residuals
#' @param dvec is the sequence of maximum effective lags for each day t
#'
#' @return a lag-minor indexed vector of B(s, t) coefficients constructed
#' by deconvolving a set of b coefficients
get_beta_from_b_safely <- function(bvec, m, max_lag, ars, dvec) {
  if (ars > 0) {
    if (is.null(dvec)) {
      dvec <- rep(max_lag, (m + 1))
    }
    dec <- deconvolve_b_to_beta(bvec = bvec,
                                m = m, max_lag = max_lag,
                                ars = ars)
    if (!is_stationary(dec$pred_phi)) stop("Nonstationary phi found by get_beta_from_b_safely().")                                              ## nolint
    betavec <- dec$pred_beta

    ## re-enforce sparsity as required by dvec to get rid of any
    ## artificially extended tails from the deconvolution
    betavec[rep(seq_len(max_lag), m + 1) >
              rep(dvec, each = max_lag)] <- 0
    betavec
  }
}

### helper for k-folds CV #########
##
## build a set of k training/validation splits
## that contain all necessary information for
## (fast) fits, retain eligible target points,
## and have no overlap between the training and
## validation data
##
###################################
#' @param 
#' @return 
#' TODO: clean up documentation and read through this to make sure it's doing
#' what I want it to
## Shared chronological folds for rainfall-only validation of AR-adjusted fits.
## datasplit = NULL: in-sample scoring. Otherwise datasplit[2] sets the
## validation fraction in every split, and k sets the number of splits.
## Validation blocks may overlap across splits; set.seed() controls extra blocks.
## All returned indices refer to original x/y timestamps, not matrix rows.
build_model_cv_folds <- function(x, y, m, max_lag, ars, datasplit,
                                 k_folds_for_cv, remove_na_rows) {
  stopifnot(length(x) == length(y), length(y) >= max_lag + ars,
            length(k_folds_for_cv) == 1L, is.finite(k_folds_for_cv),
            k_folds_for_cv >= 1L, k_folds_for_cv == as.integer(k_folds_for_cv),
            is.logical(remove_na_rows), length(remove_na_rows) == 1L,
            !is.na(remove_na_rows))
  n <- length(y)
  ar_design <- get_design_matrix(x, y, 1, m, max_lag, ars, FALSE)
  val_design <- get_design_matrix(x, y, 1, m, max_lag, 0L, FALSE)
  train_times <- seq.int(max_lag + ars, n)
  val_times <- seq.int(max_lag, n)
  complete_history <- function(z, times, offsets) {
    ok <- rep(TRUE, length(times))
    for (offset in offsets) ok <- ok & is.finite(z[times - offset])
    ok
  }
  train_ok <- is.finite(y[train_times]) &
    complete_history(x, train_times, seq_len(max_lag + ars) - 1L) &
    complete_history(y, train_times, seq_len(ars))
  val_ok <- is.finite(y[val_times]) &
    complete_history(x, val_times, seq_len(max_lag) - 1L)

  if (is.null(datasplit)) {
    assignments <- list(val_times)
  } else {
    stopifnot(length(datasplit) == 2L, all(is.finite(datasplit)),
              all(datasplit > 0 & datasplit < 1),
              abs(sum(datasplit) - 1) < 1e-8)
    n_targets <- length(val_times)
    n_val <- floor(datasplit[2] * n_targets)
    if (n_val < 1L || n_val >= n_targets) {
      stop("The holdout fraction must leave training and validation targets.")
    }
    ## Start with disjoint blocks working backwards from the end. Additional
    ## splits use random circular blocks of the same size. Only assignments
    ## wrap; predictor history always follows the original chronological data.
    default_starts <- seq.int(n_targets - n_val + 1L, 1L, by = -n_val)
    assignments <- lapply(seq_len(k_folds_for_cv), function(i) {
      block_start <- if (i <= length(default_starts)) {
        default_starts[i]
      } else {
        sample.int(n_targets, 1L)
      }
      positions <- ((block_start - 1L + seq_len(n_val) - 1L) %% n_targets) + 1L
      val_times[positions]
    })
  }

  lapply(seq_along(assignments), function(i) {
    held_out <- rep(FALSE, n)
    if (!is.null(datasplit)) held_out[assignments[[i]]] <- TRUE
    assigned_train <- !held_out[train_times]
    history_held_out <- rep(FALSE, length(train_times))
    for (lag in seq_len(ars)) {
      history_held_out <- history_held_out | held_out[train_times - lag]
    }
    usable_train <- assigned_train & !history_held_out
    assigned_val <- val_times %in% assignments[[i]]
    if (!remove_na_rows &&
          (any(usable_train & !train_ok) || any(assigned_val & !val_ok))) {
      stop(sprintf("fold %d has nonfinite data; use remove_na_rows = TRUE.", i))
    }
    tr <- usable_train & train_ok
    va <- assigned_val & val_ok
    if (!any(tr) || !any(va)) {
      stop(sprintf("fold %d has no usable training or validation targets.", i))
    }
    list(
      train_mat = ar_design$design_matrix[tr, , drop = FALSE],
      train_y = y[train_times[tr]],
      val_mat = val_design$design_matrix[va, , drop = FALSE],
      val_y_trunc = y[val_times[va]],
      train_indices = train_times[tr],
      val_indices = val_times[va],
      val_assigned_indices = assignments[[i]],
      counts = c(training_used = sum(tr), validation_used = sum(va),
                 training_missing = sum(usable_train & !train_ok),
                 training_boundary = sum(assigned_train & history_held_out),
                 validation_missing = sum(assigned_val & !val_ok))
    )
  })
}

### hyperparameter optimization ###
##
## tests different values of w_h and w_v and optimize for performance
## on a validation set. begins by performing a grid search over
## w_h_range x w_v_range, and then uses a gaussian process to refine
## the estimates of the optimal hyperparameter values
##
###################################
#'
#' @param m is the length of the cycle which t is indexed to minus 1
#' @param max_lag is the number of effective lags s to consider (starting at 0)
#' @param ars is the degree of the ar process used to model the residuals
#'
#' @param n_grid the number of points to use in the grid search stage IN
#' EACH DIMENSION (total points checked = n_grid ** 2)
#' @param n_gp the number of points to use in the gaussian process stage
#'
#' @param w_h_range the logarithm of the range of values to consider for w_h
#' i.e. a parameter value of c(-1, 3) checks w_h values in exp(-1) to exp(3)
#' @param w_v_range the logarithm of the range of values to consider for w_v
#' i.e. a parameter value of c(-1, 3) checks w_v values in exp(-1) to exp(3)
#'
#' @param x is the full useable time series for the covariate (flattened) and
#' the first entry in x MUST align with the first day of the cycle in t
#' @param y is the full useable series for the target variable (flattened) and
#' the first entry in y MUST align with the first day of the cycle in t
#' @param dvec if provided, corresponds to the sequence of lags after which the
#' covariate is assumed to have no effect on the target variable and zeroed out
#'
#' @param datasplit is a vector of the form (training frac, validation frac)
#' which dictates the fractions of the total data time series that should be
#' used for the training and validation set, respectively
#' @param verbose is a boolean dictating whether progress updates should be
#' printed during optimization routine
#' @param n_cores is the number of cores available for parallelising this opt.
#' @param k_folds_for_cv is the number of folds to use for k-fold cross
#' validation in order to get more stable estimates of validation error and
#' to estimate standard errors for use with our final prior-informed hp
#' selection method
#' @param d_v_diff the degree of differences to penalize in the lag direction
#' (1 -> first diff i.e. Ridge Reg., 2 -> second diff i.e. Tikhonov-Phillips)
#' @param large_hp_pseudoprior is a boolean indicating whether our final
#' hyperparameter selection should make use of a physically informed
#' "pseudoprior" where we select the most strongly regularized model that
#' scored within 1 SE of the best validation score. If this value is FALSE
#' we simply choose the pair of hyperparameters that correspond to the absolute
#' best validation error
#'
#' @returns the optimal values of log(w_h) and log(w_v) along with information
#' about the search space and selection rules applied
optimize_hyperparameters <- function(m, max_lag, ars,
                                     n_grid, n_gp, w_h_range, w_v_range,
                                     x, y, dvec, datasplit,
                                     verbose, n_cores,
                                     k_folds_for_cv, d_v_diff,
                                     large_hp_pseudoprior,
                                     remove_na_rows) {

  ## assign a default dvec if none was provided
  if (is.null(dvec)) {
    dvec <- rep(max_lag, m + 1)
  }

  print("running optimize_hyperparameters...")

  train_val_splits <- build_model_cv_folds(
    x, y, m, max_lag, ars, datasplit, k_folds_for_cv, remove_na_rows
  )

  ## precalculate our dvec column mask (for training i.e. AR-aware)
  keep_coef <- get_keep_coef(dvec = dvec, m = m, max_lag = max_lag, ars = ars)

  ## build our regularization matrices & precompute penalty terms
  regmats <- get_regularization_mats(m, max_lag, ars, d_v_diff = d_v_diff)
  h_penalty <- crossprod(regmats$d_h[, keep_coef, drop = FALSE])
  v_penalty <- crossprod(regmats$d_v[, keep_coef, drop = FALSE])

  ## for each fold, mask training matrix and precompute fold-specific
  ## terms in each linear regression to reduce solving overhead
  train_val_splits <- lapply(train_val_splits, function(fold) {
    train_mat_kept <- fold$train_mat[, keep_coef, drop = FALSE]

    fold$xtx <- crossprod(train_mat_kept)
    fold$xty <- crossprod(train_mat_kept, fold$train_y)
    fold$val_tss <- sum((fold$val_y_trunc - mean(fold$val_y_trunc))^2)

    fold
  })

  ## helper function for testing a candidate pair of w_h/w_v values across
  ## all available train/val splits. report mean validation error and
  ## standard error
  score_hp <- function(w_h, w_v) {
    tryCatch({
      ## evaluate this hyperparameter pair across all folds
      fold_r2s <- sapply(train_val_splits, function(fold) {
        tryCatch({
          ## Combine pre-computed matrices for this specific fold
          lhs <- fold$xtx + exp(w_h) * h_penalty + exp(w_v) * v_penalty

          fit <- numeric(ncol(train_val_splits[[1L]]$train_mat))
          fit[keep_coef] <- Matrix::solve(lhs, fold$xty)

          if (ars > 0) {
            fit <- get_beta_from_b_safely(fit,
                                          m = m,
                                          max_lag = max_lag,
                                          ars = ars,
                                          dvec = dvec)
          }

          pred_y <- as.numeric(fold$val_mat %*% fit)
          r2 <- 1 - sum((pred_y - fold$val_y_trunc)^2) / fold$val_tss

          r2
        }, error = function(e) NA_real_)
      })

      ## filter all fits to only include the ones that didn't fail
      valid_r2s <- fold_r2s[is.finite(fold_r2s)]
      k_valid <- length(valid_r2s)

      ## calculate the mean validation r2 across all successful fits
      mean_r2 <- if (k_valid > 0) mean(valid_r2s) else NA_real_

      ## calculate the standard error of the r2 across all successful fits
      se_r2 <- if (k_valid > 1) sd(valid_r2s) / sqrt(k_valid) else NA_real_

      ## return values
      list(
        r2 = mean_r2,
        se = se_r2
      )
    }, error = function(e) {
      warning(paste0("score_hp failed with w_h/w_v = ", w_h, "/", w_v, ": ", conditionMessage(e), "\n"))                                        ## nolint
      list(
        r2 = NA_real_,
        se = NA_real_
      )
    })
  }

  ############################## GRID SEARCH ##################################

  ## define a grid to search over
  grid_w_h <- seq(from = w_h_range[1], to = w_h_range[2], length.out = n_grid)                                                                  ## nolint
  grid_w_v <- seq(from = w_v_range[1], to = w_v_range[2], length.out = n_grid)                                                                  ## nolint
  grid_cells <- expand.grid(grid_w_h, grid_w_v)
  names(grid_cells) <- c("w_h", "w_v")

  ## run score_hp over the grid
  grid_scores_list <- parallel_lapply(seq_len(nrow(grid_cells)), function(i) {
    res <- score_hp(grid_cells$w_h[i], grid_cells$w_v[i])
    if (verbose) {
      cat("grid search iteration", i, "out of", nrow(grid_cells),
          "complete; R2 is", res[["r2"]], "(SE:", res[["se"]], ")\n",
          "w_h is ", grid_cells$w_h[i], ", and w_v is ", grid_cells$w_v[i],
          "\n")
    }
    res
  }, n_cores)

  ## extract means and SEs from grid fits
  grid_r2s <- vapply(grid_scores_list, function(x) x[["r2"]], numeric(1))
  grid_ses <- vapply(grid_scores_list, function(x) x[["se"]], numeric(1))

  if (!any(is.finite(grid_r2s))) {
    stop("All hyperparameter evaluations failed.")
  }

  ########################### GAUSSIAN PROCESS ################################

  ## GP helper for scaling a data.frame of w_h and w_v values into [0, 1]
  scale_hp <- function(z) {
    cbind(
      (z$w_h - w_h_range[1]) / diff(w_h_range),
      (z$w_v - w_v_range[1]) / diff(w_v_range)
    )
  }

  ## GP helper for converting w_h/w_v pairs into string form to find dupes
  hp_key <- function(z) {
    paste(round(z$w_h, 12), round(z$w_v, 12))
  }

  ## define dense w_h x w_v surface to use for GP estimates
  dense_grid <- expand.grid(
    w_h = seq(w_h_range[1], w_h_range[2], length.out = 100),
    w_v = seq(w_v_range[1], w_v_range[2], length.out = 100)
  )

  for (gp_i in seq_len(n_gp)) {
    tryCatch(expr = {
      ## don't include w_h/w_v pairs that
      ## a) yielded problematic r2 values as this will break GP deviance calc
      ## b) are duplicates of previous rows as this will break cholesky calc
      keep <- is.finite(grid_r2s) &
        !duplicated(hp_key(grid_cells))

      if (sum(keep) < 3) {
        stop("Too few successful hyperparameter evaluations to fit the GP.")
      }

      gp <- GP_fit(
        scale_hp(grid_cells[keep, , drop = FALSE]),
        pmax(grid_r2s[keep], -1)                   ## clamp R2 to avoid blowing up GP surface                                                   ## nolint
      )

      pred <- predict.GP(gp, scale_hp(dense_grid))
      mu <- as.numeric(pred$Y_hat)
      sd <- sqrt(pmax(as.numeric(pred$MSE), 0))
      imp <- mu - max(pmax(grid_r2s[keep], -1))     ## clamp R2 to avoid blowing up GP surface                                                  ## nolint
      z <- imp / pmax(sd, .Machine$double.eps)

      ei <- imp * pnorm(z) + sd * dnorm(z)
      ei[sd == 0] <- pmax(imp[sd == 0], 0)
      ei[hp_key(dense_grid) %in% hp_key(grid_cells)] <- -Inf
      ei[!is.finite(ei)] <- -Inf

      if (!any(is.finite(ei))) break

      candidate <- dense_grid[which.max(ei), , drop = FALSE]
      candidate_res <- score_hp(candidate$w_h, candidate$w_v)

      r2 <- candidate_res$r2
      se <- candidate_res$se

      grid_cells <- rbind(grid_cells, candidate)
      grid_r2s <- c(grid_r2s, r2)
      grid_ses <- c(grid_ses, se)

      if (verbose) {
        cat(
          "gp search iteration", gp_i, "out of", n_gp,
          "complete; R2 is", r2, "(SE:", se, ")\n",
          "w_h is ", candidate$w_h, ", and w_v is ", candidate$w_v,
          "\n"
        )
      }
    }, error = function(e) {
      cat("Encountered an error (below) during GP iteration",
          gp_i, "of", n_gp, "\n")
      print(e)
    })
  }

  ########################### OPTIMUM DETECTION ###############################

  ## book-keeping for post-mortem tracing function
  tolerance <- NA_real_
  tolerance_is_fallback <- FALSE
  acceptable <- is.finite(grid_r2s)

  ## of all combinations tested, find the best pair and return
  if (large_hp_pseudoprior) {
    ## we use a standard error that assumes ~independent folds; warn user if
    ##  this is not true as this may make our selection rule overly flexible
    if (!is.null(datasplit) && k_folds_for_cv * datasplit[2] > 1 + 1e-8) {
      warning(paste0(
        "optimize_hyperparameters is using standard error method which",
        " assumes independent folds. However, with k = ", k_folds_for_cv,
        " and val_frac = ", datasplit[2],
        ", so this assumption does not hold."
      ))
    }

    ## find the absolute best validation accuracy across all tested w_h/w_v
    ## pairs, as well as its standard error, if available
    max_idx <- which.max(grid_r2s)
    max_r2 <- grid_r2s[max_idx]
    max_se <- grid_ses[max_idx]

    ## define our error tolerance. preferably use standard error, but if
    ## k-folds = 1 or something went awry during the fits for the pair with the
    ## best validation accuracy, default to a tolerance of up to a 0.01 drop in
    ## validation R2
    if (is.na(max_se)) warning("tolerance for hp prior is unavailable, defaulting to 0.01...")                                                  ## nolint
    tolerance_is_fallback <- is.na(max_se)
    tolerance <- if (is.na(max_se)) 0.01 else max_se

    ## identify all candidate w_h/w_v pairs that scored within tolerance of the
    ## best accuracy
    striking_distance_idx <- which(grid_r2s >= (max_r2 - tolerance))
    acceptable <- seq_along(grid_r2s) %in% striking_distance_idx

    w_h_pool <- grid_cells$w_h[striking_distance_idx]
    w_v_pool <- grid_cells$w_v[striking_distance_idx]

    ## compute relative regularization weights (w.r.t. the range of values of
    ## w_h and w_v within the in-tolerance candidate pairs)
    range_h <- diff(range(w_h_pool))
    range_v <- diff(range(w_v_pool))
    scaled_w_h <- if (range_h > 0) (w_h_pool - min(w_h_pool)) / range_h else rep(0, length(w_h_pool))                                           ## nolint
    scaled_w_v <- if (range_v > 0) (w_v_pool - min(w_v_pool)) / range_v else rep(0, length(w_v_pool))                                           ## nolint

    ## calculate a weighted euclidean distance from the origin of the
    ## candidate pool to serve as a measure of combined hyperparameter
    ## strength. we prioritize w_h because it is more in line with the
    ## physics of catchment hydrology to expect a large degree of day-
    ## to-day smoothing than lag-to-lag smoothing
    weight_h <- 0.65
    weight_v <- 0.35
    hp_mag <- sqrt((weight_h * scaled_w_h)^2 + (weight_v * scaled_w_v)^2)

    ## select the hyperparameter pair with the largest combined hyperparameter
    ## strength that is within "striking distance" of the best performance
    best_relative_idx <- which.max(hp_mag)
    best_idx <- striking_distance_idx[best_relative_idx]

    best_w_h <- grid_cells$w_h[best_idx]
    best_w_v <- grid_cells$w_v[best_idx]

    if (verbose) {
      cat("\"1-SE\" Rule applied: Max R2 was", round(max_r2, 4),
          "| Selected R2 is", round(grid_r2s[best_idx], 4),
          "with penalties (w_h:", round(best_w_h, 2), ",
          w_v:", round(best_w_v, 2), ")\n")
    }

  } else {
    best_idx <- which.max(grid_r2s)
    best_w_h <- grid_cells$w_h[best_idx]
    best_w_v <- grid_cells$w_v[best_idx]
  }

  ################# RETURN ALL VALUES (FOR FULL VISIBILITY) ###################

  list(
    hyperparameters = list(w_h = best_w_h, w_v = best_w_v),
    n_grid = n_grid,
    selection = list(
      method = if (large_hp_pseudoprior) "pseudoprior" else "max_r2",
      selected_idx = best_idx,
      best_idx = which.max(grid_r2s),
      tolerance = tolerance,
      tolerance_is_fallback = tolerance_is_fallback,
      acceptable = acceptable
    ),
    search_dataframe = cbind(grid_cells, grid_r2s, grid_ses),
    train_val_split_indexes = lapply(
      train_val_splits,
      function(fold) {
        list(
          train_indices = fold$train_indices,
          val_indices = fold$val_indices,
          val_assigned_indices = fold$val_assigned_indices,
          counts = fold$counts
        )
      }
    )
  )
}

### perform quantile thresholding #
##
## test different degrees of enforced dynamic sparsity to select the one
## that best balances model performance and simplicity
##
###################################
#'
#' @param w_h the parameter controlling horizontal regularization to use
#' @param w_v the parameter contorlling vertical regularization to use
#'
#' @param m is the length of the cycle which t is indexed to minus 1
#' @param max_lag is the number of effective lags s to consider (starting at 0)
#' @param ars is the degree of the ar process used to model the residuals
#'
#' @param x is the full useable time series for the covariate (flattened) and
#' the first entry in x MUST align with the first day of the cycle in t
#' @param y is the full useable series for the target variable (flattened) and
#' the first entry in y MUST align with the first day of the cycle in t
#'
#' @param q_sel_method is a string indicating which of the two q selection
#' methods ("elbow", "standard_err") should be used to choose the degree of
#' sparsity that we enforce
#'
#' @param q_range is the range of q values (corresponding to degrees of
#' enforced sparsity) to search over
#' @param nq1 is the number of points to sample in the first round of q opt.
#' @param nq2 is the number of points to sample in the second round of q opt.
#'
#' @param grp_norm_method is a number 1-3 indicating which of the following
#' three group norm calculation methods should be used to gauge the relative
#' importance of the in-day "tail" beyond a certain lag index
#'
#' @param datasplit is either NULL or a vector of the form (training frac,
#' validation frac) which dictates the fractions of the total data time series
#' that should be used for the training and validation set, respectively. If
#' this parameter is NULL, we use the full data as both the training and
#' validation set while testing different degrees of sparsity
#' @param k_folds_for_cv is the number of folds to use for k-fold cross
#' validation in order to get more stable estimates of validation error and
#' to estimate standard errors for use with our final prior-informed hp
#' selection method.
#' NOTE: if datasplit is NULL, this parameter is ignored and k-folds is not
#' performed
#'
#' @param d_v_diff the degree of differences to penalize in the lag direction
#' (1 -> first diff i.e. Ridge Reg., 2 -> second diff i.e. Tikhonov-Phillips)
#'
#' @param verbose is a boolean dictating whether progress updates should be
#' printed during optimization routine
#' @param n_cores is the number of cores available for parallelising this opt.
#'
#' @return the final delta vector derived by applying the optimal q to a beta
#' surface estimated using the entirety of x and y, as well as information
#' about the search, search space, and optimum selection process
optimize_dvec <- function(
  w_h, w_v, m, max_lag, ars, x, y,
  q_sel_method, q_range, nq1, nq2,
  grp_norm_calc_method,
  datasplit, k_folds_for_cv,
  d_v_diff, remove_na_rows,
  verbose, n_cores
) {
  train_val_splits <- build_model_cv_folds(
    x, y, m, max_lag, ars, datasplit, k_folds_for_cv, remove_na_rows
  )

  ## build our regularization matrices & precompute penalty cross products
  ## with no sparsity constraints. we can later subset these to solve for
  ## an arbitrarily sparse beta
  regmats <- get_regularization_mats(m, max_lag, ars, d_v_diff = d_v_diff)
  h_penalty <- exp(w_h) * crossprod(regmats$d_h)
  v_penalty <- exp(w_v) * crossprod(regmats$d_v)
  penalty_term <- h_penalty + v_penalty

  ## for each fold, mask precompute fold-specific terms in each linear
  ## regression to reduce solving overhead. these terms are calculated with no
  ## sparsity constraints. also precalculate the TSS of the validation target
  ## series to speed up R2 computation during loop
  train_val_splits <- lapply(train_val_splits, function(fold) {
    fold$xtx <- crossprod(fold$train_mat)
    fold$xty <- crossprod(fold$train_mat, fold$train_y)
    fold$val_tss <- sum((fold$val_y_trunc - mean(fold$val_y_trunc))^2)

    fold
  })

  ## helper function that takes a set of B(s, t) parameters and calculates their
  ## group measures in accordance with grp_norm_calc_method
  calculate_group_measures <- function(beta_vec) {
    if (grp_norm_calc_method == 1) {
      grp_norms <- as.numeric(unlist(sapply(seq_len(m + 1), function(t_index) {
        beta_t <- beta_vec[
          (((t_index - 1) * max_lag) + 1):(max_lag * t_index)
        ]
        rev(cumsum(rev(beta_t ** 2)))
      })))

      grp_norms
    } else if (grp_norm_calc_method == 2) {
      ## FIXME: finish designing and justifying this. built it pretty
      ## heuristically but I like how it looks on grid 5017 at the very least
      beta_mat <- matrix(beta_vec, ncol = max_lag, byrow = TRUE)
      pos_t_slice_totals <- rowSums(beta_mat * (beta_mat > 0))

      min_denominator <- quantile(pos_t_slice_totals, 0.1)

      grp_norms <- as.numeric(unlist(sapply(seq_len(m + 1), function(t_index) {
        beta_t <- beta_mat[t_index, ]
        pos_totals_t <- rev(cumsum(rev(beta_t * (beta_t > 0))))

        ## if all tail values are 0, return 0 before dividing by min_denom
        if (all(pos_totals_t == 0)) return(rep(0, max_lag))

        denom <- max(pos_t_slice_totals[t_index], min_denominator)
        pos_fractions_t <- pos_totals_t / denom

        neg_num_frac_t <- rev(cumsum(rev(beta_t < 0))) / rev(seq_len(max_lag))
        neg_weight_frac_t <- rev(cumsum(rev(abs(beta_t * (beta_t < 0)))) / cumsum(rev(abs(beta_t))))                                            ## nolint
        ## post-hoc correction for anywhere that the abs tail weight is 0
        neg_weight_frac_t[!is.finite(neg_weight_frac_t)] <- 0
        neg_penalty_t <- (neg_num_frac_t + neg_weight_frac_t) / 2

        pos_fractions_t * (1 - neg_penalty_t)
      })))

      grp_norms
    } else {
      stop(paste0("Invalid grp_norm_calc_method (",
                  grp_norm_calc_method,
                  ") provided to calculate_group_measures"))
    }
  }

  ## helper that takes in a set of group measures and a q in (0, 1) and returns
  ## a delta vector by calculating which (s, t) coordinates have group measures
  ## below the qth quantile of all group measures
  calculate_dvec_from_q <- function(group_measures, q_) {
    flat_sparsity_mask <- group_measures < quantile(group_measures, q_)
    as.numeric(sapply(seq_len(m + 1), function(t_index) {
      mask_t <- flat_sparsity_mask[
        (((t_index - 1) * max_lag) + 1) : (t_index * max_lag)
      ]

      first_zero_t <- which(mask_t)[1]

      if (!is.na(first_zero_t)) first_zero_t - 1 else max_lag
    }))
  }

  ## for each fold, precompute an initial estimate of B(s, t) using the in-fold
  ## training data without any sparsity constraints. also pre-calculate the
  ## group measures for this initial estimate for later use in generating delta
  ## vectors for each candidate q
  train_val_splits <- lapply(train_val_splits, function(fold) {
    lhs <- fold$xtx + penalty_term

    fit <- numeric(ncol(train_val_splits[[1L]]$train_mat))
    fit <- as.numeric(Matrix::solve(lhs, fold$xty))

    if (ars > 0) {
      fit <- get_beta_from_b_safely(fit,
                                    m = m,
                                    max_lag = max_lag,
                                    ars = ars,
                                    dvec = rep(max_lag, m + 1))
    }

    fold$init_beta_est <- fit
    fold$init_gp_norms <- calculate_group_measures(fit)

    fold
  })

  ## helper function for testing a candidate q value across all available
  ## train/val splits.
  ## for a given candidate q, first fit on the training set, then calculate
  ## group norms using that fit, perform thresholding, refit on the training
  ## set given the imposed sparsity profile, and then score on the validation
  ## set
  score_q <- function(q_) {
    tryCatch({
      ## evaluate this hyperparameter pair across all folds
      fold_fits <- lapply(train_val_splits, function(fold) {

        tryCatch({
          ## calculate a delta vector from the provided q_ and the in-fold group
          ## measures that were precalculated
          dvec_ <- calculate_dvec_from_q(fold$init_gp_norms, q_)

          ## calculate the number of non-zero parameters that the constructed
          ## delta vector permits
          n_params <- sum(dvec_)

          ## calculate sparsity mask
          keep_coef <- get_keep_coef(
            dvec = dvec_,
            m = m, max_lag = max_lag,
            ars = ars
          )

          ## mask the penalty term using the sparsity mask
          penalty_term_ <- penalty_term[keep_coef, keep_coef, drop = FALSE]

          ## mask the data-dependent terms using the sparsity mask
          xtx_ <- fold$xtx[keep_coef, keep_coef, drop = FALSE]
          xty_ <- fold$xty[keep_coef, , drop = FALSE]

          ## solve the sparse linear regression
          lhs <- xtx_ + penalty_term_

          fit <- numeric(ncol(train_val_splits[[1L]]$train_mat))
          fit[keep_coef] <- Matrix::solve(lhs, xty_)

          ## retrieve the beta coefficients from the linear regression solution
          if (ars > 0) {
            fit <- get_beta_from_b_safely(fit,
                                          m = m,
                                          max_lag = max_lag,
                                          ars = ars,
                                          dvec = dvec_)
          }

          ## score the beta coeffs against the validation set for this fold
          pred_y <- as.numeric(fold$val_mat %*% fit)
          r2 <- 1 - sum((pred_y - fold$val_y_trunc)^2) / fold$val_tss

          list(r2 = r2, n_params = n_params)
        }, error = function(e) list(r2 = NA_real_, n_params = NA_real_))
      })

      fold_r2s <- vapply(fold_fits, function(x) x[["r2"]], numeric(1))
      fold_n_params <- vapply(fold_fits, function(x) x[["n_params"]], numeric(1))                                                               ## nolint

      ## filter all fits to only include the ones that didn't fail
      valid_r2s <- fold_r2s[is.finite(fold_r2s)]
      valid_n_params <- fold_n_params[is.finite(fold_r2s)]
      k_valid <- length(valid_r2s)

      ## calculate the mean number of parameters across all fits
      mean_n_params <- if (k_valid > 0) mean(valid_n_params) else NA_real_

      ## calculate the mean validation r2 across all successful fits
      mean_r2 <- if (k_valid > 0) mean(valid_r2s) else NA_real_

      ## calculate the standard error of the r2 across all successful fits
      se_r2 <- if (k_valid > 1) sd(valid_r2s) / sqrt(k_valid) else NA_real_

      ## return values
      list(
        np = mean_n_params,
        r2 = mean_r2,
        se = se_r2
      )
    }, error = function(e) {
      warning(paste0("score_q failed with q = ", q_, ": ", conditionMessage(e), "\n"))                                                          ## nolint
      list(
        np = NA_real_,
        r2 = NA_real_,
        se = NA_real_
      )
    })
  }

  ## helper to find the elbow point in a plot of p(e) with optional e smoothing
  get_elbow_index <- function(p, e, smooth_e) {
    df <- data.frame(orig_idx = seq_along(p), x = p, y = e)
    df <- df[is.finite(df$x) & is.finite(df$y), , drop = FALSE]
    df <- df[order(df$x, df$y), ]
    df <- df[!duplicated(df$x), , drop = FALSE]

    ## check that we still have enough data to do an elbow check. if not just
    ## return the best scoring model (highest e)
    if (nrow(df) <= 6 && nrow(df) >= 1) {
      warning("Less than 7 unique fits passed to get_elbow_index. Just returning the best scoring fit.")                                        ## nolint
      return(df$orig_idx[which.max(df$y)])
    } else if (nrow(df) == 0) {
      stop("fatal error : there were no finite pair of p and e provided to get_elbow_index()")                                                  ## nolint
    }

    ## if indicated, smooth the y curve using LOESS
    if (smooth_e) {
      df$y_smooth <- tryCatch(expr = {
        predict(
          loess(y ~ x, data = df, span = 0.05, degree = 1)                                                                                      ## nolint
        )
      }, error = function(e) {
        cat("error during LOESS smoothing in optimize_dvec. defaulting to the use of the unsmoothed curve.")                                    ## nolint
        df$y
      })
    } else {
      df$y_smooth <- df$y
    }

    ## find the elbow point in the plot of smooth y as a function of x
    ## by using segmented regression and minimizing the total RSS
    ## (this is just structural break detection)
    n <- nrow(df)
    total_rss <- numeric(n)
    total_rss[] <- Inf
    for (i in 3:(n - 4)) {

      ## left segment (steep rise)
      left_fit <- lm(y_smooth ~ x, data = df[1:i, ])
      rss_left <- sum(residuals(left_fit)^2)

      ## right segment (slow increase)
      right_fit <- lm(y_smooth ~ x, data = df[i:n, ])
      rss_right <- sum(residuals(right_fit)^2)

      total_rss[i] <- rss_left + rss_right
    }

    best_sorted_idx <- which.min(total_rss)

    ## return the (possibly smoothed) curve
    smooth_full <- rep(NA_real_, length(p))
    smooth_full[df$orig_idx] <- df$y_smooth
    structure(df$orig_idx[best_sorted_idx], smooth = smooth_full)
  }

  ## helper function that takes in a set of validation errors, standard
  ## errors, qs, and corresponding model sizes (# of parameters) and
  ## returns the "best" q based on whatever q_sel_method is.
  select_best_q <- function(qs, np, ve, se) {
    if (q_sel_method == "elbow") {
      ## if datasplit is null, we have a plot of in-sample error with respect
      ## to number of parameters, so we can assume relative smoothness and
      ## monotonicity. if we are using a k-folds structure (i.e. datasplit is
      ## not NULL), then we should smooth our validation error curve
      best_q_index <- get_elbow_index(
        p = np,
        e = ve,
        smooth_e = !is.null(datasplit)
      )
      list(
        q = qs[best_q_index],
        idx = as.integer(best_q_index),
        smoothed = !is.null(datasplit),
        smooth = attr(best_q_index, "smooth")
      )
    } else if (q_sel_method == "standard_err") {
      ## we use a standard error that assumes independent folds; warn user if
      ##  this is not true as this may make our selection rule overly flexible
      if (!is.null(datasplit) && k_folds_for_cv * datasplit[2] > 1 + 1e-8) {
        warning(paste0(
          "optimize_dvec is using standard error method which assumes",
          " independent folds. However, with k = ", k_folds_for_cv,
          " and val_frac = ", datasplit[2],
          ", so this assumption does not hold."
        ))
      }

      ## we want to use the sparsest model (the model with the highest q) that
      ## acheived validation error within 1 standard error of our best observed
      ## validation error

      fits_to_consider <- is.finite(ve)

      if (sum(fits_to_consider) < 1) stop("fatal error in optimize_dvec: all fits failed and produced NA validation errors")                    ## nolint

      orig_idx <- which(fits_to_consider)

      qs <- qs[fits_to_consider]
      np <- np[fits_to_consider]
      ve <- ve[fits_to_consider]
      se <- se[fits_to_consider]

      best_ve_idx <- which.max(ve)
      best_ve <- ve[best_ve_idx]
      best_se <- se[best_ve_idx]

      ## as with hyperparameter selection, if standard error is not available
      ## for the best fit, just allow up to a 0.01 reduction in R2
      if (!is.finite(best_se)) warning("standard error for delta sel is NA, defaulting to 0.01...")                                             ## nolint
      tolerance_is_fallback <- !is.finite(best_se)
      if (!is.finite(best_se)) best_se <- 0.01

      min_acceptable_ve <- best_ve - best_se

      candidate_qs <- qs[ve >= min_acceptable_ve]

      q_chosen <- max(candidate_qs)
      ok <- ve >= min_acceptable_ve
      acceptable_full <- rep(FALSE, length(fits_to_consider))
      acceptable_full[orig_idx[ok]] <- TRUE

      list(
        q = q_chosen,
        idx = orig_idx[which(ok & qs == q_chosen)[1]],
        best_idx = orig_idx[best_ve_idx],
        threshold = min_acceptable_ve,
        tolerance = best_se,
        tolerance_is_fallback = tolerance_is_fallback,
        acceptable = acceptable_full
      )
    } else {
      stop(paste0("Invalid q_sel_method (", q_sel_method,
                  ") passed to optimize_dvec...\n"))
    }
  }

  ######################### FIRST ROUND OF SEARCH #############################

  ## run first round of q search in parallel
  round_1_qs <- seq(from = q_range[1], to = q_range[2], length.out = nq1)
  round_1_scores <- parallel_lapply(seq_along(round_1_qs), function(i) {
    res <- score_q(round_1_qs[i])
    if (verbose) {
      cat("q search round 1, iteration", i, "out of", nq1,
          "complete; R2 is", res[["r2"]], "(SE:", res[["se"]], ")\n",
          "q is", round_1_qs[i], "which corresponds to", res[["np"]],
          "nonzero parameters, total.", "\n")
    }
    res
  }, n_cores)

  ## extract val errors, standard errors, and parameter counts from fits
  round_1_r2s <- vapply(round_1_scores, function(x) x[["r2"]], numeric(1))
  round_1_ses <- vapply(round_1_scores, function(x) x[["se"]], numeric(1))
  round_1_nps <- vapply(round_1_scores, function(x) x[["np"]], numeric(1))

  ## find the best q in round 1
  sel_1 <- select_best_q(
    qs = round_1_qs, np = round_1_nps,
    ve = round_1_r2s, se = round_1_ses
  )
  best_q_1 <- sel_1$q

  ######################## SECOND ROUND OF SEARCH #############################

  ## if nq2 > 0, run the second round of q search in parallel over a smaller
  ## neighborhood centered around the best q from the first round
  if ((nq2 > 0) && (best_q_1 > 0)) {
    round_2_qs <- seq(
      from = max(best_q_1 * (1.5 ** -1), q_range[1]),
      to = min(best_q_1 * 1.5, q_range[2]),
      length.out = nq2
    )
    round_2_scores <- parallel_lapply(seq_along(round_2_qs), function(i) {
      res <- score_q(round_2_qs[i])
      if (verbose) {
        cat("q search round 2, iteration", i, "out of", nq2,
            "complete; R2 is", res[["r2"]], "(SE:", res[["se"]], ")\n",
            "q is", round_2_qs[i], "which corresponds to", res[["np"]],
            "nonzero parameters, total.", "\n")
      }
      res
    }, n_cores)

    ## extract val errors, standard errors, and parameter counts from fits
    round_2_r2s <- vapply(round_2_scores, function(x) x[["r2"]], numeric(1))
    round_2_ses <- vapply(round_2_scores, function(x) x[["se"]], numeric(1))
    round_2_nps <- vapply(round_2_scores, function(x) x[["np"]], numeric(1))

    ## find the best q from round 2
    sel_2 <- select_best_q(
      qs = round_2_qs, np = round_2_nps,
      ve = round_2_r2s, se = round_2_ses
    )
    best_q_2 <- sel_2$q
  } else {
    round_2_scores <- NA
    round_2_qs <- NA
    best_q_2 <- NA
    sel_2 <- NULL
  }

  ##################### CALCULATE FINAL DELTA VECTOR ##########################

  if (!is.na(best_q_2)) {
    best_q_overall <- best_q_2
  } else {
    best_q_overall <- best_q_1
  }

  full_beta <- perform_fit(
    m = m, max_lag = max_lag, ars = ars,
    w_h = w_h, w_v = w_v,
    x = x, y = y, first_day_index = 1,
    dvec = NULL, remove_na_rows = remove_na_rows,
    d_v_diff = d_v_diff
  )
  if (ars > 0) {
    full_beta <- get_beta_from_b_safely(
      bvec = full_beta, m = m, max_lag = max_lag,
      ars = ars, dvec = NULL
    )
  }

  full_gp_norms <- calculate_group_measures(full_beta)

  final_dvec <- calculate_dvec_from_q(
    group_measures = full_gp_norms,
    q_ = best_q_overall
  )

  ################################## RETURN ###################################

  list(
    final_dvec = final_dvec,
    q_selection = list(
      method = q_sel_method,
      grp_norm_method = grp_norm_calc_method,
      datasplit = datasplit,
      k_folds = k_folds_for_cv,
      round_1 = sel_1,
      round_2 = sel_2,
      final_q = best_q_overall
    ),
    fold_init = lapply(train_val_splits, function(fold) {
      list(beta = fold$init_beta_est, grp_norms = fold$init_gp_norms)
    }),
    round_1_qs = round_1_qs,
    round_1_scores = round_1_scores,
    round_2_qs = round_2_qs,
    round_2_scores = round_2_scores,
    train_val_split_indexes = lapply(
      train_val_splits,
      function(fold) {
        list(
          train_indices = fold$train_indices,
          val_indices = fold$val_indices,
          val_assigned_indices = fold$val_assigned_indices,
          counts = fold$counts
        )
      }
    )
  )
}

###############################################################################
###############################################################################
###############################################################################

## outer function; fits a sequence of hflmds models with increasing degrees of
## AR error correction until residuals are sufficiently whitened, then returns
## the B(s, t) parameters estimated by the first model with sufficiently white
## residuals
#' TODO: document this
#' TODO: add incremental saving code so that a single error doesn't nuke an
#' entire fitting attempt
hflmds <- function(x, y, center = FALSE, verbose = TRUE,
                   ar_lim_stat = 0.05, ar_lim_practical = 0.15, max_ar_to_check = 10,                                                           ## nolint
                   mode = "inferential",
                   n_cores = as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1")),                                                                ## nolint
                   n_grid = 13, n_gp = 25, w_h_range = c(-20, 30), w_v_range = c(-20, 30),                                                      ## nolint
                   hp_datasplit = c(0.75, 0.25), d_v_diff = 1, k_folds_hp = 1, use_hp_prior = FALSE,                                            ## nolint
                   nq1 = 100, nq2 = 100, q_range = c(0, 1), k_folds_dvec = 1, grp_norm_method = 1,                                              ## nolint
                   dvec_datasplit = NULL, dvec_selection_method = "elbow",                                                                      ## nolint
                   m = 364, max_lag = 150, remove_na_rows = TRUE) {

  ## perform both a statistical and practical test on PACF of residuals
  ## (up to lag log_10(n)); return TRUE if either test passes
  residual_whiteness <- function(residuals) {
    if (!is.numeric(residuals) || !is.null(dim(residuals))) {
      stop("residual whiteness requires a numeric vector.")
    }

    n <- length(residuals)

    if (n < 2L) stop("residual whiteness: fewer than two time positions.")
    if (any(is.infinite(residuals))) {
      stop("Residual whiteness: infinite residuals indicate a numerical failure.")                                                              ## nolint
    }
    ## preserve missing (NA) time positions; dropping them changes the lags.
    observed <- is.finite(residuals)
    neff <- sum(observed)
    if (neff < 2L) stop("Residual whiteness: fewer than two finite residuals.")
    finite_residuals <- residuals[observed]
    if (all(finite_residuals == finite_residuals[1L])) {
      stop("Residual whiteness is undefined: residuals have zero variation.")
    }
    h <- min(as.integer(log10(n)), n - 1L)

    ## Conservative support guard, not a statistical power guarantee:
    ## require more observed pairs per lag than fitted PACF parameters.
    pair_counts <- vapply(seq_len(h), function(k) {
      sum(observed[seq_len(n - k)] & observed[seq.int(k + 1L, n)])
    }, numeric(1))
    if (any(pair_counts < h + 2L)) {
      stop(sprintf(paste0("Residual whiteness: insufficient observed lag pairs ",                                                               ## nolint
                          "(minimum %d; require at least %d at each of %d lags)."),                                                             ## nolint
                   min(pair_counts), h + 2L, h))
    }
    residuals[!observed] <- NA_real_
    ## Scale before covariance calculations to avoid overflow/underflow.
    residuals <- residuals / max(abs(finite_residuals))
    acf_all <- as.numeric(stats::acf(residuals, lag.max = h, plot = FALSE,
                                     na.action = na.pass)$acf)
    if (length(acf_all) != h + 1L || any(!is.finite(acf_all))) {
      stop("Residual whiteness: some requested autocorrelations are undefined.")
    }
    ## Missing-data ACF estimates need not form a valid covariance sequence.
    covariance_ok <- tryCatch({
      chol(toeplitz(acf_all))
      TRUE
    }, error = function(e) FALSE)
    if (!covariance_ok) {
      stop("Residual whiteness: estimated correlation matrix is not positive definite.")                                                        ## nolint
    }
    acf_vals <- acf_all[-1L]
    pacf_vals <- as.numeric(stats::pacf(residuals, lag.max = h, plot = FALSE,
                                        na.action = na.pass)$acf)
    if (length(pacf_vals) != h || any(!is.finite(pacf_vals)) ||
          any(abs(pacf_vals) > 1)) {
      stop("Residual whiteness: partial autocorrelations could not be assessed.")                                                               ## nolint
    }

    ## practical test
    practical_pass_pacf <- (!any(abs(pacf_vals) > ar_lim_practical))
    practical_pass_acf <- (!any(abs(acf_vals) > ar_lim_practical))
    practical_pass <- practical_pass_acf && practical_pass_pacf

    ## Calculate the individual lag significance threshold (two tailed 95%)
    neff <- sum(is.finite(residuals))
    threshold <- 1.96 / sqrt(neff)

    ## Count the number of exceedances
    acf_exc <- sum(abs(acf_vals) > threshold)
    pacf_exc <- sum(abs(pacf_vals) > threshold)

    ## Calculate global p-values: P(X >= x)
    ## pbinom with lower.tail = FALSE computes P(X > q), so we evaluate at (x - 1)                                                              ## nolint
    ## We return 1 if x == 0, as pbinom(-1, ...) will return 1.
    p_val_acf <- pbinom(acf_exc - 1, size = h, prob = 0.05, lower.tail = FALSE)
    p_val_pacf <- pbinom(pacf_exc - 1, size = h, prob = 0.05, lower.tail = FALSE)                                                               ## nolint

    ## The binomial test passes if the probability of seeing this many
    ## exceedances by chance is greater than the user-specified ARprob tolerance
    binomial_pass <- (p_val_acf >= ar_lim_stat) && (p_val_pacf >= ar_lim_stat)

    ## if verbose, inform user about this test
    if (verbose) {
      cat("residual whiteness check results:\n",
          "  > max abs(pacf) value:", max(abs(pacf_vals)), "\n",
          "  > max abs(acf) value:", max(abs(acf_vals)), "\n",
          "  > practical pass?", practical_pass, "\n",
          "  > binomial acf/pacf probs:", p_val_acf, "/", p_val_pacf, "\n",
          "  > binomial pass:", binomial_pass)
    }

    ## Return TRUE if at least one condition is satisfied
    practical_pass || binomial_pass
  }

  ## check data validity
  stopifnot(is.numeric(x))
  stopifnot(is.numeric(y))
  stopifnot(length(x) == length(y))

  ## reserve test data if indicated
  if (mode == "predictive") {
    trainfrac <- 0.8
    n_train <- floor(trainfrac * length(x) / (m + 1)) * (m + 1)
    x_train <- x[1 : n_train]
    y_train <- y[1 : n_train]
    x_test <- x[(n_train + 1) : length(x)]
    y_test <- y[(n_train + 1) : length(y)]
    first_day_test <- (n_train %% (m + 1)) + 1
  } else if (mode == "inferential") {
    x_train <- x
    y_train <- y
    x_test <- x
    y_test <- y
    first_day_test <- 1
  } else {
    stop("invalid mode provided to hflmds()...")
  }

  model_fits <- list()
  ars <- -1
  residuals_whitened <- FALSE
  while ((!residuals_whitened) && (ars < max_ar_to_check)) {
    ars <- ars + 1
    if (verbose) cat("Fitting HFLMDS model with AR(", ars, ") error modeling...\n")                                                             ## nolint
    mod_i <- hflmds_inner(x = x_train, y = y_train, ars = ars,
                          m = m, max_lag = max_lag, center = center,
                          n_grid = n_grid, n_gp = n_gp,
                          w_h_range = w_h_range, w_v_range = w_v_range,
                          hp_datasplit = hp_datasplit,
                          k_folds_hp = k_folds_hp, use_hp_prior = use_hp_prior,
                          nq1 = nq1, nq2 = nq2, q_range = q_range,
                          dvec_datasplit = dvec_datasplit,
                          k_folds_dvec = k_folds_dvec,
                          grp_norm_method = grp_norm_method,
                          dvec_selection_method = dvec_selection_method,
                          d_v_diff = d_v_diff, remove_na_rows = remove_na_rows,
                          verbose = verbose, n_cores = n_cores)
    residuals_whitened <- tryCatch(
      expr = {
        residual_whiteness(mod_i$b_residuals)
      }, error = function(e) {
        cat("Error (below) encountered while checking residual whiteness...\n")
        stop(e)
      }
    )
    if (length(residuals_whitened) != 1L ||
          is.na(residuals_whitened)) {
      stop("Residual whiteness could not be determined.")
    }

    model_fits[[as.character(ars)]] <- mod_i
  }

  if (!residuals_whitened) {
    warning(sprintf(
      "Residuals were not successfully whitened within max_ar_to_check = %d.",
      max_ar_to_check
    ))
  }

  ## calculate BETA ONLY predictive r2 on RAW data
  r2_score <- calculate_predictive_r2(
    bvec = mod_i$pred_beta,
    x = x_test,
    y = y_test,
    first_day_index = first_day_test,
    m = m,
    max_lag = max_lag,
    ars = 0,
    remove_na_rows = remove_na_rows
  )

  ## calculate BETA ONLY predictive kge on RAW data
  kge_score <- calculate_predictive_kge(
    bvec = mod_i$pred_beta,
    x = x_test,
    y = y_test,
    first_day_index = first_day_test,
    m = m,
    max_lag = max_lag,
    ars = 0,
    remove_na_rows = remove_na_rows
  )

  ## calculate additional goodness of fit metrics for centered models

  ## synthetic raw data (we do not want to assume stationary climatology as this would be an unfair handicap                                    ## nolint
  ## on the centered model. as such, we calculate x anomalies by subtracting the TRAINING set mean. this way,                                   ## nolint
  ## if the test set is wetter, on average, than the training set, the model is not left blind to this change.                                  ## nolint
  ## to generate a realistic streamflow time series, we add back the training set mean from y after generating                                  ## nolint
  ## our prediction using these faux-anomalies in x
  ## compare: (B %*% (x_test - mean(x_train))) + mean(y_train)                                                                                  ## nolint
  ## to:      y_test

  ## true anomaly-only prediction (how well does our model map excursions from the (test set) mean in rainfall                                  ## nolint
  ## to excursions from the (test set) mean in streamflow?
  ## compare (B %*% (x_test - mean(x_test)))                                                                                                    ## nolint
  ## to      y_test - mean(y_test)
  if (center) {

    ## return a vector of the same length as the input vector where each
    ## entry is the seasonal signal on the same cycle index as the entry
    ## in the same index in the original vector. for example, if the input
    ## vector is length (m + 1) exactly, this will just return the input
    ## vector unchanged. if the input is lengt h 2(m + 1), it will return
    ## two sequential copies of the same vector which contains - for example
    ## - the average of element [1] and [m + 2] at index [1]
    calculate_seasonal_signal <- function(timeseries_vec, indices = NULL) {
      ## pad vector to have length a multiple of (m + 1) using NAs as to
      ## not affect mean calculations
      pad_length <- (-length(timeseries_vec)) %% (m + 1)
      vec_ <- c(timeseries_vec, rep(NA, pad_length))

      ## form vector into a matrix with (m + 1) columns such that each row
      ## is one cycle worth of observations
      vec_m <- matrix(vec_, ncol = (m + 1), byrow = TRUE)

      ## calculate mean across all replicates for each cycle index
      short_signal <- colMeans(vec_m, na.rm = TRUE)

      ## expand the signal to have the same length as the original vector
      if (is.null(indices)) indices <- ((seq_along(timeseries_vec) - 1) %% (m + 1)) + 1                                                         ## nolint                
      signal <- short_signal[indices]

      signal
    }

    ## define helper for R2
    calculate_r2_metric <- function(sim, obs) {
      sim <- as.numeric(sim)
      obs <- as.numeric(obs)
      1 - ((sum((sim - obs) ** 2)) / (sum((obs - mean(obs)) ** 2)))
    }

    ## do synthetic comparison
    ## note that we need to trim max_lag - 1 entries off of all y
    ## components to match the length of the predicted anomalies
    synth_pred_info <- calculate_yhat(
      bvec = mod_i$pred_beta,
      m = m, max_lag = max_lag,
      ars = 0,
      x = x_test - calculate_seasonal_signal(
        timeseries_vec = x_train,
        indices = ((seq_along(x_test) - 1 + first_day_test - 1) %% (m + 1)) + 1
      ),
      y = y_test,
      first_day_index = first_day_test,
      remove_na_rows = FALSE
    )
    synth_anomalies <- synth_pred_info$y_hat
    synth_climatology <- tail(calculate_seasonal_signal(
      timeseries_vec = y_train,
      indices = ((seq_along(y_test) - 1) %% (m + 1)) + 1
    ), -(max_lag - 1))
    synth_prediction <- synth_anomalies + synth_climatology
    synth_ground_truth <- synth_pred_info$y_true
    ## post-hoc NA filtering to ensure alignment
    keep_synth <- is.finite(synth_prediction) & is.finite(synth_ground_truth)
    synth_prediction <- synth_prediction[keep_synth]
    synth_ground_truth <- synth_ground_truth[keep_synth]
    ## score calculation
    synthetic_kge <- hydroGOF::KGE(
      sim = as.numeric(synth_prediction),
      obs = as.numeric(synth_ground_truth)
    )
    synthetic_r2 <- calculate_r2_metric(
      sim = synth_prediction, obs = synth_ground_truth
    )

    ## do anomaly only prediction
    ## note that, as above, we need to trim max_lag - 1 entries off
    ## of all y components to match the length of the predicted anomalies
    anom_pred_info <- calculate_yhat(
      bvec = mod_i$pred_beta,
      m = m, max_lag = max_lag,
      ars = 0,
      x = x_test - calculate_seasonal_signal(
        timeseries_vec = x_test
      ),
      y = y_test - calculate_seasonal_signal(
        timeseries_vec = y_test
      ),
      first_day_index = first_day_test,
      remove_na_rows = FALSE
    )
    anom_prediction <- anom_pred_info$y_hat
    anom_ground_truth <- anom_pred_info$y_true
    ## post-hoc NA filtering to ensure alignment
    keep_anom <- is.finite(anom_prediction) & is.finite(anom_ground_truth)
    anom_prediction <- anom_prediction[keep_anom]
    anom_ground_truth <- anom_ground_truth[keep_anom]
    ## score calculation
    anom_only_kge <- hydroGOF::KGE(
      sim = as.numeric(anom_prediction),
      obs = as.numeric(anom_ground_truth)
    )
    anom_only_r2 <- calculate_r2_metric(
      sim = anom_prediction, obs = anom_ground_truth
    )



    # ## pad the test sets to be a length a multiple of m + 1
    # pad_length_test <- (-length(x_test)) %% (m + 1)
    # x_test_pad <- c(x_test, rep(NA, pad_length_test))
    # y_test_pad <- c(y_test, rep(NA, pad_length_test))

    # ## calculate the test set anomalies and seasonal signals
    # ## NOTE: the first day of the seasonal signal is the first day of the
    # ## test series
    # x_test_m <- matrix(x_test_pad, ncol = m + 1, byrow = TRUE)
    # y_test_m <- matrix(y_test_pad, ncol = m + 1, byrow = TRUE)
    # x_test_signal <- colMeans(x_test_m, na.rm = TRUE)
    # y_test_signal <- colMeans(y_test_m, na.rm = TRUE)
    # x_test_anomalies_actual <- as.numeric(t(sweep(x_test_m, 2, x_test_signal, "-")))[seq_along(x_test)]                                         ## nolint
    # x_test_anomalies_actual <- as.numeric(t(sweep(x_test_m, 2, x_test_signal, "-")))[seq_along(x_test)]                                         ## nolint
    # y_test_anomalies <- as.numeric(t(sweep(y_test_m, 2, y_test_signal, "-")))[seq_along(y_test)]                                                ## nolint

    # ## calculate the training set y signal for synthetic score calculations
    # pad_length_train <- (-length(x_train)) %% (m + 1)
    # y_train_pad <- c(y_train, rep(NA, pad_length_train))
    # y_train_m <- matrix(y_train_pad, ncol = m + 1, byrow = TRUE)
    # y_train_signal <- colMeans(y_train_m, na.rm = TRUE)

    # ## calculate the anomaly-only y_hat using ONLY the beta parameters
    # ## note: we forcibly keep na rows here as we need full visibility for
    # ## our later use of the anomalies for the creation of a synthetic raw
    # ## y_hat. we simply remove non-finite pairs (y_hat[i], y_true[i]) before
    # ## calculating any GOF measures
    # anomaly_prediction <- calculate_yhat(
    #   bvec = mod_i$pred_beta,
    #   x = x_test_anomalies,
    #   y = y_test_anomalies,
    #   first_day_index = first_day_test,
    #   m = m, max_lag = max_lag, ars = 0,
    #   remove_na_rows = FALSE
    # )
    # y_hat_anomalies <- anomaly_prediction$y_hat
    # y_true_anomalies <- anomaly_prediction$y_true

    # ## create a synthetic y_hat by adding the seasonal mean (estimated from
    # ## only the training streamflow data) back to the predicted anomalies
    # synthetic_climatology <- y_train_signal[
    #   (((seq_along(y_true_anomalies) + (max_lag - 1)) - 1) %% (m + 1)) + 1
    # ]
    # y_hat_synthetic <- synthetic_climatology + y_hat_anomalies

    # ## trim y_test
    # y_true_synthetic <- y_test[seq.int(max_lag, length(y_test))]

    # ## remove any NA pairs from both sets (synthetic and raw) and ensure format
    # ## is numeric
    # keep_synthetic <- is.finite(y_true_synthetic) & is.finite(y_hat_synthetic)
    # y_true_synthetic <- y_true_synthetic[keep_synthetic]
    # y_hat_synthetic <- y_hat_synthetic[keep_synthetic]
    # keep_anomalies <- is.finite(y_true_anomalies) & is.finite(y_hat_anomalies)
    # y_true_anomalies <- y_true_anomalies[keep_anomalies]
    # y_hat_anomalies <- y_hat_anomalies[keep_anomalies]



    # ## calculate GOF measures
    # anom_only_kge <- hydroGOF::KGE(
    #   sim = as.numeric(y_hat_anomalies),
    #   obs = as.numeric(y_true_anomalies)
    # )
    # anom_only_r2 <- calculate_r2_metric(
    #   sim = y_hat_anomalies, obs = y_true_anomalies
    # )

  } else {
    anom_only_kge <- NA_real_
    synthetic_kge <- NA_real_
    anom_only_r2 <- NA_real_
    synthetic_r2 <- NA_real_
  }

  list(
    pred_beta = mod_i$pred_beta,
    pred_ars = ars,
    raw_scores = list(kge = kge_score, r2 = r2_score),
    anom_only_scores = list(kge = anom_only_kge, r2 = anom_only_r2),
    synthetic_scores = list(kge = synthetic_kge, r2 = synthetic_r2),
    all_model_fits = model_fits
  )
}

## inner function; fits an hflmds model with specified degree of AR process
## used to model residuals.
#' @return list of pred_beta, the estimated $B(s, t) coefficients and b_residuals,                                                              ## nolint
#' which are the residuals of X %% b - y. Note that b != B. These residuals are
#' the ones present when the convovled b coefficients are used for prediction
#' TODO: document this
hflmds_inner <- function(x, y, ars, center, m, max_lag,
                         n_grid, n_gp, w_h_range, w_v_range, hp_datasplit, k_folds_hp, use_hp_prior,                                            ## nolint
                         k_folds_dvec, grp_norm_method, nq1, nq2, q_range, dvec_datasplit, dvec_selection_method,                               ## nolint
                         n_cores, verbose, d_v_diff, remove_na_rows) {

  ## perform checks on x and y
  if (length(x) != length(y)) {
    stop("x and y must have equal lengths.")
  }
  if (length(x) %% (m + 1) != 0L) {
    stop("x and y must contain complete cycles.")
  }

  ## if indicated, remove the seasonal signal from x and y
  if (center) {
    xmat <- matrix(x, ncol = m + 1, byrow = TRUE)
    x_signal <- colMeans(xmat, na.rm = TRUE)
    xmat <- sweep(xmat, 2, x_signal, "-")

    ymat <- matrix(y, ncol = m + 1, byrow = TRUE)
    y_signal <- colMeans(ymat, na.rm = TRUE)
    ymat <- sweep(ymat, 2, y_signal, "-")

    x <- as.vector(t(xmat))
    y <- as.vector(t(ymat))
  }

  ## optimize hyperparameters with no sparsity constraints
  init_hp_fit_info <- optimize_hyperparameters(m = m, max_lag = max_lag, ars = ars,                                 ## nolint
                                               n_grid = n_grid, n_gp = n_gp,
                                               w_h_range = w_h_range, w_v_range = w_v_range,                        ## nolint
                                               x = x, y = y, dvec = NULL, datasplit = hp_datasplit,                 ## nolint
                                               k_folds_for_cv = k_folds_hp, large_hp_pseudoprior = use_hp_prior,    ## nolint
                                               d_v_diff = d_v_diff, remove_na_rows = remove_na_rows,                ## nolint
                                               verbose = verbose, n_cores = n_cores)                                ## nolint
  hyperparams_init <- init_hp_fit_info$hyperparameters

  ## optimize dvec using optimal hyperparameters
  dvec_fit_info <- optimize_dvec(w_h = hyperparams_init$w_h, w_v = hyperparams_init$w_v,                            ## nolint
                                 m = m, max_lag = max_lag, ars = ars, x = x, y = y,                                 ## nolint
                                 q_sel_method = dvec_selection_method, q_range = q_range,                           ## nolint
                                 nq1 = nq1, nq2 = nq2, grp_norm_calc_method = grp_norm_method,                      ## nolint
                                 datasplit = dvec_datasplit, k_folds_for_cv = k_folds_dvec,                         ## nolint
                                 d_v_diff = d_v_diff, remove_na_rows = remove_na_rows,                              ## nolint
                                 verbose = verbose, n_cores = n_cores)
  optimal_dvec <- dvec_fit_info$final_dvec

  ## refit hyperparameters using optimal dvec
  final_hp_fit_info <- optimize_hyperparameters(m = m, max_lag = max_lag, ars = ars,                                ## nolint
                                                n_grid = n_grid, n_gp = n_gp,
                                                w_h_range = w_h_range, w_v_range = w_v_range,                       ## nolint
                                                x = x, y = y, dvec = optimal_dvec, datasplit = hp_datasplit,        ## nolint
                                                k_folds_for_cv = k_folds_hp, large_hp_pseudoprior = use_hp_prior,   ## nolint
                                                d_v_diff = d_v_diff, remove_na_rows = remove_na_rows,               ## nolint
                                                verbose = verbose, n_cores = n_cores)                               ## nolint
  hyperparams_final <- final_hp_fit_info$hyperparameters

  ## perform final model fit
  b_final <- perform_fit(m = m, max_lag = max_lag, ars = ars,
                         w_h = hyperparams_final$w_h, w_v = hyperparams_final$w_v,                                  ## nolint
                         x = x, y = y, first_day_index = 1, dvec = optimal_dvec,                                    ## nolint
                         d_v_diff = d_v_diff, remove_na_rows = remove_na_rows)

  ## calculate the residuals of the convolved b coefficients when used on
  ## full x, y series for use in outer loop's whiteness test
  ## for this purpose, we do NOT remove the NA rows because this would destroy
  ## the temporal structure of our residuals (if NAs are present) and would
  ## invalidate our later whiteness checks
  prediction <- calculate_yhat(bvec = b_final, x = x, y = y,
                               first_day_index = 1,
                               m = m, max_lag = max_lag, ars = ars,
                               remove_na_rows = FALSE)
  y_hat <- prediction$y_hat
  y_trunc <- prediction$y_true

  b_residuals <- y_trunc - y_hat

  if (ars > 0) {
    tryCatch(expr = {
      b_final <- get_beta_from_b_safely(b_final,
                                        m = m, max_lag = max_lag,
                                        ars = ars, dvec = optimal_dvec)
    }, error = function(e) {
      stop("error non-stationary estimate produced during final fit\n")
    })
  }

  list(
    pred_beta = b_final,
    b_residuals = b_residuals,
    ars = ars,
    initial_hp_fit_info = init_hp_fit_info,
    dvec_fit_info = dvec_fit_info,
    final_hp_fit_info = final_hp_fit_info
  )
}
