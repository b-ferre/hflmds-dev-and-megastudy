library(RColorBrewer)
library(lattice)

calculate_delta <- function(bvec, m = 364, max_lag = 150) {
  d <- as.numeric(sapply(seq_len(m + 1), function(t) {
    b_t <- bvec[(((t - 1) * (max_lag)) + 1):(t * (max_lag))]
    rev(which(b_t != 0))[1]
  }))
  d[is.na(d)] <- 0  ## any day with all 0 coeffs will get NA above
  d
}

## number of lags plot_beta_lp shows by default: the largest nonzero lag, rounded
## up to a multiple of 10 (never more than max_lag, never less than 1)
calculate_lag_cutoff <- function(bvec, m = 364, max_lag = 150) {
  d <- calculate_delta(bvec, m = m, max_lag = max_lag)
  max(1, min(ceiling(max(d) / 10) * 10, max_lag))
}

## colour palette + breaks used by plot_beta_lp for a given value range.
## zero is always white (NA); negatives are red, positives blue. Factored out
## so that several plots (and a standalone colorkey) can share one scale.
## @param zlim c(min, max) of the values the palette must cover
## @return list(cols, at) suitable for levelplot(col.regions, at) or
## lattice::draw.colorkey(list(col, at))
beta_palette <- function(zlim, ncolors = 20) {
  zlim <- as.numeric(zlim)
  rp <- max(zlim[2], 0)
  rn <- abs(min(zlim[1], 0))

  # Generate colour key: smallest magnitudes are still distinct from white
  blue_pal <- function(n) {
    colorRampPalette(c("#d5ddfe", "#6ca4fe", "#2159e7"))(n)
  }
  red_pal <- function(n) {
    colorRampPalette(c("#f9aa98", "#d85a5e", "#67000D"))(n)
  }

  if (rp > 0 && rn == 0) {
    cols <- blue_pal(ncolors)
    at_vals <- seq(0, rp, length.out = ncolors + 1)

  } else if (rp == 0 && rn > 0) {
    cols <- rev(red_pal(ncolors))
    at_vals <- seq(-rn, 0, length.out = ncolors + 1)

  } else if (rp > 0 && rn > 0) {
    # Ensure both signs receive at least one colour
    ncolors <- max(2L, ncolors)
    nb <- max(1L, min(ncolors - 1L, round(ncolors * rp / (rp + rn))))
    nr <- ncolors - nb

    cols <- c(rev(red_pal(nr)), blue_pal(nb))
    at_vals <- c(
      seq(-rn, 0, length.out = nr + 1),
      seq(0, rp, length.out = nb + 1)[-1]
    )

  } else {
    cols <- "#FFFFFF"
    at_vals <- c(-1, 1)
  }

  list(cols = cols, at = at_vals)
}

#' @param axis_titles if FALSE, the "Day of the year" / "Lag (Days)" axis
#' titles are dropped (default: dropped when simplified = TRUE)
#' @param colorkey if FALSE, no colorkey is drawn (useful when several plots
#' share one key drawn elsewhere)
#' @param zlim optional c(min, max) used to build the colour scale instead of
#' the range of bvec, so that several plots can share an identical scale
#' @param max_lag_shown optional number of lags to display, instead of the
#' automatic cutoff, so that several plots can share an identical lag axis
#' @param tick_cex optional size of the tick labels
plot_beta_lp <- function(
  bvec, title = "", ncolors = 20, m = 364, max_lag = 150,
  delta = NULL, smooth_delta = NULL, simplified = FALSE,
  axis_titles = !simplified, colorkey = TRUE,
  zlim = NULL, max_lag_shown = NULL, tick_cex = NULL
) {
  bgrid <- cbind(expand.grid(s = seq_len(max_lag), t = seq_len(m + 1)), b = bvec)           ## nolint

  # truncate matrix to avoid plotting tens of lags with B(s, t) = 0
  cutoff <- if (is.null(max_lag_shown)) {
    calculate_lag_cutoff(bvec, m = m, max_lag = max_lag)
  } else {
    max_lag_shown
  }
  bgrid <- bgrid[bgrid$s <= cutoff, , drop = FALSE]

  # colour scale: either from this plot's own values or a shared range
  if (is.null(zlim)) zlim <- range(bgrid$b, na.rm = TRUE, finite = TRUE)
  pal <- beta_palette(zlim, ncolors)
  cols <- pal$cols
  at_vals <- pal$at

  bgrid$b[bgrid$b == 0] <- NA_real_

  line_cols <- c("Raw delta" = "#E69F00", "Smoothed delta" = "#222222")
  line_types <- c(2, 1)

  # Strip ts/matrix attributes before plotting.
  if (!is.null(delta)) delta <- as.numeric(delta)
  if (!is.null(smooth_delta)) smooth_delta <- as.numeric(smooth_delta)

  xlab_ <- if (axis_titles) list("Day of the year", cex = 1.4) else NULL
  ylab_ <- if (axis_titles) list("Lag (Days)", cex = 1.4) else NULL
  scale_cex <- if (!is.null(tick_cex)) tick_cex else if (simplified) 0.6 else 1.2
  colorkey_width <- if (simplified) 0.6 else 1
  colorkey_ <- if (isTRUE(colorkey)) {
    list(width = colorkey_width, axis.text = list(cex = scale_cex))
  } else {
    FALSE
  }

  lattice::levelplot(
    b ~ t * s,
    data = bgrid,
    col.regions = cols,
    at = at_vals,
    xlab = xlab_,
    ylab = ylab_,
    scales = list(cex = scale_cex),
    colorkey = colorkey_,
    aspect = "xy",
    main = list(title, cex = scale_cex),

    panel = function(...) {
      # Draw the surface first, then overlay the lines.
      lattice::panel.levelplot(...)

      if (!is.null(delta)) {
        delta <- delta + 0.5
        lattice::panel.lines(
          x = seq_along(delta),
          y = as.numeric(delta),
          col = line_cols[1],
          lty = line_types[1],
          lwd = 2
        )
      }

      if (!is.null(smooth_delta)) {
        smooth_delta <- smooth_delta + 0.5
        lattice::panel.lines(
          x = seq_along(smooth_delta),
          y = as.numeric(smooth_delta),
          col = line_cols[2],
          lty = line_types[2],
          lwd = 2
        )
      }
    },

    key = if (!is.null(delta) || !is.null(smooth_delta)) {
      present <- c(!is.null(delta), !is.null(smooth_delta))

      list(
        space = "bottom",
        columns = sum(present),
        text = list(names(line_cols)[present]),
        lines = list(
          col = unname(line_cols[present]),
          lty = line_types[present],
          lwd = 2
        )
      )
    } else {
      NULL
    }
  )
}
###############################################################################
## plot_hflmds_trace(): multi-page PDF that lets you "trace" a fitted hflmds
## model from hyperparameter search -> dvec search -> refit -> final B(s, t).
##
## Requires:
##   * the hflmds.R patch (hflmds_trace_patch.diff), which stores the extra
##     selection details these plots need,
##   * the lattice package (already a dependency of plot_beta_lp, which returns
##     a levelplot),
##   * your plot_beta_lp(), see `.trace_beta_plot()` below for the ONE place it
##     is called.
##
## Everything is drawn from the FINAL hflmds_inner() fit, i.e.
## model$all_model_fits[[as.character(model$pred_ars)]].
##
## Pages:
##   1. initial hyperparameter search (no sparsity constraint)
##   2. dvec search: per-fold raw B + group norms (if k <= 10), then q rounds
##   3. final hyperparameter search (with the optimized dvec)
##   4. final full-data B(s, t)
## No raw b coefficients are plotted anywhere.
###############################################################################

#' @param model list returned by hflmds()
#' @param title string printed at the top of every page
#' @param file output pdf path
#' @param page_width,page_height pdf size in inches (one size for all pages)
#' @param max_folds_shown per-fold beta/group-norm rows are drawn only when the
#' number of folds is <= this value (default 10)
#' @param hp_color_floor_quantile levelplot colors are clamped below at this
#' quantile of the finite candidate R2s so a few terrible candidates don't wash
#' out the useful part of the color scale (set to 0 to disable clamping)
#' @param mark_best if TRUE, mark the best-scoring hyperparameter candidate with
#' a "+" when it differs from the selected one
#' @param m,max_lag override the cycle length - 1 / lag count. By default they
#' are inferred from length(final_dvec) = m + 1 and
#' length(pred_beta) = (m + 1) * max_lag
#' @param beta_plot_fun function(vec, title, m, max_lag, kind, compact, zlim,
#' max_lag_shown) returning an object that can be drawn (lattice 'trellis',
#' grob or ggplot). `kind` is "beta" or "grpnorm". For the per-fold rows it is
#' called with compact = TRUE (no axis titles, no colorkey) and a `zlim` /
#' `max_lag_shown` shared by every plot in the row; the shared key is drawn
#' separately. Default calls plot_beta_lp(); pass your own if needed
#' @return (invisibly) the output file path
plot_hflmds_trace <- function(model, title, file = "hflmds_trace.pdf",
                              page_width = 16, page_height = 11,
                              max_folds_shown = 10L,
                              hp_color_floor_quantile = 0.10,
                              mark_best = TRUE,
                              m = NULL, max_lag = NULL,
                              beta_plot_fun = .trace_beta_plot) {

  if (!requireNamespace("lattice", quietly = TRUE)) {
    stop("plot_hflmds_trace needs the lattice package.")
  }
  stopifnot(is.list(model), is.character(title), length(title) == 1L)

  ## ----------------------- pull out the final inner fit --------------------
  fit_name <- as.character(model$pred_ars)
  fit <- model$all_model_fits[[fit_name]]
  if (is.null(fit)) {
    stop("could not find all_model_fits[[\"", fit_name, "\"]] in `model`.")
  }
  hp1 <- fit$initial_hp_fit_info
  hp2 <- fit$final_hp_fit_info
  dv  <- fit$dvec_fit_info
  .trace_require(!is.null(hp1$selection) && !is.null(hp2$selection),
                 "hyperparameter selection details (`selection`, `n_grid`)")
  .trace_require(!is.null(dv$q_selection),
                 "q selection details (`q_selection`)")

  ## ----------------------- dimensions --------------------------------------
  if (is.null(m)) m <- length(dv$final_dvec) - 1L
  if (is.null(max_lag)) max_lag <- length(fit$pred_beta) / (m + 1L)
  if (max_lag != round(max_lag)) {
    stop("length(pred_beta) is not a multiple of m + 1; supply m and max_lag.")
  }

  ## ----------------------- header strings ----------------------------------
  isf <- function(v) length(v) == 1L && is.finite(v)
  fmt <- function(v) if (isf(v)) sprintf("%.3f", v) else "NA"
  score_bits <- c(
    sprintf("raw: R2 = %s, KGE = %s",
            fmt(model$raw_scores$r2), fmt(model$raw_scores$kge))
  )
  if (isf(model$synthetic_scores$r2) || isf(model$synthetic_scores$kge)) {
    score_bits <- c(score_bits, sprintf(
      "synthetic: R2 = %s, KGE = %s",
      fmt(model$synthetic_scores$r2), fmt(model$synthetic_scores$kge)))
  }
  if (isf(model$anom_only_scores$r2) || isf(model$anom_only_scores$kge)) {
    score_bits <- c(score_bits, sprintf(
      "anomaly-only: R2 = %s, KGE = %s",
      fmt(model$anom_only_scores$r2), fmt(model$anom_only_scores$kge)))
  }
  subtitle <- paste0("AR(", model$pred_ars, ") error model   |   ",
                     "final test-set scores   ",
                     paste(score_bits, collapse = "   |   "))

  grDevices::pdf(file, width = page_width, height = page_height,
                 onefile = TRUE)
  on.exit(grDevices::dev.off(), add = TRUE)

  ## ============================= PAGE 1 ====================================
  .trace_page(title, "1. Initial hyperparameter search (no sparsity constraint)",
              subtitle, function() {
    .trace_hp_page(hp1, "Initial hyperparameter search", hp_color_floor_quantile,
                   mark_best)
  })

  ## ============================= PAGE 2 ====================================
  .trace_page(title, "2. dvec (sparsity) search", subtitle, function() {
    .trace_dvec_page(dv, m, max_lag, max_folds_shown, beta_plot_fun)
  })

  ## ============================= PAGE 3 ====================================
  .trace_page(title,
              "3. Final hyperparameter search (using the optimized dvec)",
              subtitle, function() {
    .trace_hp_page(hp2, "Final hyperparameter search", hp_color_floor_quantile,
                   mark_best)
  })

  ## ============================= PAGE 4 ====================================
  .trace_page(title, "4. Final full-data fit: B(s, t)", subtitle, function() {
    .trace_draw(beta_plot_fun(fit$pred_beta, "Final B(s, t)", m, max_lag,
                              "beta"))
  })

  invisible(file)
}

###############################################################################
## internals
###############################################################################

## ---- the ONE place plot_beta_lp is called ---------------------------------
.trace_beta_plot <- function(vec, title, m, max_lag, kind = "beta",
                             compact = FALSE, zlim = NULL,
                             max_lag_shown = NULL) {
  plot_beta_lp(bvec = vec, title = title, m = m, max_lag = max_lag,
               simplified = compact, colorkey = !compact,
               zlim = zlim, max_lag_shown = max_lag_shown)
}

.trace_require <- function(ok, what) {
  if (!isTRUE(ok)) {
    stop("This model object lacks ", what, ". Apply hflmds_trace_patch.diff to ",
         "hflmds.R and refit.", call. = FALSE)
  }
}

## ---- page scaffolding -----------------------------------------------------
.trace_page <- function(title, page_title, subtitle, draw_body) {
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(
    2, 1, heights = grid::unit.c(grid::unit(1.05, "inches"),
                                 grid::unit(1, "null")))))
  ## header
  grid::pushViewport(grid::viewport(layout.pos.row = 1))
  grid::grid.text(title, x = 0.01, y = 0.82, just = "left",
                  gp = grid::gpar(fontface = "bold", cex = 1.3))
  grid::grid.text(page_title, x = 0.01, y = 0.52, just = "left",
                  gp = grid::gpar(cex = 1.05))
  grid::grid.text(subtitle, x = 0.01, y = 0.22, just = "left",
                  gp = grid::gpar(cex = 0.85, col = "gray25"))
  grid::popViewport()
  ## body
  grid::pushViewport(grid::viewport(layout.pos.row = 2))
  draw_body()
  grid::popViewport(2)
}

## draw a trellis / grob / ggplot into the current viewport
.trace_draw <- function(obj) {
  if (inherits(obj, "trellis")) {
    print(obj, newpage = FALSE)
  } else if (inherits(obj, "grob") || inherits(obj, "gTree")) {
    grid::grid.draw(obj)
  } else if (inherits(obj, "ggplot")) {
    print(obj, newpage = FALSE)
  } else {
    stop("don't know how to draw an object of class ",
         paste(class(obj), collapse = "/"))
  }
}

## draw into layout cell (row, col) of the current viewport
.trace_draw_in <- function(obj, row, col) {
  grid::pushViewport(grid::viewport(layout.pos.row = row, layout.pos.col = col))
  .trace_draw(obj)
  grid::popViewport()
}

.trace_text_in <- function(label, row, col, ...) {
  grid::pushViewport(grid::viewport(layout.pos.row = row, layout.pos.col = col))
  grid::grid.text(label, ...)
  grid::popViewport()
}

###############################################################################
## hyperparameter pages
###############################################################################

.trace_hp_page <- function(info, name, floor_q, mark_best) {
  sel <- info$selection
  df <- info$search_dataframe
  stopifnot(nrow(df) == length(sel$acceptable))

  grid::pushViewport(grid::viewport(layout = grid::grid.layout(
    1, 2, widths = grid::unit(c(2.4, 1), "null"))))
  .trace_draw_in(.trace_hp_scatter(info, name, floor_q, mark_best), 1, 1)

  ## ---- text summary in the right-hand column ----
  r2 <- df[[3]]; se <- df[[4]]
  i_sel <- sel$selected_idx; i_best <- sel$best_idx
  n_cells <- info$n_grid^2
  n_gp <- nrow(df) - n_cells
  fmt <- function(v, d = 4) if (is.finite(v)) formatC(v, format = "f", digits = d) else "NA"
  lines <- c(
    paste0("Selection rule: ", .trace_hp_rule_label(sel)),
    "",
    sprintf("candidates: %d grid + %d GP-added", n_cells, n_gp),
    sprintf("failed candidates: %d", sum(!is.finite(r2))),
    sprintf("best mean val R2: %s (SE %s)", fmt(r2[i_best]), fmt(se[i_best])),
    if (sel$method == "pseudoprior") {
      c(sprintf("tolerance used: %s%s", fmt(sel$tolerance),
                if (isTRUE(sel$tolerance_is_fallback)) " (0.01 fallback; no SE)" else " (1 SE)"),
        sprintf("candidates within tolerance: %d of %d finite",
                sum(sel$acceptable), sum(is.finite(r2))))
    },
    "",
    sprintf("SELECTED:  log(w_h) = %s,  log(w_v) = %s",
            fmt(df[[1]][i_sel], 2), fmt(df[[2]][i_sel], 2)),
    sprintf("           mean val R2 = %s (SE %s)", fmt(r2[i_sel]), fmt(se[i_sel])),
    "",
    "Symbols",
    "  open circle : selected candidate",
    if (mark_best) "  +           : best-scoring candidate (if different)",
    "  x           : failed fit",
    "  squares     : initial grid candidates",
    "  circles     : GP-added candidates",
    if (sel$method == "pseudoprior") "  gray veil   : outside tolerance (not eligible)",
    "Color = mean validation R2 (clamped below at a low quantile)"
  )
  lines <- unlist(lines)
  grid::pushViewport(grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
  grid::grid.text(lines, x = 0.04, y = grid::unit(0.97, "npc") -
                    grid::unit(seq_along(lines) * 1.35, "lines"),
                  just = c("left", "top"),
                  gp = grid::gpar(fontfamily = "mono", cex = 0.75))
  grid::popViewport(2)
}

.trace_hp_rule_label <- function(sel) {
  if (sel$method == "pseudoprior") {
    "1-SE pseudoprior (most strongly regularized candidate within 1 SE of best R2)"
  } else {
    "maximum mean validation R2"
  }
}

.trace_hp_scatter <- function(info, name, floor_q, mark_best) {
  sel <- info$selection
  df <- info$search_dataframe
  names(df)[1:4] <- c("w_h", "w_v", "r2", "se")
  n_cells <- info$n_grid^2
  df$acc <- sel$acceptable
  df$is_grid <- seq_len(nrow(df)) <= n_cells

  ## ---- color scale (clamped below so outliers don't dominate) ----
  fin <- df$r2[is.finite(df$r2)]
  hi <- max(fin)
  lo <- if (floor_q > 0) as.numeric(stats::quantile(fin, floor_q)) else min(fin)
  if (!is.finite(lo) || lo >= hi) lo <- hi - 1e-6
  at <- seq(lo, hi, length.out = 101)
  pal <- grDevices::hcl.colors(100, "YlGnBu", rev = TRUE)
  col_of <- function(z) {
    pal[findInterval(pmin(pmax(z, lo), hi), at, all.inside = TRUE)]
  }
  df$col <- col_of(df$r2)

  pad_rng <- function(v) {
    r <- range(v)
    d <- diff(r)
    if (d == 0) d <- 1
    r + c(-1, 1) * 0.05 * d
  }

  show_veil <- sel$method == "pseudoprior"
  best_idx <- sel$best_idx
  sel_idx <- sel$selected_idx
  ## draw worst -> best so the best-scoring candidates end up on top
  ord <- order(df$r2, na.last = FALSE)
  d <- df[ord, , drop = FALSE]
  ok <- is.finite(d$r2)

  main_lab <- paste0(name, "\nselection: ", .trace_hp_rule_label(sel))

  lattice::xyplot(
    w_v ~ w_h, data = df,
    xlim = pad_rng(df$w_h), ylim = pad_rng(df$w_v),
    xlab = "log(w_h)   (day-to-day smoothing)",
    ylab = "log(w_v)   (lag-to-lag smoothing)",
    main = list(label = main_lab, cex = 0.9),
    legend = list(right = list(
      fun = lattice::draw.colorkey,
      args = list(key = list(col = pal, at = at, width = 1.2,
                             tick.number = 6, axis.text = list(cex = 0.8)))
    )),
    panel = function(x, y, ...) {
      lattice::panel.grid(h = -1, v = -1, col = "gray90")

      ## candidates colored by mean validation R2; squares = initial grid,
      ## circles = points added by the GP search
      g <- d[ok & d$is_grid, , drop = FALSE]
      p <- d[ok & !d$is_grid, , drop = FALSE]
      if (nrow(g) > 0L) {
        lattice::panel.points(g$w_h, g$w_v, pch = 22, cex = 1.3, fill = g$col,
                              col = "gray25", lwd = 0.6)
      }
      if (nrow(p) > 0L) {
        lattice::panel.points(p$w_h, p$w_v, pch = 21, cex = 1.3, fill = p$col,
                              col = "gray25", lwd = 0.6)
      }

      ## gray veil over candidates outside the acceptable range
      if (show_veil) {
        g_out <- g[!g$acc, , drop = FALSE]
        p_out <- p[!p$acc, , drop = FALSE]
        if (nrow(g_out) > 0L) {
          lattice::panel.points(g_out$w_h, g_out$w_v, pch = 22, cex = 1.3,
                                fill = "gray55", col = "gray40", lwd = 0.6,
                                alpha = 0.6)
        }
        if (nrow(p_out) > 0L) {
          lattice::panel.points(p_out$w_h, p_out$w_v, pch = 21, cex = 1.3,
                                fill = "gray55", col = "gray40", lwd = 0.6,
                                alpha = 0.6)
        }
      }

      ## failed fits
      bad <- d[!ok, , drop = FALSE]
      if (nrow(bad) > 0L) {
        lattice::panel.points(bad$w_h, bad$w_v, pch = 4, cex = 0.9,
                              col = "gray30")
      }

      ## best-scoring candidate, if it isn't the selected one
      if (mark_best && best_idx != sel_idx) {
        lattice::panel.points(df$w_h[best_idx], df$w_v[best_idx], pch = 3,
                              cex = 1.8, lwd = 3, col = "white")
        lattice::panel.points(df$w_h[best_idx], df$w_v[best_idx], pch = 3,
                              cex = 1.8, lwd = 1.5, col = "black")
      }

      ## selected candidate: circled (white halo + black ring for contrast)
      lattice::panel.points(df$w_h[sel_idx], df$w_v[sel_idx], pch = 1,
                            cex = 3, lwd = 4.5, col = "white")
      lattice::panel.points(df$w_h[sel_idx], df$w_v[sel_idx], pch = 1,
                            cex = 3, lwd = 2.2, col = "black")
    }
  )
}

###############################################################################
## dvec page
###############################################################################

.trace_grp_norm_label <- function(method) {
  switch(as.character(method),
    "1" = "1 (tail energy: cumulative sum of squared B from each lag out to the last lag)",
    "2" = "2 (heuristic: positive tail mass fraction x (1 - negative-weight penalty))",
    as.character(method))
}

.trace_q_rule_label <- function(method, smoothed = NULL) {
  if (method == "standard_err") {
    "1-SE rule (largest q whose mean val R2 is within 1 SE of the best)"
  } else if (method == "elbow") {
    paste0("elbow of val R2 vs number of parameters",
           if (isTRUE(smoothed)) " (LOESS-smoothed curve)" else " (unsmoothed)")
  } else {
    method
  }
}

.trace_dvec_page <- function(dv, m, max_lag, max_folds_shown, beta_plot_fun) {
  qs <- dv$q_selection
  k <- length(dv$fold_init)
  show_folds <- k >= 1L && k <= max_folds_shown && !is.null(dv$fold_init)
  if (is.null(dv$fold_init) || k == 0L) {
    show_folds <- FALSE
    warning("no per-fold estimates stored (fold_init); skipping the per-fold ",
            "beta / group-norm rows. Refit with the patched hflmds.R.")
  } else if (!show_folds) {
    message("plot_hflmds_trace: ", k, " folds > max_folds_shown (",
            max_folds_shown, "); skipping per-fold beta / group-norm rows.")
  }

  ## sub-title for the whole dvec panel
  sub1 <- paste0("Group norm method: ", .trace_grp_norm_label(qs$grp_norm_method))
  sub2 <- paste0("q selection: ",
                 .trace_q_rule_label(qs$method, qs$round_1$smoothed))
  fold_word <- if (is.null(qs$datasplit)) "in-sample (no holdout)" else
    sprintf("%d fold(s), validation fraction %.3f", qs$k_folds, qs$datasplit[2])
  sub3 <- paste0("Validation scheme: ", fold_word)

  row_heights <- if (show_folds) c(0.55, 1.15, 1.15, 1.35) else c(0.55, 1.35)
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(
    length(row_heights), 1, heights = grid::unit(row_heights, "null"))))

  ## --- row 1: subtitle block ---
  grid::pushViewport(grid::viewport(layout.pos.row = 1))
  grid::grid.text(c(sub1, sub2, sub3), x = 0.01,
                  y = c(0.85, 0.5, 0.15), just = "left",
                  gp = grid::gpar(cex = 0.85, fontface = "italic"))
  grid::popViewport()

  row_i <- 2L
  if (show_folds) {
    fold_lab <- function(i) if (is.null(qs$datasplit)) "in-sample fit" else
      paste0("fold ", i)
    for (kind in c("beta", "grpnorm")) {
      vecs <- lapply(dv$fold_init, function(f) {
        if (kind == "beta") f$beta else f$grp_norms
      })
      ## one colour scale and one lag axis shared by every plot in this row,
      ## so the folds are directly comparable and a single key suffices
      zlim <- range(unlist(vecs), finite = TRUE)
      shown <- max(vapply(vecs, calculate_lag_cutoff, numeric(1),
                          m = m, max_lag = max_lag))
      pal <- beta_palette(zlim)

      grid::pushViewport(grid::viewport(layout.pos.row = row_i,
        layout = grid::grid.layout(1, k + 2,
          widths = grid::unit.c(grid::unit(0.3, "inches"),
                                grid::unit(rep(1, k), "null"),
                                grid::unit(0.9, "inches")))))
      .trace_text_in(
        if (kind == "beta") "raw B (unconstrained)" else "group norms",
        1, 1, rot = 90, gp = grid::gpar(cex = 0.75))
      for (i in seq_len(k)) {
        lab <- paste0(fold_lab(i), if (kind == "beta") ": B" else ": group norms")
        .trace_draw_in(
          beta_plot_fun(vecs[[i]], lab, m, max_lag, kind,
                        compact = TRUE, zlim = zlim, max_lag_shown = shown),
          1, i + 1L)
      }
      ## the single shared colorkey for this row
      grid::pushViewport(grid::viewport(layout.pos.row = 1,
                                        layout.pos.col = k + 2L))
      lattice::draw.colorkey(
        key = list(col = pal$cols, at = pal$at, width = 1.2, height = 0.8,
                   tick.number = 6, axis.text = list(cex = 0.7)),
        draw = TRUE)
      grid::popViewport()
      grid::popViewport()
      row_i <- row_i + 1L
    }
  }

  ## --- last row: q-selection rounds ---
  grid::pushViewport(grid::viewport(layout.pos.row = row_i,
    layout = grid::grid.layout(1, 2)))
  p1 <- .trace_q_plot(dv$round_1_qs, dv$round_1_scores, qs$round_1,
                      qs$method, "Round 1")
  .trace_draw_in(p1, 1, 1)
  if (is.null(qs$round_2)) {
    .trace_text_in(
      "No round 2 of the q search was run\n(nq2 = 0, or the round-1 q was 0).",
      1, 2, gp = grid::gpar(cex = 1.1, col = "gray30"))
  } else {
    p2 <- .trace_q_plot(dv$round_2_qs, dv$round_2_scores, qs$round_2,
                        qs$method, "Round 2")
    .trace_draw_in(p2, 1, 2)
  }
  grid::popViewport(2)
}

## scatter of q vs. mean validation R2 for one round of the q search
.trace_q_plot <- function(q, scores, sel, method, round_label) {
  r2 <- vapply(scores, function(s) s[["r2"]], numeric(1))
  df <- data.frame(q = q, r2 = r2)
  fin <- is.finite(df$r2)
  qr <- diff(range(df$q[fin]))
  cap <- if (is.finite(qr) && qr > 0) 0.012 * qr else 0.01
  sel_idx <- sel$idx

  if (method == "standard_err") {
    thr <- sel$threshold
    best_idx <- sel$best_idx
    acc <- sel$acceptable
    ylim <- range(c(df$r2[fin], thr))
    ylim <- ylim + c(-0.06, 0.06) * diff(ylim + c(0, 1e-9))
    main_lab <- paste0(round_label, " - 1-SE rule")
    lattice::xyplot(
      r2 ~ q, data = df, xlab = "q", ylab = "mean validation R2",
      main = list(label = main_lab, cex = 0.9), ylim = ylim,
      panel = function(x, y, ...) {
        ## candidates below the acceptability threshold are grayed out
        lattice::panel.points(df$q[fin & !acc], df$r2[fin & !acc], pch = 16,
                              cex = 0.8, col = "gray75")
        lattice::panel.points(df$q[fin & acc], df$r2[fin & acc], pch = 16,
                              cex = 0.8, col = "#1f4e79")
        ## one-sided (downward), boxplot-style whisker on the best candidate
        qb <- df$q[best_idx]; rb <- df$r2[best_idx]
        lty <- if (isTRUE(sel$tolerance_is_fallback)) 2 else 1
        lattice::panel.segments(qb, rb, qb, thr, col = "black", lwd = 1.6, lty = lty)
        lattice::panel.segments(qb - cap, thr, qb + cap, thr, col = "black",
                                lwd = 1.6, lty = 1)
        ## selected q circled
        lattice::panel.points(df$q[sel_idx], df$r2[sel_idx], pch = 1,
                              cex = 2.4, lwd = 2.2, col = "#c0392b")
      }
    )
  } else {
    ## the elbow is located on validation R2 vs. NUMBER OF PARAMETERS, so that
    ## is the x axis here too (the LOESS curve, if any, is a function of it)
    np <- vapply(scores, function(s) s[["np"]], numeric(1))
    df$np <- np
    fin <- is.finite(df$r2) & is.finite(df$np)
    smooth_line <- !is.null(sel$smooth) && isTRUE(sel$smoothed) &&
      any(is.finite(sel$smooth))
    main_lab <- paste0(round_label, " - elbow selection",
                       if (smooth_line) " (LOESS curve shown)" else "")
    lattice::xyplot(
      r2 ~ np, data = df,
      xlab = "mean number of nonzero B(s, t) parameters",
      ylab = "mean validation R2",
      main = list(label = main_lab, cex = 0.9),
      panel = function(x, y, ...) {
        lattice::panel.points(df$np[fin], df$r2[fin], pch = 16, cex = 0.8,
                              col = "#1f4e79")
        if (smooth_line) {
          ok <- is.finite(sel$smooth) & is.finite(df$np)
          o <- order(df$np[ok])
          lattice::panel.lines(df$np[ok][o], sel$smooth[ok][o],
                               col = "#e67e22", lwd = 2)
        }
        lattice::panel.points(df$np[sel_idx], df$r2[sel_idx], pch = 1,
                              cex = 2.4, lwd = 2.2, col = "#c0392b")
      }
    )
  }
}
