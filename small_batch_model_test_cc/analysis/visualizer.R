tryCatch({setwd("./small_batch_model_test_cc/analysis")}, error = function(e) {}) ## nolint\

source("../../model code/hflmds_trace.R")
library(stringr)
library(leaflet)

## all new results
all_res_files <- list.files("../results/raw/")
all_res_gc <- unname(sapply(all_res_files, function(f_) {
  str_remove_all(str_remove_all(rev(str_split(f_, "_")[[1]])[1], "grid"), ".rda") ## nolint
}))

## get a list of all gridcodes that have been fully tested in micro study
old_uc_inf_gc <- all_res_gc[sapply(all_res_files, function(f_) str_detect(f_, "oldest_model_uncentered_inf_"))] ## nolint
old_c_inf_gc <- all_res_gc[sapply(all_res_files, function(f_) str_detect(f_, "oldest_model_centered_inf_"))]    ## nolint
new_uc_inf_gc <- all_res_gc[sapply(all_res_files, function(f_) str_detect(f_, "newest_model_uncentered_inf_"))] ## nolint
new_c_inf_gc <- all_res_gc[sapply(all_res_files, function(f_) str_detect(f_, "newest_model_centered_inf_"))]    ## nolint
inf_avail <- intersect(intersect(intersect(old_uc_inf_gc, old_c_inf_gc), new_uc_inf_gc), new_c_inf_gc)          ## nolint

old_uc_pred_gc <- all_res_gc[sapply(all_res_files, function(f_) str_detect(f_, "oldest_model_uncentered_pred_"))] ## nolint
old_c_pred_gc <- all_res_gc[sapply(all_res_files, function(f_) str_detect(f_, "oldest_model_centered_pred_"))]    ## nolint
new_uc_pred_gc <- all_res_gc[sapply(all_res_files, function(f_) str_detect(f_, "newest_model_uncentered_pred_"))] ## nolint
new_c_pred_gc <- all_res_gc[sapply(all_res_files, function(f_) str_detect(f_, "newest_model_centered_pred_"))]    ## nolint
pred_avail <- intersect(intersect(intersect(old_uc_pred_gc, old_c_pred_gc), new_uc_pred_gc), new_c_pred_gc)       ## nolint

avail_from_micro <- intersect(inf_avail, pred_avail)

## ensure that we have results from penultimate run for all of these models
prev_res_dir <- "../../results (penultimate full run)/"
all_prev_files <- list.files(prev_res_dir)
avail_from_prev <- c()
for (g in avail_from_micro) {
  prev_inf_uc <- paste0("inf_model_uncentered_grid", g, ".rda") %in% all_prev_files     ## nolint
  prev_pred_uc <- paste0("pred_model_uncentered_grid", g, ".rda") %in% all_prev_files   ## nolint
  prev_inf_c <- paste0("inf_model_centered_grid", g, ".rda") %in% all_prev_files        ## nolint
  prev_pred_c <- paste0("pred_model_centered_grid", g, ".rda") %in% all_prev_files      ## nolint
  if (prev_inf_uc && prev_pred_uc && prev_inf_c && prev_pred_c) {
    avail_from_prev <- c(avail_from_prev, g)
  }
}

## get list of all useable catchments
avail <- intersect(avail_from_micro, avail_from_prev)

if (length(avail) == 0L) {
  stop("No catchment has all micro-study and previous-run results available.")
}
message(length(avail), " catchments have all required results.")

###############################################################################
## Interactive micro-study explorer (shiny + leaflet)
##
## Map colour layers (red = bad, green = good, grey = median; grey = 0 for the
## two difference layers):
##   new / old model x inferential / predictive KGE,
##   new - old predictive KGE, new - previous-run predictive KGE.
## Clicking a catchment opens a popup with the three beta surfaces (new, old,
## previous run) side by side, titled by gridcode / centering / testing mode and
## subtitled by the KGE of all three regimes. Inside the popup you can toggle
## between all four centering x testing-mode combinations.
##
## Run:   source("visualizer.R");  shiny::runApp(app)
##   or   shiny::runApp("visualizer.R")
###############################################################################

library(shiny)
library(sf)
library(grid)

## ---------------------------------------------------------------------------
## configuration -- EDIT THESE
## ---------------------------------------------------------------------------
MICRO_DIR     <- "../results/raw/"
PREV_DIR      <- prev_res_dir
CACHE_FILE    <- "../results/score_table_cache_v2.rds"  # KGE table (loading every
REBUILD_CACHE <- FALSE                                  # .rda is slow; TRUE = redo)

## Catchment locations: ./map_data.rds, a data frame with gridcode, latitude and
## longitude (one point per catchment, drawn as a circle marker). A .csv with
## the same columns, or an sf file (.gpkg/.shp/.geojson/.rds), also works.
GEOM <- list(
  file    = "./map_data.rds",
  layer   = NULL,          # only for multi-layer files such as .gpkg
  id_col  = "gridcode",
  lon_col = "longitude",   # used when the file is a plain table
  lat_col = "latitude"
)

REGIMES      <- c("new", "old", "prev")
REGIME_NAMES <- c(new = "New model", old = "Old model",
                  prev = "Previous full-run model")

## ---------------------------------------------------------------------------
## reading model files
## ---------------------------------------------------------------------------
model_path <- function(regime, centered, mode, g) {
  cen <- if (centered) "centered" else "uncentered"
  switch(regime,
    new  = file.path(MICRO_DIR, sprintf("newest_model_%s_%s_grid%s.rda", cen, mode, g)),
    old  = file.path(MICRO_DIR, sprintf("oldest_model_%s_%s_grid%s.rda", cen, mode, g)),
    prev = file.path(PREV_DIR,  sprintf("%s_model_%s_grid%s.rda", mode, cen, g)),
    stop("unknown regime: ", regime)
  )
}

## every model file stores one object (`model`); take it whatever it is called
load_model <- function(path) {
  e <- new.env()
  nm <- load(path, envir = e)
  if ("model" %in% nm) e[["model"]] else e[[nm[1L]]]
}

## first element as a number; NULL / missing / non-numeric -> NA
num1 <- function(expr) {
  v <- tryCatch(suppressWarnings(as.numeric(expr)), error = function(e) NA_real_)
  if (length(v) < 1L) NA_real_ else v[1L]
}

## last-resort search for KGE-like fields in models whose layout differs from
## the current hflmds() return value (e.g. a previous-run version). Looks at
## most two levels deep and never inside all_model_fits.
find_kge_fields <- function(obj, path = "model", depth = 0L) {
  out <- list()
  if (!is.list(obj) || depth > 2L) return(out)
  for (nm in names(obj)) {
    if (is.null(nm) || !nzchar(nm) || nm == "all_model_fits") next
    el <- obj[[nm]]
    p <- paste0(path, "$", nm)
    if (grepl("kge", nm, ignore.case = TRUE) && is.numeric(el) && length(el) >= 1L) {
      out[[p]] <- as.numeric(el)[1L]
    } else if (is.list(el)) {
      out <- c(out, find_kge_fields(el, p, depth + 1L))
    }
  }
  out
}

FALLBACK_NOTED <- new.env()
extract_scores <- function(model, regime = "?") {
  sc <- data.frame(
    kge_raw   = num1(model$raw_scores$kge),         # beta-only, raw data
    kge_synth = num1(model$synthetic_scores$kge),   # centered fits only
    kge_anom  = num1(model$anom_only_scores$kge),   # centered fits only
    ars       = num1(model$pred_ars)
  )
  if (!is.finite(sc$kge_raw)) {
    f <- find_kge_fields(model)
    f <- f[!grepl("anom|synth", names(f), ignore.case = TRUE)]
    if (length(f) > 0L) {
      sc$kge_raw <- f[[1L]]
      if (is.null(FALLBACK_NOTED[[regime]])) {
        message("regime '", regime, "': no model$raw_scores$kge; using ", names(f)[1L],
                " instead (candidates: ", paste(names(f), collapse = ", "), ")")
        FALLBACK_NOTED[[regime]] <- TRUE
      }
    }
  }
  sc
}

NO_SCORES <- data.frame(kge_raw = NA_real_, kge_synth = NA_real_,
                        kge_anom = NA_real_, ars = NA_real_)

LOAD_ERRORS <- new.env()

## KGE of every (catchment, regime, centering, mode); one model in memory at a time
build_score_table <- function(gcs) {
  combos <- expand.grid(regime = REGIMES, centered = c(FALSE, TRUE),
                        mode = c("inf", "pred"), KEEP.OUT.ATTRS = FALSE,
                        stringsAsFactors = FALSE)
  out <- vector("list", length(gcs) * nrow(combos))
  k <- 0L
  for (gi in seq_along(gcs)) {
    if (gi %% 10L == 1L) {
      message(sprintf("reading scores: catchment %d of %d", gi, length(gcs)))
      gc(verbose = FALSE)
    }
    for (ci in seq_len(nrow(combos))) {
      k <- k + 1L
      cb <- combos[ci, ]
      sc <- tryCatch(
        extract_scores(load_model(model_path(cb$regime, cb$centered, cb$mode, gcs[gi])),
                       cb$regime),
        error = function(e) {
          if (is.null(LOAD_ERRORS[[cb$regime]])) LOAD_ERRORS[[cb$regime]] <- conditionMessage(e)
          NO_SCORES
        }
      )
      out[[k]] <- cbind(gridcode = gcs[gi], cb, sc, stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, out)
}

SC <- NULL
if (!REBUILD_CACHE && file.exists(CACHE_FILE)) {
  SC <- readRDS(CACHE_FILE)
  if (!setequal(unique(SC$gridcode), avail)) SC <- NULL   # stale cache
}
if (is.null(SC)) {
  SC <- build_score_table(avail)
  dir.create(dirname(CACHE_FILE), showWarnings = FALSE, recursive = TRUE)
  saveRDS(SC, CACHE_FILE)
}
message(sprintf("%d of %d (catchment, regime, centering, mode) combinations have no readable raw KGE.",
                sum(!is.finite(SC$kge_raw)), nrow(SC)))
local({
  bad <- SC[!is.finite(SC$kge_raw), ]
  if (nrow(bad) > 0L) {
    message("missing raw KGE by regime / centering / mode:")
    print(table(regime = bad$regime, centered = bad$centered, mode = bad$mode))
    for (r in unique(bad$regime)) {
      b1 <- bad[bad$regime == r, ][1L, ]
      f <- model_path(r, b1$centered, b1$mode, b1$gridcode)
      message("-- regime '", r, "', e.g. ", f)
      if (!is.null(LOAD_ERRORS[[r]])) message("   load/extract error: ", LOAD_ERRORS[[r]])
      mod <- tryCatch(load_model(f), error = function(e) NULL)
      if (!is.null(mod)) {
        message("   top-level fields: ", paste(names(mod), collapse = ", "))
        message("   raw_scores fields: ", paste(names(mod$raw_scores), collapse = ", "))
      }
    }
    message("If a regime's scores live somewhere else, edit extract_scores(); ",
            "then set REBUILD_CACHE <- TRUE once.")
  }
})

## named vector gridcode -> KGE for one (regime, mode, centering, variant)
get_scores <- function(regime, mode, centered, variant = "raw") {
  d <- SC[SC$regime == regime & SC$mode == mode & SC$centered == centered, ]
  col <- if (centered) {
    c(raw = "kge_raw", synthetic = "kge_synth", anomaly = "kge_anom")[[variant]]
  } else "kge_raw"
  stats::setNames(d[[col]], d$gridcode)
}

## ---------------------------------------------------------------------------
## geometry
## ---------------------------------------------------------------------------
## gridcodes as the strings used in the result file names (no "1e+05" surprises)
id_string <- function(x) {
  if (is.numeric(x)) trimws(format(x, scientific = FALSE, trim = TRUE)) else as.character(x)
}

load_geometry <- function(gcs) {
  if (!file.exists(GEOM$file)) {
    stop("Catchment geometry file not found: ", normalizePath(GEOM$file, mustWork = FALSE),
         "\nEdit GEOM at the top of the app section of this script.")
  }
  ext <- tolower(tools::file_ext(GEOM$file))
  g <- if (ext == "rds") {
    readRDS(GEOM$file)
  } else if (ext == "csv") {
    utils::read.csv(GEOM$file, stringsAsFactors = FALSE)
  } else if (is.null(GEOM$layer)) {
    sf::st_read(GEOM$file, quiet = TRUE)
  } else {
    sf::st_read(GEOM$file, layer = GEOM$layer, quiet = TRUE)
  }
  if (!GEOM$id_col %in% names(g)) {
    stop("geometry has no column '", GEOM$id_col, "'; columns are: ",
         paste(names(g), collapse = ", "))
  }
  if (!inherits(g, "sf")) {                      # plain table of points
    need <- c(GEOM$lon_col, GEOM$lat_col)
    if (!all(need %in% names(g))) {
      stop("point table needs columns ", paste(need, collapse = " and "),
           "; columns are: ", paste(names(g), collapse = ", "))
    }
    g <- g[stats::complete.cases(g[, need]), ]
    g <- sf::st_as_sf(g, coords = need, crs = 4326, remove = FALSE)
  }
  ids <- id_string(g[[GEOM$id_col]])
  g <- sf::st_transform(sf::st_zm(g, drop = TRUE), 4326)
  keep <- !duplicated(ids) & ids %in% gcs
  g <- g[keep, ]
  g$gridcode <- ids[keep]
  missing_geom <- setdiff(gcs, g$gridcode)
  if (length(missing_geom) > 0L) {
    warning(length(missing_geom), " usable catchments have no location and ",
            "will not appear on the map: ",
            paste(utils::head(missing_geom, 10L), collapse = ", "),
            if (length(missing_geom) > 10L) ", ...")
  }
  if (nrow(g) == 0L) stop("no overlap between geometry ids and available gridcodes")
  g
}

GEO <- load_geometry(avail)
GEO_IDS <- GEO$gridcode
IS_POINT <- all(as.character(sf::st_geometry_type(GEO)) %in% c("POINT", "MULTIPOINT"))
GEO_BBOX <- unname(sf::st_bbox(GEO))     # xmin, ymin, xmax, ymax

## ---------------------------------------------------------------------------
## map layers
## ---------------------------------------------------------------------------
##   a (and b): c(regime, mode); value = score(a), or score(a) - score(b)
LAYERS <- list(
  new_inf  = list(label = "New model: inferential KGE",
                  a = c("new", "inf"), b = NULL),
  new_pred = list(label = "New model: predictive KGE",
                  a = c("new", "pred"), b = NULL),
  old_inf  = list(label = "Old model: inferential KGE",
                  a = c("old", "inf"), b = NULL),
  old_pred = list(label = "Old model: predictive KGE",
                  a = c("old", "pred"), b = NULL),
  d_old    = list(label = "Predictive KGE: new - old",
                  a = c("new", "pred"), b = c("old", "pred")),
  d_prev   = list(label = "Predictive KGE: new - previous run",
                  a = c("new", "pred"), b = c("prev", "pred"))
)
LAYER_CHOICES <- stats::setNames(names(LAYERS),
                                 vapply(LAYERS, function(l) l$label, character(1)))
VARIANTS <- c("raw (raw_scores)" = "raw",
              "synthetic (anomalies + training climatology)" = "synthetic",
              "anomaly-only" = "anomaly")

PALETTES <- list(
  rg  = c("#B2182B", "#BDBDBD", "#1A9850"),   # red - grey - green
  cvd = c("#8C510A", "#BDBDBD", "#01665E")    # brown - grey - teal
)

## ---------------------------------------------------------------------------
## popup figure: three beta surfaces side by side
## ---------------------------------------------------------------------------
get_beta <- function(regime, centered, mode, g, m = 364, max_lag = 150) {
  f <- model_path(regime, centered, mode, g)
  if (!file.exists(f)) return(NULL)
  b <- tryCatch(as.numeric(load_model(f)$pred_beta), error = function(e) NULL)
  if (is.null(b) || length(b) != (m + 1L) * max_lag) return(NULL)
  b
}

fmt_kge <- function(x) ifelse(is.finite(x), sprintf("%.2f", x), "NA")

draw_beta_triplet <- function(g, centered, mode, betas) {
  cen_txt  <- if (centered) "centered" else "uncentered"
  mode_txt <- if (mode == "inf") "inferential" else "predictive"
  d <- SC[SC$gridcode == g & SC$centered == centered & SC$mode == mode, ]
  d <- d[match(REGIMES, d$regime), ]

  kge_line <- function(col, tag) {
    paste0(tag, ": ", paste(sprintf("%s %s", c("new", "old", "previous"),
                                    fmt_kge(d[[col]])), collapse = "  |  "))
  }
  sub <- kge_line("kge_raw", "KGE (raw)")
  if (centered) {
    sub <- c(sub, kge_line("kge_synth", "KGE (synthetic)"),
             kge_line("kge_anom", "KGE (anomaly-only)"))
  }

  ## Header text is drawn on the full device; the three beta surfaces then share
  ## the area underneath it, one third of the width each. Lattice objects are
  ## placed with print(position = ...), which is the standard way to put several
  ## lattice plots on one page (each print gets its own x-range, so they cannot
  ## sit on top of each other).
  hdr_lines <- 2 + 1.1 * length(sub)
  grid::grid.newpage()
  grid::grid.text(sprintf("Gridcode %s  |  %s  |  %s", g, cen_txt, mode_txt),
                  y = grid::unit(1, "npc") - grid::unit(0.5, "lines"),
                  just = "top", gp = grid::gpar(fontface = "bold", cex = 1.2))
  grid::grid.text(paste(sub, collapse = "\n"),
                  y = grid::unit(1, "npc") - grid::unit(2, "lines"),
                  just = "top", gp = grid::gpar(cex = 0.95))

  grid::pushViewport(grid::viewport(
    x = 0, y = 0, width = 1,
    height = grid::unit(1, "npc") - grid::unit(hdr_lines, "lines"),
    just = c("left", "bottom")))
  n_reg <- length(REGIMES)
  for (i in seq_len(n_reg)) {
    x0 <- (i - 1) / n_reg
    x1 <- i / n_reg
    p <- if (is.null(betas[[REGIMES[i]]])) NULL else tryCatch(
      plot_beta_lp(bvec = betas[[REGIMES[i]]], title = REGIME_NAMES[[REGIMES[i]]]),
      error = function(e) NULL)
    if (is.null(p)) {
      grid::pushViewport(grid::viewport(x = (x0 + x1) / 2, width = 1 / n_reg))
      grid::grid.text(paste0(REGIME_NAMES[[REGIMES[i]]], "\n(beta not available)"))
      grid::popViewport()
    } else {
      print(p, position = c(x0, 0, x1, 1), newpage = FALSE, more = (i < n_reg))
    }
  }
  grid::upViewport(0)
  invisible(NULL)
}

## ---------------------------------------------------------------------------
## app
## ---------------------------------------------------------------------------
ui <- shiny::fluidPage(
  shiny::titlePanel("HFLMDS micro-study explorer"),
  shiny::sidebarLayout(
    shiny::sidebarPanel(
      width = 3,
      shiny::radioButtons("layer", "Colour catchments by", choices = LAYER_CHOICES,
                          selected = "new_pred"),
      shiny::radioButtons("centering", "Models shown on the map",
                          c("Uncentered" = "uncentered", "Centered" = "centered"),
                          inline = TRUE),
      shiny::conditionalPanel(
        "input.centering == 'centered'",
        shiny::selectInput("variant", "KGE reported for centered models", VARIANTS,
                           selected = "raw")),
      shiny::sliderInput("clip", "Colour range spans the middle (%) of catchments",
                         min = 50, max = 100, value = 90, step = 5),
      shiny::checkboxInput("cvd", "Colour-blind-safe palette (brown-grey-teal)", FALSE),
      shiny::helpText("Values outside the colour range are clipped to its ends. ",
                      "Click a catchment for its beta surfaces.")
    ),
    shiny::mainPanel(width = 9, leaflet::leafletOutput("map", height = "85vh"))
  )
)

server <- function(input, output, session) {
  rv <- shiny::reactiveValues(gc = NULL, map_ready = FALSE)

  ## ---- map ----------------------------------------------------------------
  output$map <- leaflet::renderLeaflet({
    leaflet::leaflet() %>%
      leaflet::addTiles() %>%
      leaflet::fitBounds(GEO_BBOX[1], GEO_BBOX[2], GEO_BBOX[3], GEO_BBOX[4])
  })
  shiny::observeEvent(input$map_bounds, rv$map_ready <- TRUE, once = TRUE)

  ## value, clipped value and colour of every catchment for the active layer
  layer_df <- shiny::reactive({
    lay <- LAYERS[[input$layer]]
    cen <- identical(input$centering, "centered")
    variant <- if (is.null(input$variant)) "raw" else input$variant
    v <- get_scores(lay$a[1], lay$a[2], cen, variant)[GEO_IDS]
    if (!is.null(lay$b)) {
      v <- v - get_scores(lay$b[1], lay$b[2], cen, variant)[GEO_IDS]
    }
    v <- unname(as.numeric(v))
    v[!is.finite(v)] <- NA_real_

    fin <- v[is.finite(v)]
    ctr <- if (!is.null(lay$b)) 0 else if (length(fin)) stats::median(fin) else 0
    half <- NA_real_
    if (length(fin)) {
      p <- (1 - input$clip / 100) / 2
      half <- max(abs(stats::quantile(fin, c(p, 1 - p), names = FALSE) - ctr))
      if (!is.finite(half) || half <= 0) half <- max(abs(fin - ctr))
    }
    if (!is.finite(half) || half <= 0) half <- 1
    lo <- ctr - half
    hi <- ctr + half

    cols <- PALETTES[[if (isTRUE(input$cvd)) "cvd" else "rg"]]
    pal <- leaflet::colorNumeric(grDevices::colorRampPalette(cols)(101),
                                 domain = c(lo, hi), na.color = "#FFFFFF")
    vc <- pmin(pmax(v, lo), hi)
    list(v = v, fill = pal(vc), pal = pal, lo = lo, hi = hi, ctr = ctr,
         label = lay$label, is_diff = !is.null(lay$b))
  })

  shiny::observe({
    shiny::req(rv$map_ready)
    df <- layer_df()
    if (all(is.na(df$v))) {
      shiny::showNotification("No finite scores for this layer / centering / KGE variant.",
                              type = "warning")
    }
    lab <- sprintf("%s: %s", GEO_IDS,
                   ifelse(is.na(df$v), "no score", formatC(df$v, format = "f", digits = 2)))

    proxy <- leaflet::leafletProxy("map") %>%
      leaflet::clearShapes() %>% leaflet::clearMarkers() %>% leaflet::clearControls()
    if (IS_POINT) {
      proxy <- proxy %>% leaflet::addCircleMarkers(
        data = GEO, layerId = GEO_IDS, radius = 6, stroke = TRUE, color = "#333333",
        weight = 1, fillColor = df$fill, fillOpacity = 0.9, label = lab)
    } else {
      proxy <- proxy %>% leaflet::addPolygons(
        data = GEO, layerId = GEO_IDS, color = "#333333", weight = 1,
        fillColor = df$fill, fillOpacity = 0.85, label = lab,
        highlightOptions = leaflet::highlightOptions(weight = 3, color = "#000000",
                                                     bringToFront = TRUE))
    }
    proxy %>% leaflet::addLegend(
      position = "bottomright", pal = df$pal,
      values = c(df$lo, df$hi, if (anyNA(df$v)) NA_real_),
      na.label = "no score", opacity = 0.9,
      title = paste0(df$label, "<br><small>grey = ",
                     if (df$is_diff) "0" else "median", "; clipped at ends</small>"))
  })

  ## ---- popup --------------------------------------------------------------
  open_popup <- function(g) {
    if (is.null(g)) return(invisible(NULL))
    rv$gc <- as.character(g)
    lay <- LAYERS[[shiny::isolate(input$layer)]]
    shiny::showModal(shiny::modalDialog(
      title = paste("Catchment", g), size = "l", easyClose = TRUE,
      footer = shiny::modalButton("Close"),
      shiny::fluidRow(
        shiny::column(6, shiny::radioButtons(
          "pop_cen", "Centering",
          c("Uncentered" = "uncentered", "Centered" = "centered"),
          selected = shiny::isolate(input$centering), inline = TRUE)),
        shiny::column(6, shiny::radioButtons(
          "pop_mode", "Testing mode",
          c("Inferential" = "inf", "Predictive" = "pred"),
          selected = lay$a[2], inline = TRUE))
      ),
      shiny::plotOutput("beta_plot", height = "440px"),
      shiny::h5("Raw KGE, all four combinations"),
      shiny::tableOutput("kge_table")
    ))
  }
  shiny::observeEvent(input$map_shape_click, open_popup(input$map_shape_click$id))
  shiny::observeEvent(input$map_marker_click, open_popup(input$map_marker_click$id))

  betas <- shiny::reactive({
    g <- rv$gc
    shiny::req(g, input$pop_cen, input$pop_mode)
    cen <- identical(input$pop_cen, "centered")
    shiny::withProgress(message = paste("Loading models for", g), value = 0, {
      out <- list()
      for (r in REGIMES) {
        out[[r]] <- get_beta(r, cen, input$pop_mode, g)
        shiny::incProgress(1 / length(REGIMES))
      }
      out
    })
  })

  output$beta_plot <- shiny::renderPlot({
    shiny::req(rv$gc, input$pop_cen, input$pop_mode)
    draw_beta_triplet(rv$gc, identical(input$pop_cen, "centered"),
                      input$pop_mode, betas())
  })

  output$kge_table <- shiny::renderTable({
    shiny::req(rv$gc)
    d <- SC[SC$gridcode == rv$gc, ]
    cell <- function(r, cen, mode) {
      x <- d$kge_raw[d$regime == r & d$centered == cen & d$mode == mode]
      fmt_kge(if (length(x)) x[1] else NA_real_)
    }
    tab <- t(vapply(REGIMES, function(r) {
      c(cell(r, FALSE, "inf"), cell(r, FALSE, "pred"),
        cell(r, TRUE, "inf"), cell(r, TRUE, "pred"))
    }, character(4)))
    dimnames(tab) <- list(unname(REGIME_NAMES[REGIMES]),
                          c("uncentered / inferential", "uncentered / predictive",
                            "centered / inferential", "centered / predictive"))
    tab
  }, rownames = TRUE)
}

app <- shiny::shinyApp(ui, server)
app
