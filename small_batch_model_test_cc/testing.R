
if (FALSE) {
  ## only relevant for local runs; guard with FALSE
  setwd("./small_batch_model_test_cc")
  source("../model code/hflmds.R")
} else {
  source("../model code/hflmds.R")
}

load("./gc_index.rda")
if (!dir.exists("./results/")) {
  dir.create("./results/")
}

args <- commandArgs(trailingOnly = TRUE)
index_ <- as.integer(args[1])

if (length(args) != 1L ||
      is.na(index_) ||
      index_ < 1L) {
  stop("Invalid catchment index.")
}

## convert single index into all index-relevant params
grid_index_block_size <- 4
grid <- gc_index[((index_ - 1) %/% grid_index_block_size) + 1]

deseasonalize <- ((index_ - 1) %% 2) == 1
ctring_string <- if (deseasonalize) "centered" else ("uncentered")
testingmode <- if (((index_ - 1) %/% 2) %% 2) "predictive" else "inferential"
mode_string <- if (testingmode == "predictive") "pred" else "inf"


## load and flatten data vectors
x <- readRDS(paste0("./data/grid", grid, "_rain.rds"))
x <- as.vector(t(x))
y <- readRDS(paste0("./data/grid", grid, "_streamflow.rds"))
y <- as.vector(t(y))

t0 <- Sys.time()

## run and save the model using newest sets of params
model <- hflmds(
  x = x,
  y = y,
  center = deseasonalize,
  verbose = TRUE,
  ar_lim_stat = 0.05,
  ar_lim_practical = 0.15,
  max_ar_to_check = 3,
  mode = testingmode,
  n_grid = 9,
  n_gp = 30,
  w_h_range = c(-20, 30),
  w_v_range = c(-20, 30),
  hp_datasplit = c(0.875, 0.125),
  d_v_diff = 2,
  k_folds_hp = 8,
  use_hp_prior = TRUE,
  nq1 = 250,
  nq2 = 0,
  q_range = c(0, 1),
  k_folds_dvec = 8,
  grp_norm_method = 2,
  dvec_datasplit = c(0.875, 0.125),
  dvec_selection_method = "standard_err",
  m = 364,
  max_lag = 150,
  remove_na_rows = TRUE
)

save(model, file = paste0("./results/newest_model_", ctring_string, "_", mode_string, "_grid", grid, ".rda"))    ## nolint
tc <- Sys.time()
cat("\n\n ##################################################\n",
    paste0("Finished fitting new,", ctring_string, ",
           ", testingmode, ", model to catchment", grid,
           ". Total time elapsed:", difftime(tc, t0, units = "hours")),
    "\n##################################################\n\n")


## run and save the model using the original methodology (for the most part)
model <- hflmds(
  x = x,
  y = y,
  center = deseasonalize,
  verbose = TRUE,
  ar_lim_stat = 0.05,
  ar_lim_practical = 0.15,
  max_ar_to_check = 3,
  mode = testingmode,
  n_grid = 9,
  n_gp = 30,
  w_h_range = c(-20, 30),
  w_v_range = c(-20, 30),
  hp_datasplit = c(0.75, 0.25),
  d_v_diff = 1,
  k_folds_hp = 1,
  use_hp_prior = FALSE,
  nq1 = 100,
  nq2 = 400,
  q_range = c(0, 1),
  k_folds_dvec = 1,
  grp_norm_method = 1,
  dvec_datasplit = NULL,
  dvec_selection_method = "elbow",
  m = 364,
  max_lag = 150,
  remove_na_rows = TRUE
)

save(model, file = paste0("./results/oldest_model_", ctring_string, "_", mode_string, "_grid", grid, ".rda"))    ## nolint

tc <- Sys.time()
cat("\n\n ##################################################\n",
    paste0("Finished fitting old,", ctring_string, ",
           ", testingmode, ", model to catchment", grid,
           ". Total time elapsed:", difftime(tc, t0, units = "hours")),
    "\n##################################################\n\n")