setwd("./small_batch_model_test_cc")
library(stringr)

extract_gc <- function(fn) {
  str_remove_all(fn, "[^\\d]")
}

data_avail_rain <- as.numeric(sapply(list.files("./data", pattern = "rain"), extract_gc))         ## nolint
data_avail_sflow <- as.numeric(sapply(list.files("./data", pattern = "streamflow"), extract_gc))  ## nolint

load("gc_index.rda")
stopifnot(
  all(
    sapply(gc_index, function(gc_) {
      (gc_ %in% as.character(data_avail_rain)) && (gc_ %in% as.character(data_avail_sflow))       ## nolint
    })
  )
)
