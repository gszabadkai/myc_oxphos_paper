# Writes interaction_results.rds: the five unshrunken contrasts of the interaction model.
source(here::here("R", "helpers", "m00_setup_packages.R"))

dds_int <- readRDS(here("output", "derived", "dds_int.rds"))

dds_int <- DESeq(dds_int)

myc_6W_raw <- results(dds_int, 
                      name = "myc_status_pos_vs_neg", 
                      filterFun = ihw)

timepoint_neg_raw <- results(dds_int, 
                              name = "timepoint_12W_vs_6W", 
                              filterFun = ihw)

myc_12W_raw <- results(dds_int, 
                        contrast = list(c("myc_status_pos_vs_neg", 
                                         "timepoint12W.myc_statuspos")), 
                        filterFun = ihw)

timepoint_pos_raw <- results(dds_int, 
                              contrast = list(c("timepoint_12W_vs_6W", 
                                               "timepoint12W.myc_statuspos")), 
                              filterFun = ihw)

interaction_raw <- results(dds_int, 
                           name = "timepoint12W.myc_statuspos", 
                           filterFun = ihw)

interaction_results <- list(
  myc_6W_raw = myc_6W_raw,
  myc_12W_raw = myc_12W_raw,
  timepoint_neg_raw = timepoint_neg_raw,
  timepoint_pos_raw = timepoint_pos_raw,
  interaction_raw = interaction_raw
)

saveRDS(interaction_results, here("output", "derived", "interaction_results.rds"))
