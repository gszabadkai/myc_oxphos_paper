# Runs the whole analysis from a fresh clone: verifies or fetches the downloads, runs R/ in map order and then scripts/, and lists any failure or missing output.
here <- function(...) here::here(...)
stopifnot(file.exists(here("run_all.R")))
RSCRIPT <- file.path(R.home("bin"), "Rscript")

ck <- read.table(here("data", "checksums.txt"), stringsAsFactors = FALSE,
                 col.names = c("sha256", "path"))
metabric <- here("data", "external", "menegollo_biclusters",
                 c("METABRIC_DATA.RData", "METABRIC_starting_data_final_corr_groups.Rdata"))
ext <- here(ck$path[startsWith(ck$path, "data/external/")])
missing_open <- setdiff(ext[!file.exists(ext)], metabric)
args <- if (length(missing_open)) character(0) else "--verify"
message("== downloads: ", if (length(missing_open)) paste(length(missing_open), "missing, fetching") else "all present, verifying")
if (system2(RSCRIPT, c(here("data", "fetch_external.R"), args)) != 0)
  stop("data/fetch_external.R failed; see above", call. = FALSE)

full_route <- all(file.exists(metabric))
message("== route: ", if (full_route) "full (METABRIC present)" else "checkpoint (METABRIC absent: x41 skipped, seeded)")

for (d in c(here("output", "derived", "docs"), here("output", "panels"), here("source_data")))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)

seed <- function(f) {
  from <- here("data", "checkpoints", f)
  stopifnot(file.copy(from, here("output", "derived", f), overwrite = TRUE, copy.mode = FALSE))
  message("   seeded output/derived/", f)
}
if (!full_route) seed("e41_metabric_ladder.rds")

R_ORDER <- c(
  "v04_snapshot_human_genesets", "v01_fetch_tcga_expression", "v02_fetch_tcga_genomics",
  "v05_gate_cnv_cooccurrence", "v03_build_covariate_table", "v06_score_myc_activity",
  "v07_score_mitochondrial", "v09_interaction_models",
  "v11_build_state_variable", "v12_fetch_neoadjuvant_cohorts", "v13_outcome_models",
  "v16_fetch_scanb",
  "x01_load_and_assert", "x02_score_cohorts", "x34_quadrant_configuration",
  "x39_prepare_and_gate", "x40_ladder", "x41_metabric_ladder",
  "x43_retrieve_proliferation_coefficient", "x44_contrast_test", "x45_fig4_human_panels",
  "x46_fig4_quadrant_heatmap", "x47_mutual_adjustment", "x48_separation_and_fig4g",
  "x49_signature_and_fig4g",
  "m01_load_data", "m03_deseq_results_qc", "m02a_deseq_interaction_model",
  "m08_mitoPPS_analysis",
  "m15_gsva_scoring", "m20_fgsea_percategory",
  "m32_mito_content_proxies", "m37_pathway_loading_and_technical_resolution",
  "m40_background_vs_myc_decomposition", "m42_priming_arm_and_teb_substrate",
  "m43_substrate_specificity_and_tradeoff", "m44_collapse_module_and_ownership",
  "m48_gate_model_mouse_verification", "m52_orthotopic_escape_series",
  "m54_two_timeline_verification", "m55_departure_from_myc_fade",
  "m56_window_and_chain_statistics", "m57_section3_panel_readout",
  "m58_orthotopic_tf_activity")

PANEL_ORDER <- c(
  "fig1b_ii", "fig1d", "fig1e", "fig1f", "fig1g", "fig1h", "fig1i",
  "edfig1a", "edfig1b", "edfig1c", "edfig2b", "edfig2c", "edfig2d", "edfig2e",
  "edfig2f", "edfig2g", "edfig3a", "edfig3b", "edfig3c",
  "fig3g_right", "fig3h_right", "fig3i", "edfig5d",
  "fig4e", "fig4f", "fig4g", "fig4hi", "edfig6ab", "edfig6c", "edfig6d",
  "supp_table4_coverage")

failed <- character(0)
run <- function(path) {
  message("== ", path, "  (", format(Sys.time(), "%H:%M:%S"), ")")
  if (system2(RSCRIPT, here(path)) != 0) {
    message("!! ", path, " FAILED; see the lines above")
    failed <<- c(failed, path)
  }
}
for (s in R_ORDER) {
  if (s == "x41_metabric_ladder" && !full_route) {
    message("== R/x41_metabric_ladder.R skipped (METABRIC absent); output seeded from data/checkpoints/")
    next
  }
  run(file.path("R", paste0(s, ".R")))
}

for (s in PANEL_ORDER) run(file.path("scripts", paste0(s, ".R")))

CSV <- c("fig1b_ii", "fig1d", "fig1e", "fig1f", "fig1g", "fig1h", "fig1i",
         "edfig1a", "edfig1b", "edfig1c", "edfig2b", "edfig2c", "edfig2d", "edfig2e",
         "edfig2f", "edfig2g", "edfig3a", "edfig3b", "edfig3c",
         "fig3g_right", "fig3h_right", "fig3i_left", "fig3i_right", "edfig5d",
         "fig4e", "fig4f", "fig4g", "fig4h", "fig4i", "edfig6a", "edfig6b", "edfig6c", "edfig6d",
         "supp_table4_coverage")
PDF <- setdiff(CSV, c("fig3g_right", "fig3h_right", "fig3i_left", "fig3i_right", "supp_table4_coverage"))
want <- c(here("source_data", paste0(CSV, ".csv")), here("output", "panels", paste0(PDF, ".pdf")))
stopifnot(length(CSV) == 34L, length(PDF) == 29L)
absent <- want[!file.exists(want)]
message("== ", if (full_route) "full route" else "checkpoint route", ": ",
        sum(file.exists(want[seq_along(CSV)])), " of ", length(CSV), " source_data CSVs, ",
        sum(file.exists(want[-seq_along(CSV)])), " of ", length(PDF), " panel PDFs")
if (length(failed)) message("!! scripts that failed:\n   ", paste(failed, collapse = "\n   "))
if (length(absent)) message("!! expected outputs missing:\n   ",
                            paste(sub(paste0(here(), "/"), "", absent, fixed = TRUE), collapse = "\n   "))
if (length(failed) || length(absent)) quit(status = 1)
