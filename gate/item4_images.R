# Step 4, item 4: each R-drawn panel's PDF against its archived export (inventory row,
# `output file`), rasterised at the same resolution with magick (Ghostscript). Also the
# same panel drawn from the archived inputs (sandbox arch_inputs), to tell data from
# drawing. Writes docs/gate/images.csv and docs/gate/images/<panel>.png.
# Step 6a, the container run: GATE_REF_PANELS=<folder> compares the PDFs of GATE_NEW_PANELS
# (default output/panels) with that folder's, panel by panel, in place of the archived
# exports and without the archived-input render; writes GATE_OUT, and the side-by-sides to
# GATE_SCRATCH/images.
# Since 2026-11-27 the Fig. 4 panels carry the manuscript's letters (gate/panel_names.R): a
# folder of panels written before then is read under the old names.
source("/Users/gs/code/myc_oxphos_paper/output/gate/raster_lib.R")
ROOT <- "/Users/gs/code/myc_oxphos_paper"
setwd(ROOT)
source(file.path(ROOT, "gate", "panel_names.R"))
A <- "/Users/gs/work/myc_consolidation/archive"
M <- file.path(A, "myc_mouse/outputs/natmetab")
X <- file.path(A, "myc_human_exploratory/outputs/figures")
SBX <- file.path(ROOT, "output/gate/sbx")
GATE_DIR <- Sys.getenv("GATE_DIR", "docs/gate")             # step 5: docs/gate_step5
GATE_SCRATCH <- Sys.getenv("GATE_SCRATCH", "output/gate")   # step 5: output/step5/gate5
REF_MODE <- nzchar(Sys.getenv("GATE_REF_PANELS"))
REF_P <- Sys.getenv("GATE_REF_PANELS")
NEW_P <- Sys.getenv("GATE_NEW_PANELS", "output/panels")
P <- tibble::tribble(
  ~panel, ~file, ~class, ~archived,
  "1b (ii)", "fig1b_ii", "Prism (R export)", file.path(M, "Fig1/Fig1b_myc_transcript.pdf"),
  "1d", "fig1d", "R", file.path(M, "Fig1/Fig1d_mito_content.pdf"),
  "1e", "fig1e", "R", file.path(M, "Fig1/Fig1e_myc_reallocation.pdf"),
  "1f", "fig1f", "R", file.path(M, "Fig1/Fig1f_window_reallocation.pdf"),
  "1g", "fig1g", "R", file.path(M, "Fig1/Fig1g_bcl2_heatmap.pdf"),
  "1h", "fig1h", "R", file.path(M, "Fig1/Fig1h_bcl2_fade.pdf"),
  "1i", "fig1i", "R", file.path(M, "Fig1/Fig1i_coupling.pdf"),
  "ED1a", "edfig1a", "R", file.path(M, "EDFig1/EDFig1a_myc_network.pdf"),
  "ED1b", "edfig1b", "R", file.path(M, "EDFig1/EDFig1b_myc_effect_rescaled.pdf"),
  "ED1c", "edfig1c", "R", file.path(M, "EDFig1/EDFig1c_nes_by_programme.pdf"),
  "ED2b", "edfig2b", "R", file.path(M, "EDFig2/EDFig2b_geneset_library.pdf"),
  "ED2c", "edfig2c", "R", file.path(M, "EDFig2/EDFig2c_pathway_axis.pdf"),
  "ED2d", "edfig2d", "R", file.path(M, "EDFig2/EDFig2e_myc_reallocation_ages.pdf"),
  "ED2e", "edfig2e", "R", file.path(M, "EDFig2/EDFig2d_window_independent.pdf"),
  "ED2f", "edfig2f", "R", file.path(M, "EDFig2/EDFig2f_reallocation_ranked.pdf"),
  "ED2g", "edfig2g", "R", file.path(M, "EDFig2/EDFig2g_reallocation_window_ranked.pdf"),
  "ED3a", "edfig3a", "R", file.path(M, "EDFig3/EDFig3a_fade_downstream.pdf"),
  "ED3b", "edfig3b", "R", file.path(M, "EDFig3/EDFig3b_ratio_expected.pdf"),
  "ED3c", "edfig3c", "R", file.path(M, "EDFig3/EDFig3c_puma_regulators.pdf"),
  "ED5d", "edfig5d", "R", file.path(M, "EDFig5/EDFig5d_invasion_genes.pdf"),
  "4e", "fig4e", "R", file.path(X, "E50_bcl2_family_heatmap_reference_score.pdf"),
  "4f", "fig4f", "R", file.path(X, "E52_puma_bclxl_against_priority_26mm.pdf"),
  "4g", "fig4g", "R", file.path(X, "E54_myc_coamplification_odds_ratios.pdf"),
  "4h", "fig4h", "R", file.path(X, "E57_pcr_forest.pdf"),
  "4i", "fig4i", "R", file.path(X, "E57_metabric_survival_forest.pdf"),
  "ED6a", "edfig6a", "R", file.path(X, "E53_score_correlations_half_width.pdf"),
  "ED6b", "edfig6b", "R", file.path(X, "E53_bcl2l1_against_bbc3_half_width.pdf"),
  "ED6c", "edfig6c", "R", file.path(X, "E55_raw_correlations_heatmap.pdf"),
  "ED6d", "edfig6d", "R", file.path(X, "E56_quadrant_configuration_fifteen_genes.pdf"))
dir.create(if (REF_MODE) file.path(GATE_SCRATCH, "images") else file.path(GATE_DIR, "images"),
           recursive = TRUE, showWarnings = FALSE)
npages <- function(f) length(image_read(f, density = "10"))
res <- lapply(seq_len(nrow(P)), function(i) {
  p <- P[i, ]
  if (REF_MODE) {
    ref <- file.path(REF_P, paste0(name_in(p$file, REF_P, "pdf"), ".pdf"))
    new <- file.path(NEW_P, paste0(name_in(p$file, NEW_P, "pdf"), ".pdf"))
    a <- rast(ref); r <- rast(new); c_rn <- cmp(a, r)
    png <- file.path(GATE_SCRATCH, "images", paste0(p$file, ".png"))
    side_by_side(a, c_rn$b_resized, c(paste0(p$panel, ": ", REF_P), NEW_P), png, max_w = 1500)
    message(sprintf("%-8s %s vs %s %.5f", p$panel, NEW_P, REF_P, c_rn$frac_diff))
    return(data.frame(panel = p$panel, class = p$class, compared = new, reference = ref,
                      pages_compared = npages(new), pages_reference = npages(ref), dpi = DPI,
                      size_reference_px = sprintf("%dx%d", c_rn$w_a, c_rn$h_a),
                      size_compared_px = sprintf("%dx%d", c_rn$w_b, c_rn$h_b), same_size = c_rn$same_size,
                      frac_pixels_differing = signif(c_rn$frac_diff, 4),
                      frac_differing_fuzz5pct = signif(c_rn$frac_diff_fuzz5, 4),
                      n_pixels_differing = c_rn$n_diff, side_by_side = png, stringsAsFactors = FALSE))
  }
  reg <- file.path(ROOT, "output/panels", paste0(p$file, ".pdf"))
  reg_src <- "output/panels"
  if (!file.exists(reg)) {   # 4e, 4f, ED6c: the step 4 item-1 run with the regenerated E49 object (old names)
    reg <- file.path(SBX, "e49_tagged/output/panels", paste0(old_name(p$file), ".pdf"))
    reg_src <- "output/gate/sbx/e49_tagged/output/panels (item 1, tagged; archived run pixel-identical)"
  }
  sbx <- file.path(SBX, "arch_inputs/output/panels")
  sbx <- file.path(sbx, paste0(name_in(p$file, sbx, "pdf"), ".pdf"))
  a <- rast(p$archived); r <- rast(reg); s <- rast(sbx)
  c_ar <- cmp(a, r); c_sr <- cmp(s, r); c_as <- cmp(a, s)
  side_by_side(a, c_ar$b_resized, c(paste0(p$panel, ": archived export"), "regenerated"),
               file.path(GATE_DIR, "images", paste0(p$file, ".png")), max_w = 1500)
  message(sprintf("%-8s export vs regenerated %.5f | archived-input render vs regenerated %.5f | export vs archived-input render %.5f",
                  p$panel, c_ar$frac_diff, c_sr$frac_diff, c_as$frac_diff))
  data.frame(panel = p$panel, class = p$class,
             regenerated = sub(paste0(ROOT, "/"), "", reg), regenerated_from = reg_src,
             archived_export = sub(paste0(A, "/"), "archive/", p$archived),
             pages_regenerated = npages(reg), pages_archived = npages(p$archived),
             dpi = DPI, size_archived_px = sprintf("%dx%d", c_ar$w_a, c_ar$h_a),
             size_regenerated_px = sprintf("%dx%d", c_ar$w_b, c_ar$h_b), same_size = c_ar$same_size,
             frac_pixels_differing = signif(c_ar$frac_diff, 4), frac_differing_fuzz5pct = signif(c_ar$frac_diff_fuzz5, 4),
             n_pixels_differing = c_ar$n_diff,
             frac_vs_archived_input_render = signif(c_sr$frac_diff, 4),
             frac_export_vs_archived_input_render = signif(c_as$frac_diff, 4),
             side_by_side = file.path(GATE_DIR, "images", paste0(p$file, ".png")),
             stringsAsFactors = FALSE)
})
R <- do.call(rbind, res)
if (REF_MODE) {
  utils::write.csv(R, Sys.getenv("GATE_OUT", file.path(GATE_SCRATCH, "panels_vs_reference.csv")), row.names = FALSE)
  print(R[, c("panel", "same_size", "pages_compared", "pages_reference", "n_pixels_differing", "frac_pixels_differing", "frac_differing_fuzz5pct")])
} else {
  utils::write.csv(R, file.path(GATE_SCRATCH, "item4_images_raw.csv"), row.names = FALSE)
  print(R[, c("panel", "same_size", "frac_pixels_differing", "frac_differing_fuzz5pct", "frac_vs_archived_input_render", "frac_export_vs_archived_input_render")])
}
