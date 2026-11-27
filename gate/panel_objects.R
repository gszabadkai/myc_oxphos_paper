x <- read.csv("docs/gate/objects.csv", stringsAsFactors = FALSE); x$f <- sub("output/derived/", "", x$regenerated)
P <- list("1b (ii)" = c("dds_int_run.rds","interaction_results.rds"), "1d" = c("mito_content_proxies.rds","background_vs_myc.rds"), "1e" = "background_vs_myc.rds",
 "1f" = c("background_vs_myc.rds","substrate_specificity_tradeoff.rds","two_timeline_verification.rds","window_and_chain_statistics.rds","mitopps_scores.rds"),
 "1g" = c("gsva_scores.rds","departure_from_myc_fade.rds"), "1h" = "departure_from_myc_fade.rds", "1i" = "two_timeline_verification.rds", "ED1a" = "interaction_results.rds",
 "ED1b" = "collapse_module_ownership.rds", "ED1c" = "fgsea_percategory.rds", "ED2b" = c("pathway_loading.rds","gsva_scores.rds"), "ED2c" = c("gsva_scores.rds","pathway_loading.rds"),
 "ED2d" = "background_vs_myc.rds", "ED2e" = "background_vs_myc.rds", "ED2f" = c("mitopps_scores.rds","background_vs_myc.rds"), "ED2g" = c("mitopps_scores.rds","background_vs_myc.rds"),
 "ED3a" = "departure_from_myc_fade.rds", "ED3b" = "two_timeline_verification.rds", "ED3c" = "departure_from_myc_fade.rds",
 "3g (right)" = c("orthotopic/57_fig3g_ppargc1a_prism.csv","orthotopic_escape_series.rds"), "3h (right)" = c("natmetab/EDFig5/EDFig5_prism_cdkn2a_per_animal.csv"),
 "3i (left)" = c("orthotopic_section3_panels.rds","orthotopic_escape_series.rds","natmetab/Fig3/Fig3i_prism_mitopps_contrast.csv"), "3i (right)" = c("orthotopic_section3_panels.rds","natmetab/Fig3/Fig3i_prism_retained_dose.csv"),
 "ED5d" = c("orthotopic_tf_activity.rds","orthotopic_escape_series.rds"), "4e" = c("e49_signature_and_fig4g.rds","e50_fig4g_in_fig1g_style.rds"), "4f" = c("e49_signature_and_fig4g.rds","e52_puma_bclxl_panel_26mm.rds"),
 "4g" = c("g2_cnv_cooccurrence.rds","e54_myc_coamplification_panel.rds"), "4h" = c("e45_fig4_human_panels.rds","e57_outcome_forest_panels.rds"), "4i" = c("e45_fig4_human_panels.rds","e57_outcome_forest_panels.rds"),
 "ED6a" = c("e48_separation_and_fig4g.rds","e39_prepare_and_gate.rds","e53_half_width_ed_panels.rds"), "ED6b" = c("e48_separation_and_fig4g.rds","e47_mutual_adjustment.rds","e53_half_width_ed_panels.rds"),
 "ED6c" = c("e49_signature_and_fig4g.rds","e48_separation_and_fig4g.rds","e55_raw_correlations_heatmap.rds"), "ED6d" = c("e34_quadrant_configuration.rds","e46_fig4_quadrant_panels.rds","e56_quadrant_configuration_fifteen_genes.rds","tcga_brca_linear.rds","scanb_linear.rds","scanb_pheno.rds"))
for (p in names(P)) {
  s <- sapply(P[[p]], function(f) { k <- which(x$f == f); if (!length(k)) "not a pair" else paste0(x$status[k], if (!is.na(x$stripped[k]) && nzchar(x$stripped[k])) paste0(" [", x$stripped[k], "]") else "") })
  cat(sprintf("%-11s %s\n", p, paste(paste0(tools::file_path_sans_ext(basename(names(s))), ": ", s), collapse = "; ")))
}
