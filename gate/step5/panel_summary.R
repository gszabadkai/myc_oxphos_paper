# One line per panel from the step 5 archive comparison (docs/gate_step5/*.csv and the element
# reading docs/gate_step5/objects_elements.csv), to write docs/gate_step5.md from.
E <- read.csv("docs/gate_step5/objects_elements.csv", stringsAsFactors = FALSE)
S <- read.csv("docs/gate_step5/source_data.csv", stringsAsFactors = FALSE)
I <- read.csv("docs/gate_step5/images.csv", stringsAsFactors = FALSE)
Q <- read.csv("docs/gate_step5/quoted_values.csv", stringsAsFactors = FALSE)
P <- list("1b (ii)" = c("dds_int_run.rds","interaction_results.rds"), "1d" = c("mito_content_proxies.rds","background_vs_myc.rds"), "1e" = "background_vs_myc.rds",
 "1f" = c("background_vs_myc.rds","substrate_specificity_tradeoff.rds","two_timeline_verification.rds","window_and_chain_statistics.rds","mitopps_scores.rds"),
 "1g" = c("gsva_scores.rds","departure_from_myc_fade.rds"), "1h" = "departure_from_myc_fade.rds", "1i" = "two_timeline_verification.rds", "ED1a" = "interaction_results.rds",
 "ED1b" = "collapse_module_ownership.rds", "ED1c" = "fgsea_percategory.rds", "ED2b" = c("pathway_loading.rds","gsva_scores.rds"), "ED2c" = c("gsva_scores.rds","pathway_loading.rds"),
 "ED2d" = "background_vs_myc.rds", "ED2e" = "background_vs_myc.rds", "ED2f" = c("mitopps_scores.rds","background_vs_myc.rds"), "ED2g" = c("mitopps_scores.rds","background_vs_myc.rds"),
 "ED3a" = "departure_from_myc_fade.rds", "ED3b" = "two_timeline_verification.rds", "ED3c" = "departure_from_myc_fade.rds",
 "3g (right)" = c("orthotopic/57_fig3g_ppargc1a_prism.csv","orthotopic_escape_series.rds"), "3h (right, Cdkn2a)" = character(0),
 "3i (left)" = c("orthotopic_section3_panels.rds","orthotopic_escape_series.rds"), "3i (right)" = "orthotopic_section3_panels.rds",
 "ED5d" = c("orthotopic_tf_activity.rds","orthotopic_escape_series.rds"), "4f" = "e49_signature_and_fig4g.rds", "4g" = "e49_signature_and_fig4g.rds",
 "4h" = "g2_cnv_cooccurrence.rds", "4i" = "e45_fig4_human_panels.rds", "4j" = c("e45_fig4_human_panels.rds", "e41_metabric_ladder.rds"),
 "ED6a" = c("e48_separation_and_fig4g.rds","e39_prepare_and_gate.rds"), "ED6b" = c("e48_separation_and_fig4g.rds","e47_mutual_adjustment.rds"),
 "ED6c" = c("e49_signature_and_fig4g.rds","e48_separation_and_fig4g.rds"), "ED6d" = c("e34_quadrant_configuration.rds","e46_fig4_quadrant_panels.rds","tcga_brca_linear.rds","scanb_linear.rds","scanb_pheno.rds"))
ip <- function(p) sub(" \\(right, Cdkn2a\\)", " (right, Cdkn2a)", p)
for (p in names(P)) {
  ob <- vapply(P[[p]], function(f) { k <- which(E$file == f); paste0(sub("\\.(rds|csv)$", "", basename(f)), ": ", if (length(k)) E$status[k] else "not compared") }, "")
  s <- S[S$panel == p, ]; s <- paste0(substr(sub(" \\(.*", "", s$comparison), 1, 40), " = ", s$result, collapse = "; ")
  im <- I[I$panel == p, ]; im <- if (nrow(im)) sprintf("%d px (%.4f)", im$n_pixels_differing, im$frac_pixels_differing) else "-"
  q <- Q[Q$panel == p, ]; q <- if (nrow(q)) sprintf("%d of %d", sum(q$regenerated_matches_print %in% TRUE), nrow(q)) else "-"
  cat(sprintf("== %s\n   objects: %s\n   data: %s\n   image: %s   quoted: %s\n", p, paste(ob, collapse = "; "), s, im, q))
}
