GATE_DIR <- Sys.getenv("GATE_DIR", "docs/gate")             # step 5: docs/gate_step5
GATE_SCRATCH <- Sys.getenv("GATE_SCRATCH", "output/gate")   # step 5: output/step5/gate5
STEP4 <- GATE_DIR == "docs/gate"                            # the step 4 readings below describe that run only
x <- read.csv(file.path(GATE_SCRATCH, "item4_images_raw.csv"), stringsAsFactors = FALSE)
x$inventory_visual_match <- ifelse(x$panel == "1b (ii)", "partial (Prism-drawn; this is the R export of the same values)", "yes")
x$what_differs <- ifelse(x$n_pixels_differing == 0, "nothing: pixel-identical at 300 dpi",
  ifelse(STEP4 & x$panel == "ED1c", "every point shifts (NES from fgsea multilevel, no seed; max |dNES| 0.19), and two pairs of rows, ordered by the 6W median, swap: Curated mitochondrial/OXPHOS and Mitochondrial metabolism & dynamics/E2F / cell cycle; the archived export equals the same code drawn from the archived object", "see side-by-side"))
x$expected <- ifelse(x$n_pixels_differing == 0, "", ifelse(STEP4 & x$panel == "ED1c", "not under the inventory rule (visual match yes); expected from the unseeded resampling (decision 6)", ""))
x$regenerated_from <- NULL
x$note <- ifelse(STEP4 & x$panel %in% c("4e", "4f", "ED6c"), "no output/panels PDF (the build stops at the E49 guard): the item-1 run with the regenerated E49 object and the guard skipped; the run with the archived E49 object is pixel-identical to it", "")
x$frac_vs_archived_input_render <- NULL
names(x)[names(x) == "frac_export_vs_archived_input_render"] <- "frac_export_vs_same_code_on_archived_inputs"
keep <- c("panel", "class", "regenerated", "archived_export", "pages_regenerated", "pages_archived", "dpi", "size_archived_px",
          "size_regenerated_px", "same_size", "n_pixels_differing", "frac_pixels_differing", "frac_differing_fuzz5pct",
          "frac_export_vs_same_code_on_archived_inputs", "inventory_visual_match", "what_differs", "expected", "side_by_side", "note")
write.csv(x[, keep], file.path(GATE_DIR, "images.csv"), row.names = FALSE)
print(x[, c("panel", "n_pixels_differing", "frac_pixels_differing")])
