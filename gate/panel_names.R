# The Fig. 4 panels took the manuscript's letters on 2026-11-27 (docs/panels.md, v5): fig4f became
# fig4e, fig4g fig4f, fig4h fig4g, fig4i fig4h and fig4j fig4i (scripts/fig4ij.R scripts/fig4hi.R).
# A folder of panel files written before then names them by the old letters: every frozen
# reference up to output/reference_final_a/ and the step 4 sandboxes under output/gate/sbx/.
# PANEL_OLD_NAME maps a current name to the name it had before the renaming.
PANEL_OLD_NAME <- c(fig4e = "fig4f", fig4f = "fig4g", fig4g = "fig4h", fig4h = "fig4i", fig4i = "fig4j")

# The old name of a current panel file name (stem, no extension); other names are returned as given.
old_name <- function(stem) unname(ifelse(stem %in% names(PANEL_OLD_NAME), PANEL_OLD_NAME[stem], stem))

# TRUE when a folder of panel files (<stem>.<ext>) predates the renaming: it holds fig4j and not
# fig4e. A folder of a few panels only (the step 4 item-1 sandboxes) cannot be told this way;
# their callers use old_name() directly.
named_before_renaming <- function(dir, ext) {
  file.exists(file.path(dir, paste0("fig4j.", ext))) && !file.exists(file.path(dir, paste0("fig4e.", ext)))
}

# The name under which the current panel file `stem` is found in the folder `dir`.
name_in <- function(stem, dir, ext) if (named_before_renaming(dir, ext)) old_name(stem) else stem
