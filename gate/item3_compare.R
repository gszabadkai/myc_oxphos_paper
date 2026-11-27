# Step 4, item 3: source_data/<panel>.csv against the archived frames, by value.
# Reference for every panel: the same panel script run on the archived objects it reads
# (sandbox output/gate/sbx/arch_inputs, whose output/derived/ holds archive results/ and
# outputs/), so the frame it plots is the archived frame put through the plotting code.
# For the five Prism-drawn panels also the Prism sheet (figures/prism_csv/) and, where one
# exists, the archived values table. Writes docs/gate/source_data.csv.
# Step 5 phase comparisons: GATE_REF_SOURCE_DATA=<folder> takes that folder (the frozen
# step 4 source_data/) as the reference for every panel, skips the comparisons that read
# the archive or the Prism sheets, and writes to GATE_OUT instead of docs/gate/.
# Step 6a, the container run: GATE_NEW_SOURCE_DATA=<folder> (reference mode only, relative
# to the repository) compares that folder's files in place of source_data/. Every
# comparison also gives the largest relative difference, |new - reference| / |reference|.
# Since 2026-11-27 the Fig. 4 panels carry the manuscript's letters (gate/panel_names.R): a
# reference folder written before then is read under the old names.
suppressPackageStartupMessages(library(dplyr))
ROOT <- "/Users/gs/code/myc_oxphos_paper"
setwd(ROOT)
source(file.path(ROOT, "gate", "panel_names.R"))
ARCH <- "/Users/gs/work/myc_consolidation/archive"
PRISM <- "/Users/gs/work/myc_consolidation/figures/prism_csv"
SBX <- file.path(ROOT, "output/gate/sbx")
REF_MODE <- nzchar(Sys.getenv("GATE_REF_SOURCE_DATA"))
REF <- if (REF_MODE) normalizePath(Sys.getenv("GATE_REF_SOURCE_DATA")) else file.path(SBX, "arch_inputs/source_data")
NEW_SD <- Sys.getenv("GATE_NEW_SOURCE_DATA", "source_data")
stopifnot(REF_MODE || NEW_SD == "source_data")
GATE_DIR <- Sys.getenv("GATE_DIR", "docs/gate")   # the archive comparison's folder (step 5: docs/gate_step5)
OUT_CSV <- if (REF_MODE) Sys.getenv("GATE_OUT", file.path(ROOT, "output/step5/source_data_vs_reference.csv")) else
  file.path(ROOT, GATE_DIR, "source_data.csv")
VS <- if (REF_MODE) sprintf("%s vs the reference (GATE_REF_SOURCE_DATA)", NEW_SD) else
  "source_data vs the panel script run on the archived inputs"

PANELS <- tibble::tribble(
  ~panel, ~csv, ~class, ~inputs,
  "1b (ii)", "fig1b_ii", "Prism", "results/dds_int_run.rds; results/interaction_results.rds",
  "1d", "fig1d", "R", "results/mito_content_proxies.rds ($shares, $share_stats); results/background_vs_myc.rds ($ruler)",
  "1e", "fig1e", "R", "results/background_vs_myc.rds ($ruler)",
  "1f", "fig1f", "R", "results/background_vs_myc.rds ($ruler); substrate_specificity_tradeoff.rds ($comparator, $paired_null); two_timeline_verification.rds ($arm_null); window_and_chain_statistics.rds ($window_null); mitopps_scores.rds ($mitopps_pairwise)",
  "1g", "fig1g", "R", "results/gsva_scores.rds ($expr_mat, $sample_meta); departure_from_myc_fade.rds ($rosters)",
  "1h", "fig1h", "R", "results/departure_from_myc_fade.rds ($rosters, $band)",
  "1i", "fig1i", "R", "results/two_timeline_verification.rds ($coupling_panel, $coupling_lines, $coupling_fits, $coupling_interaction, $coupling_perm)",
  "ED1a", "edfig1a", "R", "results/interaction_results.rds",
  "ED1b", "edfig1b", "R", "results/collapse_module_ownership.rds ($collapse_genes, $defs)",
  "ED1c", "edfig1c", "R", "results/fgsea_percategory.rds ($fgsea)",
  "ED2b", "edfig2b", "R", "data/genesets_from_library/provenance_table.csv (library v1.0)",
  "ED2c", "edfig2c", "R", "results/gsva_scores.rds; results/pathway_loading.rds ($mito_classification)",
  "ED2d", "edfig2d", "R", "results/background_vs_myc.rds ($ruler, $regressions)",
  "ED2e", "edfig2e", "R", "results/background_vs_myc.rds ($ruler)",
  "ED2f", "edfig2f", "R", "results/mitopps_scores.rds ($mitopps_pairwise, $pathway_tier1_map); background_vs_myc.rds ($ruler)",
  "ED2g", "edfig2g", "R", "results/mitopps_scores.rds ($mitopps_pairwise, $pathway_tier1_map); background_vs_myc.rds ($ruler)",
  "ED3a", "edfig3a", "R", "results/departure_from_myc_fade.rds ($rosters, $band, $defs)",
  "ED3b", "edfig3b", "R", "results/two_timeline_verification.rds ($ratios, $ratio_line)",
  "ED3c", "edfig3c", "R", "results/departure_from_myc_fade.rds ($rosters, $band, $defs)",
  "3g (right)", "fig3g_right", "Prism", "outputs/orthotopic/57_fig3g_ppargc1a_prism.csv (values table, script 57)",
  "3h (right, Cdkn2a)", "fig3h_right", "Prism", "data/orthotopic_series/salmon.merged.gene_counts.tsv (entry point)",
  "3i (left)", "fig3i_left", "Prism", "results/orthotopic_section3_panels.rds ($summary_numbers)",
  "3i (right)", "fig3i_right", "Prism", "results/orthotopic_section3_panels.rds ($per_animal)",
  "ED5d", "edfig5d", "R", "results/orthotopic_tf_activity.rds ($heatmap, $genes)",
  "4e", "fig4e", "R", "results/e49_signature_and_fig4g.rds",
  "4f", "fig4f", "R", "results/e49_signature_and_fig4g.rds ($fig1i, $all_readouts_m3)",
  "4g", "fig4g", "R", "results/g2_cnv_cooccurrence.rds (V05's object, which fig4g reads from output/derived/ since step 6a; until then a frozen copy of the archived one)",
  "4h", "fig4h", "R", "results/e45_fig4_human_panels.rds",
  "4i", "fig4i", "R", "results/e45_fig4_human_panels.rds",
  "ED6a", "edfig6a", "R", "results/e48_separation_and_fig4g.rds ($displays$ed_a, $displays$ed_a_e39)",
  "ED6b", "edfig6b", "R", "results/e48_separation_and_fig4g.rds ($displays$ed_b_coefficients, $displays$ed_b_difference)",
  "ED6c", "edfig6c", "R", "results/e49_signature_and_fig4g.rds ($raw_correlations); e48 ($displays$ed_a, labels)",
  "ED6d", "edfig6d", "R", "results/e34_quadrant_configuration.rds; e46_fig4_quadrant_panels.rds; validation tcga_brca_linear.rds, scanb_linear.rds, scanb_pheno.rds")

num_or_chr <- function(x) { y <- suppressWarnings(as.numeric(x)); if (all(is.na(y) == is.na(x))) y else x }
cmp_csv <- function(new, ref) {
  out <- list(result = NA_character_, n_values = NA_integer_, n_differing = NA_integer_,
              max_abs_diff = NA_real_, max_rel_diff = NA_real_, columns_differing = "", detail = "")
  if (!file.exists(new)) { out$result <- "no file"; return(out) }
  if (!file.exists(ref)) { out$result <- "no reference"; return(out) }
  if (identical(unname(tools::md5sum(new)), unname(tools::md5sum(ref)))) {
    A <- utils::read.csv(new, check.names = FALSE, stringsAsFactors = FALSE)
    out$result <- "identical"; out$n_values <- nrow(A) * ncol(A); out$n_differing <- 0L
    out$max_abs_diff <- 0; out$max_rel_diff <- 0; out$detail <- "byte-identical"; return(out)
  }
  A <- utils::read.csv(new, check.names = FALSE, stringsAsFactors = FALSE)
  B <- utils::read.csv(ref, check.names = FALSE, stringsAsFactors = FALSE)
  if (!identical(names(A), names(B)) || nrow(A) != nrow(B)) {
    out$result <- "differs"
    out$detail <- sprintf("shape %dx%d vs %dx%d; columns %s", nrow(A), ncol(A), nrow(B), ncol(B),
                          if (identical(names(A), names(B))) "same" else "differ")
    return(out)
  }
  nd <- 0L; mx <- 0; mr <- 0; cols <- character(0); within <- TRUE; det <- character(0)
  for (cn in names(A)) {
    a <- num_or_chr(A[[cn]]); b <- num_or_chr(B[[cn]])
    if (is.numeric(a) && is.numeric(b)) {
      d <- abs(a - b); nam <- xor(is.na(a), is.na(b))
      k <- sum(d > 0, na.rm = TRUE) + sum(nam)
      if (k) {
        cols <- c(cols, cn); nd <- nd + k
        m <- suppressWarnings(max(d, na.rm = TRUE)); mx <- max(mx, m)
        rd <- ifelse(b == 0, ifelse(d > 0, Inf, 0), d / abs(b))   # relative to the reference
        mr <- max(mr, suppressWarnings(max(rd, na.rm = TRUE)))
        if (!isTRUE(all.equal(a, b, tolerance = 1e-8)) || any(nam)) within <- FALSE
        det <- c(det, sprintf("%s: %d differ, max |d| %s", cn, k, format(signif(m, 3))))
      }
    } else {
      k <- sum(xor(is.na(a), is.na(b)) | (!is.na(a) & !is.na(b) & as.character(a) != as.character(b)))
      if (k) { cols <- c(cols, cn); nd <- nd + k; within <- FALSE; det <- c(det, sprintf("%s: %d text values differ", cn, k)) }
    }
  }
  out$n_values <- nrow(A) * ncol(A); out$n_differing <- nd; out$max_abs_diff <- mx; out$max_rel_diff <- mr
  out$columns_differing <- paste(cols, collapse = "; ")
  out$detail <- paste(det, collapse = "; ")
  out$result <- if (nd == 0) "equal" else if (within) "equal within 1e-8" else "differs"
  out
}

rows <- list()
add <- function(p, comparison, new, ref, r, note = "") {
  rows[[length(rows) + 1L]] <<- data.frame(
    panel = p$panel, class = p$class, source_data = new, reference = ref, comparison = comparison,
    archived_inputs = p$inputs, result = r$result, n_values = r$n_values, n_differing = r$n_differing,
    max_abs_diff = r$max_abs_diff, max_rel_diff = if (is.null(r$max_rel_diff)) NA_real_ else r$max_rel_diff,
    columns_differing = r$columns_differing, detail = r$detail,
    note = note, stringsAsFactors = FALSE)
}
rel <- function(x) sub(paste0(ROOT, "/"), "", sub(paste0(ARCH, "/"), "archive/", sub("/Users/gs/work/myc_consolidation/", "$WS/", x)))

for (i in seq_len(nrow(PANELS))) {
  p <- PANELS[i, ]
  f <- paste0(name_in(p$csv, file.path(ROOT, NEW_SD), "csv"), ".csv")
  ref <- file.path(REF, paste0(name_in(p$csv, REF, "csv"), ".csv"))
  if (file.exists(file.path(ROOT, NEW_SD, f))) {
    add(p, VS, file.path(NEW_SD, f), rel(ref),
        cmp_csv(file.path(ROOT, NEW_SD, f), ref))
  } else if (REF_MODE) {
    add(p, VS, file.path(NEW_SD, f), rel(ref),
        list(result = "no source_data file", n_values = NA, n_differing = NA, max_abs_diff = NA,
             columns_differing = "", detail = ""))
  } else {
    add(p, VS, file.path("source_data", f), rel(ref),
        list(result = "no source_data file", n_values = NA, n_differing = NA, max_abs_diff = NA,
             columns_differing = "", detail = ""),
        "the build stopped at the E49 guard; the item-1 runs below stand in")
    for (st in c("tagged", "archived")) {
      new <- file.path(SBX, paste0("e49_", st), "source_data", paste0(old_name(p$csv), ".csv"))
      add(p, sprintf("item-1 '%s' run (%s E49 object) vs the panel script run on the archived inputs", st,
                     if (st == "tagged") "regenerated" else "archived"), rel(new), rel(ref), cmp_csv(new, ref),
          if (st == "tagged") "guard skipped in a patched copy" else "guard passes")
    }
  }
}

if (!REF_MODE) {   # the comparisons below read the archive and the Prism sheets
# --- archived tables written by the original scripts, where they exist ------------------------------
vt <- list(
  list("3g (right)", "fig3g_right", file.path(ARCH, "myc_mouse/outputs/orthotopic/57_fig3g_ppargc1a_prism.csv")),
  list("3h (right, Cdkn2a)", "fig3h_right", file.path(ARCH, "myc_mouse/outputs/natmetab/EDFig5/EDFig5_prism_cdkn2a_per_animal.csv")),
  list("3i (left)", "fig3i_left", file.path(ARCH, "myc_mouse/outputs/natmetab/Fig3/Fig3i_prism_mitopps_contrast.csv")),
  list("3i (right)", "fig3i_right", file.path(ARCH, "myc_mouse/outputs/natmetab/Fig3/Fig3i_prism_retained_dose.csv")))
for (v in vt) {
  p <- PANELS[PANELS$panel == v[[1]], ]
  add(p, "source_data vs the archived values table (inventory output file)", file.path("source_data", paste0(v[[2]], ".csv")),
      rel(v[[3]]), cmp_csv(file.path(ROOT, "source_data", paste0(v[[2]], ".csv")), v[[3]]))
}
for (v in list(list("4e", "E50_heatmap_cells.csv"), list("4f", "E52_slopes_and_p.csv"), list("ED6c", "E55_raw_correlations.csv"))) {
  p <- PANELS[PANELS$panel == v[[1]], ]
  for (st in c("tagged", "archived")) {
    new <- file.path(SBX, paste0("e49_", st), "output/derived/tables", v[[2]])
    add(p, sprintf("item-1 '%s' run: the table the script writes vs the archived table", st), rel(new),
        rel(file.path(ARCH, "myc_human_exploratory/outputs/tables", v[[2]])),
        cmp_csv(new, file.path(ARCH, "myc_human_exploratory/outputs/tables", v[[2]])))
  }
}

# --- Prism sheets ---------------------------------------------------------------------------------------
prism_row <- function(panel, sheet, r, note) {
  p <- PANELS[PANELS$panel == panel, ]
  add(p, "source_data vs the Prism sheet", file.path("source_data", paste0(p$csv, ".csv")),
      paste0("$WS/figures/prism_csv/", sheet), r, note)
}
digits_of <- function(txt) { s <- sub("^[^.]*\\.?", "", txt); nchar(sub("0+$", "", s)) }
# 1b (ii): four columns of six, to the digit Prism holds
sd <- utils::read.csv(file.path(ROOT, "source_data/fig1b_ii.csv"), stringsAsFactors = FALSE)
pr_txt <- utils::read.csv(file.path(PRISM, "fig1b.csv"), check.names = FALSE, colClasses = "character")
map <- c("6 wk neg" = "6W_neg", "6 wk pos" = "6W_pos", "12 wk neg" = "12W_neg", "12 Wk Pos" = "12W_pos")
nd <- 0L; mx <- 0; det <- character(0); nv <- 0L; dig <- integer(0); unordered <- character(0)
for (k in names(map)) {
  pv <- as.numeric(pr_txt[[k]]); y <- sd$y[sd$group == map[[k]]]
  dk <- max(vapply(pr_txt[[k]], function(s) digits_of(sub("0+$", "", s)), integer(1)))
  dig <- c(dig, dk)
  if (!identical(round(y, 1), pv) && identical(sort(round(y, 1)), sort(pv))) unordered <- c(unordered, k)
  d <- abs(round(y, 1) - pv); nd <- nd + sum(d > 0); nv <- nv + length(pv)
  mx <- max(mx, max(abs(y - pv)))
}
prism_row("1b (ii)", "fig1b.csv",
          list(result = if (nd == 0) "equal to the digit" else "differs", n_values = nv, n_differing = nd,
               max_abs_diff = mx, columns_differing = "",
               detail = sprintf("source_data rounded to 1 decimal (Prism holds at most %d) equals all 24 Prism values in order; largest unrounded difference %.3f",
                                max(dig), mx)),
          "Prism columns 6 wk neg / 6 wk pos / 12 wk neg / 12 Wk Pos = groups 6W_neg / 6W_pos / 12W_neg / 12W_pos")
# 3g (right): NTEV and NTPgc1a against Prism EV and the column titled Ndi1 (its copy PGC-1a also checked)
sd <- utils::read.csv(file.path(ROOT, "source_data/fig3g_right.csv"), check.names = FALSE)
pr_txt <- utils::read.csv(file.path(PRISM, "fig3g.csv"), check.names = FALSE, colClasses = "character")
pr <- as.data.frame(lapply(pr_txt, function(x) as.numeric(ifelse(x == "", NA, x))), check.names = FALSE)
cmpcol <- function(y, ptxt) {   # each value to the decimals Prism holds for it
  pv <- as.numeric(ptxt); dk <- vapply(ptxt, digits_of, integer(1))
  list(eq = all(mapply(function(a, b, k) round(a, k) == round(b, k), y, pv, dk)), mx = max(abs(y - pv)), dk = max(dk))
}
a <- cmpcol(sd$NTEV, pr_txt$EV); b <- cmpcol(sd$NTPgc1a, pr_txt$Ndi1); c3 <- cmpcol(sd$NTPgc1a, pr_txt[["PGC-1α"]])
prism_row("3g (right)", "fig3g.csv",
          list(result = if (a$eq && b$eq && c3$eq) "equal to the digit" else "differs", n_values = 14L,
               n_differing = as.integer(!a$eq) + as.integer(!b$eq), max_abs_diff = max(a$mx, b$mx),
               columns_differing = "",
               detail = sprintf("NTEV = Prism 'EV' (up to %d decimals), NTPgc1a = Prism 'Ndi1' and its copy 'PGC-1α' (up to %d decimals), each value to the decimals Prism holds; largest difference %.2g. Prism's fourth column, 'Nrf1' (3 values), is not in the panel's table",
                                a$dk, b$dk, max(a$mx, b$mx))),
          "the Prism sheet titles the Pgc-1α column 'Ndi1' and repeats it as 'PGC-1α', as the inventory recorded")
# 3h (right, Cdkn2a)
sd <- utils::read.csv(file.path(ROOT, "source_data/fig3h_right.csv"), check.names = FALSE)
pr_txt <- utils::read.delim(file.path(PRISM, "fig3h.csv"), check.names = FALSE, colClasses = "character")
ok <- identical(names(sd), names(pr_txt))
mxx <- 0; ndd <- 0L
for (k in names(sd)) { pv <- as.numeric(pr_txt[[k]]); mxx <- max(mxx, max(abs(sd[[k]] - pv))); ndd <- ndd + sum(round(sd[[k]], 2) != pv) }
prism_row("3h (right, Cdkn2a)", "fig3h.csv",
          list(result = if (ok && ndd == 0) "equal to the digit" else "differs", n_values = 28L, n_differing = ndd,
               max_abs_diff = mxx, columns_differing = "",
               detail = sprintf("four columns, titles %s; all 28 values to the 2 decimals both hold; largest difference %.2g",
                                if (ok) "identical" else "differ", mxx)), "")
# 3i (left): value, + and - error per arm; the Bcl-xL row holds interval ends
sd <- utils::read.csv(file.path(ROOT, "source_data/fig3i_left.csv"), stringsAsFactors = FALSE)
pr <- utils::read.delim(file.path(PRISM, "fig3i_left.csv"), header = FALSE, stringsAsFactors = FALSE,
                        col.names = c("label", "x", "value", "plus", "minus"))
lab <- c("Bcl-xL" = "BclxL", "NTPGC1a" = "NTPgc1a", "Bcl-xL PGC1a" = "Pgc1a_BclxL", "KOPgc1a" = "KOPgc1a")
det <- character(0); mxv <- 0; ndd <- 0L
for (k in names(lab)) {
  s <- sd[sd$arm == lab[[k]], ]; q <- pr[pr$label == k, ]
  dv <- abs(s$value - q$value)
  if (k == "Bcl-xL") {   # Prism's entries are the interval ends, ci_high and -ci_low: convert to distances
    plus_d <- q$plus - q$value; minus_d <- q$value - (-q$minus)
    dp <- abs(plus_d - s$err_plus); dm <- abs(minus_d - s$err_minus)
    det <- c(det, sprintf("Bcl-xL: value %+.4f vs %+.4f; Prism +%.4f/-%.4f are the interval ends (ci_high %.4f, -ci_low %.4f); as distances %.4f/%.4f vs err_plus %.4f/err_minus %.4f (|d| %.4f, %.4f)",
                          q$value, s$value, q$plus, q$minus, s$ci_high, -s$ci_low, plus_d, minus_d, s$err_plus, s$err_minus, dp, dm))
    tol <- c(0.0005, 0.005)  # Prism's entries carry 3 and 2 decimals (0.087, 0.05)
    ndd <- ndd + sum(c(dv > 5e-5, dp > tol[1], dm > tol[2]))
  } else {
    dp <- abs(q$plus - s$err_plus); dm <- abs(q$minus - s$err_minus)
    det <- c(det, sprintf("%s: value, +err, -err equal to 4 decimals (|d| %.1g, %.1g, %.1g)", k, dv, dp, dm))
    ndd <- ndd + sum(c(dv, dp, dm) > 5e-5)
  }
  mxv <- max(mxv, dv, dp, dm)
}
prism_row("3i (left)", "fig3i_left.csv",
          list(result = if (ndd == 0) "equal after converting Bcl-xL's interval ends to distances" else "differs",
               n_values = 12L, n_differing = ndd, max_abs_diff = mxv, columns_differing = "",
               detail = paste(det, collapse = " | ")),
          "Prism draws +/- entries as distances, so the published Bcl-xL bar spans value-0.050 to value+0.087, not the interval -0.0502 to 0.0869")
# 3i (right): per-tumour Ppargc1a against the sheet '3i Orthotopic Ppargc1a retained', re-exported
# 2026-11-16 (the first export at this path was another sheet, recorded as not comparable).
# Rows: title, X, seven values; no header. Arms matched by the code in the source_data column titles.
sd <- utils::read.csv(file.path(ROOT, "source_data/fig3i_right.csv"), check.names = FALSE, colClasses = "character")
names(sd) <- sub("^.*\\((.*)\\)$", "\\1", names(sd))
pr_txt <- utils::read.delim(file.path(PRISM, "fig3i_right.csv"), header = FALSE, colClasses = "character")
lab <- c("Bcl-xL" = "BclxL", "NTPGC1a" = "NTPgc1a", "Bcl-xL PGC1a" = "Pgc1a_BclxL", "KOPgc1a" = "KOPgc1a")
stopifnot(setequal(pr_txt$V1, names(lab)), setequal(names(sd), lab))
dec <- function(x) nchar(sub("^[^.]*\\.?", "", x))   # decimals as written, trailing zeros kept
nv <- 0L; ndd <- 0L; mxx <- 0; inord <- TRUE
for (k in names(lab)) {
  q <- unlist(pr_txt[pr_txt$V1 == k, -(1:2)]); s <- sd[[lab[[k]]]]
  stopifnot(length(q) == length(s), all(dec(q) == 4L), all(dec(s) <= 4L))   # both hold 4 decimals
  pv <- as.numeric(q); y <- as.numeric(s)
  inord <- inord && identical(round(y, 4), round(pv, 4))
  nv <- nv + length(pv); ndd <- ndd + sum(round(y, 4) != round(pv, 4)); mxx <- max(mxx, abs(y - pv))
}
prism_row("3i (right)", "fig3i_right.csv",
          list(result = if (ndd == 0) "equal to the digit" else "differs", n_values = nv, n_differing = ndd,
               max_abs_diff = mxx, columns_differing = "",
               detail = sprintf("four rows of seven; Prism rows 'Bcl-xL', 'NTPGC1a', 'Bcl-xL PGC1a', 'KOPgc1a' = arms BclxL, NTPgc1a, Pgc1a_BclxL, KOPgc1a; all %d values %sto the 4 decimals both hold; largest difference %.2g",
                                nv, if (inord) "in order " else "", mxx)),
          sprintf("re-exported from the sheet '3i Orthotopic Ppargc1a retained' (the first export at this path was another sheet); Prism's X column (%s) is not in the panel's table",
                  paste(pr_txt$V1, pr_txt$V2, collapse = ", ")))
}

R <- do.call(rbind, rows)
utils::write.csv(R, OUT_CSV, row.names = FALSE)
print(R[, c("panel", "comparison", "result", "n_differing", "max_abs_diff", "max_rel_diff", "columns_differing")], right = FALSE)
