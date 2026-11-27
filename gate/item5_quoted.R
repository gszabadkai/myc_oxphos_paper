# Step 4, item 5: every number the legends (manuscript snapshot 2026-11-13) quote for a code
# panel, found in source_data/ or output/derived/ (regenerated) and in the archive, and
# compared to the printed precision. Writes docs/gate/quoted_values.csv.
# The quotes keep the Fig. 4 letters of that snapshot; the panel column and the file names are
# the current ones (gate/panel_names.R), and the step 4 sandboxes are read under the old names.
suppressPackageStartupMessages(library(dplyr))
ROOT <- "/Users/gs/code/myc_oxphos_paper"; setwd(ROOT)
source(file.path(ROOT, "gate", "panel_names.R"))
A <- "/Users/gs/work/myc_consolidation/archive"
AM <- file.path(A, "myc_mouse/results"); AX <- file.path(A, "myc_human_exploratory/results")
SD <- "source_data"; SDA <- "output/gate/sbx/arch_inputs/source_data"      # archived-input panel runs
SDT <- "output/gate/sbx/e49_tagged/source_data"                             # 4e, 4f, ED6c (item 1)
if (all(file.exists(file.path(SD, c("fig4e.csv", "fig4f.csv", "edfig6c.csv"))))) SDT <- SD   # step 5: the shipped code writes them
GATE_DIR <- Sys.getenv("GATE_DIR", "docs/gate")                             # step 5: docs/gate_step5
csv <- function(dir, f) utils::read.csv(file.path(dir, f), check.names = FALSE, stringsAsFactors = FALSE)
sd_csv <- function(stem) csv(SD, paste0(stem, ".csv"))
sda_csv <- function(stem) csv(SDA, paste0(name_in(stem, SDA, "csv"), ".csv"))
sdt_csv <- function(stem) if (identical(SDT, SD)) sd_csv(stem) else csv(SDT, paste0(old_name(stem), ".csv"))
reg <- function(f) readRDS(file.path("output/derived", f))
arc <- function(f, dir = AM) readRDS(file.path(dir, f))

rows <- list()
q <- function(panel, quoted, printed, what, source_reg, val_reg, source_arc, val_arc, kind = "result",
              digits = NULL, note = "") {
  # printed precision: the number of decimals shown (or an integer count)
  pv <- suppressWarnings(as.numeric(gsub("[^0-9.eE+-]", "", printed)))
  dec <- if (!is.null(digits)) digits else if (grepl("\\.", printed)) nchar(sub(".*\\.", "", gsub("[^0-9.]", "", printed))) else 0L
  fmt <- function(v) if (is.na(v)) NA_character_ else formatC(round(v, dec), format = "f", digits = dec)
  m_reg <- !is.na(val_reg) && isTRUE(abs(round(val_reg, dec) - pv) < 10^(-dec - 6))
  m_arc <- !is.na(val_arc) && isTRUE(abs(round(val_arc, dec) - pv) < 10^(-dec - 6))
  rows[[length(rows) + 1L]] <<- data.frame(
    panel = panel, quoted_in_legend = quoted, printed = printed, kind = kind, quantity = what,
    regenerated_source = source_reg, regenerated_value = signif(val_reg, 7), regenerated_rounded = fmt(val_reg),
    archived_source = source_arc, archived_value = signif(val_arc, 7), archived_rounded = fmt(val_arc),
    regenerated_matches_print = m_reg, archived_matches_print = m_arc,
    difference_regenerated_minus_archived = signif(val_reg - val_arc, 3), note = note, stringsAsFactors = FALSE)
}
claim <- function(panel, quoted, what, source_reg, ok_reg, source_arc, ok_arc, detail_reg, detail_arc, note = "") {
  rows[[length(rows) + 1L]] <<- data.frame(
    panel = panel, quoted_in_legend = quoted, printed = quoted, kind = "statement", quantity = what,
    regenerated_source = source_reg, regenerated_value = NA, regenerated_rounded = detail_reg,
    archived_source = source_arc, archived_value = NA, archived_rounded = detail_arc,
    regenerated_matches_print = ok_reg, archived_matches_print = ok_arc,
    difference_regenerated_minus_archived = NA, note = note, stringsAsFactors = FALSE)
}

# ---------------------------------------------------------------- Fig. 1 -------------------------
b <- csv(SD, "fig1b_ii.csv"); ba <- csv(SDA, "fig1b_ii.csv")
q("1b (ii)", "n = 6 mice per group", "6", "mice per group (smallest of four)", "source_data/fig1b_ii.csv",
  min(table(b$group)), "fig1b_ii.csv from the archived dds_int_run.rds", min(table(ba$group)), "n")
ms <- as.data.frame(reg("mito_content_proxies.rds")$share_stats); msa <- as.data.frame(arc("mito_content_proxies.rds")$share_stats)
for (x in list(c("MASS_MARKERS_NOCHAP", "12 mitochondrial mass markers", "12"),
               c("MITOCARTA_NUCLEAR_ENCODED", "1,126 nuclear MitoCarta3.0 genes", "1126"),
               c("MITOCARTA_OXPHOS_NU", "155 nuclear OXPHOS genes", "155"),
               c("BIOGENESIS_FULL", "314 mitochondrial biogenesis genes (central dogma and protein import)", "314")))
  q("1d", x[2], x[3], paste0("genes in module ", x[1]), "output/derived/mito_content_proxies.rds $share_stats$n_genes",
    ms$n_genes[ms$panel == x[1]][1], "archive mito_content_proxies.rds", msa$n_genes[msa$panel == x[1]][1], "n")
d <- csv(SD, "fig1d.csv"); da <- csv(SDA, "fig1d.csv")
nmice <- function(d) min(table(d$group[d$layer == "shares"]) / length(unique(d$panel[d$layer == "shares"])))
q("1d", "per mouse (n = 6 mice per group)", "6", "mice per group in each module", "source_data/fig1d.csv (shares)",
  nmice(d), "fig1d.csv from archived inputs", nmice(da), "n")
q("1d", "each of 143 nuclear MitoPathways", "143", "MitoPathways per age in the strip", "source_data/fig1d.csv (pathway_lfc)",
  sum(d$layer == "pathway_lfc") / 2, "fig1d.csv from archived inputs", sum(da$layer == "pathway_lfc") / 2, "n")
f1 <- csv(SD, "fig1f.csv"); f1a <- csv(SDA, "fig1f.csv")
q("1f", "Right, ... 143 nuclear MitoPathways", "143", "pathways in the scatter", "source_data/fig1f.csv (scatter)",
  sum(f1$layer == "scatter") / 2, "fig1f.csv from archived inputs", sum(f1a$layer == "scatter") / 2, "n",
  note = "scatter rows / 2 genotypes")
tv <- reg("two_timeline_verification.rds"); tva <- arc("two_timeline_verification.rds")
q("1f", "against 2,000 random gene sets of the same size", "2000", "matched draws per arm (script 54 $params$NSET)",
  "output/derived/two_timeline_verification.rds", tv$params$NSET, "archive two_timeline_verification.rds", tva$params$NSET, "parameter")
s43 <- reg("substrate_specificity_tradeoff.rds"); s43a <- arc("substrate_specificity_tradeoff.rds")
npd <- function(s) { x <- s$defs; v <- unlist(x[grepl("draw|NSET|n_set|n_paired|paired", names(x), ignore.case = TRUE)]); as.numeric(v[1]) }
q("1f", "tested against 2,000 paired draws of matched sets", "2000", "paired matched draws (script 43 $defs)",
  "output/derived/substrate_specificity_tradeoff.rds $defs", npd(s43), "archive substrate_specificity_tradeoff.rds", npd(s43a), "parameter")
g <- reg("gsva_scores.rds"); ga <- arc("gsva_scores.rds")
gcol <- function(m) { m <- as.data.frame(m); k <- intersect(c("group", "Group", "condition"), names(m)); if (length(k)) m[[k[1]]] else interaction(m$age, m$genotype) }
q("1e-1i, ED1a-c, ED2d-g, ED3a-c", "n = 6 mice per group (each legend)", "6", "mice per age x genotype group in the 24-mouse matrix (smallest group)",
  "output/derived/gsva_scores.rds $sample_meta", min(table(gcol(g$sample_meta))), "archive gsva_scores.rds", min(table(gcol(ga$sample_meta))), "n",
  note = "one count matrix and one sample table serve every mouse MEC panel")
q("1g", "z-scored per gene across all 24 mice", "24", "mice", "output/derived/gsva_scores.rds $sample_meta",
  nrow(g$sample_meta), "archive gsva_scores.rds", nrow(ga$sample_meta), "n")
dp <- reg("departure_from_myc_fade.rds"); dpa <- arc("departure_from_myc_fade.rds")
q("1h", "0.49 times the 6W log2 fold change", "0.49", "attenuation rate (script 55 $defs$rate, fitted in 44)",
  "output/derived/departure_from_myc_fade.rds $defs$rate", dp$defs$rate, "archive departure_from_myc_fade.rds", dpa$defs$rate)
q("1h", "among the 8,774 genes changed by Myc at 6W", "8774", "genes in the responsive reference",
  "output/derived/departure_from_myc_fade.rds $band$n (responsive)", dp$band$n[dp$band$reference == "responsive"],
  "archive departure_from_myc_fade.rds", dpa$band$n[dpa$band$reference == "responsive"], "n")
q("1h", "Dashed lines, two-sided empirical P = 0.05", "0.05", "band quantile (1 - $defs$band_q)",
  "departure_from_myc_fade.rds $defs$band_q", 1 - dp$defs$band_q, "archive", 1 - dpa$defs$band_q, "threshold", digits = 2)
q("1h", "and P = 0.01", "0.01", "band quantile (1 - $defs$band_q99)",
  "departure_from_myc_fade.rds $defs$band_q99", 1 - dp$defs$band_q99, "archive", 1 - dpa$defs$band_q99, "threshold", digits = 2)
ci <- as.data.frame(tv$coupling_interaction); cia <- as.data.frame(tva$coupling_interaction)
sel <- function(x) x[x$axis == "ox_ppd" & x$covariates == "epi + imm", ]
q("1i", "Difference in slope, +0.78", "+0.78", "genotype x OXPHOS interaction (ox_ppd, epi + imm)",
  "two_timeline_verification.rds $coupling_interaction", sel(ci)$interaction, "archive", sel(cia)$interaction)
q("1i", "(s.e. 0.25)", "0.25", "its standard error", "two_timeline_verification.rds $coupling_interaction",
  sel(ci)$se, "archive", sel(cia)$se)
q("1i", "P = 0.0052 (two-sided t-test)", "0.0052", "interaction P", "two_timeline_verification.rds $coupling_interaction",
  sel(ci)$p, "archive", sel(cia)$p)
cp <- as.data.frame(tv$coupling_perm); cpa <- as.data.frame(tva$coupling_perm)
q("1i", "P = 0.085 against 5,000 permutations within each age", "0.085", "permutation P (ox_ppd, epi + imm)",
  "two_timeline_verification.rds $coupling_perm$p_emp", sel(cp)$p_emp, "archive", sel(cpa)$p_emp,
  note = "resampled (script 54, seed 54); tolerance in tolerance.csv")
q("1i", "5,000 permutations", "5000", "permutations", "two_timeline_verification.rds $coupling_perm$n_perm",
  sel(cp)$n_perm, "archive", sel(cpa)$n_perm, "parameter")
i1 <- csv(SD, "fig1i.csv"); i1a <- csv(SDA, "fig1i.csv")
q("1i", "n = 12 mice per genotype", "12", "mice per genotype (smallest)", "source_data/fig1i.csv (mice)",
  min(table(i1$genotype[i1$layer == "mice"])), "fig1i.csv from archived inputs", min(table(i1a$genotype[i1a$layer == "mice"])), "n")

# ---------------------------------------------------------------- ED Fig. 1 -----------------------
e1 <- csv(SD, "edfig1a.csv"); e1a <- csv(SDA, "edfig1a.csv")
ir <- reg("interaction_results.rds"); ira <- arc("interaction_results.rds")
padj_net <- function(ir, ens) {
  v <- c(); for (k in c("myc_6W", "myc_12W")) if (!is.null(ir[[k]])) { r <- as.data.frame(ir[[k]]); v <- c(v, r$padj[match(ens, rownames(r))]) }
  suppressWarnings(min(v, na.rm = TRUE))
}
mn <- padj_net(ir, unique(e1$ens)); mna <- padj_net(ira, unique(e1a$ens))
claim("ED1a", "No comparison reached P < 0.05 (IHW-adjusted)", "smallest IHW-adjusted P among the drawn network genes, both ages",
      "output/derived/interaction_results.rds ($myc_6W, $myc_12W padj)", isTRUE(mn >= 0.05),
      "archive interaction_results.rds", isTRUE(mna >= 0.05), sprintf("min padj %.3f", mn), sprintf("min padj %.3f", mna),
      note = if (is.null(ir$myc_6W)) "contrast names not found" else "")
cm <- reg("collapse_module_ownership.rds"); cma <- arc("collapse_module_ownership.rds")
e1b <- csv(SD, "edfig1b.csv"); e1ba <- csv(SDA, "edfig1b.csv")
q("ED1b", "the 2,648 genes changed by Myc at 6W", "2648", "genes drawn", "source_data/edfig1b.csv (rows)",
  nrow(e1b), "edfig1b.csv from archived inputs", nrow(e1ba), "n")
q("ED1b", "IHW-adjusted P < 0.1", "0.1", "selection threshold ($defs$padj6)", "collapse_module_ownership.rds $defs",
  cm$defs$padj6, "archive", cma$defs$padj6, "threshold")
q("ED1b", "|log2 fold change| >= 0.2", "0.2", "selection threshold ($defs$lfc6_floor)", "collapse_module_ownership.rds $defs",
  cm$defs$lfc6_floor, "archive", cma$defs$lfc6_floor, "threshold")
q("ED1b", "mean normalised count >= 20", "20", "selection threshold ($defs$basemean_floor)", "collapse_module_ownership.rds $defs",
  cm$defs$basemean_floor, "archive", cma$defs$basemean_floor, "threshold")
c1 <- csv(SD, "edfig1c.csv"); c1a <- csv(SDA, "edfig1c.csv")
per <- function(d) sum(d$contrast == unique(d$contrast)[1])
hm <- function(d) sum(d$contrast == unique(d$contrast)[1] & d$category == "hallmark_msigdb")
q("ED1c", "Normalised enrichment scores of 866 gene sets", "866", "sets per contrast", "source_data/edfig1c.csv",
  per(c1), "edfig1c.csv from archived inputs", per(c1a), "n")
q("ED1c", "(816 from the custom gene-set library", "816", "library sets per contrast", "source_data/edfig1c.csv",
  per(c1) - hm(c1), "edfig1c.csv from archived inputs", per(c1a) - hm(c1a), "n")
q("ED1c", "and 50 MSigDB Hallmarks)", "50", "Hallmark sets per contrast", "source_data/edfig1c.csv",
  hm(c1), "edfig1c.csv from archived inputs", hm(c1a), "n")

# ---------------------------------------------------------------- ED Fig. 2 -----------------------
e2b <- csv(SD, "edfig2b.csv"); e2ba <- csv(SDA, "edfig2b.csv")
q("ED2b", "number of gene sets per category (986 sets)", "986", "sets in the library", "source_data/edfig2b.csv (sets)",
  sum(e2b$Freq[e2b$layer == "sets"]), "edfig2b.csv from archived inputs", sum(e2ba$Freq[e2ba$layer == "sets"]), "n")
e2c <- csv(SD, "edfig2c.csv"); e2ca <- csv(SDA, "edfig2c.csv")
q("ED2c", "per-mouse gene-set scores ... 885 sets", "885", "sets with a PC1 loading", "source_data/edfig2c.csv (loadings)",
  sum(e2c$layer == "loadings"), "edfig2c.csv from archived inputs", sum(e2ca$layer == "loadings"), "n")
for (pp in c("edfig2d", "edfig2e", "edfig2f", "edfig2g")) {
  x <- csv(SD, paste0(pp, ".csv")); xa <- csv(SDA, paste0(pp, ".csv"))
  q(sub("edfig", "ED", pp), "143 nuclear MitoPathways", "143", "pathways drawn", paste0("source_data/", pp, ".csv"),
    length(unique(x$pathway)), paste0(pp, ".csv from archived inputs"), length(unique(xa$pathway)), "n")
}
x <- csv(SD, "edfig2f.csv"); xa <- csv(SDA, "edfig2f.csv")
q("ED2f", "circled and named are the seven top-level MitoPathways", "7", "top-level MitoPathways (tiers)", "source_data/edfig2f.csv",
  length(unique(x$tier)), "edfig2f.csv from archived inputs", length(unique(xa$tier)), "n")
x <- csv(SD, "edfig2g.csv"); xa <- csv(SDA, "edfig2g.csv")
claim("ED2g", "asterisks, adjusted P < 0.05; no WT change reached it", "smallest WT adjusted P across the 143 pathways",
      "source_data/edfig2g.csv (wt_padj)", min(x$wt_padj, na.rm = TRUE) >= 0.05, "edfig2g.csv from archived inputs",
      min(xa$wt_padj, na.rm = TRUE) >= 0.05, sprintf("min %.3f", min(x$wt_padj, na.rm = TRUE)), sprintf("min %.3f", min(xa$wt_padj, na.rm = TRUE)))

# ---------------------------------------------------------------- ED Fig. 3 -----------------------
rl <- as.data.frame(tv$ratio_line); rla <- as.data.frame(tva$ratio_line)
q("ED3b", "multiplied by 0.43, the slope of the overall change of all ratios", "0.43",
  "slope through the origin over the other eight ratios", "two_timeline_verification.rds $ratio_line",
  rl$slope[1], "archive", rla$slope[1], note = paste0("fitted over ", rl$n_ratios[1], " ratios (", rl$comparator[1], "); the legend says all ratios"))
q("ED3b", "across 24 mice", "24", "mice in each ratio model", "output/derived/gsva_scores.rds $sample_meta (24 mice)",
  nrow(g$sample_meta), "archive", nrow(ga$sample_meta), "n", note = "the ratio models are fitted on the 24 mice of the count matrix")

# ---------------------------------------------------------------- Fig. 3 ---------------------------
x <- csv(SD, "fig3g_right.csv"); xa <- csv(SDA, "fig3g_right.csv")
q("3g (right)", "n = 7 randomly chosen tumours per group", "7", "tumours per group", "source_data/fig3g_right.csv",
  min(colSums(!is.na(x))), "fig3g_right.csv from archived inputs", min(colSums(!is.na(xa))), "n")
x <- csv(SD, "fig3h_right.csv"); xa <- csv(SDA, "fig3h_right.csv")
q("3h (right, Cdkn2a)", "Cdkn2a mRNA (n = 7 tumours per group, in the four groups shown)", "7", "tumours per group",
  "source_data/fig3h_right.csv", min(colSums(!is.na(x))), "fig3h_right.csv from archived inputs", min(colSums(!is.na(xa))), "n")
q("3h (right, Cdkn2a)", "in the four groups shown", "4", "groups", "source_data/fig3h_right.csv", ncol(x),
  "fig3h_right.csv from archived inputs", ncol(xa), "n")
es <- reg("orthotopic_escape_series.rds"); esa <- arc("orthotopic_escape_series.rds")
q("3i (left)", "the 2.5th to 97.5th percentiles of 5,000 bootstrap resamples", "5000", "bootstrap resamples ($params$NBOOT)",
  "orthotopic_escape_series.rds $params", es$params$NBOOT, "archive", esa$params$NBOOT, "parameter")
x <- csv(SD, "fig3i_right.csv"); xa <- csv(SDA, "fig3i_right.csv")
q("3i (left, right)", "n = 7 tumours per arm in both", "7", "tumours per arm", "source_data/fig3i_right.csv",
  min(colSums(!is.na(x))), "fig3i_right.csv from archived inputs", min(colSums(!is.na(xa))), "n")

# ---------------------------------------------------------------- ED Fig. 5 -----------------------
x <- csv(SD, "edfig5d.csv"); xa <- csv(SDA, "edfig5d.csv")
q("ED5d", "Expression of 35 genes", "35", "genes in the heatmap", "source_data/edfig5d.csv", length(unique(x$gene)),
  "edfig5d.csv from archived inputs", length(unique(xa$gene)), "n")
tf <- reg("orthotopic_tf_activity.rds"); tfa <- arc("orthotopic_tf_activity.rds")
q("ED5d", "z-scored per gene across the 21 tumours", "21", "tumours in the fit", "orthotopic_tf_activity.rds $sample_table / $params",
  { st <- tf$sample_table; if (!is.null(st)) nrow(st) else NA }, "archive", { st <- tfa$sample_table; if (!is.null(st)) nrow(st) else NA }, "n")
st <- as.data.frame(tf$genes$set_test); sta <- as.data.frame(tfa$genes$set_test)
pick <- function(s, pat) s[grepl(pat, s$contrast, ignore.case = TRUE), ][1, ]
for (cc in list(c("BclxL$|vs_BclxL|_BclxL$|BclxL_EV|bclxl$", "against Bcl-xL + EV", "+0.90", "0.61"),
                c("EV$|vs_EV|EVEV|_EV$", "against EV + EV", "+0.84", "0.70"))) {
  r1 <- st[grepl(cc[1], st$contrast), ]; r2 <- sta[grepl(cc[1], sta$contrast), ]
  if (nrow(r1) != 1) { r1 <- st[order(-st$NES), ][if (cc[3] == "+0.90") 1 else 2, ]; r2 <- sta[order(-sta$NES), ][if (cc[3] == "+0.90") 1 else 2, ] }
  q("ED5d", paste("normalised enrichment score", cc[3], cc[2]), cc[3], paste0("signature NES, contrast ", r1$contrast),
    "orthotopic_tf_activity.rds $genes$set_test", r1$NES, "archive", r2$NES, note = "fgseaMultilevel, set.seed(42) before the call")
  q("ED5d", paste0("(P = ", cc[4], ")"), cc[4], paste0("signature P, contrast ", r1$contrast),
    "orthotopic_tf_activity.rds $genes$set_test", r1$pval, "archive", r2$pval)
}

# ---------------------------------------------------------------- Fig. 4 ---------------------------
f4 <- sdt_csv("fig4e"); f4a <- sda_csv("fig4e")
q("4e", "Heatmap of fifteen BCL-2 family genes", "15", "genes drawn", "fig4e.csv (item-1 tagged run; no source_data file)",
  length(setdiff(unique(f4$readout), "S6")), "fig4e.csv from archived inputs", length(setdiff(unique(f4a$readout), "S6")), "n")
e49 <- reg("e49_signature_and_fig4g.rds"); e49a <- arc("e49_signature_and_fig4g.rds", AX)
nsig <- function(e) { sc <- as.data.frame(e$signature_coefficients); v <- unlist(sc[, grepl("^n_genes|genes_in|n_sig", names(sc))]); if (length(v)) as.numeric(v[1]) else NA }
ar <- as.data.frame(e49$all_readouts_m3); ara <- as.data.frame(e49a$all_readouts_m3)
ncoh <- function(r, k) unique(r$n[r$cohort == k & r$estimator == "M_a" & r$instrument == "gsva"])
q("4e", "TCGA-BRCA (n = 938)", "938", "TCGA-BRCA tumours in the drawn models (M_a, OXPHOS level)", "e49_signature_and_fig4g.rds $all_readouts_m3$n",
  ncoh(ar, "TCGA"), "archive", ncoh(ara, "TCGA"), "n")
q("4e", "SCAN-B (n = 3,143)", "3143", "SCAN-B tumours in the drawn models (M_a, OXPHOS level)", "e49_signature_and_fig4g.rds $all_readouts_m3$n",
  ncoh(ar, "SCAN-B"), "archive", ncoh(ara, "SCAN-B"), "n")
f4g <- sdt_csv("fig4f"); f4ga <- sda_csv("fig4f")
sl <- function(d, k) d$n_model[d$layer == "slopes" & d$cohort == k][1]
q("4f", "in the same tumours (n as in f): TCGA-BRCA", "938", "tumours in the TCGA slope model", "fig4f.csv slopes (item-1 tagged run)",
  sl(f4g, "TCGA"), "fig4f.csv from archived inputs", sl(f4ga, "TCGA"), "n")
q("4f", "in the same tumours (n as in f): SCAN-B", "3143", "tumours in the SCAN-B slope model", "fig4f.csv slopes (item-1 tagged run)",
  sl(f4g, "SCAN-B"), "fig4f.csv from archived inputs", sl(f4ga, "SCAN-B"), "n")
h <- sd_csv("fig4g"); ha <- sda_csv("fig4g")
q("4g", "in TCGA-BRCA (n = 1,043)", "1043", "tumours in the overall models (largest n)", "source_data/fig4g.csv (n)",
  max(h$n), "fig4g.csv from archived inputs", max(ha$n), "n")

# ---------------------------------------------------------------- ED Fig. 6 -----------------------
a6 <- csv(SD, "edfig6a.csv"); a6a <- csv(SDA, "edfig6a.csv")
c3 <- as.data.frame(reg("e48_separation_and_fig4g.rds")$c3); c3a <- as.data.frame(arc("e48_separation_and_fig4g.rds", AX)$c3)
nc <- function(x, k) unique(x$n[x$cohort == k])
q("ED6a", "TCGA-BRCA (n = 938)", "938", "TCGA-BRCA tumours in E48's analysis set (DSET; recorded in $c3$n)",
  "e48_separation_and_fig4g.rds $c3$n", nc(c3, "TCGA"), "archive", nc(c3a, "TCGA"), "n",
  note = "edfig6a.csv carries no n for the matrix; E48 computes the correlations on the same DSET (line 804)")
q("ED6a", "SCAN-B (n = 3,143)", "3143", "SCAN-B tumours in E48's analysis set (DSET; recorded in $c3$n)",
  "e48_separation_and_fig4g.rds $c3$n", nc(c3, "SCAN-B"), "archive", nc(c3a, "SCAN-B"), "n",
  note = "edfig6a.csv carries no n for the matrix; E48 computes the correlations on the same DSET (line 804)")
nm <- function(d) length(unique(c(d$var_row[d$layer == "ed_a"], d$var_col[d$layer == "ed_a"])))
q("ED6a", "the two OXPHOS scores, four MYC activity scores and the proliferation score", "7", "measures in the matrix",
  "source_data/edfig6a.csv (ed_a)", nm(a6), "edfig6a.csv from archived inputs", nm(a6a), "n")
q("ED6a", "in the three neoadjuvant cohorts", "3", "neoadjuvant cohorts", "source_data/edfig6a.csv (ed_a_e39)",
  length(unique(a6$cohort[a6$layer == "ed_a_e39"])), "edfig6a.csv from archived inputs", length(unique(a6a$cohort[a6a$layer == "ed_a_e39"])), "n")
c6 <- csv(SDT, "edfig6c.csv"); c6a <- csv(SDA, "edfig6c.csv")
q("ED6c", "the fifteen genes of Fig. 4f and of the signature", "16", "rows (15 genes + signature)", "edfig6c.csv (item-1 tagged run)",
  length(unique(c6$readout)), "edfig6c.csv from archived inputs", length(unique(c6a$readout)), "n")
q("ED6c", "with all seven measures", "7", "measures", "edfig6c.csv (item-1 tagged run)", length(unique(c6$exposure)),
  "edfig6c.csv from archived inputs", length(unique(c6a$exposure)), "n")
d6 <- csv(SD, "edfig6d.csv"); d6a <- csv(SDA, "edfig6d.csv")
q("ED6d", "across the four MYC x OXPHOS groups", "4", "groups", "source_data/edfig6d.csv", length(unique(d6$quadrant)),
  "edfig6d.csv from archived inputs", length(unique(d6a$quadrant)), "n")
q("ED6d", "The fifteen genes", "15", "genes", "source_data/edfig6d.csv", length(unique(d6$gene)),
  "edfig6d.csv from archived inputs", length(unique(d6a$gene)), "n")

R <- do.call(rbind, rows)
if (identical(SDT, SD)) R$regenerated_source <- sub("\\(item-1 tagged run(; no source_data file)?\\)", "(source_data)", R$regenerated_source)
utils::write.csv(R, file.path(ROOT, GATE_DIR, "quoted_values.csv"), row.names = FALSE)
options(width = 250)
print(R[, c("panel", "printed", "quantity", "regenerated_value", "archived_value", "regenerated_matches_print", "archived_matches_print")], right = FALSE)
