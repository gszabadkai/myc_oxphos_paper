# Item 3c: every number the manuscript snapshot quotes that the code computes, in the text, the
# legends of the code panels, the computational Methods and Supplementary Table 4, against the object
# it comes from in output/reference_final/ (the run from empty of 3828aaf), compared at the precision
# printed. Statements ("no comparison reached P < 0.05") are checked as claims. First run on
# 2026-11-27_nat_metab_tab.md (saved 00:45 UTC). This edition, the closing session's item 2, quotes
# 2026-11-27_nat_metab_tab_v2.md (saved 09:51 UTC): its two changed quotations (the pooled interval's
# upper end; the immune composite), its nine new ones, and for every row whether the quoted words
# stand verbatim in that snapshot (text_v2).
# Writes output/scratch_closing/item2/quoted_values.csv.
suppressPackageStartupMessages(library(dplyr))
R <- "output/reference_final/derived"; SD <- "output/reference_final/source_data"
reg <- function(f) readRDS(file.path(R, f))
csv <- function(f) utils::read.csv(file.path(SD, f), check.names = FALSE, stringsAsFactors = FALSE)
rows <- list()
q <- function(where, quoted, printed, value, source, digits = NULL, note = "") {
  pv <- suppressWarnings(as.numeric(gsub("[^0-9.eE+-]", "", sub("^−", "-", printed))))
  dec <- if (!is.null(digits)) digits else if (grepl("[.]", printed)) nchar(sub(".*[.]", "", gsub("[^0-9.]", "", printed))) else 0L
  ok <- !is.na(value) && isTRUE(abs(round(value, dec) - pv) < 10^(-dec - 6))
  rows[[length(rows) + 1L]] <<- data.frame(where, quoted, printed, value = signif(value, 7),
    rounded = if (is.na(value)) NA else formatC(round(value, dec), format = "f", digits = dec),
    matches = ok, source, note, stringsAsFactors = FALSE)
}
claim <- function(where, quoted, ok, detail, source, note = "")
  rows[[length(rows) + 1L]] <<- data.frame(where, quoted, printed = quoted, value = NA, rounded = detail, matches = ok, source, note, stringsAsFactors = FALSE)

# ---- objects
e49 <- reg("e49_signature_and_fig4g.rds"); ar <- as.data.frame(e49$all_readouts_m3)
ncoh <- function(k) unique(ar$n[ar$cohort == k & ar$estimator == "M_a" & ar$instrument == "gsva"])
nT <- ncoh("TCGA"); nS <- ncoh("SCAN-B")
h4 <- csv("fig4h.csv"); mk <- h4[h4$layer == "marks", ]
e45 <- reg("e45_fig4_human_panels.rds"); pf <- as.data.frame(e45$plot_frame)
neo_n <- pf %>% filter(panel == "pCR", row_key != "Pooled") %>% distinct(row_key, n, events)
pool <- function(key) pf[pf$panel == "pCR" & pf$row_key == "Pooled" & pf$key == key, ]
cc <- as.data.frame(e45$contrast_column); cpool <- cc[cc$panel == "pCR" & cc$row_key == "Pooled", ]
e41 <- reg("e41_metabric_ladder.rds"); mb_n <- nrow(e41$frame)
g4 <- csv("fig4g.csv")
tv <- reg("two_timeline_verification.rds"); ci <- as.data.frame(tv$coupling_interaction); cp <- as.data.frame(tv$coupling_perm)
dp <- reg("departure_from_myc_fade.rds"); cm <- reg("collapse_module_ownership.rds")
ms <- as.data.frame(reg("mito_content_proxies.rds")$share_stats)
s43 <- reg("substrate_specificity_tradeoff.rds"); cmp43 <- as.data.frame(s43$comparator)
gs <- reg("gsva_scores.rds")
es <- reg("orthotopic_escape_series.rds"); tf <- reg("orthotopic_tf_activity.rds"); st <- as.data.frame(tf$genes$set_test)

# ---- Abstract and text
q("Abstract", "analysis of 4,081 primary breast tumours", "4081", nT + nS, "e49 $all_readouts_m3$n: TCGA-BRCA + SCAN-B", note = sprintf("%d + %d", nT, nS))
q("Abstract", "three independent cohorts comprising 1,935 patients", "1935", sum(neo_n$n), "e45 $plot_frame: n of the three pCR cohorts", note = paste(neo_n$row_key, neo_n$n, collapse = " + "))
q("Main (Fig. 1a-c paragraph)", "reduced to around half", "0.5", dp$defs$rate, "departure_from_myc_fade.rds $defs$rate (the attenuation slope, Fig. 1h, ED1b)", digits = 1, note = "\"around half\": 0.49")
gsx <- gs$scores; ex <- gs$expr_mat[, colnames(gsx), drop = FALSE]; pw <- gs$pathways[intersect(names(gs$pathways), rownames(gsx))]
zg <- t(scale(t(ex))); zg <- zg[is.finite(rowSums(zg)), , drop = FALSE]
M <- t(vapply(rownames(gsx), function(s) { g <- intersect(pw[[s]], rownames(zg)); if (length(g) < 5L) rep(NA_real_, ncol(zg)) else colMeans(zg[g, , drop = FALSE]) }, numeric(ncol(zg))))
M <- M[intersect(rownames(M)[stats::complete.cases(M)], rownames(gsx)[stats::complete.cases(gsx)]), , drop = FALSE]
vfr <- { p <- stats::prcomp(t(M), center = TRUE, scale. = FALSE); p$sdev^2 / sum(p$sdev^2) }
q("Main (Fig. 1d-f paragraph)", "Across 885 gene sets", "885", nrow(M), "scripts/edfig2c.R's score matrix, rebuilt from gsva_scores.rds")
q("Main (Fig. 1d-f paragraph)", "a single axis carried 77% of the variance", "77", 100 * vfr[1], "scripts/edfig2c.R: prcomp of the same matrix (drawn as PC1 (77%))")
pct <- 100 * (2^ms$geno_beta - 1)
q("Main (Fig. 1d-f paragraph)", "Myc raised mitochondrial content by 20-33% (lower end)", "20", min(pct), "mito_content_proxies.rds $share_stats: 2^geno_beta - 1, the four modules", note = paste(sprintf("%s %.1f%%", ms$panel, pct), collapse = "; "))
q("Main (Fig. 1d-f paragraph)", "Myc raised mitochondrial content by 20-33% (upper end)", "33", max(pct), "as above")
rr <- cmp43$c_wt_time[cmp43$arm == "OXPHOS subunits"] / cmp43$c_wt_time[cmp43$arm == "PROLIF_* pooled"]
q("Main (Fig. 1d-f paragraph)", "the reduction was five times greater than the decline in the proliferative signature", "5", rr, "substrate_specificity_tradeoff.rds $comparator: WT 12W vs 6W, OXPHOS subunits / PROLIF_* pooled", note = sprintf("%.4f / %.4f", cmp43$c_wt_time[cmp43$arm == "OXPHOS subunits"], cmp43$c_wt_time[cmp43$arm == "PROLIF_* pooled"]))
q("Main (Fig. 4e paragraph)", "In TCGA-BRCA (n = 938)", "938", nT, "e49 $all_readouts_m3$n")
q("Main (Fig. 4e paragraph)", "and SCAN-B (n = 3,143)", "3143", nS, "e49 $all_readouts_m3$n")
TW <- c("BAD", "BIK", "BBC3", "BID", "BCL2L11", "BMF", "PMAIP1", "BCL2L1", "MCL1", "BCL2", "BCL2L2", "BCL2A1")
x47 <- readLines("R/x47_mutual_adjustment.R")
q("Main (Fig. 4e paragraph)", "we screened twelve BH3-only and anti-apoptotic BCL-2 family genes", "12", length(unique(ar$readout[ar$readout %in% TW])), "e49 $all_readouts_m3: the readouts among R/x47's TWELVE")
hmc <- as.data.frame(readxl::read_xls("data/external/mitocarta_human/Human.MitoCarta3.0.xls", sheet = 2))
q("Main (Fig. 4e paragraph)", "Six of the eleven mitochondrial family members", "11", sum(TW %in% hmc$Symbol), "Human MitoCarta3.0 sheet 2 Symbol, the twelve", note = paste("not in MitoCarta3.0:", paste(setdiff(TW, hmc$Symbol), collapse = ", ")))
S6 <- c("BBC3", "BID", "BIK", "BAD", "BCL2L1", "MCL1")
q("Main (Fig. 4e paragraph)", "Six of the eleven ... (the signature)", "6", length(S6), "R/x47_mutual_adjustment.R SIGS$S6", note = sprintf("all six in MitoCarta3.0: %s", all(S6 %in% hmc$Symbol)))
q("Main (pCR paragraph)", "three neoadjuvant chemotherapy cohorts comprising 1,935 patients", "1935", sum(neo_n$n), "e45 $plot_frame")
q("Main (pCR paragraph)", "pooled odds ratio per standard deviation, 0.85", "0.85", pool("OXPHOS, m1")$ratio, "e45 $plot_frame, Pooled, OXPHOS adjusted for proliferation", note = pool("OXPHOS, m1")$summary)
q("Main (pCR paragraph)", "pooled ratio of proliferation to OXPHOS odds ratios, 1.93", "1.93", cpool$ratio, "e45 $contrast_column, Pooled", note = cpool$summary)
q("Main (pCR paragraph)", "95% CI, 1.56", "1.56", cpool$ratio_lo, "e45 $contrast_column, Pooled")
q("Main (pCR paragraph)", "95% CI, 1.56–2.38", "2.38", cpool$ratio_hi, "e45 $contrast_column, Pooled", note = "2.39 in the snapshot of 00:45, the value before the symbol map of 2026-11-26")
q("Main (METABRIC)", "METABRIC (n = 1,981)", "1981", mb_n, "e41_metabric_ladder.rds $frame (checkpoint)")

# ---- legends of the code panels
b <- csv("fig1b_ii.csv")
q("Fig. 1b legend", "n = 6 mice per group", "6", min(table(b$group)), "source_data/fig1b_ii.csv")
for (x in list(c("MASS_MARKERS_NOCHAP", "12 mitochondrial mass markers", "12"), c("MITOCARTA_NUCLEAR_ENCODED", "1,126 nuclear MitoCarta3.0 genes", "1126"),
               c("MITOCARTA_OXPHOS_NU", "155 nuclear OXPHOS genes", "155"), c("BIOGENESIS_FULL", "314 mitochondrial biogenesis genes", "314")))
  q("Fig. 1d legend", x[2], x[3], ms$n_genes[ms$panel == x[1]], "mito_content_proxies.rds $share_stats$n_genes")
d1 <- csv("fig1d.csv")
q("Fig. 1d legend", "each of 143 nuclear MitoPathways", "143", sum(d1$layer == "pathway_lfc") / 2, "source_data/fig1d.csv (pathway_lfc rows / 2 ages)")
f1e <- csv("fig1e.csv"); dds <- reg("dds_int_run.rds"); ot <- readRDS("data/ortholog_table.rds")
ft <- ot[ot$external_gene_name != "", ]; ft <- ft[!duplicated(ft$ensembl_gene_id), ]           # R/m08: the first symbol of each ID
tsym <- unique(ft$external_gene_name[ft$ensembl_gene_id %in% rownames(dds)])
g2p <- as.data.frame(reg("mitopps_scores.rds")$gene_to_pathway)
q("Fig. 1e legend", "84 of the 87 OXPHOS subunits", "84", length(intersect(unique(g2p$Gene[g2p$Pathway == "OXPHOS subunits"]), tsym)), "mitopps_scores.rds $gene_to_pathway (OXPHOS subunits) among the table symbols of the tested genes, R/m08's route", note = "the priority score's genes")
q("Fig. 1e legend", "the 87 OXPHOS subunits", "87", f1e$n_genes[f1e$pathway == "OXPHOS subunits"], "source_data/fig1e.csv n_genes, the count the label prints (R/m40)")
f1 <- csv("fig1f.csv")
q("Fig. 1f legend", "2,000 random gene sets", "2000", tv$params$NSET, "two_timeline_verification.rds $params$NSET")
q("Fig. 1f legend", "2,000 paired draws of matched sets", "2000", s43$defs$n_set_draws, "substrate_specificity_tradeoff.rds $defs$n_set_draws")
q("Fig. 1f legend", "143 nuclear MitoPathways", "143", sum(f1$layer == "scatter") / 2, "source_data/fig1f.csv (scatter rows / 2)")
q("Fig. 1g legend", "z-scored per gene across all 24 mice", "24", nrow(gs$sample_meta), "gsva_scores.rds $sample_meta")
q("Fig. 1h legend", "0.49 times the 6W log2 fold change", "0.49", dp$defs$rate, "departure_from_myc_fade.rds $defs$rate")
q("Fig. 1h legend", "P = 0.05", "0.05", 1 - dp$defs$band_q, "departure_from_myc_fade.rds $defs$band_q", digits = 2)
q("Fig. 1h legend", "P = 0.01", "0.01", 1 - dp$defs$band_q99, "departure_from_myc_fade.rds $defs$band_q99", digits = 2)
q("Fig. 1h legend", "among the 8,774 genes", "8774", dp$band$n[dp$band$reference == "responsive"], "departure_from_myc_fade.rds $band$n (responsive)")
q("Fig. 1h legend", "|log2 fold change| >= 0.2", "0.2", cm$defs$lfc6_floor, "collapse_module_ownership.rds $defs$lfc6_floor")
q("Fig. 1h legend", "mean normalised count >= 20", "20", cm$defs$basemean_floor, "collapse_module_ownership.rds $defs$basemean_floor")
sel <- function(x) x[x$axis == "ox_ppd" & x$covariates == "epi + imm", ]
q("Fig. 1i legend", "Difference in slope, +0.78", "+0.78", sel(ci)$interaction, "two_timeline_verification.rds $coupling_interaction")
q("Fig. 1i legend", "(s.e. 0.25)", "0.25", sel(ci)$se, "two_timeline_verification.rds $coupling_interaction")
q("Fig. 1i legend", "P = 0.0052 (two-sided t-test)", "0.0052", sel(ci)$p, "two_timeline_verification.rds $coupling_interaction")
q("Fig. 1i legend", "P = 0.081 (one-sided, against 5,000 permutations)", "0.081", sel(cp)$p_emp, "two_timeline_verification.rds $coupling_perm$p_emp")
q("Fig. 1i legend", "5,000 permutations", "5000", sel(cp)$n_perm, "two_timeline_verification.rds $coupling_perm$n_perm")
i1 <- csv("fig1i.csv")
q("Fig. 1i legend", "n = 12 mice per genotype", "12", min(table(i1$genotype[i1$layer == "mice"])), "source_data/fig1i.csv")
ir <- reg("interaction_results.rds"); e1a <- csv("edfig1a.csv")
pnet <- unlist(lapply(c("myc_6W_raw", "myc_12W_raw"), function(k) { r <- as.data.frame(ir[[k]]); r$padj[match(unique(e1a$ens), rownames(r))] }))
stopifnot(length(pnet) == 2 * length(unique(e1a$ens)), sum(!is.na(pnet)) > 0)
claim("ED Fig. 1a legend", "No comparison reached P < 0.05 (independent hypothesis weighting-adjusted)", min(pnet, na.rm = TRUE) >= 0.05,
      sprintf("smallest IHW-adjusted P %.3f over %d of %d comparisons with a P", min(pnet, na.rm = TRUE), sum(!is.na(pnet)), length(pnet)), "interaction_results.rds $myc_6W_raw, $myc_12W_raw (padj)")
e1b <- csv("edfig1b.csv")
q("ED Fig. 1b legend", "the 2,648 genes changed by Myc at 6W", "2648", nrow(e1b), "source_data/edfig1b.csv")
q("ED Fig. 1b legend", "IHW-adjusted P < 0.1", "0.1", cm$defs$padj6, "collapse_module_ownership.rds $defs$padj6")
q("ED Fig. 1b legend", "|log2 fold change| >= 0.2", "0.2", cm$defs$lfc6_floor, "collapse_module_ownership.rds $defs")
q("ED Fig. 1b legend", "mean normalised count >= 20", "20", cm$defs$basemean_floor, "collapse_module_ownership.rds $defs")
c1 <- csv("edfig1c.csv"); per <- sum(c1$contrast == unique(c1$contrast)[1]); hm <- sum(c1$contrast == unique(c1$contrast)[1] & c1$category == "hallmark_msigdb")
q("ED Fig. 1c legend", "866 gene sets", "866", per, "source_data/edfig1c.csv (per contrast)")
q("ED Fig. 1c legend", "816 from the custom gene-set library", "816", per - hm, "source_data/edfig1c.csv")
q("ED Fig. 1c legend", "50 MSigDB Hallmarks", "50", hm, "source_data/edfig1c.csv")
e2b <- csv("edfig2b.csv")
q("ED Fig. 2b legend", "number of gene sets per category (986 sets)", "986", sum(e2b$Freq[e2b$layer == "sets"]), "source_data/edfig2b.csv")
e2c <- csv("edfig2c.csv")
q("ED Fig. 2c legend", "885 sets (PCA)", "885", sum(e2c$layer == "loadings"), "source_data/edfig2c.csv (loadings)")
q("ED Fig. 2c legend", "of the 885 sets, ranked", "885", sum(e2c$layer == "loadings"), "source_data/edfig2c.csv (loadings)")
for (pp in c("edfig2d", "edfig2e", "edfig2f", "edfig2g")) { x <- csv(paste0(pp, ".csv")); q(paste0("ED Fig. 2", substr(pp, 7, 7), " legend"), "143 nuclear MitoPathways", "143", length(unique(x$pathway)), paste0("source_data/", pp, ".csv")) }
x <- csv("edfig2f.csv"); q("ED Fig. 2f legend", "the seven top-level MitoPathways", "7", length(unique(x$tier)), "source_data/edfig2f.csv (tier)")
x <- csv("edfig2g.csv"); claim("ED Fig. 2g legend", "no WT change reached it (adjusted P < 0.05)", min(x$wt_padj, na.rm = TRUE) >= 0.05, sprintf("smallest WT adjusted P %.3f", min(x$wt_padj, na.rm = TRUE)), "source_data/edfig2g.csv (wt_padj)")
rl <- as.data.frame(tv$ratio_line)
q("ED Fig. 3b legend", "multiplied by 0.43", "0.43", rl$slope[1], "two_timeline_verification.rds $ratio_line (the other eight ratios)")
q("ED Fig. 3b legend", "excluding Bbc3:Bcl2l1 (the ratios fitted)", "8", rl$n_ratios[1], "two_timeline_verification.rds $ratio_line$n_ratios")
q("ED Fig. 3b legend", "across 24 mice", "24", nrow(gs$sample_meta), "gsva_scores.rds $sample_meta")
x <- csv("fig3g_right.csv"); q("Fig. 3g legend", "n = 7 randomly chosen tumours per group", "7", min(colSums(!is.na(x))), "source_data/fig3g_right.csv")
x <- csv("fig3h_right.csv"); q("Fig. 3h legend", "Cdkn2a mRNA (n = 7 tumours per group", "7", min(colSums(!is.na(x))), "source_data/fig3h_right.csv")
q("Fig. 3h legend", "in the four groups shown", "4", ncol(x), "source_data/fig3h_right.csv")
q("Fig. 3i legend", "5,000 bootstrap resamples", "5000", es$params$NBOOT, "orthotopic_escape_series.rds $params$NBOOT")
x <- csv("fig3i_right.csv"); q("Fig. 3i legend", "n = 7 tumours per arm in both", "7", min(colSums(!is.na(x))), "source_data/fig3i_right.csv")
x <- csv("edfig5d.csv"); q("ED Fig. 5d legend", "Expression of 35 genes", "35", length(unique(x$gene)), "source_data/edfig5d.csv")
q("ED Fig. 5d legend", "z-scored per gene across the 21 tumours", "21", nrow(tf$sample_table), "orthotopic_tf_activity.rds $sample_table")
for (cc5 in list(c("vs_bclxl", "+0.90", "0.61", "against Bcl-xL + EV"), c("vs_ev", "+0.84", "0.70", "against EV + EV"))) {
  r <- st[st$contrast == cc5[1], ]
  q("ED Fig. 5d legend", paste("normalised enrichment score", cc5[2], cc5[4]), cc5[2], r$NES, "orthotopic_tf_activity.rds $genes$set_test")
  q("ED Fig. 5d legend", paste0("(P = ", cc5[3], ") ", cc5[4]), cc5[3], r$pval, "orthotopic_tf_activity.rds $genes$set_test") }
f4 <- csv("fig4e.csv")
q("Fig. 4e legend", "Heatmap of fifteen BCL-2 family genes", "15", length(setdiff(unique(f4$readout), "S6")), "source_data/fig4e.csv (readouts other than S6)")
q("Fig. 4e legend", "a signature of six of them", "6", length(S6), "R/x47 SIGS$S6")
q("Fig. 4e legend", "TCGA-BRCA (n = 938)", "938", nT, "e49 $all_readouts_m3$n")
q("Fig. 4e legend", "SCAN-B (n = 3,143)", "3143", nS, "e49 $all_readouts_m3$n")
f4f <- csv("fig4f.csv"); sl <- function(k) f4f$n_model[f4f$layer == "slopes" & f4f$cohort == k][1]
q("Fig. 4f legend", "in the same tumours (n as in e), TCGA-BRCA", "938", sl("TCGA"), "source_data/fig4f.csv (slopes, n_model)")
q("Fig. 4f legend", "in the same tumours (n as in e), SCAN-B", "3143", sl("SCAN-B"), "source_data/fig4f.csv (slopes, n_model)")
q("Fig. 4g legend", "in TCGA-BRCA (n = 1,043)", "1043", max(g4$n), "source_data/fig4g.csv (n)")
stn <- as.data.frame(reg("g2_cnv_cooccurrence.rds")$stratified)
claim("Fig. 4g legend", "the PAM50 subtypes other than Normal-like", setequal(unique(g4$row), c("All tumours", "Basal", "Her2", "LumA", "LumB")) && "BRCA_Normal" %in% stn$stratum,
      paste0("drawn: ", paste(setdiff(unique(g4$row), "All tumours"), collapse = ", "), "; fitted and not drawn: Normal-like"), "source_data/fig4g.csv (row); g2_cnv_cooccurrence.rds $stratified")
q("Fig. 4g legend", "other than Normal-like (n = 35)", "35", unique(stn$n[stn$stratum == "BRCA_Normal"]), "g2_cnv_cooccurrence.rds $stratified (BRCA_Normal)")
q("Fig. 4h legend", "in three neoadjuvant chemotherapy cohorts", "3", nrow(neo_n), "e45 $plot_frame")
a6 <- csv("edfig6a.csv"); c3 <- as.data.frame(reg("e48_separation_and_fig4g.rds")$c3)
q("ED Fig. 6a legend", "TCGA-BRCA (n = 938)", "938", unique(c3$n[c3$cohort == "TCGA"]), "e48 $c3$n")
q("ED Fig. 6a legend", "SCAN-B (n = 3,143)", "3143", unique(c3$n[c3$cohort == "SCAN-B"]), "e48 $c3$n")
q("ED Fig. 6a legend", "the two OXPHOS scores, four MYC activity scores and the proliferation score", "7", length(unique(c(a6$var_row[a6$layer == "ed_a"], a6$var_col[a6$layer == "ed_a"]))), "source_data/edfig6a.csv (ed_a)")
q("ED Fig. 6a legend", "in the three neoadjuvant cohorts", "3", length(unique(a6$cohort[a6$layer == "ed_a_e39"])), "source_data/edfig6a.csv (ed_a_e39)")
c6 <- csv("edfig6c.csv")
q("ED Fig. 6c legend", "the fifteen genes of Fig. 4e and of the signature", "16", length(unique(c6$readout)), "source_data/edfig6c.csv (rows)")
q("ED Fig. 6c legend", "with all seven measures", "7", length(unique(c6$exposure)), "source_data/edfig6c.csv")
d6 <- csv("edfig6d.csv")
q("ED Fig. 6d legend", "The fifteen genes", "15", length(unique(d6$gene)), "source_data/edfig6d.csv")
q("ED Fig. 6d legend", "the four MYC x OXPHOS groups", "4", length(unique(d6$quadrant)), "source_data/edfig6d.csv")

# ---- Methods, the computational sections
cd <- reg("coldata.rds")
q("Methods, RNA-seq", "The 24 MEC samples", "24", nrow(gs$sample_meta), "gsva_scores.rds $sample_meta")
q("Methods, RNA-seq", "(six mice per age and genotype)", "6", min(table(interaction(cd$timepoint, cd$myc_status))), "coldata.rds")
m01 <- readLines("R/m01_load_data.R"); claim("Methods, RNA-seq", "retaining genes with at least 10 counts in at least four samples", any(grepl("keep <- rowSums(counts(ddsMat_int) >= 10) >= 4", m01, fixed = TRUE)), "R/m01_load_data.R:25", "code")
gap <- setdiff(rownames(dds), ft$ensembl_gene_id)
q("Methods, RNA-seq", "the 18,523 tested in the MEC data", "18523", nrow(dds), "dds_int_run.rds (rows: the genes DESeq2 tests)")
q("Methods, RNA-seq", "Genes outside it (4,400", "4400", length(gap), "dds_int_run.rds rows without a symbol in data/ortholog_table.rds")
s2m <- as.data.frame(readxl::read_xls("data/external/Mouse.MitoCarta3.0.xls", sheet = 2)); s4m <- as.data.frame(readxl::read_xls("data/external/Mouse.MitoCarta3.0.xls", sheet = 4))
ox <- trimws(strsplit(s4m$Genes[s4m$MitoPathway == "OXPHOS subunits"], ",")[[1]]); ox <- ox[!grepl("^mt-", ox)]
oxid <- s2m$EnsemblGeneID[match(ox, s2m$Symbol)]; ingap <- ox[oxid %in% gap]
claim("Methods, RNA-seq", "three OXPHOS subunits are among them (Atp5mc1, Atp5mg and Cox7b)", setequal(ingap, c("Atp5g1", "Atp5l", "Cox7b")),
      sprintf("of the %d nuclear OXPHOS subunits, by MitoCarta3.0's own Ensembl IDs, %d are tested and %d of these have no table symbol: %s (MitoCarta3.0's Atp5g1 and Atp5l are Atp5mc1 and Atp5mg)", length(ox), sum(oxid %in% rownames(dds)), length(ingap), paste(ingap, collapse = ", ")),
      "Mouse MitoCarta3.0 sheets 2 and 4; dds_int_run.rds; data/ortholog_table.rds")
q("Methods, gene sets", "986 sets", "986", sum(e2b$Freq[e2b$layer == "sets"]), "source_data/edfig2b.csv")
q("Methods, gene sets", "in nine categories", "9", length(unique(e2b$category[e2b$layer == "sets"])), "source_data/edfig2b.csv (categories)")
m20 <- readLines("R/m20_fgsea_percategory.R")
claim("Methods, gene sets", "multilevel method (eps = 0, sets of 10 to 500 genes)", any(grepl("min_sz <- 10L; max_sz <- 500L", m20, fixed = TRUE)) && any(grepl("eps = 0", m20, fixed = TRUE)), "R/m20_fgsea_percategory.R:50, 57", "code")
q("Methods, gene sets", "the 50 MSigDB Hallmark sets", "50", hm, "source_data/edfig1c.csv")
q("Methods, PCA", "(885 sets)", "885", nrow(M), "the score matrix of scripts/edfig2c.R")
q("Methods, PCA", "four mitochondrial gene sets", "4", nrow(ms), "mito_content_proxies.rds $share_stats")
mp <- reg("mitopps_scores.rds"); gp <- as.data.frame(mp$gene_to_pathway)
q("Methods, mitoPPS", "the 13 mtDNA-encoded genes", "13", length(unique(gp[[2]][gp[[1]] == mp$mtdna_pathway_name])), "mitopps_scores.rds $gene_to_pathway (the mtDNA pathway)")
q("Methods, mitoPPS", "143 nuclear MitoPathways", "143", sum(f1$layer == "scatter") / 2, "source_data/fig1f.csv")
q("Methods, random sets", "2,000 random gene sets", "2000", tv$params$NSET, "two_timeline_verification.rds $params")
q("Methods, random sets", "20 equal-sized bins", "20", tv$params$NBIN, "two_timeline_verification.rds $params$NBIN")
q("Methods, random sets", "2,000 paired draws", "2000", s43$defs$n_set_draws, "substrate_specificity_tradeoff.rds $defs")
q("Methods, attenuation", "IHW-adjusted P < 0.1", "0.1", cm$defs$padj6, "collapse_module_ownership.rds $defs")
q("Methods, attenuation", "absolute log2 fold change of at least 0.2", "0.2", cm$defs$lfc6_floor, "collapse_module_ownership.rds $defs")
q("Methods, attenuation", "mean normalised count of at least 20", "20", cm$defs$basemean_floor, "collapse_module_ownership.rds $defs")
pa <- reg("priming_arm_teb.rds")
q("Methods, ratios", "nine pro-apoptotic to anti-apoptotic Bcl-2 family gene pairs", "9", nrow(pa$priming), "priming_arm_teb.rds $priming")
q("Methods, ratios", "over the eight ratios other than Bbc3:Bcl2l1", "8", rl$n_ratios[1], "two_timeline_verification.rds $ratio_line")
m48 <- readLines("R/m48_gate_model_mouse_verification.R"); m42 <- readLines("R/m42_priming_arm_and_teb_substrate.R")
claim("Methods, ratios", "calculated per mouse from log2(normalised count + 1)", any(grepl("L  <- log2(nc + 1)", m42, fixed = TRUE)) && any(grepl("as.numeric(L[ep, ]) - as.numeric(L[ea, ])", m42, fixed = TRUE)) && any(grepl("L  <- log2(NC + 1)", m48, fixed = TRUE)),
      "the nine ratios from L = log2(normalised count + 1), as Fig. 1i's", "R/m42:14, 100-103; R/m48:8, 23", "code")
listed <- function(src, var) { l <- grep(paste0("^", var, " *<- *comp_of[(]c[(]"), src, value = TRUE); stopifnot(length(l) == 1L)
  trimws(gsub("\"", "", strsplit(sub(".*comp_of[(]c[(](.*)[)][)].*", "\\1", l), ",")[[1]])) }
imm_l <- listed(m48, "imm"); epi_l <- listed(m48, "epi")
stopifnot(identical(imm_l, listed(m42, "imm_comp")), identical(epi_l, listed(m42, "epi_comp")))
cdf <- reg("combined_df_annotated.rds"); s2e <- cdf[!is.na(cdf$mgi_symbol) & !duplicated(cdf$mgi_symbol), c("mgi_symbol", "gene")]
by_code <- function(s) s[!is.na(s2e$gene[match(s, s2e$mgi_symbol)]) & s2e$gene[match(s, s2e$mgi_symbol)] %in% rownames(dds)]   # the scripts' route
by_table <- function(s) s[s %in% ft$external_gene_name[ft$ensembl_gene_id %in% rownames(dds)]]                               # the table, read directly
IMM <- c("Ptprc", "Cd52", "Cd3e", "Cd74", "Itgam", "Ms4a1"); EPI <- c("Epcam", "Krt8", "Krt18", "Krt5", "Krt14", "Krt17", "Cdh1")
claim("Methods, ratios", "immune (Ptprc, Cd52, Cd3e, Cd74, Itgam and Ms4a1", setequal(by_code(imm_l), IMM) && setequal(by_table(imm_l), IMM) && setequal(by_code(epi_l), EPI) && setequal(epi_l, EPI),
      sprintf("R/m42 and R/m48 list %d immune genes; %d reach the composite (%s have no table symbol); the %d epithelial all do", length(imm_l), length(by_code(imm_l)), paste(setdiff(imm_l, by_code(imm_l)), collapse = " and "), length(by_code(epi_l))),
      "R/m42:28-29, R/m48:25-26; combined_df_annotated.rds and data/ortholog_table.rds, the tested genes", "code and table")
q("Methods, ratios", "5,000 permutations", "5000", sel(cp)$n_perm, "two_timeline_verification.rds $coupling_perm")
sm52 <- as.data.frame(es$sample_table)
q("Methods, orthotopic", "seven randomly selected tumours per group", "7", min(table(sm52$group)), "orthotopic_escape_series.rds $sample_table")
q("Methods, orthotopic", "The analyses used 49 tumours", "49", nrow(sm52), "orthotopic_escape_series.rds $sample_table")
q("Methods, orthotopic", "5,000 bootstrap resamples", "5000", es$params$NBOOT, "orthotopic_escape_series.rds $params")
q("Methods, orthotopic", "the 21 tumours of the vector series", "21", nrow(tf$sample_table), "orthotopic_tf_activity.rds $sample_table")
m58 <- readLines("R/m58_orthotopic_tf_activity.R")
claim("Methods, orthotopic", "at least 10 counts in at least two tumours", any(grepl("MIN_COUNT  <- 10L", m58, fixed = TRUE)) && any(grepl("MIN_SAMPLES <- 2L", m58, fixed = TRUE)), "R/m58:8-9", "code")
q("Methods, orthotopic", "the 22-gene signature", "22", sum(grepl('rep\\("C", 22\\)', m58)) * 22, "R/m58 GENES, module C", note = "module C, rep(\"C\", 22)")
v <- reg("tcga_brca_vst.rds"); nT0 <- ncol(v$mat); rm(v); s <- reg("scanb_vst.rds"); nS0 <- ncol(s$mat); rm(s); invisible(gc())
q("Methods, human", "primary tumours were retained (n = 1,095)", "1095", nT0, "tcga_brca_vst.rds (columns)")
q("Methods, human", "SCAN-B counts (GSE202203, n = 3,207)", "3207", nS0, "scanb_vst.rds (columns)")
q("Methods, human", "TCGA-BRCA (n = 938)", "938", nT, "e49")
q("Methods, human", "SCAN-B (n = 3,143)", "3143", nS, "e49")
s4 <- csv("supp_table4_coverage.csv")
q("Methods, human", "the 89 nuclear-encoded OXPHOS subunits", "89", unique(s4$genes_in_set[s4$set == "OXPHOS subunits"]), "source_data/supp_table4_coverage.csv")
q("Methods, human", "(318 genes)", "318", unique(s4$genes_in_set[s4$set == "proliferation (PROLIF_DISJOINT)"]), "source_data/supp_table4_coverage.csv")
q("Methods, human", "which left 61 genes in the reference signature", "61", unique(s4$genes_in_set[s4$set == "reference MYC (Felsher M-a)"]), "source_data/supp_table4_coverage.csv")
claim("Methods, human", "the number of genes scored for the OXPHOS, reference MYC and proliferation sets is given in Supplementary Table 4",
      setequal(unique(s4$set), c("OXPHOS subunits", "reference MYC (Felsher M-a)", "proliferation (PROLIF_DISJOINT)")),
      paste("its sets:", paste(unique(s4$set), collapse = "; ")), "source_data/supp_table4_coverage.csv")
q("Methods, BCL-2", "Twelve BH3-only and anti-apoptotic BCL-2 family genes", "12", length(TW), "R/x47 TWELVE")
q("Methods, BCL-2", "the six MitoCarta3.0 members of the twelve", "6", sum(S6 %in% hmc$Symbol), "R/x47 SIGS$S6 in Human MitoCarta3.0")
q("Methods, BCL-2", "2,000 bootstrap resamples (ED Fig. 6b)", "2000", as.numeric(sub(".*<- *([0-9]+)L.*", "\\1", grep("^BOOT_N", readLines("R/x48_separation_and_fig4g.R"), value = TRUE))), "R/x48 BOOT_N")
q("Methods, copy number", "1,043 TCGA-BRCA primary tumours", "1043", max(g4$n), "source_data/fig4g.csv")
x45 <- readLines("R/x45_fig4_human_panels.R")
claim("Methods, pCR", "fixed effect where I2 was below 50%, DerSimonian-Laird random effects otherwise", any(grepl("I2 >= 50, \"random effects\"", x45, fixed = TRUE)), "R/x45:28", "code")
for (k in c("OXPHOS, m0", "OXPHOS, m1", "Proliferation, m1")) { p0 <- pool(k)
  claim("Fig. 4h (drawn), the pooled marks", sprintf("%s: %s at I2 %.1f%%", k, p0$summary, p0$I2), (p0$I2 >= 50) == (p0$summary == "random effects"), sprintf("I2 %.1f%%, %s", p0$I2, p0$summary), "e45 $plot_frame") }

# ---- Statistics and reproducibility
lock <- jsonlite::fromJSON("renv.lock")
pv <- function(p) lock$Packages[[p]]$Version
for (pk in list(c("DESeq2", "1.52.0"), c("IHW", "1.40.0"), c("fgsea", "1.38.0"), c("GSVA", "2.6.15"), c("decoupleR", "2.17.0"), c("survival", "3.8-9")))
  claim("Statistics and reproducibility", paste(pk[1], pk[2]), identical(pv(pk[1]), pk[2]), paste("renv.lock:", pv(pk[1])), "renv.lock")
claim("Statistics and reproducibility", "R 4.6.1 and Bioconductor 3.23", identical(lock$R$Version, "4.6.1") && identical(lock$Bioconductor$Version, "3.23"), sprintf("renv.lock: R %s, Bioconductor %s", lock$R$Version, lock$Bioconductor$Version), "renv.lock")
tol <- utils::read.csv("docs/gate_step5/tolerance_ed1c_sets.csv")
q("Statistics and reproducibility", "NES varied with a median standard deviation of 0.02", "0.02", stats::median(tol$sd_10runs, na.rm = TRUE), "docs/gate_step5/tolerance_ed1c_sets.csv (sd_10runs; the gate's ten runs)")

# ---- Supplementary Table 4
pcr_n <- function(k) neo_n[neo_n$row_key == k, ]
q("Supp. Table 4", "TCGA-BRCA RNA-seq: 938 of 1,095 primary tumours (938)", "938", nT, "e49"); q("Supp. Table 4", "... of 1,095", "1095", nT0, "tcga_brca_vst.rds")
q("Supp. Table 4", "TCGA-BRCA covariates: 938", "938", nT, "e49")
q("Supp. Table 4", "TCGA-BRCA copy number: 1,043", "1043", max(g4$n), "source_data/fig4g.csv")
q("Supp. Table 4", "SCAN-B: 3,143 of 3,207 (3,143)", "3143", nS, "e49"); q("Supp. Table 4", "SCAN-B: ... of 3,207", "3207", nS0, "scanb_vst.rds")
q("Supp. Table 4", "I-SPY2: 988", "988", pcr_n("GSE194040")$n, "e45 $plot_frame"); q("Supp. Table 4", "I-SPY2: (319 pCR)", "319", pcr_n("GSE194040")$events, "e45 $plot_frame")
q("Supp. Table 4", "BrighTNess: 482", "482", pcr_n("GSE164458")$n, "e45 $plot_frame"); q("Supp. Table 4", "BrighTNess: (236 pCR)", "236", pcr_n("GSE164458")$events, "e45 $plot_frame")
neo <- reg("neoadjuvant_cohorts.rds")
q("Supp. Table 4", "Hatzis: 465 of 508 (465)", "465", pcr_n("GSE25066")$n, "e45 $plot_frame"); q("Supp. Table 4", "Hatzis: ... of 508", "508", ncol(neo$cohorts$GSE25066$expr), "neoadjuvant_cohorts.rds (GSE25066 columns)")
q("Supp. Table 4", "Hatzis: (93 pCR)", "93", pcr_n("GSE25066")$events, "e45 $plot_frame")
fr <- e41$frame
q("Supp. Table 4", "METABRIC: 1,981", "1981", mb_n, "e41 $frame"); q("Supp. Table 4", "METABRIC: (623 breast-cancer deaths)", "623", sum(fr[[grep("bcss.*event|event.*bcss|bcss_status|BCSS_event", names(fr), ignore.case = TRUE, value = TRUE)[1]]], na.rm = TRUE), "e41 $frame (BCSS events)")
q("Supp. Table 4, footnote", "the 157 tumours lacking a PAM50 subtype, an ABSOLUTE purity estimate or a leukocyte fraction", "157", nT0 - nT, "1,095 - 938")
q("Supp. Table 4, footnote", "the 64 SCAN-B tumours lacking a PAM50 subtype", "64", nS0 - nS, "3,207 - 3,143")
G <- c("TCGA-BRCA" = "TCGA-BRCA", "SCAN-B" = "SCAN-B (GSE202203)", "I-SPY2" = "I-SPY2 (GSE194040)", "BrighTNess" = "BrighTNess (GSE164458)", "Hatzis et al." = "Hatzis (GSE25066)", "METABRIC" = "METABRIC")
printed <- list("TCGA-BRCA" = c(88, 61, 316), "SCAN-B" = c(88, 61, 316), "I-SPY2" = c(88, 61, 317), "BrighTNess" = c(88, 61, 316), "Hatzis et al." = c(74, 47, 302), "METABRIC" = c(69, 59, 293))
SETS <- c("OXPHOS subunits", "reference MYC (Felsher M-a)", "proliferation (PROLIF_DISJOINT)")
for (k in names(G)) for (j in 1:3) q("Supp. Table 4, genes scored", sprintf("%s, %s", k, SETS[j]), as.character(printed[[k]][j]),
  s4$genes_scored[s4$cohort == G[[k]] & s4$set == SETS[j]], "source_data/supp_table4_coverage.csv")

Q <- do.call(rbind, rows)
# text_v2: whether the quoted words stand verbatim in the snapshot (markdown emphasis, escapes and
# citation links removed; dashes, minus, >=, x and the superscript 2 normalised). The other rows name a
# passage (a table cell, a claim, a drawn mark) rather than quote it.
norm <- function(s) {
  s <- gsub("\\[[0-9\u2013,+ -]+\\]\\(https?://[^)]*\\)", "", s); s <- gsub("[\\\\*]", "", s)
  for (p in list(c("\u2013", "-"), c("\u2014", "-"), c("\u2212", "-"), c("\u2265", ">="), c("\u2264", "<="), c("\u00d7", "x"),
                 c("\u00b2", "2"), c("\u2009", " "), c("\u00a0", " "), c("\u2019", "'"))) s <- gsub(p[1], p[2], s, fixed = TRUE)
  gsub("[[:space:]]+", " ", s)
}
TXT <- norm(paste(readLines("/Users/gs/work/myc_consolidation/manuscript/2026-11-27_nat_metab_tab_v2.md", warn = FALSE, encoding = "UTF-8"), collapse = " "))
Q$text_v2 <- ifelse(vapply(norm(Q$quoted), function(s) grepl(s, TXT, fixed = TRUE), logical(1)), "verbatim", "a passage, not verbatim")
utils::write.csv(Q, "output/scratch_closing/item2/quoted_values.csv", row.names = FALSE)
cat(sum(Q$text_v2 == "verbatim"), "of", nrow(Q), "rows quote the v2 snapshot verbatim\n")
options(width = 250)
print(Q[, c("where", "printed", "value", "matches")], right = FALSE, row.names = FALSE)
cat("\n", nrow(Q), "numbers and statements;", sum(Q$matches), "match;", sum(!Q$matches), "do not:\n")
print(Q[!Q$matches, c("where", "quoted", "printed", "rounded", "source", "note")], row.names = FALSE)
