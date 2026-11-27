# Writes priming_arm_teb.rds: the apoptotic machinery, the priming ratios and two exclusion gene tables.
source(here::here("R", "helpers", "m00_setup_packages.R"))

GLOBAL_RATE <- 0.55

ir  <- readRDS(here::here("output", "derived", "interaction_results.rds"))
dds <- readRDS(here::here("output", "derived", "dds_int_run.rds"))
cdf <- readRDS(here::here("output", "derived", "combined_df_annotated.rds"))

CONTRASTS <- c("myc_6W_raw", "myc_12W_raw", "timepoint_neg_raw", "timepoint_pos_raw",
               "interaction_raw")
D  <- lapply(ir[CONTRASTS], as.data.frame)
nc <- DESeq2::counts(dds, normalized = TRUE)
L  <- log2(nc + 1)
sm <- as.data.frame(SummarizedExperiment::colData(dds))
sm$group <- factor(sm$group, levels = c("6W_neg", "6W_pos", "12W_neg", "12W_pos"))
sm$tp    <- stats::relevel(as.factor(sm$timepoint),  "6W")
sm$myc   <- stats::relevel(as.factor(sm$myc_status), "neg")

sym2ens <- cdf[!is.na(cdf$mgi_symbol) & !duplicated(cdf$mgi_symbol), c("mgi_symbol", "gene")]
ens_of  <- function(s) sym2ens$gene[match(s, sym2ens$mgi_symbol)]
zrow    <- function(m) t(scale(t(m)))
comp_of <- function(syms) {
  e <- ens_of(syms); e <- e[!is.na(e) & e %in% rownames(L)]
  colMeans(zrow(L[e, , drop = FALSE]))
}

epi_comp <- comp_of(c("Epcam", "Krt8", "Krt18", "Krt5", "Krt14", "Cdh1", "Krt17"))
imm_comp <- comp_of(c("Ptprc", "Cd52", "Cd3e", "Lyz2", "Cd74", "H2-Aa", "Itgam", "Ms4a1"))

roster <- tibble::tribble(
  ~gene,      ~arm,
  "Htra2",    "execution (IMS protease)",
  "Diablo",   "execution (IAP antagonist)",
  "Cycs",     "execution (apoptosome)",
  "Apaf1",    "execution (apoptosome)",
  "Casp9",    "execution (apoptosome)",
  "Casp3",    "execution (effector caspase)",
  "Bax",      "effector (pro)",
  "Bak1",     "effector (pro)",
  "Bbc3",     "BH3-only trigger (PUMA)",
  "Bcl2l11",  "BH3-only trigger (BIM)",
  "Pmaip1",   "BH3-only trigger (NOXA)",
  "Bid",      "BH3-only trigger",
  "Bmf",      "BH3-only trigger",
  "Bcl2l1",   "brake (Bcl-xL)",
  "Mcl1",     "brake",
  "Bcl2",     "brake",
  "Xiap",     "brake (IAP)",
  "Birc5",    "brake (IAP, survivin)",
  "Tomm20",   "biogenesis / import",
  "Tomm22",   "biogenesis / import",
  "Tomm40",   "biogenesis / import",
  "Timm23",   "biogenesis / import",
  "Timm44",   "biogenesis / import",
  "Hspd1",    "biogenesis / import",
  "Immt",     "biogenesis / import",
  "Opa1",     "biogenesis / import",
  "Atp5f1a",  "OXPHOS subunit (blot: Atp5a)",
  "Uqcrc2",   "OXPHOS subunit (blot)",
  "Ndufb8",   "OXPHOS subunit (blot)",
  "Sdhb",     "OXPHOS subunit (blot)",
  "Cox4i1",   "OXPHOS subunit",
  "mt-Co1",   "OXPHOS subunit (mtDNA, blot: Mt-Co1)",
  "Vdac1",    "outer membrane",
  "Esrra",    "biogenesis TF (PGC1a axis)",
  "Nrf1",     "biogenesis TF (PGC1a axis)",
  "Gabpa",    "biogenesis TF (PGC1a axis)",
  "Ppargc1a", "biogenesis coactivator (PGC1a -- see note, baseMean too low)",
  "Ppargc1b", "biogenesis coactivator",
  "Tfam",     "mtDNA machinery")

pull <- function(genes) {
  e  <- ens_of(genes)
  ok <- !is.na(e) & e %in% rownames(D$myc_6W_raw)
  g  <- function(contrast, col) D[[contrast]][match(e[ok], rownames(D[[contrast]])), col]
  tibble::tibble(
    gene            = genes[ok],
    baseMean        = round(g("myc_6W_raw", "baseMean")),
    lfc_myc_6W      = g("myc_6W_raw",        "log2FoldChange"),
    padj_myc_6W     = g("myc_6W_raw",        "padj"),
    lfc_myc_12W     = g("myc_12W_raw",       "log2FoldChange"),
    padj_myc_12W    = g("myc_12W_raw",       "padj"),
    lfc_wt_time     = g("timepoint_neg_raw", "log2FoldChange"),
    padj_wt_time    = g("timepoint_neg_raw", "padj"),
    lfc_myc_time    = g("timepoint_pos_raw", "log2FoldChange"),
    padj_myc_time   = g("timepoint_pos_raw", "padj"),
    lfc_interaction = g("interaction_raw",   "log2FoldChange"),
    padj_interaction= g("interaction_raw",   "padj"))
}

machinery <- pull(roster$gene) |>
  dplyr::left_join(roster, by = "gene") |>
  dplyr::mutate(
    retention = ifelse(abs(lfc_myc_6W) >= 0.2, round(lfc_myc_12W / lfc_myc_6W, 2), NA_real_),
    vs_global = ifelse(is.na(retention), NA_character_,
                       ifelse(retention < GLOBAL_RATE - 0.15, "below global",
                       ifelse(retention > GLOBAL_RATE + 0.15, "above global", "at global"))))

ratio_of <- function(pro, anti) {
  ep <- ens_of(pro); ea <- ens_of(anti)
  as.numeric(L[ep, ]) - as.numeric(L[ea, ])
}
fit_ratio <- function(r, adjust = FALSE) {
  d  <- data.frame(r = r, tp = sm$tp, myc = sm$myc, epi = epi_comp, imm = imm_comp)
  fo <- if (adjust) r ~ tp * myc + epi + imm else r ~ tp * myc
  m  <- summary(stats::lm(fo, d))$coefficients
  d6 <- m["mycpos", "Estimate"]; i <- m["tp12W:mycpos", "Estimate"]
  c(d6 = d6, p6 = m["mycpos", "Pr(>|t|)"],
    d12 = d6 + i, int = i, int_p = m["tp12W:mycpos", "Pr(>|t|)"])
}

pair_panel <- tibble::tribble(
  ~pro,      ~anti,
  "Bax",     "Bcl2l1",
  "Bbc3",    "Bcl2l1",
  "Bcl2l11", "Bcl2l1",
  "Bak1",    "Bcl2l1",
  "Bid",     "Bcl2l1",
  "Bmf",     "Bcl2l1",
  "Pmaip1",  "Bcl2l1",
  "Bax",     "Mcl1",
  "Bbc3",    "Mcl1")

priming <- dplyr::bind_rows(lapply(seq_len(nrow(pair_panel)), function(i) {
  p <- pair_panel$pro[i]; a <- pair_panel$anti[i]
  r <- ratio_of(p, a); f0 <- fit_ratio(r, FALSE); f1 <- fit_ratio(r, TRUE)
  tibble::tibble(
    pair = paste0(p, ":", a), pro = p, anti = a,
    d6 = f0[["d6"]], p6 = f0[["p6"]], d12 = f0[["d12"]],
    retention = f0[["d12"]] / f0[["d6"]], int = f0[["int"]], int_p = f0[["int_p"]],
    d6_adj = f1[["d6"]], p6_adj = f1[["p6"]], int_adj = f1[["int"]], int_p_adj = f1[["int_p"]])
})) |>
  dplyr::mutate(int_p_bh = stats::p.adjust(int_p, "BH"))

exclusions <- list(
  p53_axis        = pull(c("Trp53", "Mdm2", "Cdkn1a", "Cdkn2a", "Trp53inp1", "Zmat3",
                           "Eda2r", "Phlda3", "Ccng1")),
  puma_inputs     = pull(c("E2f1", "Trp73", "Atf4", "Ddit3", "Trib3", "Chac1",
                           "Foxo1", "Foxo3", "Foxo4", "Sesn2", "Eif2ak3", "Nupr1")))

out <- list(machinery = machinery, priming = priming, exclusions = exclusions,
  axis_scores       = tibble::as_tibble(c(list(sample = colnames(L)))))

saveRDS(out, here::here("output", "derived", "priming_arm_teb.rds"))
