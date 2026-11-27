# Writes mito_content_proxies.rds: the expression share of four mitochondrial modules per mouse and their tests.
source(here::here("R", "helpers", "m00_setup_packages.R"))
source(here::here("R", "helpers", "reconcile_gene_symbols.R"))

group_levels <- c("6W_neg", "6W_pos", "12W_neg", "12W_pos")

dds <- readRDS(here::here("output", "derived", "dds_int_run.rds"))
sm  <- as.data.frame(SummarizedExperiment::colData(dds))
sm$timepoint  <- stats::relevel(as.factor(sm$timepoint),  "6W")
sm$myc_status <- stats::relevel(as.factor(sm$myc_status), "neg")
sm$group      <- factor(sm$group, levels = group_levels)
samples       <- colnames(dds)

cts <- readRDS(here::here("output", "derived", "count_matrix.rds"))
cts <- cts[, samples, drop = FALSE]
ens_of  <- function(syms, universe = rownames(cts)) recon_to_ensembl(syms, universe)

gmt <- fgsea::gmtPathways(
  here::here("data", "genesets_from_library", "mammary_mito_myc_metab_v1_mouse.gmt"))

mp  <- readRDS(here::here("output", "derived", "mitopps_scores.rds"))

mt_syms <- mp$mtdna_genes_separated
mt_ens  <- ens_of(mt_syms)

mass_roster <- tibble::tribble(
  ~gene,      ~arm,
  "Vdac1",    "OMM_structural",
  "Vdac2",    "OMM_structural",
  "Vdac3",    "OMM_structural",
  "Tomm20",   "OMM_structural",
  "Tomm22",   "OMM_structural",
  "Tomm40",   "OMM_structural",
  "Tspo",     "OMM_structural",
  "Cs",       "matrix_IMM",
  "Immt",     "matrix_IMM",
  "Slc25a3",  "matrix_IMM",
  "Timm23",   "matrix_IMM",
  "Timm44",   "matrix_IMM",
  "Hspa9",    "chaperone",
  "Hspd1",    "chaperone")

mass_nochap <- mass_roster$gene[mass_roster$arm != "chaperone"]

panel_roster <- tibble::tribble(
  ~panel,                     ~source,   ~tag,
  "MITOCARTA_NUCLEAR_ENCODED","gmt",     "compartment",
  "MASS_MARKERS_NOCHAP",      "roster",  "mass proxy (claim-bearing)",
  "BIOGENESIS_FULL",          "derived", "biogenesis machinery (claim-bearing)",
  "MITOCARTA_OXPHOS_NU",      "gmt",     "OXPHOS (reconciles script 29)")

gmt_panels <- panel_roster$panel[panel_roster$source == "gmt"]

panel_syms <- c(
  stats::setNames(lapply(gmt_panels, function(p) gmt[[p]]), gmt_panels),
  list(BIOGENESIS_FULL     = union(gmt[["MITOCARTA_MITOCHONDRIAL_CENTRAL_DOGMA"]],
                                   gmt[["MITOCARTA_PROTEIN_IMPORT_SORTING_AND_HOMEOSTASIS"]]),
       MASS_MARKERS_NOCHAP = mass_nochap))
panel_syms <- panel_syms[panel_roster$panel]
panel_ens  <- lapply(panel_syms, ens_of)

panel_roster$n_genes <- vapply(panel_ens, length, integer(1))

den_all  <- colSums(cts)
den_nomt <- colSums(cts[setdiff(rownames(cts), mt_ens), , drop = FALSE])

share_of <- function(ens, den) 100 * colSums(cts[ens, , drop = FALSE]) / den

shares <- purrr::map_dfr(names(panel_ens), function(p) {
  tibble::tibble(
    panel      = p,
    sample     = samples,
    group      = sm$group,
    timepoint  = sm$timepoint,
    myc_status = sm$myc_status,
    share_all  = share_of(panel_ens[[p]], den_all),
    share_nomt = share_of(panel_ens[[p]], den_nomt))
})

share_stat_one <- function(y, label, denominator, meta = sm) {
  d   <- data.frame(y = y, myc = meta$myc_status, tp = meta$timepoint, grp = meta$group)
  wsd <- sqrt(mean(tapply(d$y, d$grp, stats::var)))
  ma  <- summary(stats::lm(y ~ myc + tp, d))$coefficients["mycpos", ]
  mi  <- summary(stats::lm(y ~ tp * myc, d))$coefficients["tp12W:mycpos", ]
  wt  <- summary(stats::lm(y ~ tp, subset(d, myc == "neg")))$coefficients["tp12W", ]
  mc  <- summary(stats::lm(y ~ tp, subset(d, myc == "pos")))$coefficients["tp12W", ]
  gm  <- tapply(d$y, d$grp, mean)
  tibble::tibble(
    panel = label, denominator = denominator, within_sd = wsd,
    geno_beta = unname(ma["Estimate"]), geno_d = unname(ma["Estimate"]) / wsd,
    geno_p = unname(ma["Pr(>|t|)"]),
    int_beta = unname(mi["Estimate"]), int_p = unname(mi["Pr(>|t|)"]),
    wt_temporal_beta = unname(wt["Estimate"]), wt_temporal_p = unname(wt["Pr(>|t|)"]),
    myc_temporal_beta = unname(mc["Estimate"]), myc_temporal_p = unname(mc["Pr(>|t|)"]),
    m6_neg = unname(gm["6W_neg"]),   m6_pos  = unname(gm["6W_pos"]),
    m12_neg = unname(gm["12W_neg"]), m12_pos = unname(gm["12W_pos"]))
}

share_stats <- purrr::map_dfr(names(panel_ens), function(p) {
  s <- shares[shares$panel == p, ]
  dplyr::bind_rows(
    share_stat_one(log2(s$share_nomt), p, "share_nomt"))
}) |>
  dplyr::left_join(panel_roster[, c("panel", "tag", "n_genes")], by = "panel")

content_out <- list(shares = shares, share_stats = share_stats)

saveRDS(content_out, here::here("output", "derived", "mito_content_proxies.rds"))
