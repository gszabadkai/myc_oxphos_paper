# Writes collapse_module_ownership.rds: the collapse genes and the fitted global fade rate.
source(here::here("R", "helpers", "m00_setup_packages.R"))
source(here::here("R", "helpers", "reconcile_gene_symbols.R"))

PADJ6       <- 0.1
LFC6_FLOOR  <- 0.2
BM_FLOOR    <- 20

ir   <- readRDS(here::here("output", "derived", "interaction_results.rds"))
cdf  <- readRDS(here::here("output", "derived", "combined_df_annotated.rds"))

CONTRASTS <- c("myc_6W_raw", "myc_12W_raw", "timepoint_neg_raw", "timepoint_pos_raw",
               "interaction_raw")
D  <- lapply(ir[CONTRASTS], as.data.frame)

universe_all <- rownames(D$myc_6W_raw)
V   <- function(k) stats::setNames(D[[k]]$log2FoldChange, rownames(D[[k]]))
m6  <- V("myc_6W_raw");        m12 <- V("myc_12W_raw")
bm  <- stats::setNames(D$myc_6W_raw$baseMean, rownames(D$myc_6W_raw))

se6  <- stats::setNames(D$myc_6W_raw$lfcSE,  rownames(D$myc_6W_raw))
se12 <- stats::setNames(D$myc_12W_raw$lfcSE, rownames(D$myc_12W_raw))
padj6 <- stats::setNames(D$myc_6W_raw$padj,  rownames(D$myc_6W_raw))

keep_rep <- universe_all[abs(m6) >= LFC6_FLOOR & bm >= BM_FLOOR & is.finite(m12)]
keep6    <- keep_rep[!is.na(padj6[keep_rep]) & padj6[keep_rep] < PADJ6]

rate_fit  <- stats::lm(m12[keep6] ~ 0 + m6[keep6])
RATE_HAT  <- unname(stats::coef(rate_fit)[1])

stat_for <- function(g) {
  ra <- sign(m6[g]) * (m12[g] - RATE_HAT * m6[g])
  sr <- sqrt(se12[g]^2 + RATE_HAT^2 * se6[g]^2)
  list(resid_aligned = as.numeric(ra), se_resid = as.numeric(sr),
       z_resid = as.numeric(ra / sr), retention = as.numeric(m12[g] / m6[g]))
}
S <- stat_for(keep_rep)

collapse_genes <- tibble::tibble(
  ens = keep_rep, gene = cdf$mgi_symbol[match(keep_rep, cdf$gene)],
  baseMean = as.numeric(bm[keep_rep]),
  lfc_6W = as.numeric(m6[keep_rep]), lfc_12W = as.numeric(m12[keep_rep]),
  padj_6W = as.numeric(padj6[keep_rep]),
  resid_aligned = S$resid_aligned, se_resid = S$se_resid, z_resid = S$z_resid,
  retention = S$retention, ret_minus_rate = S$retention - RATE_HAT,
  myc_induced = as.numeric(m6[keep_rep]) > 0,
  in_ranking = keep_rep %in% keep6) |>
  dplyr::mutate(pct_z = 100 * rank(z_resid) / dplyr::n()) |>
  dplyr::arrange(z_resid)

out <- list(collapse_genes = collapse_genes,
  defs = list(global_rate_fitted = RATE_HAT, padj6 = PADJ6,
              lfc6_floor = LFC6_FLOOR, basemean_floor = BM_FLOOR))

saveRDS(out, here::here("output", "derived", "collapse_module_ownership.rds"))
