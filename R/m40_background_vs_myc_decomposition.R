# Writes background_vs_myc.rds: the per-pathway transcript and mitoPPS ruler.
source(here::here("R", "helpers", "m00_setup_packages.R"))
source(here::here("R", "helpers", "reconcile_gene_symbols.R"))

ir  <- readRDS(here::here("output", "derived", "interaction_results.rds"))
mp  <- readRDS(here::here("output", "derived", "mitopps_scores.rds"))

universe_all <- rownames(ir$myc_6W_raw)
ens_of <- function(syms, universe = universe_all) recon_to_ensembl(syms, universe)

V  <- function(k) stats::setNames(ir[[k]]$log2FoldChange, rownames(ir[[k]]))
m6  <- V("myc_6W_raw");      m12 <- V("myc_12W_raw")
tn  <- V("timepoint_neg_raw"); tp <- V("timepoint_pos_raw")

pwise <- mp$mitopps_pairwise
tier1 <- mp$pathway_tier1_map
gp    <- mp$gene_to_pathway
pcol  <- names(gp)[1]; gcol <- names(gp)[2]

paths <- intersect(unique(pwise$pathway), names(tier1))
path_ens <- lapply(stats::setNames(paths, paths), function(p)
  ens_of(unique(gp[[gcol]][gp[[pcol]] == p])))

set_mean <- function(v) vapply(paths, function(p) {
  x <- v[path_ens[[p]]]
  if (length(x)) mean(x, na.rm = TRUE) else NA_real_
}, numeric(1))

grab <- function(k) {
  s <- pwise[pwise$contrast == k, ]
  list(diff = s$diff[match(paths, s$pathway)], padj = s$padj[match(paths, s$pathway)])
}
g_m6 <- grab("Myc_effect_6W"); g_m12 <- grab("Myc_effect_12W")
g_tn <- grab("Temporal_Myc-"); g_tp  <- grab("Temporal_Myc+")

ruler <- tibble::tibble(
  pathway = paths,
  tier    = unname(tier1[paths]),
  n_genes = vapply(path_ens, length, integer(1)),
  c_m6 = set_mean(m6), c_m12 = set_mean(m12),
  c_tn = set_mean(tn), c_tp  = set_mean(tp),
  p_m6 = g_m6$diff,    p_m12 = g_m12$diff,
  p_tn = g_tn$diff,    p_tp  = g_tp$diff,
  p_m6_padj = g_m6$padj, p_m12_padj = g_m12$padj) |>
  dplyr::mutate(c_int = c_m12 - c_m6, p_int = p_m12 - p_m6,
                is_mtdna = pathway == mp$mtdna_pathway_name) |>
  dplyr::filter(!is.na(c_m6), !is.na(p_m6))

out <- list(ruler = ruler)

saveRDS(out, here::here("output", "derived", "background_vs_myc.rds"))
