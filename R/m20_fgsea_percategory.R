# Writes fgsea_percategory.rds: fGSEA per gene-set category on the 6W and 12W genotype contrasts.
source(here::here("R", "helpers", "m00_setup_packages.R"))

ir       <- readRDS(here::here("output", "derived", "interaction_results.rds"))
ortholog <- readRDS(here::here("data", "ortholog_table.rds"))
prov     <- readr::read_csv(
  here::here("data", "genesets_from_library", "provenance_table.csv"),
  show_col_types = FALSE)
fgsea_ok <- prov$set_name[prov$fgsea_eligible]

gmt_dir   <- here::here("data", "genesets_from_library", "by_category")
gmt_files <- list.files(gmt_dir, pattern = "_mouse\\.gmt$", full.names = TRUE)

ens2sym <- ortholog |>
  dplyr::select(ensembl_gene_id, external_gene_name) |>
  dplyr::filter(!is.na(external_gene_name), external_gene_name != "") |>
  dplyr::distinct(ensembl_gene_id, .keep_all = TRUE)

make_ranks <- function(res) {
  df <- tibble::as_tibble(as.data.frame(res), rownames = "ensembl_gene_id") |>
    dplyr::filter(!is.na(stat)) |>
    dplyr::inner_join(ens2sym, by = "ensembl_gene_id") |>
    dplyr::group_by(external_gene_name) |>
    dplyr::slice_max(abs(stat), n = 1, with_ties = FALSE) |>
    dplyr::ungroup() |>
    dplyr::arrange(dplyr::desc(stat))
  stats::setNames(df$stat, df$external_gene_name)
}

rankings <- list(
  myc_6W        = ir$myc_6W_raw,
  myc_12W       = ir$myc_12W_raw
)
ranks_list <- lapply(rankings, make_ranks)

cat_pathways <- lapply(gmt_files, function(f) {
  p <- fgsea::gmtPathways(f)
  p[names(p) %in% fgsea_ok]
})
names(cat_pathways) <- sub("_mouse\\.gmt$", "", basename(gmt_files))

source(here::here("R", "helpers", "reconcile_gene_symbols.R"))
.sync <- recon_current_map(unique(unlist(cat_pathways, use.names = FALSE)))
cat_pathways <- lapply(cat_pathways, function(cat) lapply(cat, function(genes) {
  m <- .sync[genes]; unique(ifelse(is.na(m), genes, unname(m)))
}))

cat_pathways[["hallmark_msigdb"]] <- fgsea::gmtPathways(here::here("data", "msigdb_hallmark_mouse.gmt"))

min_sz <- 10L; max_sz <- 500L

run_one <- function(ranks, pathways, ranking_name, category_name) {
  if (length(pathways) == 0) return(NULL)
  set.seed(42)
  res <- tryCatch(
    suppressWarnings(fgsea::fgsea(pathways = pathways, stats = ranks,
                                  minSize = min_sz, maxSize = max_sz, eps = 0)),
    error = function(e) NULL)
  if (is.null(res) || nrow(res) == 0) return(NULL)
  tibble::as_tibble(res) |>
    dplyr::transmute(ranking = ranking_name, category = category_name,
                     pathway, NES, pval, padj_within_category = padj,
                     size, leadingEdge)
}

fgsea_all <- purrr::map_dfr(names(ranks_list), function(rn)
  purrr::map_dfr(names(cat_pathways), function(cn)
    run_one(ranks_list[[rn]], cat_pathways[[cn]], rn, cn)))

fgsea_out <- list(
  fgsea      = fgsea_all)

saveRDS(fgsea_out, here::here("output", "derived", "fgsea_percategory.rds"))
