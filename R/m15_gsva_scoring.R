# Writes gsva_scores.rds: GSVA scores of the library gene sets per mouse.
source(here::here("R", "helpers", "m00_setup_packages.R"))

dds_int   <- readRDS(here::here("output", "derived", "dds_int_run.rds"))
ortholog  <- readRDS(here::here("data", "ortholog_table.rds"))
provenance <- readr::read_csv(
  here::here("data", "genesets_from_library", "provenance_table.csv"),
  show_col_types = FALSE
)

gmt_dir  <- here::here("data", "genesets_from_library", "by_category")
gmt_files <- list.files(gmt_dir, pattern = "_mouse\\.gmt$", full.names = TRUE)

vsd      <- DESeq2::vst(dds_int, blind = FALSE)
vst_mat  <- SummarizedExperiment::assay(vsd)

ens2sym <- ortholog |>
  dplyr::select(ensembl_gene_id, external_gene_name) |>
  dplyr::filter(!is.na(external_gene_name), external_gene_name != "") |>
  dplyr::distinct(ensembl_gene_id, .keep_all = TRUE)

vst_df <- tibble::as_tibble(vst_mat, rownames = "ensembl_gene_id") |>
  dplyr::inner_join(ens2sym, by = "ensembl_gene_id")

sample_cols <- colnames(vst_mat)
vst_collapsed <- vst_df |>
  dplyr::mutate(row_mean = rowMeans(dplyr::across(dplyr::all_of(sample_cols)))) |>
  dplyr::arrange(external_gene_name, dplyr::desc(row_mean)) |>
  dplyr::distinct(external_gene_name, .keep_all = TRUE)

expr_mat <- vst_collapsed |>
  dplyr::select(dplyr::all_of(sample_cols)) |>
  as.matrix()
rownames(expr_mat) <- vst_collapsed$external_gene_name

all_pathways <- unlist(
  lapply(gmt_files, fgsea::gmtPathways),
  recursive = FALSE
)

gsva_tags   <- provenance$set_name[provenance$method %in% c("gsva", "both")]
pathways    <- all_pathways[names(all_pathways) %in% gsva_tags]

source(here::here("R", "helpers", "reconcile_gene_symbols.R"))
.sync    <- recon_current_map(unique(unlist(pathways, use.names = FALSE)))
pathways <- lapply(pathways, function(genes) {
  m <- .sync[genes]; unique(ifelse(is.na(m), genes, unname(m)))
})

min_sz <- 5L

gp <- GSVA::gsvaParam(
  exprData = expr_mat,
  geneSets = pathways,
  kcdf     = "Gaussian",
  minSize  = min_sz,
  maxSize  = Inf
)
gsva_scores <- GSVA::gsva(gp, verbose = TRUE)

gsva_scores <- gsva_scores[, colnames(expr_mat), drop = FALSE]

set_meta <- provenance |>
  dplyr::filter(set_name %in% rownames(gsva_scores)) |>
  dplyr::select(set_name, category_primary, category, method, size_mouse) |>
  dplyr::arrange(match(set_name, rownames(gsva_scores)))

sample_meta <- as.data.frame(SummarizedExperiment::colData(dds_int))

gsva_out <- list(scores = gsva_scores, set_meta = set_meta, sample_meta = sample_meta,
                 expr_mat = expr_mat, pathways = pathways)

saveRDS(gsva_out, here::here("output", "derived", "gsva_scores.rds"))
