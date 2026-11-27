# Writes pathway_loading.rds: the gene-set classification by PC1 loading.
source(here::here("R", "helpers", "m00_setup_packages.R"))

gs    <- readRDS(here::here("output", "derived", "gsva_scores.rds"))

sm       <- gs$sample_meta
set_meta <- gs$set_meta
pathways <- gs$pathways
expr     <- gs$expr_mat

M_gsva <- gs$scores

meta <- data.frame(timepoint  = factor(sm$timepoint),
                   myc_status = factor(sm$myc_status))
X   <- stats::model.matrix(~ timepoint * myc_status, data = meta)

sets_universe <- rownames(M_gsva)
pw <- pathways[intersect(names(pathways), sets_universe)]

row_z <- function(mat) {
  z <- t(scale(t(mat)))
  z[is.finite(rowSums(z)), , drop = FALSE]
}
score_linear <- function(gene_z) {
  t(vapply(sets_universe, function(s) {
    g <- intersect(pw[[s]], rownames(gene_z))
    if (length(g) < 5L) return(rep(NA_real_, ncol(gene_z)))
    colMeans(gene_z[g, , drop = FALSE])
  }, numeric(ncol(gene_z))))
}
M_z <- score_linear(row_z(expr))

common_sets <- intersect(rownames(M_z)[stats::complete.cases(M_z)],
                         rownames(M_gsva)[stats::complete.cases(M_gsva)])
M_z    <- M_z[common_sets, , drop = FALSE]

global_mean <- function(M) colMeans(M, na.rm = TRUE)
resid_on    <- function(M, XX) t(qr.resid(qr(XX), t(M)))
pc1_oriented <- function(Mres, gm) {
  pc <- stats::prcomp(t(Mres), center = TRUE, scale. = FALSE)
  g  <- pc$x[, 1]
  if (suppressWarnings(stats::cor(g, gm)) < 0) { g <- -g; pc$rotation[, 1] <- -pc$rotation[, 1] }
  list(g = g, var = pc$sdev^2 / sum(pc$sdev^2), load = pc$rotation[, 1], eig = pc$sdev^2)
}

Sd  <- resid_on(M_z, X)

gm_z          <- global_mean(M_z)
G_bio_design  <- pc1_oriented(Sd,  gm_z)
loading_movement <- tibble::tibble(
  set = rownames(Sd),
  lambda_design = as.numeric(suppressWarnings(stats::cor(t(Sd),  G_bio_design$g))),
  category = set_meta$category_primary[match(set, set_meta$set_name)])

mito_classification <- loading_movement |>
  dplyr::transmute(
    set,
    lambda_design,
    abs_load  = abs(lambda_design),
    category  = dplyr::coalesce(category, ""),
    name_mito = grepl("_MITO$|_MITO_|MITO_NU|^MITO_|CORE_MITO", set)) |>
  dplyr::mutate(
    mito_defined = category == "MitoCarta" | name_mito |
                   (category == "Metabolism" &
                    grepl("OXPHOS|KREBS|TCA|ELECTRON|RESPIRAT", set)),
    is_construction_mito = name_mito,
    class3 = dplyr::case_when(
      category == "MitoCarta" ~ "mitocarta_proper",
      is_construction_mito    ~ "construction_MITO",
      mito_defined            ~ "mitocarta_proper",
      TRUE                    ~ "non_mito")) |>
  dplyr::arrange(dplyr::desc(abs_load)) |>
  dplyr::mutate(load_rank = dplyr::row_number())

pl_out <- list(mito_classification = mito_classification)

saveRDS(pl_out, here::here("output", "derived", "pathway_loading.rds"))
