# Writes tcga_brca_mito_scores.rds: TCGA-BRCA mitochondrial arms by GSVA and mitoPPS, with their set definitions.
source(here::here("R", "helpers", "v00_setup_packages.R"))
source(here::here("R", "helpers", "symbol_map.R"))

G7_MIN_SET_GENES  <- 3L

MTDNA_PATHWAY <- "mtDNA-encoded OXPHOS subunits"

vst <- readRDS(file.path(DIR_RESULTS, "tcga_brca_vst.rds"))
E <- vst$mat

lin <- readRDS(file.path(DIR_RESULTS, "tcga_brca_linear.rds"))
L <- lin$mat

mitocarta_inventory  <- suppressWarnings(readxl::read_xls(PATH_MITOCARTA, sheet = 2))
mitocarta_pathways   <- suppressWarnings(readxl::read_xls(PATH_MITOCARTA, sheet = 4))

mitocarta_pathways <- mitocarta_pathways %>% dplyr::filter(!is.na(MitoPathway))

g1 <- readRDS(file.path(DIR_RESULTS, "g1_overlap_audit.rds"))
felsher_stripped <- g1$estimators_stripped$FELSHER

hallmark <- fgsea::gmtPathways(here::here("data", "msigdb_hallmark_human.gmt"))
hm_e2f <- unique(hallmark[["HALLMARK_E2F_TARGETS"]])
hm_g2m <- unique(hallmark[["HALLMARK_G2M_CHECKPOINT"]])

MATRIX_SYMBOLS <- rownames(E)

.split_genes <- function(x) trimws(unlist(strsplit(x, ",", fixed = TRUE)))

mito_paths_raw <- stats::setNames(
  lapply(mitocarta_pathways$Genes, .split_genes),
  mitocarta_pathways$MitoPathway
)

mtdna_genes <- grep("^MT-", unique(mitocarta_inventory$Symbol), value = TRUE)

mito_paths <- lapply(mito_paths_raw, function(g) setdiff(g, mtdna_genes))
mito_paths[[MTDNA_PATHWAY]] <- mtdna_genes

ARM_PATHWAYS <- list(
  "OXPHOS subunits"          = "OXPHOS subunits",
  "OXPHOS umbrella"          = "OXPHOS",
  "OXPHOS assembly factors"  = "OXPHOS assembly factors",
  "Mitochondrial ribosome"   = "Mitochondrial ribosome",
  "Nucleotide metabolism"    = "Nucleotide metabolism",
  "ROS and glutathione"      = "ROS and glutathione metabolism",
  "TCA cycle"                = "TCA cycle",
  "Amino acid metabolism"    = "Amino acid metabolism",
  "Lipid metabolism"         = "Lipid metabolism",
  "Fatty acid oxidation"     = c("Fatty acid oxidation", "Carnitine shuttle"),
  "Folate and 1-C"           = "Folate and 1-C metabolism",
  "Glycine metabolism"       = "Glycine metabolism",
  "mtDNA-encoded OXPHOS"     = MTDNA_PATHWAY,
  "CI subunits"              = "CI subunits",
  "CII subunits"             = "CII subunits",
  "CIII subunits"            = "CIII subunits",
  "CIV subunits"             = "CIV subunits",
  "CV subunits"              = "CV subunits"
)

PROLIF_STD      <- union(hm_e2f, hm_g2m)
PROLIF_DISJOINT <- setdiff(PROLIF_STD, felsher_stripped)

arm_sets <- stats::setNames(
  lapply(ARM_PATHWAYS,
         function(p) unique(unlist(mito_paths[p], use.names = FALSE))),
  names(ARM_PATHWAYS))
covariate_sets <- list(PROLIF_STD = PROLIF_STD, PROLIF_DISJOINT = PROLIF_DISJOINT)

sym <- .build_symbol_map(c(unlist(arm_sets, use.names = FALSE),
                           unlist(covariate_sets, use.names = FALSE),
                           unlist(mito_paths, use.names = FALSE)))
.remap <- function(g) unique(unname(sym$map[g]))

arm_sets       <- lapply(arm_sets, .remap)
covariate_sets <- lapply(covariate_sets, .remap)
mito_paths     <- lapply(mito_paths, .remap)

.in_matrix <- function(g) intersect(g, MATRIX_SYMBOLS)

all_scored <- c(arm_sets, covariate_sets)

.PIN_A <- MATRIX_SYMBOLS[c(TRUE, FALSE)]
.PIN_B <- MATRIX_SYMBOLS[c(FALSE, TRUE)]

.gsva_batch <- function(sets) {
  present <- lapply(sets, .in_matrix)
  wanted <- names(present)
  present[[".PIN_A"]] <- .PIN_A
  present[[".PIN_B"]] <- .PIN_B

  par <- GSVA::gsvaParam(exprData = E, geneSets = present, kcdf = "Gaussian",
                         minSize = G7_MIN_SET_GENES, maxSize = Inf)
  s <- GSVA::gsva(par, verbose = FALSE)

  s[wanted, , drop = FALSE]
}

gsva_all  <- .gsva_batch(all_scored)
gsva_arms <- gsva_all[names(arm_sets), , drop = FALSE]
gsva_cov  <- gsva_all[names(covariate_sets), , drop = FALSE]

.pathway_score_matrix <- function(sets, min_genes = G7_MIN_SET_GENES) {
  present <- lapply(sets, .in_matrix)
  present <- present[vapply(present, length, integer(1)) >= min_genes]
  out <- t(vapply(present, function(g) colMeans(L[g, , drop = FALSE]),
                  numeric(ncol(L))))
  rownames(out) <- names(present)
  colnames(out) <- colnames(L)
  out
}

S_universe <- .pathway_score_matrix(mito_paths)

.mitopps_query <- function(Sq, Su) {
  N <- ncol(Su); P <- nrow(Su)
  Bi  <- 1 / Su
  A   <- (Sq %*% t(Bi)) / N
  out <- Sq * ((1 / A) %*% Bi) / P
  dimnames(out) <- list(rownames(Sq), colnames(Sq))
  out
}

S_arms <- .pathway_score_matrix(arm_sets)

arm_universe_path <- vapply(names(arm_sets), function(a) {
  p <- ARM_PATHWAYS[[a]]
  if (!is.null(p) && length(p) == 1L && p %in% rownames(S_universe)) p
  else NA_character_
}, character(1))

.arm_universe <- function(a) {
  hold <- arm_universe_path[[a]]
  if (is.na(hold)) S_universe
  else S_universe[setdiff(rownames(S_universe), hold), , drop = FALSE]
}

mitopps_arms <- t(vapply(names(arm_sets), function(a)
  as.numeric(.mitopps_query(S_arms[a, , drop = FALSE], .arm_universe(a))),
  numeric(ncol(L))))
colnames(mitopps_arms) <- colnames(L)

mito <- list(
  gsva_arms        = gsva_arms,
  mitopps_arms     = mitopps_arms,
  gsva_cov         = gsva_cov,
  arm_sets         = arm_sets,
  covariate_sets   = covariate_sets,
  mito_paths       = mito_paths,
  arm_universe_path = arm_universe_path
)

saveRDS(mito, file.path(DIR_RESULTS, "tcga_brca_mito_scores.rds"))
