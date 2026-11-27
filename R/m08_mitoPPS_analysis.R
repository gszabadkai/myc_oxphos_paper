# Writes mitopps_scores.rds: mitoPPS per sample and pathway, its pairwise tests and the pathway annotations.
source(here::here("R", "helpers", "m00_setup_packages.R"))

dds_int <- readRDS(here("output", "derived", "dds_int_run.rds"))
expr_matrix <- counts(dds_int, normalized = TRUE)

coldata <- readRDS(here("output", "derived", "coldata.rds"))

ortholog_table <- readRDS(here("data", "ortholog_table.rds"))

ensembl_to_symbol <- ortholog_table %>%
  dplyr::select(ensembl_gene_id, external_gene_name) %>%
  distinct() %>%
  filter(external_gene_name != "") %>%
  group_by(ensembl_gene_id) %>%
  slice_head(n = 1) %>%
  ungroup() %>%
  deframe()

mitocarta_path <- here("data", "external", "Mouse.MitoCarta3.0.xls")

mitocarta_sheet4 <- read_xls(mitocarta_path, sheet = 4) %>%
  dplyr::select(MitoPathway, Genes) %>%
  na.omit()

gene_to_pathway <- cSplit(mitocarta_sheet4, "Genes", ",") %>%
  column_to_rownames("MitoPathway") %>%
  t() %>%
  as.data.frame()
gene_to_pathway <- gene_to_pathway %>%
  pivot_longer(cols = colnames(gene_to_pathway),
               names_to = "Pathway", values_to = "Gene") %>%
  na.omit() %>%
  mutate(Gene = as.character(Gene))

sheet4_cols <- colnames(read_xls(mitocarta_path, sheet = 4))
hierarchy_col <- intersect(
  c("MitoPathway Hierarchy", "MitoPathways Hierarchy"),
  sheet4_cols
)
pathway_levels <- read_xls(mitocarta_path, sheet = 4) %>%
  dplyr::select(MitoPathway, all_of(hierarchy_col[1])) %>%
  dplyr::rename(Hierarchy = 2) %>%
  separate(Hierarchy,
           into = c("Pathway_Level1", "Pathway_Level2", "Pathway_Level3"),
           sep = " > ", fill = "right") %>%
  mutate(Level = case_when(
    MitoPathway == Pathway_Level1 ~ "Pathway_Level1",
    MitoPathway == Pathway_Level2 ~ "Pathway_Level2",
    MitoPathway == Pathway_Level3 ~ "Pathway_Level3"
  )) %>%
  unique() %>%
  dplyr::rename(Pathway = MitoPathway)

pathway_tier1_map <- pathway_levels %>%
  dplyr::select(Pathway, Pathway_Level1) %>%
  distinct() %>%
  group_by(Pathway) %>%
  slice_head(n = 1) %>%
  ungroup() %>%
  deframe()

MTDNA_PATHWAY_NAME <- "mtDNA-encoded OXPHOS subunits"

is_mtdna_gene <- grepl("^[Mm][Tt]-", gene_to_pathway$Gene)
mtdna_genes   <- unique(gene_to_pathway$Gene[is_mtdna_gene])

gene_to_pathway <- gene_to_pathway[!is_mtdna_gene, ]

mtdna_rows <- data.frame(
  Pathway = MTDNA_PATHWAY_NAME,
  Gene    = mtdna_genes,
  stringsAsFactors = FALSE
)
gene_to_pathway <- bind_rows(gene_to_pathway, mtdna_rows)

mtdna_level_row <- data.frame(
  Pathway         = MTDNA_PATHWAY_NAME,
  Pathway_Level1  = "OXPHOS",
  Pathway_Level2  = "OXPHOS subunits",
  Pathway_Level3  = MTDNA_PATHWAY_NAME,
  Level           = "Pathway_Level3",
  stringsAsFactors = FALSE
)
pathway_levels <- bind_rows(pathway_levels, mtdna_level_row)

pathway_tier1_map[MTDNA_PATHWAY_NAME] <- "OXPHOS"

APOPTOSIS_PRO_NAME  <- "Apoptosis-PRO"
APOPTOSIS_ANTI_NAME <- "Apoptosis-ANTI"

apoptosis_pro_genes <- c(
  "Aifm1", "Aifm3", "Aifm2", "Bad",     "Bak1",    "Bax",     "Bbc3",
  "Bcl2l11", "Bid", "Bik",   "Bnip3",   "Bnip3l",  "Bok",     "Casp3",
  "Casp8",   "Casp9", "Cycs", "Diablo", "Endog",   "Htra2",   "Ifi27",
  "Pmaip1",  "Septin4", "Bcl2l13", "Sphk2"
)

apoptosis_anti_genes <- c(
  "Bcl2", "Bcl2a1d", "Bcl2l1", "Bcl2l10", "Bcl2l2",
  "Mcl1", "Ghitm",   "Styxl1", "Chchd2"
)

apoptosis_hierarchy <- pathway_levels %>%
  filter(Pathway == "Apoptosis") %>%
  slice_head(n = 1)

apoptosis_level1 <- if (nrow(apoptosis_hierarchy) > 0) apoptosis_hierarchy$Pathway_Level1 else "Mitochondrial dynamics and surveillance"
apoptosis_level2 <- if (nrow(apoptosis_hierarchy) > 0) apoptosis_hierarchy$Pathway_Level2 else "Apoptosis"

new_apoptosis_rows <- bind_rows(
  data.frame(Pathway = APOPTOSIS_PRO_NAME,  Gene = apoptosis_pro_genes,  stringsAsFactors = FALSE),
  data.frame(Pathway = APOPTOSIS_ANTI_NAME, Gene = apoptosis_anti_genes, stringsAsFactors = FALSE)
)
gene_to_pathway <- bind_rows(gene_to_pathway, new_apoptosis_rows)

new_apoptosis_levels <- data.frame(
  Pathway        = c(APOPTOSIS_PRO_NAME,  APOPTOSIS_ANTI_NAME),
  Pathway_Level1 = c(apoptosis_level1,    apoptosis_level1),
  Pathway_Level2 = c(apoptosis_level2,    apoptosis_level2),
  Pathway_Level3 = c(APOPTOSIS_PRO_NAME,  APOPTOSIS_ANTI_NAME),
  Level          = c("Pathway_Level3",    "Pathway_Level3"),
  stringsAsFactors = FALSE
)
pathway_levels    <- bind_rows(pathway_levels, new_apoptosis_levels)
pathway_tier1_map[APOPTOSIS_PRO_NAME]  <- apoptosis_level1
pathway_tier1_map[APOPTOSIS_ANTI_NAME] <- apoptosis_level1

mapped_genes <- intersect(rownames(expr_matrix), names(ensembl_to_symbol))
expr_symbols <- expr_matrix[mapped_genes, ]
rownames(expr_symbols) <- ensembl_to_symbol[mapped_genes]

mean_expr <- rowMeans(expr_symbols)
expr_symbols <- expr_symbols[order(-mean_expr), ]
expr_symbols <- expr_symbols[!duplicated(rownames(expr_symbols)), ]

source(here::here("R", "helpers", "reconcile_gene_symbols.R"))
.mc_sync <- recon_current_map(unique(gene_to_pathway$Gene))
.mc_new  <- .mc_sync[gene_to_pathway$Gene]
gene_to_pathway$Gene <- ifelse(is.na(.mc_new), gene_to_pathway$Gene, .mc_new)

compute_pathway_scores <- function(expr_mat, gene_to_pathway_df, min_genes = 3) {
  pathways <- unique(gene_to_pathway_df$Pathway)

  scores <- sapply(pathways, function(pw) {
    genes <- gene_to_pathway_df %>%
      filter(Pathway == pw) %>%
      pull(Gene) %>%
      unique()
    genes_found <- intersect(genes, rownames(expr_mat))

    if (length(genes_found) < min_genes) {
      return(rep(NA, ncol(expr_mat)))
    }
    colMeans(expr_mat[genes_found, , drop = FALSE])
  })

  scores <- as.data.frame(scores)
  rownames(scores) <- colnames(expr_mat)
  scores
}

raw_pathway_scores <- compute_pathway_scores(expr_symbols, gene_to_pathway, min_genes = 3)

raw_pathway_scores <- raw_pathway_scores[, colSums(is.na(raw_pathway_scores)) == 0]

pathway_names <- colnames(raw_pathway_scores)

compute_mitopps <- function(raw_scores) {
  data_long <- raw_scores %>%
    as.data.frame() %>%
    rownames_to_column("Sample") %>%
    pivot_longer(cols = -Sample, names_to = "Pathway", values_to = "score")

  data_ratios <- data_long %>%
    group_by(Sample) %>%
    nest() %>%
    mutate(pairs = map(data, ~ {
      df <- .x
      expand.grid(
        Pathway1 = df$Pathway,
        Pathway2 = df$Pathway,
        stringsAsFactors = FALSE
      ) %>%
        filter(Pathway1 != Pathway2) %>%
        left_join(df, by = c("Pathway1" = "Pathway")) %>%
        dplyr::rename(value1 = score) %>%
        left_join(df, by = c("Pathway2" = "Pathway")) %>%
        dplyr::rename(value2 = score) %>%
        mutate(ratio = value1 / value2)
    })) %>%
    dplyr::select(-data) %>%
    unnest(pairs)

  data_ratios <- data_ratios %>%
    group_by(Pathway1, Pathway2) %>%
    mutate(average_ratio = mean(ratio, na.rm = TRUE)) %>%
    ungroup() %>%
    mutate(corrected = ratio / average_ratio)

  mitopps <- data_ratios %>%
    filter(!is.na(corrected)) %>%
    group_by(Sample, Pathway1) %>%
    summarize(mitoPPS = mean(corrected, na.rm = TRUE), .groups = "drop") %>%
    dplyr::rename(Pathway = Pathway1)

  mitopps_wide <- mitopps %>%
    pivot_wider(names_from = Pathway, values_from = mitoPPS) %>%
    column_to_rownames("Sample")

  mitopps_wide <- mitopps_wide[rownames(raw_scores), colnames(raw_scores)]

  mitopps_wide
}

mitopps_scores <- compute_mitopps(raw_pathway_scores)

annotate_scores <- function(scores_df, coldata) {
  cd <- as.data.frame(coldata)
  if (!"sample" %in% colnames(cd)) {
    cd <- cd %>% rownames_to_column("sample")
  }
  scores_df %>%
    as.data.frame() %>%
    rownames_to_column("sample") %>%
    left_join(cd %>% dplyr::select(sample, group, timepoint, myc_status),
              by = "sample")
}

mitopps_scores_ann <- annotate_scores(mitopps_scores, coldata)

run_pairwise <- function(scores_ann, pathway_names, group_a, group_b, contrast_name) {
  results <- lapply(pathway_names, function(pw) {
    vals_a <- scores_ann %>% filter(group == group_a) %>% pull(all_of(pw))
    vals_b <- scores_ann %>% filter(group == group_b) %>% pull(all_of(pw))

    tt <- tryCatch(t.test(vals_b, vals_a), error = function(e) NULL)

    if (is.null(tt)) {
      return(data.frame(pathway = pw, contrast = contrast_name,
                        mean_a = NA, mean_b = NA, diff = NA, p_value = NA))
    }

    data.frame(
      pathway = pw,
      contrast = contrast_name,
      mean_a = mean(vals_a),
      mean_b = mean(vals_b),
      diff = mean(vals_b) - mean(vals_a),
      p_value = tt$p.value
    )
  }) %>% bind_rows()

  results %>% mutate(padj = p.adjust(p_value, method = "BH"))
}

pps_pw_myc6W    <- run_pairwise(mitopps_scores_ann, pathway_names, "6W_neg", "6W_pos", "Myc_effect_6W")
pps_pw_myc12W   <- run_pairwise(mitopps_scores_ann, pathway_names, "12W_neg", "12W_pos", "Myc_effect_12W")
pps_pw_time_pos <- run_pairwise(mitopps_scores_ann, pathway_names, "6W_pos", "12W_pos", "Temporal_Myc+")
pps_pw_time_neg <- run_pairwise(mitopps_scores_ann, pathway_names, "6W_neg", "12W_neg", "Temporal_Myc-")
pps_pairwise <- bind_rows(pps_pw_myc6W, pps_pw_myc12W, pps_pw_time_pos, pps_pw_time_neg)

mitopps_results <- list(
  mitopps_scores = mitopps_scores_ann, mitopps_pairwise = pps_pairwise,
  gene_to_pathway = gene_to_pathway, pathway_levels = pathway_levels,
  pathway_tier1_map = pathway_tier1_map,
  mtdna_genes_separated = mtdna_genes, mtdna_pathway_name = MTDNA_PATHWAY_NAME)

saveRDS(mitopps_results, here("output", "derived", "mitopps_scores.rds"))
