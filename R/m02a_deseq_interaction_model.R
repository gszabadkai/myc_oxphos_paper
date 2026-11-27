# Writes dds_int_run.rds and combined_df_annotated.rds: the fitted interaction model and the gene-symbol table.
source(here::here("R", "helpers", "m00_setup_packages.R"))

dds_int <- readRDS(here::here("output", "derived", "dds_int.rds"))

dds_int <- DESeq(dds_int)

saveRDS(dds_int, here::here("output", "derived", "dds_int_run.rds"))

myc_6W_log2FC_raw         <- results(dds_int, name = "myc_status_pos_vs_neg", filterFun = ihw)

combined_df_annotated <- data.frame(
  gene = rownames(myc_6W_log2FC_raw)
)

gene_annotations <- readRDS(here::here("data", "ortholog_table.rds")) %>%
  dplyr::select(ensembl_gene_id, external_gene_name) %>%
  distinct() %>%
  dplyr::rename(gene = ensembl_gene_id, mgi_symbol = external_gene_name)

combined_df_annotated <- combined_df_annotated %>%
  left_join(gene_annotations, by = "gene")

saveRDS(combined_df_annotated, here::here("output", "derived", "combined_df_annotated.rds"))
