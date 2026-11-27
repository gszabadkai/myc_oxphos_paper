# Writes tcga_brca_vst.rds and tcga_brca_linear.rds: TCGA-BRCA primary-tumour expression, VST and DESeq2-normalised.
source(here::here("R", "helpers", "v00_setup_packages.R"))

suppressPackageStartupMessages({
  library(SummarizedExperiment)
  library(DESeq2)
  library(data.table)
})

DIR_TCGA_RAW <- file.path(DIR_DATA, "external", "tcga_brca_expression")
PATH_VST     <- file.path(DIR_RESULTS, "tcga_brca_vst.rds")
PATH_LINEAR  <- file.path(DIR_RESULTS, "tcga_brca_linear.rds")

PATH_XENA <- file.path(DIR_DATA, "external", "tcga_expression_xena",
                       "TCGA-BRCA.star_counts.tsv.gz")
xz <- data.table::fread(cmd = paste("gzip -dc", shQuote(PATH_XENA)),
                        sep = "\t", header = TRUE, showProgress = FALSE)
gid <- xz[[1]]
xm  <- as.matrix(xz[, -1, with = FALSE])
rownames(xm) <- gid
lin <- 2^xm - 1
frac <- abs(lin - round(lin))

avg_flag <- apply(frac, 2L, function(v) any(v > 0.25, na.rm = TRUE))

counts_raw <- round(lin)
storage.mode(counts_raw) <- "integer"
averaged_col <- colnames(lin)[avg_flag]

gdc_any <- list.files(DIR_TCGA_RAW, pattern = "augmented_star_gene_counts\\.tsv$",
                      recursive = TRUE, full.names = TRUE)
ann <- data.table::fread(gdc_any[1], sep = "\t", skip = 1L,
                         showProgress = FALSE)
gene_ann <- as.data.frame(ann[, c("gene_id", "gene_name", "gene_type")])
gene_ann <- gene_ann[!startsWith(gene_ann$gene_id, "N_"), ]

common <- intersect(rownames(counts_raw), gene_ann$gene_id)
counts_raw <- counts_raw[common, , drop = FALSE]
gene_ann   <- gene_ann[match(common, gene_ann$gene_id), ]

bc  <- colnames(counts_raw)
pat <- vapply(strsplit(bc, "-"), function(p) paste(p[1:3], collapse = "-"), character(1))
sty <- substr(vapply(strsplit(bc, "-"), `[`, character(1), 4), 1, 2)
vial <- substr(vapply(strsplit(bc, "-"), `[`, character(1), 4), 3, 3)

averaged <- colnames(counts_raw) %in% averaged_col

keep       <- which(sty == "01")
counts_raw <- counts_raw[, keep, drop = FALSE]
pat        <- pat[keep]; vial <- vial[keep]; averaged <- averaged[keep]

has_clean <- pat %in% pat[!averaged]
drop_avg  <- averaged & has_clean
if (any(drop_avg)) {
  counts_raw <- counts_raw[, !drop_avg, drop = FALSE]
  pat <- pat[!drop_avg]; vial <- vial[!drop_avg]; averaged <- averaged[!drop_avg]
}

if (any(duplicated(pat))) {
  ord        <- order(pat, vial)
  counts_raw <- counts_raw[, ord, drop = FALSE]
  pat        <- pat[ord]; vial <- vial[ord]
  first      <- !duplicated(pat)
  counts_raw <- counts_raw[, first, drop = FALSE]
  pat        <- pat[first]
}
sample_map <- tibble::tibble(patient = pat, sample_id = colnames(counts_raw))

colnames(counts_raw) <- pat

is_pc <- gene_ann$gene_type == "protein_coding" &
         !is.na(gene_ann$gene_name) & gene_ann$gene_name != ""
counts <- counts_raw[is_pc, , drop = FALSE]
sym    <- gene_ann$gene_name[is_pc]

if (any(duplicated(sym))) {
  mu   <- rowMeans(counts)
  ord  <- order(sym, -mu)
  counts <- counts[ord, , drop = FALSE]
  sym    <- sym[ord]
  first  <- !duplicated(sym)
  counts <- counts[first, , drop = FALSE]
  sym    <- sym[first]
}
rownames(counts) <- sym

keep_g  <- rowSums(counts >= 10) >= 10
counts  <- counts[keep_g, , drop = FALSE]

cd  <- data.frame(patient = colnames(counts), row.names = colnames(counts))
dds <- DESeqDataSetFromMatrix(counts, cd, design = ~ 1)
dds <- estimateSizeFactors(dds)

mat_linear <- counts(dds, normalized = TRUE)
saveRDS(list(mat = mat_linear), PATH_LINEAR)

vsd <- vst(dds, blind = TRUE)
mat_vst <- assay(vsd)
saveRDS(list(mat = mat_vst, sample_map = sample_map), PATH_VST)
