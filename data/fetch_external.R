# data/fetch_external.R
# Downloads the open external files into data/external/ and verifies every file
# that data/checksums.txt lists and that is present. Run from the repository root:
#
#   Rscript data/fetch_external.R            # fetch what is missing, then verify
#   Rscript data/fetch_external.R --verify   # verify only
#
# Nothing present is overwritten. URLs are those recorded in
# docs/2026-11-11_human_datasets_sources.md and the source repositories' data
# READMEs, and the Broad Institute's for the MitoCarta workbooks (data/README.md,
# sections 4 and 8). Files that cannot be fetched by URL (METABRIC) are named with
# what to do. Needs the digest package for SHA-256.

verify_only <- "--verify" %in% commandArgs(trailingOnly = TRUE)
options(timeout = max(3600, getOption("timeout")))

EXT <- here::here("data", "external")
GDC <- "https://api.gdc.cancer.gov/data/"
GEO <- "https://ftp.ncbi.nlm.nih.gov/geo/"

# how: url (fetched), controlled (access required).
FILES <- read.table(header = TRUE, stringsAsFactors = FALSE, text = "
path how source
tcga_expression_xena/TCGA-BRCA.star_counts.tsv.gz url https://gdc-hub.s3.us-east-1.amazonaws.com/download/TCGA-BRCA.star_counts.tsv.gz
tcga_brca_expression/GDCdata/TCGA-BRCA/Transcriptome_Profiling/Gene_Expression_Quantification/00469928-b243-4cae-acd7-134508e99ceb/2f51534b-248b-4999-bc3f-e42a2e98332e.rna_seq.augmented_star_gene_counts.tsv url GDC:00469928-b243-4cae-acd7-134508e99ceb
tcga_pancanatlas/TCGA_mastercalls.abs_tables_JSedit.fixed.txt url GDC:4f277128-f793-4354-a13d-30cc7fe9f6b5
tcga_pancanatlas/TCGA_all_leuk_estimate.masked.20170107.tsv url GDC:6f75c9d7-5134-4ed1-b8f3-72856c98a4e8
gistic_tcga_brca/ISAR_GISTIC.all_thresholded.by_genes.txt.gz url GDC:a9dae2ab-9462-4f9a-9730-5bad520ab2d7
scanb/GSE202203_RawCounts_gene_3207.tsv.gz url GEO:series/GSE202nnn/GSE202203/suppl/GSE202203_RawCounts_gene_3207.tsv.gz
scanb/GSE202203-GPL11154_series_matrix.txt.gz url GEO:series/GSE202nnn/GSE202203/matrix/GSE202203-GPL11154_series_matrix.txt.gz
scanb/GSE202203-GPL18573_series_matrix.txt.gz url GEO:series/GSE202nnn/GSE202203/matrix/GSE202203-GPL18573_series_matrix.txt.gz
neoadjuvant/GSE194040_ISPY2ResID_AgilentGeneExp_990_FrshFrzn_meanCol_geneLevel_n988.txt.gz url GEO:series/GSE194nnn/GSE194040/suppl/GSE194040_ISPY2ResID_AgilentGeneExp_990_FrshFrzn_meanCol_geneLevel_n988.txt.gz
neoadjuvant/GSE194040-GPL20078_series_matrix.txt.gz url GEO:series/GSE194nnn/GSE194040/matrix/GSE194040-GPL20078_series_matrix.txt.gz
neoadjuvant/GSE194040-GPL30493_series_matrix.txt.gz url GEO:series/GSE194nnn/GSE194040/matrix/GSE194040-GPL30493_series_matrix.txt.gz
neoadjuvant/GSE164458_BrighTNess_RNAseq_log2_Processed_ASTOR.txt.gz url GEO:series/GSE164nnn/GSE164458/suppl/GSE164458_BrighTNess_RNAseq_log2_Processed_ASTOR.txt.gz
neoadjuvant/GSE164458_series_matrix.txt.gz url GEO:series/GSE164nnn/GSE164458/matrix/GSE164458_series_matrix.txt.gz
neoadjuvant/GSE25066_series_matrix.txt.gz url GEO:series/GSE25nnn/GSE25066/matrix/GSE25066_series_matrix.txt.gz
neoadjuvant/GPL96.annot.gz url GEO:platforms/GPLnnn/GPL96/annot/GPL96.annot.gz
Mouse.MitoCarta3.0.xls url https://sites.broadinstitute.org/files/mitocarta/files/documents/mouse.mitocarta3.0.xls
mitocarta_human/Human.MitoCarta3.0.xls url https://sites.broadinstitute.org/files/mitocarta/files/documents/human.mitocarta3.0.xls
menegollo_biclusters/METABRIC_DATA.RData controlled Synapse:syn1757063
menegollo_biclusters/METABRIC_starting_data_final_corr_groups.Rdata controlled author
")

sha256 <- function(f) digest::digest(f, algo = "sha256", file = TRUE)
url_of <- function(s) sub("^GEO:", GEO, sub("^GDC:", GDC, s))

fetch <- function(url, dest) {
  dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(dest, ".part")
  utils::download.file(url, tmp, mode = "wb")
  file.rename(tmp, dest)
}

if (!verify_only) {
  for (i in seq_len(nrow(FILES))) {
    dest <- file.path(EXT, FILES$path[i])
    if (file.exists(dest)) next
    how <- FILES$how[i]; src <- FILES$source[i]
    if (how == "url") {
      message("fetching ", FILES$path[i])
      fetch(url_of(src), dest)
    } else {
      message("ACCESS: ", FILES$path[i], " needs controlled or private access (", src,
              "). Without it run_all.R seeds Fig. 4i from data/checkpoints/.")
    }
  }
}

# Verify every listed file that is present.
ck <- read.table(here::here("data", "checksums.txt"), stringsAsFactors = FALSE,
                 col.names = c("sha256", "path"))
present <- file.exists(here::here(ck$path))
got <- vapply(here::here(ck$path[present]), sha256, character(1))
ok <- got == ck$sha256[present]
message(sum(ok), " of ", length(ok), " present files verified; ",
        sum(!present), " listed files absent")
if (any(!present)) message("absent: ", paste(ck$path[!present], collapse = "\n        "))
if (any(!ok)) {
  stop("checksum mismatch:\n  ", paste(ck$path[present][!ok], collapse = "\n  "), call. = FALSE)
}
