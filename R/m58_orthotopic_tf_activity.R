# Writes orthotopic_tf_activity.rds: the TF-module gene readouts, set test and heatmap of the vector arms.
source(here::here("R", "helpers", "m00_setup_packages.R"))

VEC        <- c("EV", "BclxL", "Pgc1a_BclxL")
CONTRASTS  <- list(vs_bclxl = c("Pgc1a_BclxL", "BclxL"),
                   vs_ev    = c("Pgc1a_BclxL", "EV"))
CONSTRUCTS <- c("Ppargc1a", "Bcl2l1")
MIN_COUNT  <- 10L
MIN_SAMPLES <- 2L

OUT_RDS <- getOption("myc.s58_rds", here::here("output", "derived", "orthotopic_tf_activity.rds"))

GENES <- data.frame(
  module = c(rep("A", 3), rep("B", 6), rep("C", 22), rep("D", 2), rep("E", 2)),
  gene = c("Id1", "Id2", "Id3",
           "Twist1", "Cdh2", "Vim", "Pthlh", "Cdh1", "Tcf4",
           "Itga3", "Itga4", "Itga10", "Itgb3", "Itgb5", "Cav1", "Cav2", "Actn2", "Lama4",
           "Col4a1", "Inhba", "Tgfbi", "Tgfbr3", "Tgfbr2", "Smad3", "Smad7", "Il11", "Lef1",
           "Tcf7l2", "Dkk3", "Ppp3ca", "Sfrp1",
           "Mmp2", "Mmp9",
           "Snai1", "Snai2"),
  predicted = c(rep("up", 3),
                "down", "down", "down", "down", "up", "none",
                rep("down", 22),
                "down", "down",
                "down", "down"),
  stringsAsFactors = FALSE)
GENES$seen_before <- GENES$gene %in% c("Twist1", "Mmp2", "Mmp9", "Cdh1")
MODULE_ORDER <- c("A", "B", "D", "C", "E")

res52 <- readRDS(here::here("output", "derived", "orthotopic_escape_series.rds"))
sm <- as.data.frame(res52$sample_table)
sm$sample <- as.character(sm$sample)
sm <- sm[as.character(sm$group) %in% VEC, ]
sm$arm <- factor(as.character(sm$group), levels = VEC)
sm <- sm[order(sm$arm, sm$sample), c("sample", "arm", "series")]
rownames(sm) <- NULL

raw <- data.table::fread(
  here::here("data", "orthotopic_series", "salmon.merged.gene_counts.tsv"),
  data.table = FALSE, check.names = FALSE)
CNT <- as.matrix(raw[, -(1:2)]); rownames(CNT) <- raw$gene_id

cd  <- data.frame(row.names = sm$sample, arm = sm$arm)
dds <- DESeq2::DESeqDataSetFromMatrix(countData = round(CNT[, sm$sample]),
                                      colData = cd, design = ~ arm)
keep <- rowSums(DESeq2::counts(dds) >= MIN_COUNT) >= MIN_SAMPLES
dds  <- dds[keep, ]
dds  <- DESeq2::DESeq(dds, quiet = TRUE)

sym <- AnnotationDbi::mapIds(org.Mm.eg.db::org.Mm.eg.db, keys = rownames(dds),
                             column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")

de <- lapply(CONTRASTS, function(cn) {
  r <- DESeq2::results(dds, contrast = c("arm", cn), filterFun = IHW::ihw)
  d <- as.data.frame(r)
  d$ensembl <- rownames(d)
  d$symbol  <- unname(sym[d$ensembl])
  d$lo95 <- d$log2FoldChange - 1.96 * d$lfcSE
  d$hi95 <- d$log2FoldChange + 1.96 * d$lfcSE
  rownames(d) <- NULL
  d[, c("ensembl", "symbol", "baseMean", "log2FoldChange", "lfcSE", "lo95", "hi95",
        "stat", "pvalue", "padj")]
})

stat_vec <- function(d, drop = CONSTRUCTS) {
  d <- d[is.finite(d$stat) & !is.na(d$pvalue) & !is.na(d$symbol) & !(d$symbol %in% drop), ]
  d <- d[order(-abs(d$stat)), ]
  d <- d[!duplicated(d$symbol), ]
  stats::setNames(d$stat, d$symbol)
}
sv <- lapply(de, stat_vec)

lookup <- function(d, g) {
  r <- d[!is.na(d$symbol) & d$symbol == g, ]
  if (!nrow(r)) return(NULL)
  r[which.max(r$baseMean), ]
}

gene_tab <- do.call(rbind, lapply(names(de), function(k) {
  do.call(rbind, lapply(seq_len(nrow(GENES)), function(i) {
    g <- GENES$gene[i]
    r <- lookup(de[[k]], g)
    base <- data.frame(contrast = k, module = GENES$module[i], gene = g,
                       predicted = GENES$predicted[i], seen_before = GENES$seen_before[i])
    if (is.null(r)) return(cbind(base, ensembl = NA_character_, baseMean = NA_real_,
                                 log2FC = NA_real_, lo95 = NA_real_, hi95 = NA_real_,
                                 pvalue = NA_real_, padj = NA_real_,
                                 status = "below the expression filter"))
    cbind(base, ensembl = r$ensembl, baseMean = r$baseMean, log2FC = r$log2FoldChange,
          lo95 = r$lo95, hi95 = r$hi95, pvalue = r$pvalue, padj = r$padj, status = "fitted")
  }))
}))
rownames(gene_tab) <- NULL
gene_tab$agrees <- ifelse(gene_tab$predicted == "none" | is.na(gene_tab$log2FC), NA,
                          (gene_tab$predicted == "up") == (gene_tab$log2FC > 0))

set_test <- do.call(rbind, lapply(names(sv), function(k) {
  luo <- intersect(GENES$gene[GENES$module == "C"], names(sv[[k]]))
  set.seed(42)
  f <- fgsea::fgseaMultilevel(pathways = list(luo2016_signature = luo), stats = sv[[k]],
                              minSize = 10, maxSize = 500, eps = 0)
  data.frame(contrast = k, set = "Luo 2016 signature (22 mouse genes)", genes_present = length(luo),
             size = f$size, NES = f$NES, pval = f$pval, padj = f$padj,
             leading_edge = paste(unlist(f$leadingEdge), collapse = " "))
}))
rownames(set_test) <- NULL

COMPARTMENTS <- list(
  epithelial    = c("Krt8", "Krt18", "Epcam", "Cdh1", "Krt5", "Krt14"),
  stromal       = c("Col1a1", "Pdgfrb", "Acta2", "Thy1"),
  adipose       = c("Adipoq", "Plin1", "Fabp4", "Cidec"),
  immune        = c("Ptprc", "Cd52", "Lyz2", "Cd74"),
  endothelial   = c("Pecam1", "Cdh5", "Cldn5", "Emcn", "Tek"),
  proliferation = c("Mki67", "Top2a", "Ccnb1"))

vsd <- SummarizedExperiment::assay(DESeq2::vst(dds, blind = FALSE))
hm_rows <- rbind(
  data.frame(block = "genes", set = GENES$module, gene = GENES$gene),
  do.call(rbind, lapply(names(COMPARTMENTS), function(cmp)
    data.frame(block = "composition", set = cmp, gene = COMPARTMENTS[[cmp]]))))
hm <- do.call(rbind, lapply(seq_len(nrow(hm_rows)), function(i) {
  r <- lookup(de[[1]], hm_rows$gene[i])
  if (is.null(r)) return(NULL)
  z <- as.numeric(scale(vsd[r$ensembl, sm$sample]))
  m <- tapply(z, sm$arm, mean)
  data.frame(hm_rows[i, ], ensembl = r$ensembl, arm = names(m), mean_z = as.numeric(m),
             row.names = NULL)
}))
hm_sig <- data.frame(
  gene = GENES$gene,
  padj_vs_bclxl = gene_tab$padj[gene_tab$contrast == "vs_bclxl"][match(GENES$gene, gene_tab$gene[gene_tab$contrast == "vs_bclxl"])],
  padj_vs_ev    = gene_tab$padj[gene_tab$contrast == "vs_ev"][match(GENES$gene, gene_tab$gene[gene_tab$contrast == "vs_ev"])])
hm_sig$sig_vs_bclxl <- !is.na(hm_sig$padj_vs_bclxl) & hm_sig$padj_vs_bclxl < 0.05
hm_sig$sig_vs_ev    <- !is.na(hm_sig$padj_vs_ev) & hm_sig$padj_vs_ev < 0.05
lfc_of <- function(k) gene_tab$log2FC[gene_tab$contrast == k][match(GENES$gene, gene_tab$gene[gene_tab$contrast == k])]
hm_sig$lfc_vs_bclxl <- lfc_of("vs_bclxl")
hm_sig$lfc_vs_ev    <- lfc_of("vs_ev")
hm_sig$predicted    <- GENES$predicted
hm_sig$star <- hm_sig$sig_vs_bclxl | hm_sig$sig_vs_ev
right <- function(lfc) ifelse(hm_sig$predicted == "up", lfc > 0, lfc < 0)
hm_sig$bold <- hm_sig$predicted != "none" & GENES$module != "C" &
  ((hm_sig$sig_vs_bclxl & right(hm_sig$lfc_vs_bclxl)) | (hm_sig$sig_vs_ev & right(hm_sig$lfc_vs_ev))) &
  !(hm_sig$sig_vs_bclxl & !right(hm_sig$lfc_vs_bclxl)) & !(hm_sig$sig_vs_ev & !right(hm_sig$lfc_vs_ev))

out <- list(
  sample_table = sm,
  genes = list(spec = GENES, module_order = MODULE_ORDER, readout = gene_tab, set_test = set_test),
  heatmap = list(genes = hm, sig = hm_sig))
saveRDS(out, OUT_RDS)
