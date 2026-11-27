# Writes count_matrix.rds, coldata.rds and dds_int.rds: the mouse counts, sample table and filtered DESeq2 object.
source(here::here("R", "helpers", "m00_setup_packages.R"))

coldata <- read.csv(here("data", "coldata.csv"), row.names = 1)

coldata$timepoint <- as.factor(coldata$timepoint) %>% relevel('6W')
coldata$myc_status <- as.factor(coldata$myc_status) %>% relevel('neg')
coldata$group <- factor(coldata$group, levels = c('6W_neg', '6W_pos', '12W_neg', '12W_pos'))
coldata <- coldata[order(coldata$group), ]

cts <- read.csv(here("data", "FULL.DAT.csv"))
cts <- cts[-2]
cts <- cts %>%
  remove_rownames() %>%
  column_to_rownames(var = "gene_id") %>%
  as.matrix() %>%
  round()
storage.mode(cts) <- "integer"
cts <- cts[, rownames(coldata)]

ddsMat_int <- DESeqDataSetFromMatrix(countData = cts,
                                     colData = coldata,
                                     design = ~ timepoint * myc_status)

keep <- rowSums(counts(ddsMat_int) >= 10) >= 4
dds_int <- ddsMat_int[keep, ]

saveRDS(cts, here("output", "derived", "count_matrix.rds"))
saveRDS(coldata, here("output", "derived", "coldata.rds"))
saveRDS(dds_int, here("output", "derived", "dds_int.rds"))
