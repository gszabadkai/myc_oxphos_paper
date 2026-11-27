# Draws Extended Data Fig. 1a and writes its source data.
source(here::here("R", "helpers", "_style.R"))
source(here::here("R", "helpers", "reconcile_gene_symbols.R"))

ir <- readRDS(here::here("output", "derived", "interaction_results.rds"))
universe <- rownames(as.data.frame(ir[["myc_6W_raw"]]))

net <- data.frame(
  gene = c("Max", "Mxd1", "Mxd3", "Mxd4", "Mxi1", "Mnt", "Mga", "Mlx", "Mlxip", "Mlxipl"),
  role = c("Obligate\npartner", rep("MXD/MNT\nrepressors", 6), rep("MLX arm", 3)),
  stringsAsFactors = FALSE)
net$role <- factor(net$role, levels = unique(net$role))
net$ens  <- vapply(net$gene, function(g) recon_to_ensembl(g, universe), character(1))

grab <- function(slot) {
  r <- as.data.frame(ir[[slot]])[net$ens, ]
  data.frame(lfc = r$log2FoldChange, se = r$lfcSE, padj = r$padj, baseMean = r$baseMean)
}
g6 <- grab("myc_6W_raw"); g12 <- grab("myc_12W_raw")

ord <- order(net$role, g6$lfc)
net$gene <- factor(net$gene, levels = net$gene[ord])
dl <- rbind(data.frame(net, contrast = "myc_6W",  lfc = g6$lfc,  se = g6$se),
            data.frame(net, contrast = "myc_12W", lfc = g12$lfc, se = g12$se))
dl$contrast <- factor(dl$contrast, levels = names(contrast_cols))
dl$lo <- dl$lfc - 1.96 * dl$se
dl$hi <- dl$lfc + 1.96 * dl$se

dodge <- position_dodge(width = 0.6, orientation = "y", reverse = TRUE)
p <- ggplot(dl, aes(lfc, gene, colour = contrast)) +
  geom_vline(xintercept = 0, linewidth = NM_LINE, colour = box_line) +
  geom_linerange(aes(xmin = lo, xmax = hi), orientation = "y", position = dodge,
                 linewidth = 0.4) +
  geom_point(position = dodge, size = 1.1, shape = 16) +
  facet_grid(role ~ ., scales = "free_y", space = "free_y") +
  scale_colour_manual(values = contrast_cols, labels = contrast_labels, name = NULL) +
  scale_x_nm(step = 0.5, top = max(dl$hi), bottom = min(dl$lo), minor = TRUE,
             labels = lab_signed) +
  labs(x = "MYC+ vs WT (log2 fold change)", y = NULL) +
  theme_nm(legend = "bottom") +
  theme(axis.text.y  = element_text(face = "italic"),
        axis.line.y  = element_blank(),
        axis.ticks.y = element_blank(),
        strip.text.y = element_text(size = NM_TXT, angle = 0, hjust = 0),
        panel.spacing.y = unit(1.5, "mm"),
        legend.margin = margin(0, 0, 0, 0))

save_panel(p, fig = "EDFig1", panel = "a", name = "myc_network", width = 80, height = 64)
stopifnot(file.copy(here::here("output", "derived", "natmetab", "EDFig1", "EDFig1a_myc_network.pdf"), here::here("output", "panels", "edfig1a.pdf"), overwrite = TRUE))
utils::write.csv(dl, here::here("source_data", "edfig1a.csv"), row.names = FALSE)
