# Draws Fig. 1e and writes its source data.
source(here::here("R", "helpers", "_style.R"))

ruler <- as.data.frame(readRDS(here::here("output", "derived", "background_vs_myc.rds"))$ruler)

TXT   <- 5
TITLE <- 6

GROUPS <- c(bio = "Biogenesis and\nbiosynthesis", ox = "OXPHOS",
            dyn = "Dynamics,\nsurveillance and\nsignalling")
rows <- data.frame(
  pathway = c("Translation", "Transcription", "Chaperones", "Serine metabolism",
              "Folate and 1-C metabolism",
              "OXPHOS subunits",
              "Mitochondrial dynamics and surveillance", "Fission", "Apoptosis",
              "Calcium homeostasis", "SLC25A family"),
  label   = c("Mitochondrial translation", "Mitochondrial transcription", "Chaperones",
              "Serine metabolism", "Folate and 1C metabolism",
              "OXPHOS subunits",
              "Dynamics and surveillance", "Fission", "Apoptosis",
              "Calcium homeostasis", "SLC25A carriers"),
  group   = c(rep("bio", 5), "ox", rep("dyn", 5)),
  stringsAsFactors = FALSE)
k <- match(rows$pathway, ruler$pathway)
rows <- cbind(rows, ruler[k, c("n_genes", "p_m6", "p_m6_padj", "p_m12", "p_m12_padj")])

rows$label_n <- sprintf("%s (%d)", rows$label, rows$n_genes)
ord <- order(match(rows$group, names(GROUPS)), -rows$p_m6)
rows$label_n <- factor(rows$label_n, levels = rev(rows$label_n[ord]))
rows$group   <- factor(GROUPS[rows$group], levels = GROUPS)

long <- rbind(
  data.frame(rows[, c("label_n", "group")], contrast = "myc_6W",  eff = rows$p_m6,
             sig = rows$p_m6_padj < 0.05),
  data.frame(rows[, c("label_n", "group")], contrast = "myc_12W", eff = rows$p_m12,
             sig = rows$p_m12_padj < 0.05))
long$contrast <- factor(long$contrast, levels = names(contrast_cols))
PT_SIZE <- c(myc_6W = 1.6, myc_12W = 1.1)
long$sig <- factor(ifelse(long$sig, "sig", "ns"), levels = c("sig", "ns"))

p <- ggplot(long, aes(eff, label_n)) +
  geom_vline(xintercept = 0, linewidth = NM_LINE, colour = box_line) +
  geom_segment(data = rows, aes(x = p_m6, xend = p_m12, y = label_n, yend = label_n),
               inherit.aes = FALSE, linewidth = 0.4, colour = "grey70") +
  geom_point(aes(colour = contrast, shape = sig, size = contrast), stroke = 0.5) +
  facet_grid(group ~ ., scales = "free_y", space = "free_y") +
  scale_colour_manual(values = contrast_cols, labels = contrast_labels, name = NULL) +
  scale_size_manual(values = PT_SIZE, guide = "none") +
  scale_shape_manual(values = c(sig = 16, ns = 1), name = NULL,
                     labels = c(sig = expression("adjusted" ~ italic(P) < "0.05"),
                                ns  = "not significant")) +
  scale_x_nm(step = 0.2, top = max(long$eff), bottom = min(long$eff), minor = TRUE,
             labels = lab_signed) +
  labs(x = "MYC+ vs WT (mitoPPS)", y = NULL) +
  guides(colour = guide_legend(order = 1, override.aes = list(size = unname(PT_SIZE))),
         shape  = guide_legend(order = 2, override.aes = list(size = 1.4))) +
  theme_nm(legend = "bottom", txt = TXT, txt_title = TITLE) +
  theme(axis.line.y  = element_blank(),
        axis.ticks.y = element_blank(),
        strip.text.y = element_text(size = TITLE, angle = 0, hjust = 0, lineheight = 0.95),
        panel.spacing.y = unit(1.5, "mm"),
        legend.box = "vertical",
        legend.spacing.y = unit(0, "mm"),
        legend.margin = margin(0, 0, 0, 0))

save_panel(p, fig = "Fig1", panel = "e", name = "myc_reallocation", width = 78, height = 55)
stopifnot(file.copy(here::here("output", "derived", "natmetab", "Fig1", "Fig1e_myc_reallocation.pdf"), here::here("output", "panels", "fig1e.pdf"), overwrite = TRUE))
utils::write.csv(rows, here::here("source_data", "fig1e.csv"), row.names = FALSE)
