# Draws Fig. 1b (ii) and writes its source data.
source(here::here("R", "helpers", "_style.R"))
source(here::here("R", "helpers", "reconcile_gene_symbols.R"))
suppressPackageStartupMessages(library(DESeq2))

dds <- readRDS(here::here("output", "derived", "dds_int_run.rds"))
ir  <- readRDS(here::here("output", "derived", "interaction_results.rds"))

myc <- recon_to_ensembl("Myc", rownames(dds))

cd <- as.data.frame(colData(dds))
d  <- data.frame(group = factor(paste(cd$timepoint, cd$myc_status, sep = "_"),
                                levels = order_by_age),
                 y = counts(dds, normalized = TRUE)[myc, ])

tests <- data.frame(
  group1 = c("6W_neg", "12W_neg", "6W_neg", "6W_pos"),
  group2 = c("6W_pos", "12W_pos", "12W_neg", "12W_pos"),
  slot   = c("myc_6W_raw", "myc_12W_raw", "timepoint_neg_raw", "timepoint_pos_raw"),
  level  = c(1, 2, 3, 4))
res <- do.call(rbind, lapply(tests$slot, function(s)
  as.data.frame(ir[[s]])[myc, c("log2FoldChange", "lfcSE", "pvalue", "padj")]))
tests <- cbind(tests, res)
tests$p <- tests$padj

GRAPH <- 20
LINE  <- lw_pt(0.9)
TXT   <- 5
TITLE <- 6

STEP <- 5000
TOP  <- ceiling(max(d$y) / (STEP / 2)) * STEP / 2
MM <- TOP / GRAPH

top_of <- function(g) max(d$y[d$group %in% g])
drawn  <- tests[tests$slot != "timepoint_neg_raw", ]
drawn$base <- c(myc_6W_raw        = top_of(c("6W_neg", "6W_pos")) + 1.5 * MM,
                myc_12W_raw       = top_of(c("12W_neg", "12W_pos")) + 1.5 * MM,
                timepoint_pos_raw = top_of(c("6W_neg", "6W_pos")) + 4.8 * MM)[drawn$slot]
br <- brackets(drawn[, c("group1", "group2", "p")], base = drawn$base, step = 3.3 * MM,
               txt = TXT, line = LINE, tips = FALSE)
above <- (attr(br, "top") - TOP) / MM

p <- ggplot(d, aes(group, y)) +
  geom_boxplot(aes(fill = group), outlier.shape = NA, width = 0.6, coef = Inf,
               colour = box_line, linewidth = LINE, median.linewidth = LINE) +
  ggbeeswarm::geom_quasirandom(aes(colour = group), width = 0.2, size = 0.9, shape = 16) +
  br +
  scale_colour_manual(values = group_cols) +
  scale_fill_manual(values = group_fill) +
  scale_y_nm(step = STEP, top = max(d$y), minor = TRUE, oob = scales::oob_keep,
             labels = function(x) lab_num(x / 1000)) +
  labs(x = NULL, y = NULL) +
  coord_cartesian(clip = "off") +
  theme_nm(txt = TXT, txt_title = TITLE, line = LINE) +
  theme(axis.line.x = element_blank(), axis.ticks.x = element_blank(),
        axis.text.x = element_blank(), plot.margin = margin(above, 1.4, 0.8, 0, "mm"))

LEAD <- 2.4; GAP <- 0.6; COL <- 5.2
title <- ggplot() +
  annotate("text", x = COL - GAP - c(LEAD, 0), y = 0.5, angle = 90, vjust = 0, parse = TRUE,
           label = c('italic(Myc)~"mRNA (×1,000,"', '"normalised counts)"'),
           size = pt(TITLE), family = NM_FONT, colour = "black") +
  scale_x_continuous(limits = c(0, COL), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  theme_void(base_family = NM_FONT) + theme(plot.margin = margin(0, 0, 0, 0))

panel <- stack_parts(title, p, ncol = 2, widths = grid::unit(c(COL, GRAPH), "mm"),
                     heights = grid::unit(GRAPH, "mm"))
size  <- ceiling(natural_size(panel) * 2) / 2
save_panel(panel, fig = "Fig1", panel = "b", name = "myc_transcript",
           width = size[["width"]], height = size[["height"]])
stopifnot(file.copy(here::here("output", "derived", "natmetab", "Fig1", "Fig1b_myc_transcript.pdf"), here::here("output", "panels", "fig1b_ii.pdf"), overwrite = TRUE))
utils::write.csv(data.frame(sample = rownames(d), d), here::here("source_data", "fig1b_ii.csv"), row.names = FALSE)
