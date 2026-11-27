# Draws Extended Data Fig. 5d and writes its source data.
source(here::here("R", "helpers", "_style.R"))

REC <- here::here("output", "derived", "orthotopic_tf_activity.rds")
S58 <- getOption("natmetab.s58_rds", REC)
o   <- readRDS(S58)
is_record <- identical(normalizePath(S58), normalizePath(REC, mustWork = FALSE))
OUT <- if (is_record) NULL else here::here("output", "derived", "natmetab", "proposals", "preview")

TXT    <- 5
TITLE  <- 6
STAR   <- 7
LIM    <- 1.5
TILE_W <- 7
ROW_H  <- 2.1
SH     <- "\u00ad"
ARMS   <- c("EV", "BclxL", "Pgc1a_BclxL")

G   <- as.data.frame(o$genes$spec)
ORD <- o$genes$module_order
sig <- as.data.frame(o$heatmap$sig)
hm  <- as.data.frame(o$heatmap$genes)
hm  <- hm[hm$block == "genes", ]
gt  <- as.data.frame(o$genes$readout)
fc1 <- gt[gt$contrast == "vs_bclxl", ]

GROUP_LINES <- list(
  A = '"Id proteins"',
  B = c(sprintf('"Tcf4%sTwist1"', SH), '"programme"'),
  D = '"MMPs"',
  C = c(sprintf('"Adhesion, TGF%s"*beta', SH), '"and Wnt signature"~"" %down% ""'),
  E = '"Snail"')

G$lfc <- fc1$log2FC[match(G$gene, fc1$gene)]
G <- G[order(match(G$module, ORD), -G$lfc), ]

d <- hm[, c("gene", "arm", "mean_z")]
d$module <- factor(G$module[match(d$gene, G$gene)], levels = ORD)
d$gene   <- factor(d$gene, levels = rev(G$gene))
d$arm    <- factor(d$arm, levels = ARMS)
d$star   <- ifelse(d$arm == "Pgc1a_BclxL" & as.character(d$gene) %in% sig$gene[sig$star], "*", "")

gene_label <- function(x) {
  bold <- sig$bold[match(x, sig$gene)]
  pred <- G$predicted[match(x, G$gene)]
  pred[G$module[match(x, G$gene)] == "C"] <- "none"
  nm <- ifelse(bold, sprintf('bolditalic("%s")', x), sprintf('italic("%s")', x))
  ar <- ifelse(pred == "up", '~~"" %up% ""',
        ifelse(pred == "down", '~~"" %down% ""', '~~phantom("" %up% "")'))
  parse(text = paste0(nm, ar))
}

n_in <- table(factor(G$module, levels = ORD))
y2   <- n_in[[ORD[1]]] + 0.5 + 0.8 / ROW_H
hdr  <- data.frame(module = factor(ORD[1], levels = ORD), arm = factor(rep(ARMS, 2), levels = ARMS),
                   y = rep(c(y2 + 2.0 / ROW_H, y2), each = 3),
                   lab = paste0(c('"EV"', sprintf('"Bcl%sxL"', SH), sprintf('"Bcl%sxL"', SH),
                                  '"+ EV"', '"+ EV"', sprintf('"+ Pgc%s1"*alpha', SH)),
                                '*phantom("g")'))

GAP_MM <- 1.5; LINE_MM <- 2.3
grp <- do.call(rbind, lapply(ORD, function(m) {
  L <- GROUP_LINES[[m]]; k <- length(L)
  off <- (seq_len(k) - (k + 1) / 2) * LINE_MM / ROW_H
  data.frame(module = factor(m, levels = ORD), x = length(ARMS) + 0.5 + GAP_MM / TILE_W,
             y = (n_in[[m]] + 1) / 2 - off, lab = L)
}))
right_mm <- GAP_MM + 3 + max(text_mm(c("Adhesion, TGF-b", "Tcf4-Twist1", "and Wnt signature"), txt = TITLE)[, "w"])

p <- ggplot(d, aes(arm, gene)) +
  geom_tile(aes(fill = mean_z), colour = "white", linewidth = 0.3) +
  geom_text(aes(label = star), size = pt(STAR), family = NM_FONT, colour = "black", vjust = 0.75) +
  geom_text(data = hdr, aes(x = arm, y = y, label = lab), inherit.aes = FALSE, parse = TRUE,
            vjust = 0, size = pt(TXT), family = NM_FONT, colour = "black") +
  geom_text(data = grp, aes(x = x, y = y, label = lab), inherit.aes = FALSE, parse = TRUE,
            hjust = 0, size = pt(TITLE), family = NM_FONT, colour = "black") +
  coord_cartesian(clip = "off") +
  facet_grid(module ~ ., scales = "free_y", space = "free_y") +
  scale_fill_div(c(-LIM, LIM), name = sprintf("z%sscore", SH), breaks = c(-LIM, 0, LIM)) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(labels = gene_label, expand = c(0, 0)) +
  labs(x = NULL, y = NULL) +
  guides(fill = guide_colourbar(barwidth = unit(18, "mm"), barheight = unit(1.6, "mm"),
                                ticks.colour = "grey30", title.position = "left", title.vjust = 1)) +
  theme_nm(legend = "bottom", txt = TXT, txt_title = TITLE) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x = element_blank(),
        strip.text.y = element_blank(), strip.background = element_blank(),
        panel.spacing.y = unit(0.8, "mm"),
        legend.title = element_text(size = TITLE),
        plot.margin = margin(5.2, right_mm, 0.5, 0.5, "mm"))

panel <- fixed_size(p, length(ARMS) * TILE_W, nrow(G) * ROW_H)
size  <- ceiling(natural_size(panel) * 2) / 2
save_panel(panel, fig = "EDFig5", panel = "d", name = "invasion_genes",
           width = size[["width"]], height = size[["height"]], dir = OUT)
stopifnot(file.copy(here::here("output", "derived", "natmetab", "EDFig5", "EDFig5d_invasion_genes.pdf"), here::here("output", "panels", "edfig5d.pdf"), overwrite = TRUE))
utils::write.csv(d, here::here("source_data", "edfig5d.csv"), row.names = FALSE)
