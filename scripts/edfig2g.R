# Draws Extended Data Fig. 2g and writes its source data.
source(here::here("R", "helpers", "_style.R"))

DATA_W  <- 120
PANEL_H <- 45

mp    <- readRDS(here::here("output", "derived", "mitopps_scores.rds"))
pw    <- as.data.frame(mp$mitopps_pairwise)
tier  <- mp$pathway_tier1_map
ruler <- as.data.frame(readRDS(here::here("output", "derived", "background_vs_myc.rds"))$ruler)
r143  <- ruler[!ruler$is_mtdna, ]

w <- pw[pw$contrast == "Temporal_Myc-", ]
m <- pw[pw$contrast == "Temporal_Myc+", ]
d <- data.frame(pathway = r143$pathway,
                wt  = w$diff[match(r143$pathway, w$pathway)], wt_padj  = w$padj[match(r143$pathway, w$pathway)],
                myc = m$diff[match(r143$pathway, m$pathway)], myc_padj = m$padj[match(r143$pathway, m$pathway)])
d$tier <- factor(unname(mito_tier_labels[tier[d$pathway]]), levels = mito_tier_labels)

d <- d[order(-d$wt), ]
d$rank <- seq_len(nrow(d))
d$sig  <- d$myc_padj < 0.05

pts <- rbind(data.frame(rank = d$rank, y = d$wt,  tier = d$tier, geno = "neg"),
             data.frame(rank = d$rank, y = d$myc, tier = d$tier, geno = "pos"))
pts$geno <- factor(pts$geno, levels = c("neg", "pos"))
yl  <- range(pts$y) + c(-1, 1) * 0.04 * diff(range(pts$y))
DOT <- c(neg = 1.1, pos = 0.9)
OPEN_STROKE <- 0.4

l1  <- mp$pathway_levels$Pathway[mp$pathway_levels$Level == "Pathway_Level1"]
anc <- d[d$pathway %in% l1, ]
anchors <- data.frame(rank = anc$rank, y = anc$wt, tier = anc$tier,
                      label = unname(mito_tier_text[as.character(anc$tier)]))
stars <- data.frame(rank = d$rank[d$sig], y = d$myc[d$sig], up = d$myc[d$sig] > d$wt[d$sig],
                    r_mm = point_r_mm(DOT[["pos"]], OPEN_STROKE))

base <- ggplot(d, aes(rank, wt)) +
  geom_hline(yintercept = 0, linewidth = NM_LINE, colour = "grey55") +
  geom_segment(aes(xend = rank, yend = myc), colour = "grey80", linewidth = 0.25) +
  geom_point(data = pts, aes(rank, y, colour = tier, shape = geno, size = geno), stroke = OPEN_STROKE) +
  scale_colour_manual(values = mito_tier_cols, name = "MitoPathways\n(MitoCarta3.0, Hierarchy top level)", drop = FALSE) +
  scale_fill_manual(values = mito_tier_cols, guide = "none") +
  scale_shape_manual(values = c(neg = 16, pos = 1), labels = dev_labels, name = NULL) +
  scale_size_manual(values = DOT, guide = "none") +
  scale_x_continuous(expand = expansion(add = 1.5)) +
  scale_y_nm(step = 0.2, top = yl[2], bottom = yl[1], minor = TRUE, labels = lab_signed) +
  labs(x = NULL, y = "12W vs 6W\n(mitoPPS)") +
  guides(colour = guide_legend(order = 1, ncol = 1, override.aes = list(size = 1.5, shape = 16)),
         shape  = guide_legend(order = 2, ncol = 1, override.aes = list(colour = "grey35", size = 1.2))) +
  theme_nm(legend = "right") +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        axis.line.x = element_blank(), legend.key.size = unit(2.6, "mm"),
        legend.spacing.y = unit(2, "mm"), legend.justification = c(0, 0.5))

rest   <- natural_size(fixed_size(base, DATA_W, 30))[["height"]] - 30
DATA_H <- PANEL_H - rest
bp <- ggplot2::ggplot_build(base)$layout$panel_params[[1]]
p  <- base + ranked_tier_marks(anchors, stars, pts[, c("rank", "y")], bp$x.range, bp$y.range,
                               DATA_W, DATA_H)
panel   <- fixed_size(p, DATA_W, DATA_H)
PANEL_W <- ceiling(natural_size(panel)[["width"]])

save_panel(panel, fig = "EDFig2", panel = "g", name = "reallocation_window_ranked",
           width = PANEL_W, height = PANEL_H)
stopifnot(file.copy(here::here("output", "derived", "natmetab", "EDFig2", "EDFig2g_reallocation_window_ranked.pdf"), here::here("output", "panels", "edfig2g.pdf"), overwrite = TRUE))
utils::write.csv(d, here::here("source_data", "edfig2g.csv"), row.names = FALSE)
