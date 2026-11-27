# Draws Extended Data Fig. 2f and writes its source data.
source(here::here("R", "helpers", "_style.R"))

DATA_W  <- 120
PANEL_H <- 45

mp    <- readRDS(here::here("output", "derived", "mitopps_scores.rds"))
pw    <- as.data.frame(mp$mitopps_pairwise)
tier  <- mp$pathway_tier1_map
ruler <- as.data.frame(readRDS(here::here("output", "derived", "background_vs_myc.rds"))$ruler)
r143  <- ruler[!ruler$is_mtdna, ]

e6  <- pw[pw$contrast == "Myc_effect_6W", ]
e12 <- pw[pw$contrast == "Myc_effect_12W", ]
d <- data.frame(pathway = r143$pathway,
                eff6  = e6$diff[match(r143$pathway, e6$pathway)],
                padj6 = e6$padj[match(r143$pathway, e6$pathway)],
                eff12 = e12$diff[match(r143$pathway, e12$pathway)])
d$tier <- factor(unname(mito_tier_labels[tier[d$pathway]]), levels = mito_tier_labels)

d <- d[order(-d$eff6), ]
d$rank <- seq_len(nrow(d))
d$sig  <- d$padj6 < 0.05

pts <- rbind(data.frame(rank = d$rank, y = d$eff12, tier = d$tier, age = "12W"),
             data.frame(rank = d$rank, y = d$eff6,  tier = d$tier, age = "6W"))
pts$age <- factor(pts$age, levels = c("6W", "12W"))
yl  <- range(pts$y) + c(-1, 1) * 0.04 * diff(range(pts$y))
DOT <- c(`6W` = 1.1, `12W` = 0.5)

l1  <- mp$pathway_levels$Pathway[mp$pathway_levels$Level == "Pathway_Level1"]
anc <- d[d$pathway %in% l1, ]
anchors <- data.frame(rank = anc$rank, y = anc$eff6, tier = anc$tier,
                      label = unname(mito_tier_text[as.character(anc$tier)]))
stars <- data.frame(rank = d$rank[d$sig], y = d$eff6[d$sig], up = d$eff12[d$sig] < d$eff6[d$sig],
                    r_mm = point_r_mm(DOT[["6W"]]))

base <- ggplot(d, aes(rank, eff6)) +
  geom_hline(yintercept = 0, linewidth = NM_LINE, colour = "grey55") +
  geom_segment(aes(xend = rank, yend = eff12), colour = "grey80", linewidth = 0.2) +
  geom_point(data = pts, aes(rank, y, colour = tier, size = age), stroke = 0) +
  scale_colour_manual(values = mito_tier_cols, name = "MitoPathways\n(MitoCarta3.0, Hierarchy top level)", drop = FALSE) +
  scale_fill_manual(values = mito_tier_cols, guide = "none") +
  scale_size_manual(values = DOT, name = NULL,
                    labels = c(`6W` = "MYC+ vs WT, 6W", `12W` = "MYC+ vs WT, 12W")) +
  scale_x_continuous(expand = expansion(add = 1.5)) +
  scale_y_nm(step = 0.2, top = yl[2], bottom = yl[1], minor = TRUE, labels = lab_signed) +
  labs(x = NULL, y = "MYC+ vs WT\n(mitoPPS)") +
  guides(colour = guide_legend(order = 1, ncol = 1, override.aes = list(size = 1.5)),
         size   = guide_legend(order = 2, ncol = 1, override.aes = list(colour = "grey45"))) +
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

save_panel(panel, fig = "EDFig2", panel = "f", name = "reallocation_ranked",
           width = PANEL_W, height = PANEL_H)
stopifnot(file.copy(here::here("output", "derived", "natmetab", "EDFig2", "EDFig2f_reallocation_ranked.pdf"), here::here("output", "panels", "edfig2f.pdf"), overwrite = TRUE))
utils::write.csv(d, here::here("source_data", "edfig2f.csv"), row.names = FALSE)
