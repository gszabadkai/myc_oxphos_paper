# Draws Fig. 1g and writes its source data.
source(here::here("R", "helpers", "_style.R"))

gs  <- readRDS(here::here("output", "derived", "gsva_scores.rds"))
dep <- readRDS(here::here("output", "derived", "departure_from_myc_fade.rds"))

TXT   <- 5
TITLE <- 6
sm  <- as.data.frame(gs$sample_meta)
E   <- gs$expr_mat[, as.character(sm$sample), drop = FALSE]
grp <- factor(paste(sm$timepoint, sm$myc_status, sep = "_"), levels = order_by_geno)

fam <- as.data.frame(dep$rosters)
fam <- fam[fam$roster == "BCL-2 family" & is.na(fam$dropped), ]

ROLES <- c(effector = "Effectors", activator = "Activators", sensitiser = "Sensitisers",
           `anti-apoptotic` = "Anti­apoptotic")

Z  <- t(scale(t(E[fam$gene, , drop = FALSE])))
MZ <- t(apply(Z, 1, function(v) tapply(v, grp, mean)))

d <- do.call(rbind, lapply(seq_len(nrow(fam)), function(i)
  data.frame(gene = fam$gene[i], role = fam$role[i], lfc6 = fam$lfc6[i],
             group = factor(colnames(MZ), levels = order_by_geno), z = MZ[fam$gene[i], ])))
ord <- fam$gene[order(match(fam$role, names(ROLES)), -fam$lfc6)]
d$gene <- factor(d$gene, levels = rev(ord))
d$role <- factor(ROLES[d$role], levels = ROLES)
d$lab  <- sprintf("%+.1f", d$z)
d$lab[d$lab %in% c("+0.0", "-0.0")] <- "0"

p <- ggplot(d, aes(group, gene, fill = z)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  geom_text(aes(label = lab), size = pt(TXT), family = NM_FONT, colour = "black") +
  facet_grid(role ~ ., scales = "free_y", space = "free_y") +
  scale_fill_div(c(-2, 2), name = "z­score", breaks = c(-2, -1, 0, 1, 2)) +
  scale_x_discrete(labels = group_labels, position = "top", expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(x = NULL, y = NULL) +
  guides(fill = guide_colourbar(barwidth = unit(2, "mm"), barheight = unit(18, "mm"),
                                ticks.colour = "grey30")) +
  theme_nm(legend = "right", txt = TXT, txt_title = TITLE) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.y = element_text(face = "italic"),
        axis.text.x.top = element_text(lineheight = 0.85),
        strip.text.y = element_text(size = TITLE, angle = 0, hjust = 0),
        panel.spacing.y = unit(0.8, "mm"),
        legend.title = element_text(size = TITLE, lineheight = 0.9),
        legend.justification.right = "top")

key_spacing <- local({
  grDevices::pdf(NULL, family = NM_FONT)
  on.exit(grDevices::dev.off())
  mm <- function(u) grid::convertWidth(u, "mm", valueOnly = TRUE)
  w  <- vapply(ROLES, function(s) mm(grid::grobWidth(grid::textGrob(s,
          gp = grid::gpar(fontsize = TITLE, fontfamily = NM_FONT)))), numeric(1))
  m  <- ggplot2::calc_element("strip.text.y.right", ggplot2::complete_theme(p$theme))$margin
  max(w[c("effector", "activator")]) + 1 - max(w) - mm(m[2])
})
p <- p + theme(legend.box.spacing = unit(key_spacing, "mm"))

save_panel(p, fig = "Fig1", panel = "g", name = "bcl2_heatmap", width = 66, height = 56)
stopifnot(file.copy(here::here("output", "derived", "natmetab", "Fig1", "Fig1g_bcl2_heatmap.pdf"), here::here("output", "panels", "fig1g.pdf"), overwrite = TRUE))
utils::write.csv(d, here::here("source_data", "fig1g.csv"), row.names = FALSE)
