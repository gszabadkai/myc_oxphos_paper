# Draws Fig. 1i and writes its source data.
source(here::here("R", "helpers", "_style.R"))

tv <- readRDS(here::here("output", "derived", "two_timeline_verification.rds"))

TXT    <- 5
TITLE  <- 6
PAGE_H <- 56

pd <- as.data.frame(tv$coupling_panel)
ln <- as.data.frame(tv$coupling_lines)
la  <- ln[ln$fit == "adjusted", ]

pos <- pd$genotype == "pos"
R2  <- stats::cor(pd$x[pos], pd$y_adjusted[pos])^2

xr  <- tapply(pd$x, pd$genotype, range)
seg <- do.call(rbind, lapply(c("neg", "pos"), function(g) {
  x <- xr[[g]]; l <- la[la$genotype == g, ]
  data.frame(genotype = g, x = x[1], xend = x[2], y = l$intercept + l$slope * x[1],
             yend = l$intercept + l$slope * x[2])
}))
pd$group <- factor(pd$group, levels = order_by_geno)
XL <- c(-1.5, 3); YL <- c(-2, 2.5)

p <- ggplot(pd, aes(x, y_adjusted)) +
  geom_hline(yintercept = 0, linewidth = NM_LINE, colour = "grey85") +
  geom_vline(xintercept = 0, linewidth = NM_LINE, colour = "grey85") +
  geom_segment(data = seg, aes(x = x, xend = xend, y = y, yend = yend, colour = genotype,
                               linetype = genotype, linewidth = genotype), inherit.aes = FALSE) +
  geom_point(aes(fill = group), shape = 21, size = 1.4, stroke = 0.2, colour = "grey20") +
  annotate("text", x = XL[1] + 0.15, y = YL[2] - 0.1, hjust = 0, vjust = 1, parse = TRUE,
           label = sprintf('"MYC+"~italic(R)^scriptstyle(2)=="%.2f"', R2),
           size = pt(TXT), family = NM_FONT) +
  scale_colour_manual(values = geno_cols, labels = geno_labels, name = NULL) +
  scale_linetype_manual(values = c(neg = "22", pos = "solid"), labels = geno_labels, name = NULL) +
  scale_linewidth_manual(values = c(neg = 0.35, pos = 0.55), labels = geno_labels, name = NULL) +
  scale_fill_manual(values = group_cols, labels = group_keys, name = NULL) +
  scale_x_nm(step = 1, top = XL[2], bottom = XL[1], minor = TRUE, labels = lab_signed) +
  scale_y_nm(step = 1, top = YL[2], bottom = YL[1], minor = TRUE, labels = lab_signed) +
  coord_equal() +
  labs(x = "OXPHOS priority (mitoPPS, z­score)",
       y = expression(atop(italic("Bbc3:Bcl2l1") ~ "(z­score),", "adjusted for immune content"))) +
  guides(fill = guide_legend(order = 1, nrow = 2, override.aes = list(size = 1.5)),
         colour = guide_legend(order = 2, nrow = 2), linetype = guide_legend(order = 2, nrow = 2),
         linewidth = guide_legend(order = 2, nrow = 2)) +
  theme_nm(legend = "bottom", txt = TXT, txt_title = TITLE) +
  theme(legend.key.size = unit(2.4, "mm"), legend.key.width = unit(4, "mm"),
        legend.box = "horizontal")

rest  <- natural_size(fixed_size(p, 30, 30)) - 30
SIDE  <- PAGE_H - rest[["height"]]
panel <- fixed_size(p, SIDE, SIDE)
save_panel(panel, fig = "Fig1", panel = "i", name = "coupling",
           width = ceiling((SIDE + rest[["width"]]) * 2) / 2, height = PAGE_H)
stopifnot(file.copy(here::here("output", "derived", "natmetab", "Fig1", "Fig1i_coupling.pdf"), here::here("output", "panels", "fig1i.pdf"), overwrite = TRUE))
utils::write.csv(dplyr::bind_rows(list(mice = pd, fit_lines = seg), .id = "layer"), here::here("source_data", "fig1i.csv"), row.names = FALSE)
