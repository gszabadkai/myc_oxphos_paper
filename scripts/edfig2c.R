# Draws Extended Data Fig. 2c and writes its source data.
source(here::here("R", "helpers", "_style.R"))

gs <- readRDS(here::here("output", "derived", "gsva_scores.rds"))
pl <- readRDS(here::here("output", "derived", "pathway_loading.rds"))

M_gsva <- gs$scores
expr   <- gs$expr_mat[, colnames(M_gsva), drop = FALSE]
sets   <- rownames(M_gsva)
pw     <- gs$pathways[intersect(names(gs$pathways), sets)]
zg <- t(scale(t(expr)))
zg <- zg[is.finite(rowSums(zg)), , drop = FALSE]
M  <- t(vapply(sets, function(s) {
  g <- intersect(pw[[s]], rownames(zg))
  if (length(g) < 5L) rep(NA_real_, ncol(zg)) else colMeans(zg[g, , drop = FALSE])
}, numeric(ncol(zg))))
keep <- intersect(rownames(M)[stats::complete.cases(M)],
                  rownames(M_gsva)[stats::complete.cases(M_gsva)])
M  <- M[keep, , drop = FALSE]
pc <- stats::prcomp(t(M), center = TRUE, scale. = FALSE)
vfr <- pc$sdev^2 / sum(pc$sdev^2)
gm  <- colMeans(M)
sc  <- pc$x
if (stats::cor(sc[, 1], gm) < 0) sc[, 1] <- -sc[, 1]
lam <- stats::setNames(as.numeric(stats::cor(t(M), sc[, 1])), rownames(M))

sm  <- gs$sample_meta
pts <- data.frame(PC1 = sc[, 1], PC2 = sc[, 2],
                  group = factor(as.character(sm$group), levels = order_by_age))
cen <- stats::aggregate(cbind(PC1, PC2) ~ group, pts, mean)

far  <- which.max(pts$PC1)
gap  <- sort(pts$PC1, decreasing = TRUE)[1:2]
ypad <- 0.06 * diff(range(pts$PC2))
YLO <- min(pts$PC2) - ypad; YHI <- max(pts$PC2) + ypad
MAIN <- c(min(pts$PC1[-far]) - 1.5, gap[2] + 1.5)
OUTR <- c(floor(gap[1]) - 2, floor(gap[1]) + 2)

pca_part <- function(d, xlim, main) {
  ggplot(d, aes(PC1, PC2, colour = group)) +
    geom_hline(yintercept = 0, linewidth = NM_LINE, colour = "grey85") +
    (if (main) geom_vline(xintercept = 0, linewidth = NM_LINE, colour = "grey85")) +
    geom_point(size = 1.1, stroke = 0) +
    (if (main) geom_point(data = cen, aes(fill = group), shape = 21, size = 2.4,
                          colour = "black", stroke = 0.4, show.legend = FALSE)) +
    scale_colour_manual(values = group_cols, labels = group_keys, name = NULL, drop = FALSE) +
    scale_fill_manual(values = group_cols, guide = "none") +
    scale_y_nm(step = 10, top = YHI, bottom = YLO, minor = TRUE, labels = lab_signed) +
    coord_cartesian(clip = "off")
}
brk <- function(at) {
  mm <- function(v) grid::unit(v, "mm")
  g <- grid::segmentsGrob(x0 = grid::unit(at, "npc") + mm(c(-1.1, -0.3)),
                          x1 = grid::unit(at, "npc") + mm(c(-0.3, 0.5)),
                          y0 = grid::unit(0, "npc") - mm(1), y1 = grid::unit(0, "npc") + mm(1),
                          gp = grid::gpar(lwd = NM_LINE * ggplot2::.pt, col = "black"))
  annotation_custom(g, xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf)
}
p_main <- pca_part(pts[-far, ], MAIN, TRUE) +
  scale_x_nm(step = 10, top = MAIN[2], bottom = MAIN[1], minor = TRUE, labels = lab_signed) +
  labs(x = sprintf("PC1 (%.0f%%)", 100 * vfr[1]), y = sprintf("PC2 (%.0f%%)", 100 * vfr[2])) +
  guides(colour = guide_legend(nrow = 1, override.aes = list(size = 1.5))) +
  theme_nm(legend = "top") +
  theme(legend.key.spacing.x = unit(1, "mm"), plot.margin = margin(1, 0.5, 1, 1, "mm"))
p_main <- p_main + brk(1)
p_far <- pca_part(pts[far, , drop = FALSE], OUTR, FALSE) +
  scale_x_continuous(limits = OUTR, breaks = c(OUTR[1], round(gap[1]), OUTR[2]),
                     labels = c("", sprintf("+%d", round(gap[1])), ""), expand = c(0, 0)) +
  labs(x = NULL, y = NULL) +
  theme_nm() +
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        axis.text.y = element_blank(), plot.margin = margin(1, 3, 1, 0.5, "mm"))
PANEL_H_MM <- 30
span_y  <- diff(.nm_axis(10, YHI, YLO, TRUE)$limits)
mm_unit <- PANEL_H_MM / span_y
W_MAIN_MM <- diff(layer_scales(p_main)$x$get_limits()) * mm_unit
W_FAR_MM  <- diff(OUTR) * mm_unit

cls <- as.data.frame(pl$mito_classification)
ld  <- data.frame(set = names(lam), abs_load = abs(as.numeric(lam)))
ld  <- merge(ld, cls[, c("set", "class3")], by = "set")
ld  <- ld[order(-ld$abs_load), ]
ld$rank   <- seq_len(nrow(ld))
ld$class3 <- factor(ld$class3, levels = names(mito_class_cols))

lab <- data.frame(
  set   = c("MITOCARTA_OXPHOS", "MYC_felsher_integrative_signature", "MYC_MYC_UP.V1_UP",
            "PROLIF_CELL_CYCLE_REACTOME", "PROLIF_E2F_HALLMARK", "GS_METAB_GLUTATHIONE"),
  label = c("OXPHOS", "MYC (Felsher)", "MYC V1", "Cell cycle", "E2F targets", "Glutathione"),
  ly    = c(0.78, 0.64, 0.50, 0.36, 0.22, 0.80),
  hj    = c(1, 1, 1, 1, 1, 0),
  stringsAsFactors = FALSE)
lab <- merge(lab, ld, by = "set")
lab <- lab[order(lab$rank), ]
lab$ye <- lab$ly
lab$lx <- ifelse(lab$hj == 1, lab$rank - 8, lab$rank + 8)

p_load <- ggplot(ld, aes(rank, abs_load)) +
  geom_point(aes(colour = class3), size = 0.7, stroke = 0) +
  geom_segment(data = lab, aes(x = rank, xend = rank, y = abs_load, yend = ye),
               linewidth = 0.25, colour = "grey45") +
  geom_point(data = lab, size = 1, colour = "black", stroke = 0) +
  geom_text(data = lab, aes(x = lx, y = ly, label = label, hjust = hj), vjust = 0.5,
            lineheight = 0.85, size = pt(NM_TXT), family = NM_FONT) +
  scale_colour_manual(values = mito_class_cols, guide = "none") +
  scale_x_nm(step = 200, top = nrow(ld), bottom = 0, minor = TRUE, labels = lab_num) +
  scale_y_nm(step = 0.5, top = 1, minor = TRUE, labels = lab_num) +
  labs(x = "Gene sets, ranked", y = "PC1 loading (absolute)") +
  theme_nm()

save_panel(stack_parts(p_main, p_far, p_load, ncol = 3,
                       widths = grid::unit(c(W_MAIN_MM, W_FAR_MM, 1), c("mm", "mm", "null")),
                       heights = grid::unit(PANEL_H_MM, "mm")),
           fig = "EDFig2", panel = "c", name = "pathway_axis", width = 176, height = 46)
stopifnot(file.copy(here::here("output", "derived", "natmetab", "EDFig2", "EDFig2c_pathway_axis.pdf"), here::here("output", "panels", "edfig2c.pdf"), overwrite = TRUE))
utils::write.csv(dplyr::bind_rows(list(animals = cbind(sample = rownames(pts), pts), group_means = cen, loadings = ld), .id = "layer"), here::here("source_data", "edfig2c.csv"), row.names = FALSE)
