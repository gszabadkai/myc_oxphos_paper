# Draws Fig. 1d and writes its source data.
source(here::here("R", "helpers", "_style.R"))

content <- readRDS(here::here("output", "derived", "mito_content_proxies.rds"))
bg      <- readRDS(here::here("output", "derived", "background_vs_myc.rds"))

TXT   <- 5
TITLE <- 6

arms <- c("MASS_MARKERS_NOCHAP", "MITOCARTA_NUCLEAR_ENCODED",
          "MITOCARTA_OXPHOS_NU", "BIOGENESIS_FULL")
arm_name <- c(MASS_MARKERS_NOCHAP       = "Mass\nmarkers",
              MITOCARTA_NUCLEAR_ENCODED = "Nuclear\nMitoCarta",
              MITOCARTA_OXPHOS_NU       = "Nuclear\nOXPHOS",
              BIOGENESIS_FULL           = "Mitochondrial\nbiogenesis")

shares <- as.data.frame(content$shares)
stats  <- as.data.frame(content$share_stats)
stats  <- stats[stats$denominator == "share_nomt", ]
rownames(stats) <- stats$panel

df <- shares[shares$panel %in% arms, ]
df$panel <- factor(df$panel, levels = arms, labels = arm_name[arms])
df$group <- factor(df$group, levels = order_by_geno)

GRAPH_H <- 28
GAP     <- 1.0
CLEAR   <- 0.2
STEP    <- c(MASS_MARKERS_NOCHAP = 0.05, MITOCARTA_NUCLEAR_ENCODED = 1,
             MITOCARTA_OXPHOS_NU = 0.2, BIOGENESIS_FULL = 0.2)

lo_animal <- tapply(df$share_nomt, df$panel, min)
fac_max   <- tapply(df$share_nomt, df$panel, max)
comps <- data.frame(panel = factor(names(fac_max), levels = levels(df$panel)),
                    group1 = 1.5, group2 = 3.5, p = stats[arms, "geno_p"])
need  <- GAP + 0.01 * GRAPH_H + 1.15 * label_mm(fmt_p(comps$p, exponent = "reduced"), TXT) + CLEAR
axes  <- lapply(seq_along(arms), function(i)
  box_axis(lo_animal[[i]], fac_max[[i]], STEP[[arms[i]]], GRAPH_H, above = need[i]))
lims  <- t(vapply(axes, function(a) a$limits, numeric(2)))
pick   <- function(l) axes[[which.min(abs(lims[, 2] - l[2]))]]
per_mm <- (lims[, 2] - lims[, 1]) / GRAPH_H

br    <- brackets(comps, base = unname(fac_max) + GAP * per_mm,
                  step = (need - GAP) * per_mm, txt = TXT, exponent = "reduced")
frame <- data.frame(panel = factor(rep(names(fac_max), 2), levels = levels(df$panel)),
                    group = factor(order_by_geno[1], levels = order_by_geno),
                    y = c(lims[, 1], lims[, 2]))

p_top <- ggplot(df, aes(group, share_nomt)) +
  geom_blank(data = frame, aes(x = group, y = y), inherit.aes = FALSE) +
  geom_boxplot(aes(fill = group), outlier.shape = NA, width = 0.62, coef = Inf,
               colour = box_line, linewidth = NM_LINE) +
  ggbeeswarm::geom_quasirandom(aes(colour = group), width = 0.22, size = 0.7, shape = 16) +
  br +
  facet_wrap(~ panel, nrow = 1, scales = "free_y") +
  scale_colour_manual(values = group_cols, labels = group_keys, name = NULL) +
  scale_fill_manual(values = group_fill, guide = "none") +
  scale_y_continuous(breaks = function(l) pick(l)$breaks,
                     minor_breaks = function(l) pick(l)$minor_breaks,
                     guide = guide_axis(minor.ticks = TRUE), labels = lab_num, expand = c(0, 0)) +
  labs(x = NULL, y = "Fraction of nuclear­encoded\ntranscriptome (%)") +
  guides(colour = guide_legend(nrow = 1, override.aes = list(size = 1.5))) +
  coord_cartesian(clip = "off") +
  theme_nm(legend = "bottom", txt = TXT, txt_title = TITLE) +
  theme(axis.text.x  = element_blank(),
        axis.ticks.x = element_blank(),
        axis.line.x  = element_blank(),
        strip.text   = element_text(size = TITLE, lineheight = 0.95),
        panel.spacing.x = unit(2.5, "mm"),
        legend.margin = margin(0, 0, 0, 0))

ruler <- as.data.frame(bg$ruler)
r143  <- ruler[!ruler$is_mtdna, ]

eff <- rbind(data.frame(contrast = "myc_6W",  lfc = r143$c_m6),
             data.frame(contrast = "myc_12W", lfc = r143$c_m12))
eff$contrast <- factor(eff$contrast, levels = names(contrast_cols))
eff$row      <- factor(eff$contrast, levels = rev(names(contrast_cols)))

meds <- data.frame(contrast = factor(names(contrast_cols), levels = names(contrast_cols)),
                   med = c(stats::median(r143$c_m6), stats::median(r143$c_m12)))
meds$yi <- as.integer(factor(meds$contrast, levels = levels(eff$row)))

p_bot <- ggplot(eff, aes(lfc, row)) +
  geom_vline(xintercept = 0, linewidth = NM_LINE, colour = box_line) +
  ggbeeswarm::geom_quasirandom(aes(colour = contrast), orientation = "y", width = 0.32,
                               size = 0.8, alpha = 0.65, stroke = 0) +
  geom_segment(data = meds, aes(x = med, xend = med, y = yi - 0.4, yend = yi + 0.4),
               inherit.aes = FALSE, linewidth = 0.4, colour = "grey15") +
  scale_colour_manual(values = contrast_cols, guide = "none") +
  scale_y_discrete(labels = c(myc_6W = "6W", myc_12W = "12W")) +
  scale_x_nm(step = 0.5, top = max(eff$lfc), bottom = min(eff$lfc), minor = TRUE,
             labels = lab_signed) +
  labs(x = "MYC+ vs WT, per MitoPathway (log2 fold change)", y = NULL) +
  theme_nm(txt = TXT, txt_title = TITLE) +
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank())

PAGE_W  <- 100
PAGE_H  <- 60
LOWER_H <- PAGE_H - natural_size(stack_parts(p_top, p_bot, heights = grid::unit(c(GRAPH_H, 0), "mm"),
                                             collect_guides = TRUE))[["height"]]
panel <- stack_parts(p_top, p_bot, heights = grid::unit(c(GRAPH_H, LOWER_H), "mm"), collect_guides = TRUE)
save_panel(panel, fig = "Fig1", panel = "d", name = "mito_content", width = PAGE_W, height = PAGE_H)
stopifnot(file.copy(here::here("output", "derived", "natmetab", "Fig1", "Fig1d_mito_content.pdf"), here::here("output", "panels", "fig1d.pdf"), overwrite = TRUE))
utils::write.csv(dplyr::bind_rows(list(shares = df, shares_p = comps, pathway_lfc = eff, pathway_median = meds), .id = "layer"), here::here("source_data", "fig1d.csv"), row.names = FALSE)
