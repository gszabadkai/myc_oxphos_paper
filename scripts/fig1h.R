# Draws Fig. 1h and writes its source data.
source(here::here("R", "helpers", "_style.R"))

TXT   <- 5
TITLE <- 6

dep    <- readRDS(here::here("output", "derived", "departure_from_myc_fade.rds"))
BAND   <- dep$band$q_abs_z[dep$band$reference == "responsive"]
BAND99 <- dep$band$q99_abs_z[dep$band$reference == "responsive"]
LINES  <- c(BAND, BAND99)
r <- as.data.frame(dep$rosters)
r <- r[r$roster == "BCL-2 family" & is.na(r$dropped), ]
r$fn <- ifelse(r$fn_sign > 0, "anti", "pro")

r$gene_f <- factor(r$gene, levels = r$gene[order(r$z_function)])
lo <- min(r$z_function, -BAND99); hi <- max(r$z_function, BAND99); pad <- 0.04 * (hi - lo)
line_lab <- data.frame(x = c(-LINES - 0.2, LINES + 0.2), y = (nrow(r) + 1) / 2,
                       label = rep(c("italic(P)=='0.05'", "italic(P)=='0.01'"), 2))
FILL_LIM <- 0.5

p <- ggplot(r, aes(z_function, gene_f)) +
  geom_vline(xintercept = c(-LINES, LINES), linetype = "22", linewidth = NM_LINE, colour = "grey45") +
  geom_text(data = line_lab, aes(x, y, label = label), inherit.aes = FALSE, parse = TRUE,
            angle = 90, size = pt(TXT), family = NM_FONT) +
  geom_vline(xintercept = 0, linewidth = NM_LINE, colour = box_line) +
  geom_point(aes(shape = fn, fill = lfc6), size = 1.5, stroke = 0.3, colour = "grey15") +
  scale_shape_manual(values = c(pro = 21, anti = 22), breaks = c("pro", "anti"), name = NULL,
                     labels = c(pro = "Pro­apoptotic", anti = "Anti­apoptotic")) +
  scale_fill_div(c(-FILL_LIM, FILL_LIM), name = "MYC+ vs WT, 6W\n(log2 fold change)",
                 breaks = c(-FILL_LIM, 0, FILL_LIM)) +
  scale_x_nm(step = 1, top = hi + pad, bottom = lo - pad, minor = TRUE, labels = lab_signed) +
  scale_y_discrete() +
  labs(x = NULL, y = NULL) +
  guides(shape = guide_legend(order = 1, ncol = 1, override.aes = list(size = 1.4, fill = "grey80")),
         fill  = guide_colourbar(order = 2, direction = "horizontal", barwidth = unit(14, "mm"),
                                 barheight = unit(1.6, "mm"), title.position = "top",
                                 ticks.colour = "grey30")) +
  theme_nm(legend = "bottom", txt = TXT, txt_title = TITLE) +
  theme(axis.text.y = element_text(face = "italic"),
        axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        legend.box = "horizontal", legend.spacing.x = unit(3, "mm"),
        legend.key.size = unit(2.2, "mm"),
        legend.title = element_text(size = TITLE, lineheight = 0.9))

LEAD <- 2.4; TITLE_H <- 5
xtitle <- ggplot() +
  annotate("text", x = 0.5, y = 1 - (1.2 + c(0, LEAD)) / TITLE_H, parse = TRUE,
           label = c('"Difference from the overall MYC effect ("*italic(z)*")"',
                     '""%<-%"toward death"~~~~~~"toward survival"%->%""'),
           size = pt(TITLE), family = NM_FONT, colour = "black") +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  theme_void(base_family = NM_FONT) + theme(plot.margin = margin(0, 0, 0, 0))

panel <- stack_parts(p, xtitle, heights = grid::unit(c(1, TITLE_H), c("null", "mm")),
                     collect_guides = TRUE)
save_panel(panel, fig = "Fig1", panel = "h", name = "bcl2_fade", width = 52, height = 56)
stopifnot(file.copy(here::here("output", "derived", "natmetab", "Fig1", "Fig1h_bcl2_fade.pdf"), here::here("output", "panels", "fig1h.pdf"), overwrite = TRUE))
utils::write.csv(r, here::here("source_data", "fig1h.csv"), row.names = FALSE)
