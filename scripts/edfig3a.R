# Draws Extended Data Fig. 3a and writes its source data.
source(here::here("R", "helpers", "_style.R"))

dep    <- readRDS(here::here("output", "derived", "departure_from_myc_fade.rds"))
BAND   <- dep$band$q_abs_z[dep$band$reference == "responsive"]
BAND99 <- dep$band$q99_abs_z[dep$band$reference == "responsive"]
LINES  <- c(BAND, BAND99)
r <- as.data.frame(dep$rosters)
r <- r[r$roster == "downstream" & is.na(r$dropped), ]
r$fn <- ifelse(r$fn_sign > 0, "anti", "pro")
OMIT <- "Apaf1"
r <- r[!r$gene %in% OMIT, ]

r$gene_f <- factor(r$gene, levels = r$gene[order(r$z_function)])
lo <- min(r$z_function, -BAND99); hi <- max(r$z_function, BAND99); pad <- 0.04 * (hi - lo)
line_lab <- data.frame(x = c(-LINES - 0.15, LINES + 0.15), y = (nrow(r) + 1) / 2,
                       label = rep(c("italic(P)=='0.05'", "italic(P)=='0.01'"), 2))
FILL_LIM <- 0.5

p <- ggplot(r, aes(z_function, gene_f)) +
  geom_vline(xintercept = c(-LINES, LINES), linetype = "22", linewidth = NM_LINE, colour = "grey45") +
  geom_text(data = line_lab, aes(x, y, label = label), inherit.aes = FALSE, parse = TRUE,
            angle = 90, size = pt(NM_TXT_MIN), family = NM_FONT) +
  geom_vline(xintercept = 0, linewidth = NM_LINE, colour = box_line) +
  geom_point(aes(shape = fn, fill = lfc6), size = 1.8, stroke = 0.3, colour = "grey15") +
  scale_shape_manual(values = c(pro = 21, anti = 22), breaks = c("pro", "anti"), name = NULL,
                     labels = c(pro = "Pro­apoptotic", anti = "Anti­apoptotic")) +
  scale_fill_div(c(-FILL_LIM, FILL_LIM), name = "MYC+ vs WT, 6W\n(log2 fold change)",
                 breaks = c(-FILL_LIM, 0, FILL_LIM)) +
  scale_x_nm(step = 1, top = hi + pad, bottom = lo - pad, minor = TRUE, labels = lab_signed) +
  scale_y_discrete() +
  labs(x = expression(atop("Difference from the overall MYC effect (" * italic(z) * ")",
                           "" %<-% "toward death" ~~~~~~ "toward survival" %->% "")),
       y = NULL) +
  guides(shape = guide_legend(order = 1, ncol = 1, override.aes = list(size = 1.6, fill = "grey80")),
         fill  = guide_colourbar(order = 2, direction = "horizontal", barwidth = unit(16, "mm"),
                                 barheight = unit(2, "mm"), title.position = "top",
                                 ticks.colour = "grey30", frame.colour = "grey30")) +
  theme_nm(legend = "right") +
  theme(axis.text.y = element_text(face = "italic"),
        axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        legend.box = "vertical", legend.spacing.y = unit(1.5, "mm"),
        legend.key.size = unit(2.4, "mm"),
        legend.title = element_text(size = NM_TXT, lineheight = 0.9))

save_panel(p, fig = "EDFig3", panel = "a", name = "fade_downstream", width = 86, height = 44)
stopifnot(file.copy(here::here("output", "derived", "natmetab", "EDFig3", "EDFig3a_fade_downstream.pdf"), here::here("output", "panels", "edfig3a.pdf"), overwrite = TRUE))
utils::write.csv(r, here::here("source_data", "edfig3a.csv"), row.names = FALSE)
