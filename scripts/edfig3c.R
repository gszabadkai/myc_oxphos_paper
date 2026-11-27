# Draws Extended Data Fig. 3c and writes its source data.
source(here::here("R", "helpers", "_style.R"))

dep  <- readRDS(here::here("output", "derived", "departure_from_myc_fade.rds"))
BAND   <- dep$band$q_abs_z[dep$band$reference == "responsive"]
BAND99 <- dep$band$q99_abs_z[dep$band$reference == "responsive"]
LINES  <- c(BAND, BAND99)
r <- as.data.frame(dep$rosters)
r <- r[r$roster == "PUMA regulators" & is.na(r$dropped), ]
r$sig <- r$outside_99

ROLE <- c(PUMA = "PUMA", `p53 arm` = "p53 arm", `PUMA inducer` = "Other PUMA inducers")
r$role <- factor(ROLE[r$role], levels = ROLE)
r$gene_f <- factor(r$gene, levels = r$gene[order(-r$z)])
r$plab <- ifelse(r$sig, fmt_p(pmax(r$p_emp_resp, 0)), NA_character_)
r$lx <- ifelse(r$z < 0, r$z + 0.25, r$z - 0.25)
r$hj <- ifelse(r$z < 0, 0, 1)
lo <- min(r$z, -BAND99); hi <- max(r$z, BAND99); pad <- 0.04 * (hi - lo)
line_lab <- data.frame(x = c(-LINES - 0.13, LINES + 0.13), y = (nrow(r) + 1) / 2,
                       label = rep(c("italic(P)=='0.05'", "italic(P)=='0.01'"), 2))

p <- ggplot(r, aes(z, gene_f)) +
  geom_vline(xintercept = c(-LINES, LINES), linetype = "22", linewidth = NM_LINE, colour = "grey45") +
  geom_text(data = line_lab, aes(x, y, label = label), inherit.aes = FALSE, parse = TRUE,
            angle = 90, size = pt(NM_TXT_MIN), family = NM_FONT) +
  geom_vline(xintercept = 0, linewidth = NM_LINE, colour = box_line) +
  geom_point(aes(shape = role, fill = sig), size = 1.8, stroke = 0.3, colour = "grey15") +
  geom_label(data = r[r$sig, ], aes(x = lx, label = plab, hjust = hj), parse = TRUE,
             size = pt(NM_TXT_MIN), family = NM_FONT, fill = "white", border.colour = NA,
             label.padding = unit(0.3, "mm"), label.r = unit(0, "mm")) +
  scale_shape_manual(values = c(PUMA = 23, `p53 arm` = 21, `Other PUMA inducers` = 24), name = NULL) +
  scale_fill_manual(values = c(`TRUE` = "black", `FALSE` = "grey80"), breaks = c("TRUE", "FALSE"),
                    labels = c(`TRUE` = expression(italic(P) < "0.01"),
                               `FALSE` = expression(italic(P) > "0.05")), name = NULL) +
  scale_x_nm(step = 1, top = hi + pad, bottom = lo - pad, minor = TRUE, labels = lab_signed) +
  scale_y_discrete() +
  labs(x = expression(atop("Difference from the overall MYC effect (" * italic(z) * ")",
                           "" %<-% "lower than the fade" ~~~~~~ "higher" %->% "")),
       y = NULL) +
  guides(shape = guide_legend(order = 1, override.aes = list(size = 1.6, fill = "grey80")),
         fill  = guide_legend(order = 2, override.aes = list(shape = 21, size = 1.6))) +
  theme_nm(legend = "bottom") +
  theme(axis.text.y = element_text(face = "italic"),
        axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        legend.box = "vertical", legend.spacing.y = unit(0.3, "mm"),
        legend.key.size = unit(2.4, "mm"))

save_panel(p, fig = "EDFig3", panel = "c", name = "puma_regulators", width = 86, height = 92)
stopifnot(file.copy(here::here("output", "derived", "natmetab", "EDFig3", "EDFig3c_puma_regulators.pdf"), here::here("output", "panels", "edfig3c.pdf"), overwrite = TRUE))
utils::write.csv(r, here::here("source_data", "edfig3c.csv"), row.names = FALSE)
