# Draws Extended Data Fig. 2e and writes its source data.
source(here::here("R", "helpers", "_style.R"))

ruler <- as.data.frame(readRDS(here::here("output", "derived", "background_vs_myc.rds"))$ruler)
r143  <- ruler[!ruler$is_mtdna, ]

ED2_SCATTER_MM <- 44
v   <- c(r143$p_m6, r143$p_tn, r143$p_tp, r143$p_m12)
pad <- 0.04 * diff(range(v)); lo <- min(v) - pad; hi <- max(v) + pad

panel_xy <- function(x, y, xlab, ylab, identity) {
  d  <- data.frame(x = x, y = y)
  rv <- stats::cor(x, y)
  g <- ggplot(d, aes(x, y)) +
    geom_hline(yintercept = 0, linewidth = NM_LINE, colour = "grey80") +
    geom_vline(xintercept = 0, linewidth = NM_LINE, colour = "grey80")
  if (identity) g <- g + geom_abline(slope = 1, intercept = 0, linetype = "22",
                                     linewidth = NM_LINE, colour = "grey45")
  g + geom_point(size = 0.9, colour = "grey30", alpha = 0.7, stroke = 0) +
    annotate("text", x = lo + 0.02, y = hi - 0.03, label = sprintf("italic(r)=='%.2f'", rv),
             parse = TRUE, hjust = 0, size = pt(NM_TXT)) +
    scale_x_nm(step = 0.2, top = hi, bottom = lo, minor = TRUE, labels = lab_signed) +
    scale_y_nm(step = 0.2, top = hi, bottom = lo, minor = TRUE, labels = lab_signed) +
    coord_equal() +
    labs(x = xlab, y = ylab) +
    theme_nm()
}

p_left  <- panel_xy(r143$p_m6, r143$p_tn, "MYC+ vs WT, 6W (mitoPPS)", "12W vs 6W, WT (mitoPPS)",
                    identity = FALSE)
p_right <- panel_xy(r143$p_tn, r143$p_tp, "12W vs 6W, WT (mitoPPS)", "12W vs 6W, MYC+ (mitoPPS)",
                    identity = TRUE)

save_panel(stack_parts(p_left, p_right, ncol = 2, widths = grid::unit(rep(ED2_SCATTER_MM, 2), "mm"),
                       heights = grid::unit(ED2_SCATTER_MM, "mm")),
           fig = "EDFig2", panel = "d", name = "window_independent", width = 114, height = 56)
stopifnot(file.copy(here::here("output", "derived", "natmetab", "EDFig2", "EDFig2d_window_independent.pdf"), here::here("output", "panels", "edfig2e.pdf"), overwrite = TRUE))
utils::write.csv(r143, here::here("source_data", "edfig2e.csv"), row.names = FALSE)
