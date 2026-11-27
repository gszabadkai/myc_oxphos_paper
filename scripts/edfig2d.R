# Draws Extended Data Fig. 2d and writes its source data.
source(here::here("R", "helpers", "_style.R"))

bg    <- readRDS(here::here("output", "derived", "background_vs_myc.rds"))
ruler <- as.data.frame(bg$ruler)
r143  <- ruler[!ruler$is_mtdna, ]

fit  <- stats::lm(p_m12 ~ p_m6, data = r143)

fig1e_rows <- c("Translation", "Transcription", "Chaperones", "Serine metabolism",
                "Folate and 1-C metabolism", "OXPHOS subunits",
                "Mitochondrial dynamics and surveillance", "Fission", "Apoptosis",
                "Calcium homeostasis", "SLC25A family")
hl <- r143[r143$pathway %in% fig1e_rows, ]

ED2_SCATTER_MM <- 44
v   <- c(r143$p_m6, r143$p_tn, r143$p_tp, r143$p_m12)
pad <- 0.04 * diff(range(v)); lo <- min(v) - pad; hi <- max(v) + pad
ann <- data.frame(x = lo + 0.02, y = hi - c(0.02, 0.075),
                  lab = c(sprintf('slope~"%.2f"', stats::coef(fit)[2]),
                          sprintf('R^displaystyle(2)~"%.2f"', summary(fit)$r.squared)))
xs  <- seq(lo, hi, length.out = 2)

p <- ggplot(r143, aes(p_m6, p_m12)) +
  geom_hline(yintercept = 0, linewidth = NM_LINE, colour = "grey80") +
  geom_vline(xintercept = 0, linewidth = NM_LINE, colour = "grey80") +
  geom_abline(slope = 1, intercept = 0, linetype = "22", linewidth = NM_LINE, colour = "grey45") +
  geom_point(size = 0.8, colour = "grey60", stroke = 0) +
  geom_line(data = data.frame(x = xs, y = stats::coef(fit)[1] + stats::coef(fit)[2] * xs),
            aes(x, y), linewidth = 0.45, colour = "black") +
  geom_point(data = hl, size = 1.1, colour = "black", stroke = 0) +
  geom_text(data = ann, aes(x, y, label = lab), parse = TRUE, hjust = 0, size = pt(NM_TXT)) +
  scale_x_nm(step = 0.2, top = hi, bottom = lo, minor = TRUE, labels = lab_signed) +
  scale_y_nm(step = 0.2, top = hi, bottom = lo, minor = TRUE, labels = lab_signed) +
  coord_equal() +
  labs(x = "MYC+ vs WT, 6W (mitoPPS)", y = "MYC+ vs WT, 12W (mitoPPS)") +
  theme_nm()

save_panel(fixed_size(p, ED2_SCATTER_MM, ED2_SCATTER_MM),
           fig = "EDFig2", panel = "e", name = "myc_reallocation_ages", width = 60, height = 56)
stopifnot(file.copy(here::here("output", "derived", "natmetab", "EDFig2", "EDFig2e_myc_reallocation_ages.pdf"), here::here("output", "panels", "edfig2d.pdf"), overwrite = TRUE))
utils::write.csv(r143, here::here("source_data", "edfig2d.csv"), row.names = FALSE)
