# Draws Extended Data Fig. 1b and writes its source data.
source(here::here("R", "helpers", "_style.R"))

cm  <- readRDS(here::here("output", "derived", "collapse_module_ownership.rds"))
cg  <- as.data.frame(cm$collapse_genes)
dfs <- cm$defs

in_fit <- !is.na(cg$padj_6W) & cg$padj_6W < dfs$padj6 &
  abs(cg$lfc_6W) >= dfs$lfc6_floor & cg$baseMean >= dfs$basemean_floor
g <- cg[in_fit, c("gene", "lfc_6W", "lfc_12W")]

fit   <- stats::lm(lfc_12W ~ 0 + lfc_6W, data = g)
slope <- unname(stats::coef(fit))
r2    <- stats::cor(g$lfc_6W, g$lfc_12W)^2

WIN <- 3
shown <- g[pmax(abs(g$lfc_6W), abs(g$lfc_12W)) <= WIN, ]

ann <- data.frame(x = -WIN + 0.15, y = WIN - c(0.25, 0.75),
                  lab = c(sprintf('slope~"%.2f"', slope),
                          sprintf('R^displaystyle(2)~"%.2f"', r2)))

p <- ggplot(shown, aes(lfc_6W, lfc_12W)) +
  geom_hline(yintercept = 0, linewidth = NM_LINE, colour = "grey80") +
  geom_vline(xintercept = 0, linewidth = NM_LINE, colour = "grey80") +
  geom_abline(slope = 1, intercept = 0, linetype = "22", linewidth = NM_LINE,
              colour = "grey45") +
  geom_point(size = 0.35, alpha = 0.35, stroke = 0, colour = "grey20") +
  geom_abline(slope = slope, intercept = 0, linewidth = 0.45, colour = "black") +
  geom_text(data = ann, aes(x, y, label = lab), parse = TRUE, hjust = 0,
            size = pt(NM_TXT)) +
  scale_x_nm(step = 1, top = WIN, bottom = -WIN, labels = lab_signed) +
  scale_y_nm(step = 1, top = WIN, bottom = -WIN, labels = lab_signed) +
  coord_equal() +
  labs(x = "MYC+ vs WT, 6W (log2 fold change)",
       y = "MYC+ vs WT, 12W (log2 fold change)") +
  theme_nm()

save_panel(p, fig = "EDFig1", panel = "b", name = "myc_effect_rescaled",
           width = 58, height = 58)
stopifnot(file.copy(here::here("output", "derived", "natmetab", "EDFig1", "EDFig1b_myc_effect_rescaled.pdf"), here::here("output", "panels", "edfig1b.pdf"), overwrite = TRUE))
utils::write.csv(g, here::here("source_data", "edfig1b.csv"), row.names = FALSE)
