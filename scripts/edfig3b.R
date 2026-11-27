# Draws Extended Data Fig. 3b and writes its source data.
source(here::here("R", "helpers", "_style.R"))

tv <- readRDS(here::here("output", "derived", "two_timeline_verification.rds"))
pr <- as.data.frame(tv$ratios)
TARGET <- tv$params$target_ratio

SLOPE <- unname(stats::coef(stats::lm(d12 ~ 0 + d6, data = pr[pr$pair != TARGET, ]))[1])

pr$expected <- SLOPE * pr$d6
pr$gap      <- pr$expected - pr$d12
pr$sig6     <- pr$p6 < 0.05
pr$row      <- factor(pr$pair, levels = pr$pair[order(pr$d6)])

long <- rbind(data.frame(row = pr$row, x = pr$expected, what = "expected",
                         mark = ifelse(pr$sig6, "sig", "ns")),
              data.frame(row = pr$row, x = pr$d12, what = "observed", mark = "none"))
long$what <- factor(long$what, levels = c("expected", "observed"))
long$mark <- factor(long$mark, levels = c("sig", "ns", "none"))
ylab <- stats::setNames(ifelse(levels(pr$row) == TARGET,
                               sprintf('bolditalic("%s")', levels(pr$row)),
                               sprintf('italic("%s")', levels(pr$row))), levels(pr$row))
lo <- min(long$x); hi <- max(long$x); pad <- 0.04 * (hi - lo)

p <- ggplot(long, aes(x, row)) +
  geom_vline(xintercept = 0, linewidth = NM_LINE, colour = box_line) +
  geom_segment(data = pr, aes(x = expected, xend = d12, y = row, yend = row),
               linewidth = 0.4, colour = "grey60") +
  geom_point(aes(colour = what, size = what, shape = mark), stroke = 0.5) +
  scale_colour_manual(values = c(expected = contrast_cols[["myc_6W"]],
                                 observed = contrast_cols[["myc_12W"]]),
                      labels = c(expected = "6W", observed = "12W"), name = NULL) +
  scale_size_manual(values = c(expected = 1.6, observed = 1.1), guide = "none") +
  scale_shape_manual(values = c(sig = 16, ns = 1, none = 16), breaks = c("sig", "ns"), name = NULL,
                     labels = c(sig = expression(italic(P) < "0.05"), ns = "Not significant")) +
  scale_y_discrete(labels = parse(text = ylab)) +
  scale_x_nm(step = 0.2, top = hi + pad, bottom = lo - pad, minor = TRUE, labels = lab_signed) +
  labs(x = "MYC+ vs WT (normalised to overall MYC activity)", y = NULL) +
  guides(colour = guide_legend(order = 1, override.aes = list(size = c(1.6, 1.1), shape = 16)),
         shape  = guide_legend(order = 2, override.aes = list(size = 1.6,
                                                              colour = contrast_cols[["myc_6W"]]))) +
  theme_nm(legend = "bottom") +
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        legend.key.size = unit(2.4, "mm"), legend.box = "horizontal",
        legend.spacing.x = unit(4, "mm"))

save_panel(p, fig = "EDFig3", panel = "b", name = "ratio_expected", width = 86, height = 45)
stopifnot(file.copy(here::here("output", "derived", "natmetab", "EDFig3", "EDFig3b_ratio_expected.pdf"), here::here("output", "panels", "edfig3b.pdf"), overwrite = TRUE))
utils::write.csv(pr, here::here("source_data", "edfig3b.csv"), row.names = FALSE)
