# Item 3a/3b: Fig. 3i left as drawn in the earlier and the final composite, from the vector paths
# (pdftocairo -svg; svg_segments.py): the y axis's major ticks (0.0 to 0.6) give the scale; for each
# arm, the marker's centre (middle of its outline) and the whisker's ends, in data units.
D <- "output/scratch_final/item3"
code <- utils::read.csv("output/reference_final/source_data/fig3i_left.csv")
arms <- c(NTPgc1a = 93.6, BclxL = 108.3, Pgc1a_BclxL = 123.0, KOPgc1a = 137.6)
res <- list()
for (v in c("earlier", "final")) {
  L <- readLines(file.path(D, paste0("fig3i_left_paths_", v, ".txt")))
  pts <- lapply(L, function(s) { p <- strsplit(sub("^[LC] .*%\\) ", "", s), " ")[[1]]
    m <- do.call(rbind, lapply(strsplit(p, ","), as.numeric)); colnames(m) <- c("x", "y"); m })
  kind <- substr(L, 1, 1)
  tick <- vapply(pts, function(m) nrow(m) == 2 && abs(m[1, 2] - m[2, 2]) < 1e-3 && abs(m[1, 1] - m[2, 1]) > 1.5 && max(m[, 1]) < 80, NA)
  ty <- sort(vapply(pts[tick], function(m) m[1, 2], 0), decreasing = TRUE)        # major ticks, bottom to top
  stopifnot(length(ty) == 4)
  ppu <- (ty[1] - ty[4]) / 0.6; y0 <- ty[1]                                          # 0.0 is the lowest major tick
  val <- function(y) (y0 - y) / ppu
  for (a in names(arms)) {
    wh <- which(kind == "L" & vapply(pts, function(m) nrow(m) == 2 && abs(m[1, 1] - m[2, 1]) < 1e-3 && abs(m[1, 1] - arms[[a]]) < 1, NA))
    ci <- which(kind == "C" & vapply(pts, function(m) abs(mean(range(m[, 1])) - arms[[a]] - 1) < 2.5, NA))
    yw <- range(pts[[wh]][, 2]); yc <- mean(range(pts[[ci]][, 2]))
    k <- code$arm == a
    res[[length(res) + 1]] <- data.frame(version = v, arm = a, drawn_point = round(val(yc), 4), drawn_lower = round(val(yw[2]), 4), drawn_upper = round(val(yw[1]), 4),
      code_value = code$value[k], code_lower = code$ci_low[k], code_upper = code$ci_high[k], pt_per_unit = round(ppu, 3))
  }
}
R <- do.call(rbind, res)
R$d_point <- round(R$drawn_point - R$code_value, 4); R$d_lower <- round(R$drawn_lower - R$code_lower, 4); R$d_upper <- round(R$drawn_upper - R$code_upper, 4)
print(R, row.names = FALSE); utils::write.csv(R, file.path(D, "fig3i_left_vector.csv"), row.names = FALSE)
