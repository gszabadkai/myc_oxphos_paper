# Closing session (2026-11-27), item 1: ED1c in the re-exported ED Fig. 1 (27 Nov 09:57), row by row.
# The figure rasterised the points, so the marks cannot tell the versions apart; here the figure's
# region (at the placement marks.py gave, placements.txt) is compared band by band (the 13 rows,
# right of the labels) with the shipped panel (output/reference_final) and with the archived,
# unseeded export: the share of pixels differing by more than a quarter of the range. The same for
# the earlier ED Fig. 1 (figures/, byte-identical to the final file the gate of 20ce1d0 read; placed
# at 0.967, 45.3, 265.2 there) as a control. Run from output/scratch_closing/item1/, which it writes:
#   Rscript output/scratch_closing/item1/edfig1c_rows.R      -> edfig1c_rows.csv
suppressPackageStartupMessages(library(magick))
FIGS <- c(final = "/Users/gs/work/myc_consolidation/figures/final_2026-11-27/NM_Extended_Data_Fig1.pdf",
          earlier = "/Users/gs/work/myc_consolidation/figures/NM_Extended_Data_Fig1.pdf")
REPO <- "output/reference_final/panels/edfig1c.pdf"
ARCH <- "/Users/gs/work/myc_consolidation/archive/myc_mouse/outputs/natmetab/EDFig1/EDFig1c_nes_by_programme.pdf"
D <- "output/scratch_closing/item1"; DPI <- 300
pl <- read.table(file.path(D, "placements.txt"), col.names = c("file", "fig", "s", "dx", "dy", "matched", "marks", "parts"))
PLACE <- list(final = pl[pl$file == "edfig1c", c("s", "dx", "dy")], earlier = data.frame(s = 0.967, dx = 45.3, dy = 265.2))
rast <- function(pdf, dpi) image_convert(image_flatten(image_background(image_read(pdf, density = paste0(dpi, "x", dpi))[1], "white")), colorspace = "sRGB", type = "TrueColor")
# row bands from the shipped panel's labels (pdftotext -bbox), in panel points
tmp <- file.path(D, "edfig1c_bbox.html"); system2("pdftotext", c("-bbox", REPO, tmp))
hb <- readLines(tmp); wl <- grep("<word ", hb, value = TRUE)
g <- function(k) as.numeric(sub(paste0(".*", k, "=\"([0-9.]+)\".*"), "\\1", wl))
W <- data.frame(t = gsub("&amp;", "&", sub(".*\">(.*)</word>.*", "\\1", wl), fixed = TRUE), x0 = g("xMin"), y0 = g("yMin"), y1 = g("yMax"))
labs <- W[W$x0 < 130, ]; labs$yc <- (labs$y0 + labs$y1) / 2
rows <- aggregate(cbind(yc, x0) ~ round(yc), data = labs, FUN = mean)
words <- aggregate(t ~ round(yc), data = labs, FUN = paste, collapse = " ")
rows$label <- words$t[match(rows[[1]], words[[1]])]
rows <- rows[rows$yc > 12 & rows$yc < 200, ]; rows <- rows[order(rows$yc), ]
step <- stats::median(diff(rows$yc))
res <- list()
for (v in names(FIGS)) {
  p <- PLACE[[v]]
  mine <- rast(REPO, DPI * p$s); w <- image_info(mine)$width; h <- image_info(mine)$height
  crop <- image_crop(rast(FIGS[[v]], DPI), sprintf("%dx%d+%d+%d", w, h, round(p$dx * DPI / 72), round(p$dy * DPI / 72)))
  arch <- image_crop(rast(ARCH, DPI * p$s), sprintf("%dx%d+0+0", w, h))
  A <- function(im) as.integer(image_data(image_extent(im, sprintf("%dx%d", w, h), color = "white", gravity = "northwest"), "rgb"))
  xc <- A(crop); xr <- A(mine); xa <- A(arch)
  dr <- apply(abs(xc - xr), c(1, 2), max) > 64; da <- apply(abs(xc - xa), c(1, 2), max) > 64   # [y, x]
  out <- do.call(rbind, lapply(seq_len(nrow(rows)), function(i) {
    y0 <- round((rows$yc[i] - step / 2) * p$s * DPI / 72); y1 <- round((rows$yc[i] + step / 2) * p$s * DPI / 72)
    x0 <- round(140 * p$s * DPI / 72)                   # the points only, right of the labels
    ys <- max(1, y0):min(h, y1); xs <- x0:w
    data.frame(vs_shipped = round(mean(dr[ys, xs]), 4), vs_archived = round(mean(da[ys, xs]), 4))
  }))
  out <- rbind(out, data.frame(vs_shipped = round(mean(dr), 4), vs_archived = round(mean(da), 4)))
  out$closer <- ifelse(out$vs_shipped < out$vs_archived, "shipped", ifelse(out$vs_shipped > out$vs_archived, "archived", "tie"))
  names(out) <- paste(v, names(out), sep = "_")
  res[[v]] <- out
}
O <- cbind(row = c(rows$label, "whole panel region"), res$final, res$earlier)
print(O, row.names = FALSE)
utils::write.csv(O, file.path(D, "edfig1c_rows.csv"), row.names = FALSE)
