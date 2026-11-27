# Item 3a: for each panel, the composite's region at the placement the graphics give (placements.txt:
# scale, dx, dy in pt) beside the panel the repository draws (output/reference_final/panels), both at
# 300 dpi, and a mask of the pixels that differ by more than a quarter of the range in any channel (red);
# for ED1c and 4h also the archived export, the version the figures were made from before.
suppressPackageStartupMessages(library(magick))
FIG <- "/Users/gs/work/myc_consolidation/figures/final_2026-11-27"; D <- "output/scratch_final/item3"; OUT <- file.path(D, "sbs"); dir.create(OUT, showWarnings = FALSE)
X <- "/Users/gs/work/myc_consolidation/archive/myc_human_exploratory/outputs/figures"; M <- "/Users/gs/work/myc_consolidation/archive/myc_mouse/outputs/natmetab"
ARCH <- c(edfig1c = file.path(M, "EDFig1/EDFig1c_nes_by_programme.pdf"), fig4h = file.path(X, "E57_pcr_forest.pdf"),
          edfig6a = file.path(X, "E53_score_correlations_half_width.pdf"), fig1f = file.path(M, "Fig1/Fig1f_window_reallocation.pdf"),
          fig1i = file.path(M, "Fig1/Fig1i_coupling.pdf"))
DPI <- 300
pl <- read.table(file.path(D, "placements.txt"), col.names = c("file", "fig", "s", "dx", "dy", "matched", "marks", "parts"), stringsAsFactors = FALSE)
ONLY <- Sys.getenv("ONLY", ""); if (nzchar(ONLY)) pl <- pl[pl$file %in% strsplit(ONLY, ",")[[1]], ]
rast <- function(pdf, dpi) image_convert(image_flatten(image_background(image_read(pdf, density = paste0(dpi, "x", dpi))[1], "white")), colorspace = "sRGB", type = "TrueColor")
comp <- list()
mask <- function(a, b) {
  xa <- as.integer(image_data(a, "rgb")); xb <- as.integer(image_data(b, "rgb")); d <- apply(abs(xa - xb), c(1, 2), max) > 64
  m <- array(255L, dim(xa)); m[, , 2][d] <- 0L; m[, , 3][d] <- 0L
  list(img = image_read(as.raster(m / 255)), frac = mean(d))
}
lab <- function(im, txt) image_append(c(image_annotate(image_blank(image_info(im)$width, 34, "white"), txt, size = 22, gravity = "west", location = "+6+0"), im), stack = TRUE)
res <- list()
for (i in seq_len(nrow(pl))) {
  p <- pl[i, ]; if (is.null(comp[[p$fig]])) comp[[p$fig]] <- rast(file.path(FIG, paste0(p$fig, ".pdf")), DPI)
  mine <- rast(file.path("output/reference_final/panels", paste0(p$file, ".pdf")), DPI * p$s)
  w <- image_info(mine)$width; h <- image_info(mine)$height
  crop <- image_crop(comp[[p$fig]], sprintf("%dx%d+%d+%d", w, h, round(p$dx * DPI / 72), round(p$dy * DPI / 72)))
  crop <- image_extent(crop, sprintf("%dx%d", w, h), color = "white", gravity = "northwest")
  mk <- mask(crop, mine)
  parts <- c(lab(crop, "final composite"), lab(mine, "this repository"), lab(mk$img, sprintf("differs (red), %.1f%%", 100 * mk$frac)))
  fa <- NA
  if (p$file %in% names(ARCH)) { a <- rast(ARCH[[p$file]], DPI * p$s); a <- image_extent(image_crop(a, sprintf("%dx%d+0+0", w, h)), sprintf("%dx%d", w, h), color = "white", gravity = "northwest")
    ma <- mask(crop, a); fa <- ma$frac; parts <- c(parts, lab(a, "archived export"), lab(ma$img, sprintf("composite vs archived, %.1f%%", 100 * ma$frac))) }
  sep <- image_blank(10, h + 34, "grey70")
  row <- Reduce(function(x, y) image_append(c(x, sep, y)), as.list(parts))
  if (image_info(row)$width > 3000) row <- image_scale(row, "3000")
  image_write(image_quantize(row, max = 256, dither = FALSE), file.path(OUT, paste0(p$file, ".png")), format = "png")
  res[[i]] <- data.frame(file = p$file, frac_vs_repo = round(mk$frac, 4), frac_vs_archived = round(fa, 4))
  cat(sprintf("%-9s vs repo %.4f%s\n", p$file, mk$frac, if (is.na(fa)) "" else sprintf(" | vs archived %.4f", fa)))
}
utils::write.csv(do.call(rbind, res), file.path(D, "crops.csv"), row.names = FALSE)
