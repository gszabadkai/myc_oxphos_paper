# Rasterise PDFs with magick (Ghostscript delegate) and compare them pixel by pixel.
suppressPackageStartupMessages(library(magick))
DPI <- 300
rast <- function(pdf, dpi = DPI, page = 1) {
  im <- image_read(pdf, density = paste0(dpi, "x", dpi))
  im <- im[page]
  im <- image_flatten(image_background(im, "white"))
  image_convert(im, colorspace = "sRGB", type = "TrueColor", matte = FALSE)
}
# Compare two rasters. If the page sizes differ, b is resized to a's pixel size
# (aspect not kept), which is recorded.
cmp <- function(a, b) {
  ia <- image_info(a); ib <- image_info(b)
  same_size <- ia$width == ib$width && ia$height == ib$height
  b2 <- if (same_size) b else image_resize(b, paste0(ia$width, "x", ia$height, "!"))
  # exact count from the bitmaps: a pixel differs when any of its RGB channels differs;
  # the tolerant count needs a channel to differ by more than 5% (13 of 255)
  xa <- as.integer(image_data(a, "rgb")); xb <- as.integer(image_data(b2, "rgb"))
  dd <- abs(xa - xb)
  n_diff <- sum(apply(dd > 0, c(1, 2), any))
  n_diff5 <- sum(apply(dd > 13, c(1, 2), any))
  n_px <- ia$width * ia$height
  list(w_a = ia$width, h_a = ia$height, w_b = ib$width, h_b = ib$height, same_size = same_size,
       n_px = n_px, n_diff = n_diff, frac_diff = n_diff / n_px, frac_diff_fuzz5 = n_diff5 / n_px, b_resized = b2)
}
# Side by side: reference | regenerated | difference mask (red where any channel differs).
side_by_side <- function(a, b2, labels = c("archived export", "regenerated"), out, max_w = 2400) {
  d <- image_compare(a, b2, metric = "AE", fuzz = 0)   # magick returns a highlight image
  w <- image_info(a)$width
  lab <- function(im, txt) image_append(c(image_annotate(image_blank(image_info(im)$width, 40, "white"),
                                                         txt, size = 26, gravity = "west", location = "+8+0"), im), stack = TRUE)
  row <- image_append(c(lab(a, labels[1]), image_blank(12, image_info(a)$height + 40, "grey85"),
                        lab(b2, labels[2]), image_blank(12, image_info(a)$height + 40, "grey85"),
                        lab(d, "difference (red = differing pixel)")))
  if (image_info(row)$width > max_w) row <- image_scale(row, paste0(max_w))
  row <- image_quantize(image_convert(row, colorspace = "sRGB"), max = 256, dither = FALSE)
  image_write(row, out, format = "png", depth = 8)
  invisible(out)
}
