# Compares output/panels/*.pdf with a reference folder of panel PDFs (default: the frozen
# step 4 state). A pair is "identical" when the files are byte-identical once the
# /CreationDate and /ModDate entries are removed; otherwise both are rasterised at 300 dpi
# with gate/raster_lib.R and the differing pixels counted. Since 2026-11-27 the Fig. 4 panels
# carry the manuscript's letters: a reference folder written before then is read under the old
# names (gate/panel_names.R), and `reference_file` names the file each panel was compared with.
#   Rscript gate/step5/compare_panels.R [ref_dir] [out_csv]
args <- commandArgs(trailingOnly = TRUE)
REFD <- if (length(args) >= 1) args[1] else "output/reference_step4/panels"
OUT <- if (length(args) >= 2) args[2] else "output/step5/panels_vs_reference.csv"
source("gate/raster_lib.R")
source("gate/panel_names.R")
strip_dates <- function(f) {
  b <- readBin(f, "raw", file.size(f))
  s <- rawToChar(b[b != as.raw(0)])   # NULs dropped so the text can be matched
  s <- gsub("/(CreationDate|ModDate) *\\([^)]*\\)", "", s, useBytes = TRUE)
  s <- gsub("<xmp:(CreateDate|ModifyDate|MetadataDate)>[^<]*</xmp:[A-Za-z]+>", "", s, useBytes = TRUE)
  s
}
new <- sort(list.files("output/panels", pattern = "\\.pdf$"))
ref <- sort(list.files(REFD, pattern = "\\.pdf$"))
ref_of <- paste0(vapply(sub("\\.pdf$", "", new), name_in, "", dir = REFD, ext = "pdf"), ".pdf")
pairs <- rbind(data.frame(f = new, g = ref_of), data.frame(f = rep(NA, length(setdiff(ref, ref_of))), g = setdiff(ref, ref_of)))
rows <- lapply(seq_len(nrow(pairs)), function(i) {
  f <- pairs$f[i]; g <- pairs$g[i]
  if (is.na(f)) return(data.frame(panel = g, result = "missing (reference only)", n_pixels_differing = NA, frac = NA, reference_file = g))
  a <- file.path(REFD, g); b <- file.path("output/panels", f)
  if (!file.exists(a)) return(data.frame(panel = f, result = "new (no reference)", n_pixels_differing = NA, frac = NA, reference_file = NA))
  if (identical(unname(tools::md5sum(a)), unname(tools::md5sum(b))))
    return(data.frame(panel = f, result = "identical (bytes)", n_pixels_differing = 0, frac = 0, reference_file = g))
  if (identical(strip_dates(a), strip_dates(b)))
    return(data.frame(panel = f, result = "identical (bytes, dates aside)", n_pixels_differing = 0, frac = 0, reference_file = g))
  r <- cmp(rast(a), rast(b))
  data.frame(panel = f, result = if (r$n_diff == 0) "pixel-identical at 300 dpi" else "differs",
             n_pixels_differing = r$n_diff, frac = signif(r$frac_diff, 4), reference_file = g)
})
R <- do.call(rbind, rows)
utils::write.csv(R, OUT, row.names = FALSE)
print(R, right = FALSE)
print(table(R$result))
