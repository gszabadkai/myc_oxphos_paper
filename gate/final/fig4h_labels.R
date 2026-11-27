# Closing session (2026-11-27), item 1: the labels Fig. 4h prints, read as text from the region of the
# re-exported Fig. 4 (27 Nov 09:58) where 4h is placed (placements.txt; pdftotext -layout cropped to
# the panel), from the panel the repository draws (output/reference_final) and from the archived
# export (the earlier version): each cohort's ratio of odds ratios and the I² line. Run from
# output/scratch_closing/item1/, which it writes:
#   Rscript output/scratch_closing/item1/fig4h_labels.R      -> fig4h_labels.csv
FIG <- "/Users/gs/work/myc_consolidation/figures/final_2026-11-27/NM_Fig4.pdf"
REPO <- "output/reference_final/panels/fig4h.pdf"
ARCH <- "/Users/gs/work/myc_consolidation/archive/myc_human_exploratory/outputs/figures/E57_pcr_forest.pdf"
D <- "output/scratch_closing/item1"
pl <- read.table(file.path(D, "placements.txt"), col.names = c("file", "fig", "s", "dx", "dy", "matched", "marks", "parts"))
p <- pl[pl$file == "fig4h", ]
txt <- function(pdf, crop = NULL) {
  a <- c("-layout", if (!is.null(crop)) c("-x", crop[1], "-y", crop[2], "-W", crop[3], "-H", crop[4]), shQuote(pdf), "-")
  system2("pdftotext", a, stdout = TRUE)
}
labels <- function(l) {
  ratio <- regmatches(l, regexpr("[0-9][.][0-9]{2} [(][0-9][.][0-9]{2}, [0-9][.][0-9]{2}[)]", l))
  i2 <- trimws(sub(".*I 2", "I2", grep("I 2 ", l, value = TRUE)))
  c(ratio, i2)
}
f <- labels(txt(FIG, round(c(p$dx - 2, p$dy - 2, 180 * p$s + 4, 155 * p$s + 4))))
r <- labels(txt(REPO)); a <- labels(txt(ARCH))
row <- c("GSE194040", "GSE164458", "GSE25066", "Pooled", "I2 (OXPHOS, adjusted OXPHOS, adjusted proliferation)")
stopifnot(length(f) == 5, length(r) == 5, length(a) == 5)
out <- data.frame(label = row, final_figure = f, shipped_panel = r, archived_export = a,
                  final_is = ifelse(f == r & f != a, "shipped", ifelse(f == a & f != r, "earlier", ifelse(f == r, "both", "neither"))))
print(out, row.names = FALSE)
utils::write.csv(out, file.path(D, "fig4h_labels.csv"), row.names = FALSE)
