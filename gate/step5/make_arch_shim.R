# Lays the archive out as output/derived/ is laid out, from the pairs gate/compare_objects.R
# found (its objects.csv), so that gate/step5/compare_subset.R can compare each regenerated
# object with its archived counterpart element by element. Symbolic links only; the archive
# is read, never written.
#   Rscript gate/step5/make_arch_shim.R <objects.csv> <shim dir>
a <- commandArgs(trailingOnly = TRUE); x <- read.csv(a[1], stringsAsFactors = FALSE); out <- a[2]
WS <- normalizePath(path.expand(sub("/archive$", "", Sys.getenv("MYC_ARCHIVE", "~/work/myc_consolidation/archive"))))
x <- x[!is.na(x$archived) & nzchar(x$archived) & x$status != "missing", ]
unlink(out, recursive = TRUE)
for (i in seq_len(nrow(x))) {
  dst <- file.path(out, sub("^output/derived/", "", x$regenerated[i]))
  dir.create(dirname(dst), recursive = TRUE, showWarnings = FALSE)
  stopifnot(file.symlink(file.path(WS, x$archived[i]), dst))
}
cat(nrow(x), "links under", out, "\n")
