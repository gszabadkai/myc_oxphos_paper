# Lays output/reference_step4/derived out as the archive is laid out, as symbolic links,
# so that gate/compare_objects.R, unchanged, compares output/derived with the frozen step 4
# state: MYC_ARCHIVE=output/step5/ref_as_archive Rscript gate/compare_objects.R ...
# Each reference file takes the archived path its step 4 pair had (docs/gate/objects.csv);
# the one data file with no archived counterpart in step 4 (tables/E44_scale_check.csv)
# is placed where its writer's (X44) tables are. session_info_<date>.rds is left out:
# its name carries the run date, so it can never pair.
stopifnot(file.exists("run_all.R"))
REF <- normalizePath("output/reference_step4/derived")
SHIM <- file.path(getwd(), "output", "step5", "ref_as_archive")
unlink(SHIM, recursive = TRUE)
x <- utils::read.csv("docs/gate/objects.csv", stringsAsFactors = FALSE)
x$rel <- sub("^output/derived/", "", x$regenerated)
x$arc <- sub("^archive/", "", x$archived)
x <- x[file.exists(file.path(REF, x$rel)), ]
x <- rbind(x[, c("rel", "arc")],
           data.frame(rel = "tables/E44_scale_check.csv",
                      arc = "myc_human_exploratory/outputs/tables/E44_scale_check.csv"))
for (i in seq_len(nrow(x))) {
  dst <- file.path(SHIM, x$arc[i])
  dir.create(dirname(dst), recursive = TRUE, showWarnings = FALSE)
  stopifnot(file.symlink(file.path(REF, x$rel[i]), dst))
}
message(nrow(x), " links under ", SHIM)
