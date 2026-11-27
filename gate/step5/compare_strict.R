# Phase D comparison: every data file under output/derived/ against a reference folder, strictly.
# A file is "bytes" (MD5 equal), "identical, time stamps aside" (identical() once the time-stamp
# elements named in TS are removed and closure/formula environments set aside), or "differs";
# "missing" or "new" when it is on one side only. Attributes count, unlike compare_subset.R.
#   Rscript gate/step5/compare_strict.R <reference derived dir> <out csv>
args <- commandArgs(trailingOnly = TRUE); REF <- args[1]; OUT <- args[2]
EXT <- c("rds", "csv", "tsv", "txt")
TS <- c("built", "generated", "created", "timestamp", "time", "date", "run_date", "run_time",
        "analysis_date", "frozen_at", "date_run", "time_run")
lf <- function(d) { f <- list.files(d, recursive = TRUE); f[tolower(tools::file_ext(f)) %in% EXT] }
rd <- function(p) switch(tolower(tools::file_ext(p)), rds = readRDS(p),
  csv = utils::read.csv(p, check.names = FALSE, stringsAsFactors = FALSE),
  tsv = utils::read.delim(p, check.names = FALSE, stringsAsFactors = FALSE), txt = readLines(p, warn = FALSE))
clean <- function(x) {
  if (is.environment(x)) return("<env>")
  if (is.function(x)) { environment(x) <- emptyenv(); return(x) }
  if (inherits(x, "formula")) { attr(x, ".Environment") <- NULL; return(x) }
  if (is.list(x) && !is.data.frame(x) && !isS4(x)) {
    nm <- names(x)
    if (!is.null(nm)) x <- x[!(nm %in% TS | vapply(x, function(v) inherits(v, c("POSIXct", "POSIXlt", "Date")), logical(1)))]
    for (i in seq_along(x)) if (!is.null(x[[i]])) x[i] <- list(clean(x[[i]]))
  }
  if (!is.null(attr(x, "terms"))) attr(attr(x, "terms"), ".Environment") <- NULL
  x
}
a <- lf("output/derived"); b <- lf(REF); rows <- list()
for (f in union(a, b)) {
  pa <- file.path("output/derived", f); pb <- file.path(REF, f)
  st <- if (!file.exists(pb)) "new" else if (!file.exists(pa)) "missing" else
    if (identical(unname(tools::md5sum(pa)), unname(tools::md5sum(pb)))) "bytes" else
    if (identical(clean(rd(pa)), clean(rd(pb)))) "identical, time stamps aside" else "differs"
  rows[[length(rows) + 1]] <- data.frame(file = f, status = st)
}
R <- do.call(rbind, rows); utils::write.csv(R, OUT, row.names = FALSE)
print(table(R$status)); x <- R[!R$status %in% c("bytes", "identical, time stamps aside"), ]
if (nrow(x)) print(x, row.names = FALSE)
