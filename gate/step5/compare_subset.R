# Phase C/D comparison beside gate/compare_objects.R: every data file still written under
# output/derived/ against its copy in a reference folder, element by element, where the
# reference may hold elements (list components, data-frame columns, files) that the cuts
# removed. A file is
#   identical            byte-identical, or identical() once time stamps are set aside;
#   identical, trimmed   every element it still holds is identical to the reference's,
#                        and the reference holds more (named: the elements removed); a
#                        data frame may keep a subset of the reference's rows, each equal
#                        to the reference's row on every column kept, in the same order;
#   differs              an element it holds differs (named, with the largest difference);
#   no longer written    in the reference only;  new   in output/derived only.
# Environments of formulas and closures are set aside as in gate/compare_objects.R.
# With a tolerance (the archive comparison: 1e-8, as gate/compare_objects.R), an element that
# all.equal() accepts at that tolerance, attributes aside, counts as equal, and a file whose
# elements are equal only so is "equal within tolerance" (", trimmed" as above).
#   Rscript gate/step5/compare_subset.R <reference derived dir> <out csv> [path regex] [tolerance]
args <- commandArgs(trailingOnly = TRUE)
REF <- args[1]; OUT <- args[2]; ONLY <- if (length(args) >= 3) args[3] else ""
TOL <- if (length(args) >= 4) as.numeric(args[4]) else 0
EXT <- c("rds", "csv", "tsv", "txt")
TS <- c("built", "generated", "created", "timestamp", "time", "date", "run_date", "run_time",
        "analysis_date", "frozen_at", "date_run", "time_run")
lf <- function(d) { f <- list.files(d, recursive = TRUE); f[tolower(tools::file_ext(f)) %in% EXT] }
a <- lf("output/derived"); b <- lf(REF)
if (nzchar(ONLY)) { a <- a[grepl(ONLY, a)]; b <- b[grepl(ONLY, b)] }
rd <- function(p) switch(tolower(tools::file_ext(p)), rds = readRDS(p),
  csv = utils::read.csv(p, check.names = FALSE, stringsAsFactors = FALSE),
  tsv = utils::read.delim(p, check.names = FALSE, stringsAsFactors = FALSE),
  txt = readLines(p, warn = FALSE))
clean <- function(x) {   # environments out, S4 to slot lists, time stamps out
  if (is.environment(x)) return("<env>")
  if (is.function(x)) { environment(x) <- emptyenv(); return(paste(deparse(x), collapse = "\n")) }
  if (inherits(x, "formula")) { attr(x, ".Environment") <- NULL; return(x) }
  if (isS4(x)) { at <- attributes(x); at$class <- NULL; return(lapply(at, clean)) }
  if (is.list(x)) {
    cl <- oldClass(x); isdf <- is.data.frame(x)
    y <- unclass(x)
    for (i in seq_along(y)) if (!is.null(y[[i]])) y[i] <- list(clean(y[[i]]))
    nm <- names(y)
    if (!is.null(nm) && !isdf) {
      drop <- nm %in% TS | vapply(y, function(v) inherits(v, c("POSIXct", "POSIXlt", "Date")), logical(1))
      y <- y[!drop]
    }
    attr(y, "terms") <- NULL
    if (isdf) { y <- as.list(y); attr(y, "df_nrow") <- nrow(x); attr(y, "df_rownames") <- attr(x, "row.names") }
    return(y)
  }
  attr(x, ".Environment") <- NULL
  x
}
# a data frame that keeps fewer rows than the reference: every row it holds equals one of
# the reference's on every column it holds (doubles to the bit), in the reference's order
key_rows <- function(d, cols) do.call(paste, c(lapply(cols, function(k) {
  v <- d[[k]]
  if (is.list(v)) vapply(v, function(e) paste(deparse(e), collapse = ""), "")
  else if (is.double(v)) ifelse(is.na(v), "NA", sprintf("%a", v)) else ifelse(is.na(v), "NA", as.character(v))
}), sep = "\r"))
walk <- function(n, r, path, acc) {
  if (identical(n, r) || isTRUE(all.equal(n, r, tolerance = 0, check.attributes = FALSE))) return(acc)
  if (TOL > 0 && isTRUE(all.equal(n, r, tolerance = TOL, check.attributes = FALSE))) { acc$tol <- TRUE; return(acc) }
  if (!is.null(attr(n, "df_nrow")) && !is.null(attr(r, "df_nrow"))) {
    if (attr(n, "df_nrow") != attr(r, "df_nrow")) {
      cols <- intersect(names(n), names(r))
      if (attr(n, "df_nrow") < attr(r, "df_nrow") && length(cols) && !length(setdiff(names(n), names(r)))) {
        m <- match(key_rows(n, cols), key_rows(r, cols))
        rn_ok <- !is.character(attr(r, "df_rownames")) || identical(attr(n, "df_rownames"), attr(r, "df_rownames")[m])
        if (!anyNA(m) && !is.unsorted(m, strictly = TRUE) && rn_ok) {
          acc$removed <- c(acc$removed, sprintf("%s (rows: %d of %d kept)", path, attr(n, "df_nrow"), attr(r, "df_nrow")))
          rem <- setdiff(names(r), names(n)); if (length(rem)) acc$removed <- c(acc$removed, paste0(path, "$", rem))
          return(acc)
        }
      }
      acc$diff <- c(acc$diff, sprintf("%s (rows %d vs %d)", path, attr(n, "df_nrow"), attr(r, "df_nrow"))); return(acc)
    }
    if (!identical(attr(n, "df_rownames"), attr(r, "df_rownames"))) acc$diff <- c(acc$diff, paste0(path, " (row names)"))
    miss <- setdiff(names(n), names(r)); if (length(miss)) acc$diff <- c(acc$diff, paste0(path, "$", miss, " (not in reference)"))
    rem <- setdiff(names(r), names(n)); if (length(rem)) acc$removed <- c(acc$removed, paste0(path, "$", rem))
    for (k in intersect(names(n), names(r))) acc <- walk(n[[k]], r[[k]], paste0(path, "$", k), acc)
    return(acc)
  }
  if (is.list(n) && is.list(r) && !is.null(names(n)) && !is.null(names(r))) {
    miss <- setdiff(names(n), names(r)); if (length(miss)) acc$diff <- c(acc$diff, paste0(path, "$", miss, " (not in reference)"))
    rem <- setdiff(names(r), names(n)); if (length(rem)) acc$removed <- c(acc$removed, paste0(path, "$", rem))
    for (k in intersect(names(n), names(r))) acc <- walk(n[[k]], r[[k]], paste0(path, "$", k), acc)
    return(acc)
  }
  if (is.list(n) && is.list(r) && length(n) == length(r)) {
    for (i in seq_along(n)) acc <- walk(n[[i]], r[[i]], sprintf("%s[[%d]]", path, i), acc)
    return(acc)
  }
  d <- if (is.numeric(n) && is.numeric(r) && length(n) == length(r)) suppressWarnings(max(abs(as.numeric(n) - as.numeric(r)), na.rm = TRUE)) else NA
  acc$diff <- c(acc$diff, sprintf("%s%s", path, if (is.finite(d)) sprintf(" (max |d| %.3g)", d) else ""))
  acc
}
rows <- list()
for (f in union(a, b)) {
  pa <- file.path("output/derived", f); pb <- file.path(REF, f)
  st <- if (!file.exists(pb)) "new" else if (!file.exists(pa)) "no longer written" else NA
  removed <- ""; where <- ""
  if (is.na(st)) {
    if (identical(unname(tools::md5sum(pa)), unname(tools::md5sum(pb)))) st <- "identical" else {
      n <- clean(rd(pa)); r <- clean(rd(pb))
      if (identical(n, r)) st <- "identical" else {
        acc <- walk(n, r, "", list(diff = character(0), removed = character(0)))
        eq <- if (isTRUE(acc$tol)) "equal within tolerance" else "identical"
        st <- if (length(acc$diff)) "differs" else if (length(acc$removed)) paste0(eq, ", trimmed") else eq
        removed <- paste(utils::head(acc$removed, 40), collapse = "; ")
        if (length(acc$removed) > 40) removed <- paste0(removed, "; ... (", length(acc$removed), " in all)")
        where <- paste(utils::head(acc$diff, 12), collapse = "; ")
      }
      rm(n, r); invisible(gc(verbose = FALSE))
    }
  }
  rows[[length(rows) + 1L]] <- data.frame(file = f, status = st, removed = removed, differs = where, stringsAsFactors = FALSE)
}
R <- do.call(rbind, rows)
utils::write.csv(R, OUT, row.names = FALSE)
print(table(R$status))
x <- R[R$status %in% c("differs", "new", "no longer written", "identical, trimmed"), ]
if (nrow(x)) { options(width = 220); print(x[, c("file", "status", "differs")], right = FALSE, row.names = FALSE) }
