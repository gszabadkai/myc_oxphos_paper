# Status lines for a run_all.R run, in the runner's format, from run_all.R's own log: each
# script ends when the next starts (the last when the log was last written).
#   Rscript status_from_log.R <run_all log> <date> <out tsv>
a <- commandArgs(TRUE); L <- readLines(a[1])
m <- regmatches(L, regexec("^== (R|scripts)/([A-Za-z0-9_]+)\\.R  \\(([0-9:]+)\\)$", L)); m <- m[lengths(m) == 4]
s <- data.frame(script = vapply(m, `[`, "", 3), start = as.POSIXct(paste(a[2], vapply(m, `[`, "", 4))))
s$end <- c(s$start[-1], file.mtime(a[1])); s$dur <- as.numeric(s$end - s$start, units = "secs")
writeLines(sprintf("%s\t%s\t0\t%ds", format(s$end, "%Y-%m-%d %H:%M:%S"), s$script, round(s$dur)), a[3])
cat(nrow(s), "lines\n")
