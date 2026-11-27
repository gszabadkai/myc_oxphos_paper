# Fails if renv.lock records a package as built by r-universe: a Remote* field (RemoteUrl,
# RemoteRef, RemoteSha: the commit r-universe built from), Config/pak/sysreqs, or any other
# field naming r-universe (a Repository on *.r-universe.dev). A package's own links (URL,
# BugReports) may name its r-universe page and are not counted.
#   Rscript gate/check_lockfile.R [renv.lock]
# renv::snapshot() on the author's machine records these fields from the r-universe builds in
# its library, and with them renv::restore() in the container left the library out of sync with
# the lockfile (docs/build/tidy_notes.md, 6a.2; commits b300e98 and 6865249).
args <- commandArgs(trailingOnly = TRUE)
LOCK <- if (length(args)) args[1] else "renv.lock"
pk <- jsonlite::read_json(LOCK)$Packages
hits <- do.call(rbind, lapply(names(pk), function(p) {
  f <- pk[[p]]
  val <- vapply(f, function(v) paste(unlist(v), collapse = " "), "")
  bad <- grepl("^Remote", names(f)) | grepl("^Config/pak/", names(f)) |
    (grepl("r-universe", val, ignore.case = TRUE) & !names(f) %in% c("URL", "BugReports"))
  if (any(bad)) data.frame(package = p, field = names(f)[bad], value = val[bad]) else NULL
}))
if (!is.null(hits)) {
  print(hits, row.names = FALSE, right = FALSE)
  stop(nrow(hits), " r-universe field(s) in ", LOCK, " (", length(unique(hits$package)),
       " packages): remove them before committing", call. = FALSE)
}
message(LOCK, ": ", length(pk), " packages, no r-universe field")
