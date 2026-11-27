# Compares every data object a transplanted script wrote under output/derived/ with its archived counterpart (step 4, item 2).
#
#   Rscript gate/compare_objects.R [derived_dir] [out_csv]
#
# Defaults: output/derived and docs/gate/objects.csv. Run from the repository root.
# The archive is read from $MYC_ARCHIVE, else ~/work/myc_consolidation/archive, and is
# never written.
#
# Pairs. Each .rds, .csv, .tsv or .txt file under the derived folder is mapped to the
# archive by the transplant's layout (docs/build/transplant_notes.md, decision 7):
# <x> to <repo>/results/<x>, <sub>/<x> to <repo>/outputs/<sub>/<x> or <repo>/results/<sub>/<x>,
# and the three caches to their data/raw/ paths. A file with no archived counterpart is
# not a pair. The objects seeded from data/checkpoints/ by run_all.R are not written by a
# transplanted script and are left out. Files a script writes but did not write in this
# build (it stopped or did not run) are listed as missing where the archive has them.
# The writer of each file is read from the build's run log (output/logs/status.tsv) and
# the file's time stamp.
#
# Status of a pair:
#   identical               the files are byte-identical, or their contents are identical()
#                           once the environments of formulas and model terms are set
#                           aside (closures are compared by formals, body and the objects
#                           in their enclosing environment)
#   equal within tolerance  all.equal(tolerance = 1e-8, check.attributes = FALSE) is TRUE
#                           after the timestamp fields named in `stripped` are removed from
#                           both
#   differs                 the elements that differ and the largest absolute difference
#                           among the numeric ones
#   missing                 the archived counterpart exists; the regenerated file does not

suppressPackageStartupMessages(library(methods))
args <- commandArgs(trailingOnly = TRUE)
ROOT <- normalizePath(getwd())
stopifnot(file.exists(file.path(ROOT, "run_all.R")))
DERIVED <- normalizePath(if (length(args) >= 1) args[[1]] else file.path(ROOT, "output", "derived"))
OUT_CSV <- if (length(args) >= 2) args[[2]] else file.path(ROOT, "docs", "gate", "objects.csv")
ARCH <- normalizePath(path.expand(Sys.getenv("MYC_ARCHIVE", "~/work/myc_consolidation/archive")))
TOL <- 1e-8
REPOS <- c("myc_mouse", "myc_human_exploratory", "myc_human_validation")
DATA_EXT <- c("rds", "csv", "tsv", "txt")
SEEDED <- c("reframe_supp3.rds", "biogenesis_discrimination.rds", "myc_mito_centrality.rds",
            "attenuation_decomposition.rds", "attenuation_mechanism.rds",
            "mtdna_axis_and_coupling_null.rds", "machinery_and_priming.rds",
            "e41_metabric_ladder.rds")
CACHE <- c(
  "tcga_brca_star_counts.rds" = "myc_human_validation/data/raw/tcga_brca_expression/tcga_brca_star_counts.rds",
  "mc3_brca_subset.rds" = "myc_human_validation/data/raw/tcga_pancanatlas/mc3_brca_subset.rds",
  "firehose/all_thresholded.by_genes.txt" = "myc_human_validation/data/raw/gistic_tcga_brca/firehose/all_thresholded.by_genes.txt")
# Written by a transplanted script that did not complete in the build (transplant notes,
# "Scripts that did not run"; x41 skipped by design on the checkpoint route). The writers by
# their current names (since 2026-11-27 the Fig. 4 panels carry the manuscript's letters,
# gate/panel_names.R: fig4e and fig4f were fig4f and fig4g).
NOT_COMPLETED <- rbind(
  data.frame(writer = "x41_metabric_ladder", reason = "not run: METABRIC is controlled access (checkpoint route); its .rds is seeded",
             rel = file.path("tables", paste0("E41_", c("gene_recovery", "strata", "spine_audit", "ladder_bcss",
                   "ladder_os", "fork_rungs", "er_stratified", "er_fork_rungs", "proportional_hazards", "forkscale_rho"), ".csv"))),
  data.frame(writer = "fig4e", reason = "stopped at the E49 digest guard",
             rel = c("e50_fig4g_in_fig1g_style.rds", "tables/E50_heatmap_cells.csv", "tables/E50_assertions.csv")),
  data.frame(writer = "fig4f", reason = "stopped at the E49 digest guard",
             rel = c("e52_puma_bclxl_panel_26mm.rds", "tables/E52_slopes_and_p.csv", "tables/E52_assertions.csv")),
  data.frame(writer = "edfig6c", reason = "stopped at the E49 digest guard",
             rel = c("e55_raw_correlations_heatmap.rds", "tables/E55_raw_correlations.csv", "tables/E55_assertions.csv")))
# Scripts whose output is resampled (seed audit, decision 6). Seeded ones are expected
# identical when the whole script ran from the top; script 20's fgsea has no seed.
SEEDED_RESAMPLING <- c("m43_substrate_specificity_and_tradeoff", "m52_orthotopic_escape_series",
                       "m54_two_timeline_verification", "m56_window_and_chain_statistics",
                       "x47_mutual_adjustment", "x48_separation_and_fig4g",
                       "m21_ap6_permutation_null", "m58_orthotopic_tf_activity")
UNSEEDED_RESAMPLING <- "m20_fgsea_percategory"
# Timestamp fields: list elements of class POSIXct, POSIXlt or Date, and elements with
# one of these names holding a date-time.
TS_NAMES <- c("built", "generated", "created", "timestamp", "time", "date", "run_date",
              "run_time", "date_run", "time_run")

# --- 1. pairs ----------------------------------------------------------------------------------
files <- list.files(DERIVED, recursive = TRUE, all.files = FALSE)
files <- files[tolower(tools::file_ext(files)) %in% DATA_EXT]
counterpart <- function(rel) {
  if (rel %in% names(CACHE)) { p <- file.path(ARCH, CACHE[[rel]]); return(p[file.exists(p)]) }
  p <- if (grepl("/", rel)) c(file.path(ARCH, REPOS, "outputs", rel), file.path(ARCH, REPOS, "results", rel))
       else file.path(ARCH, REPOS, "results", rel)
  p[file.exists(p)]
}
status_log <- file.path(ROOT, "output", "logs", "status.tsv")
WIN <- NULL
if (file.exists(status_log) && identical(DERIVED, normalizePath(file.path(ROOT, "output", "derived")))) {
  WIN <- utils::read.delim(status_log, header = FALSE, stringsAsFactors = FALSE,
                           col.names = c("end", "script", "exit", "dur"))
  WIN$dur <- suppressWarnings(as.numeric(sub("s$", "", WIN$dur)))
  WIN <- WIN[!is.na(WIN$dur), ]
  WIN$end <- as.POSIXct(WIN$end)
  WIN$start <- WIN$end - WIN$dur
  WIN$repo <- ifelse(grepl("^v", WIN$script), "myc_human_validation",
              ifelse(grepl("^x|^fig4|^edfig6", WIN$script), "myc_human_exploratory", "myc_mouse"))
}
script_text <- function(s) {
  f <- c(file.path(ROOT, "R", paste0(s, ".R")), file.path(ROOT, "scripts", paste0(s, ".R")))
  f <- f[file.exists(f)]
  if (length(f)) paste(readLines(f[1], warn = FALSE), collapse = "\n") else ""
}
writer_of <- function(path, repo) {
  if (is.null(WIN)) return(NA_character_)
  t <- file.mtime(path)
  w <- WIN[t >= WIN$start - 2 & t <= WIN$end + 1 & WIN$repo == repo, ]
  if (nrow(w) > 1) {   # a file stamped at the boundary of two runs: the script naming it, else the one then running
    hit <- vapply(w$script, function(s) grepl(tools::file_path_sans_ext(basename(path)), script_text(s), fixed = TRUE), logical(1))
    w <- if (any(hit)) w[hit, ][1, ] else w[order(w$end), ][w$end[order(w$end)] >= t - 1, ][1, ]
  }
  if (nrow(w)) w$script else NA_character_
}
pairs <- do.call(rbind, lapply(files, function(rel) {
  if (!grepl("/", rel) && rel %in% SEEDED) return(NULL)
  cs <- counterpart(rel)
  if (!length(cs)) return(NULL)
  repo <- sub("/.*", "", sub(paste0(ARCH, "/"), "", cs[1]))
  data.frame(rel = rel, regenerated = file.path(DERIVED, rel), archived = cs[1], repo = repo,
             writer = writer_of(file.path(DERIVED, rel), repo), n_counterparts = length(cs),
             reason_missing = NA_character_, stringsAsFactors = FALSE)
}))
miss <- do.call(rbind, lapply(seq_len(nrow(NOT_COMPLETED)), function(i) {
  r <- NOT_COMPLETED[i, ]
  if (file.exists(file.path(DERIVED, r$rel))) return(NULL)
  cs <- counterpart(r$rel)
  if (!length(cs)) return(NULL)
  data.frame(rel = r$rel, regenerated = file.path(DERIVED, r$rel), archived = cs[1],
             repo = "myc_human_exploratory", writer = r$writer, n_counterparts = length(cs),
             reason_missing = r$reason, stringsAsFactors = FALSE)
}))
pairs <- rbind(pairs, miss)
ONLY <- Sys.getenv("GATE_ONLY", "")       # optional regular expression on the relative path
if (nzchar(ONLY)) pairs <- pairs[grepl(ONLY, pairs$rel), ]

# --- 2. making contents comparable ---------------------------------------------------------------
# Environments are not values: those of formulas and model terms are set aside; a closure is
# kept as its formals, body and the objects in its enclosing environment (one level, not the
# global or a package environment). S4 objects become the list of their slots.
ENV_TAG <- "<environment>"
is_pkg_env <- function(e) identical(e, globalenv()) || identical(e, emptyenv()) ||
  identical(e, baseenv()) || isNamespace(e) || !is.null(attr(e, "name")) ||
  environmentName(e) != ""
SEEN <- new.env()
seen_reset <- function() assign("envs", list(), envir = SEEN)
seen_before <- function(e) {
  for (s in SEEN$envs) if (identical(s, e)) return(TRUE)
  SEEN$envs <- c(SEEN$envs, list(e))
  FALSE
}
san <- function(x, d = 0L, in_enclosure = FALSE) {
  if (d > 60L) return("<depth limit>")
  if (is.null(x)) return(NULL)
  if (is.environment(x)) return(ENV_TAG)
  ty <- typeof(x)
  if (ty %in% c("externalptr", "weakref", "bytecode", "promise")) return(paste0("<", ty, ">"))
  if (ty %in% c("closure", "builtin", "special")) {
    if (ty != "closure") return(paste0("<", deparse(x)[1], ">"))
    e <- environment(x)
    env_part <- if (is.null(e) || is_pkg_env(e)) ENV_TAG else
      if (in_enclosure || seen_before(e)) "<enclosure: nested or already compared>" else
      san(mget(sort(ls(e, all.names = TRUE)), envir = e, inherits = FALSE), d + 1L, TRUE)
    at <- attributes(x)
    at <- at[setdiff(names(at), c("srcref", "srcfile", "wholeSrcref"))]
    if (!length(at)) at <- NULL
    environment(x) <- emptyenv()
    attributes(x) <- NULL
    return(list(code = paste(deparse(x, control = c("keepInteger", "keepNA", "niceNames")), collapse = "\n"),
                attributes = san(at, d + 1L, in_enclosure), enclosure = env_part))
  }
  if (isS4(x)) {
    # slots read as attributes, so that no class definition (and no package) is needed
    at <- attributes(x)
    cl <- at$class
    at$class <- NULL
    out <- lapply(at, san, d = d + 1L, in_enclosure = in_enclosure)
    if (ty != "S4") {
      base <- asS4(x, FALSE, complete = FALSE)
      attributes(base) <- NULL
      out$.Data <- san(base, d + 1L, in_enclosure)
    }
    out <- out[order(names(out))]
    attr(out, "gate_class") <- as.character(cl)
    return(out)
  }
  y <- x
  if (is.list(y)) {
    cl <- oldClass(y)
    y <- unclass(y)          # so that no class's `[<-` method runs; the class is kept below
    for (i in seq_along(y)) if (!is.null(y[[i]])) y[i] <- list(san(y[[i]], d + 1L, in_enclosure))
    if (!is.null(cl)) attr(y, "gate_class") <- cl
  }
  at <- attributes(x)
  for (nm in setdiff(names(at), c("names", "dim", "dimnames", "row.names", "class", "levels", "tsp")))
    attr(y, nm) <- if (nm == ".Environment") ENV_TAG else san(at[[nm]], d + 1L, in_enclosure)
  y
}
looks_like_time <- function(v) inherits(v, c("POSIXct", "POSIXlt", "Date")) ||
  (is.character(v) && length(v) == 1L && grepl("^\\d{4}-\\d{2}-\\d{2}([ T]\\d{2}:\\d{2})?", v))
strip_ts <- function(x, path = "") {
  found <- character(0)
  if (is.list(x) && !is.data.frame(x)) {
    nms <- names(x)
    drop <- logical(length(x))
    for (i in seq_along(x)) {
      v <- x[[i]]
      nm <- if (!is.null(nms) && nzchar(nms[i])) nms[i] else paste0("[[", i, "]]")
      p <- if (nzchar(path)) paste0(path, "$", nm) else nm
      if (inherits(v, c("POSIXct", "POSIXlt", "Date")) ||
          (!is.null(nms) && nms[i] %in% TS_NAMES && looks_like_time(v))) {
        drop[i] <- TRUE
        found <- c(found, p)
      } else if (is.list(v) && !is.data.frame(v)) {
        r <- strip_ts(v, p)
        x[i] <- list(r$x)
        found <- c(found, r$found)
      }
    }
    if (any(drop)) x <- x[!drop]
  }
  list(x = x, found = found)
}

# --- 3. locating a difference -------------------------------------------------------------------------
diff_walk <- function(a, b, path, acc, exact = FALSE) {
  if (if (exact) identical(a, b) else isTRUE(all.equal(a, b, tolerance = TOL, check.attributes = FALSE))) return(acc)
  if (is.list(a) && is.list(b)) {
    na <- names(a); nb <- names(b)
    if (!is.null(na) && !is.null(nb) && all(nzchar(na)) && all(nzchar(nb)) && !anyDuplicated(na) && !anyDuplicated(nb)) {
      for (k in union(na, nb)) {
        p <- paste0(path, "$", k)
        if (!k %in% nb) acc$where <- c(acc$where, paste0(p, " (regenerated only)"))
        else if (!k %in% na) acc$where <- c(acc$where, paste0(p, " (archived only)"))
        else acc <- diff_walk(a[[k]], b[[k]], p, acc, exact)
      }
    } else if (length(a) != length(b)) {
      acc$where <- c(acc$where, sprintf("%s (length %d vs %d)", path, length(a), length(b)))
    } else for (i in seq_along(a)) acc <- diff_walk(a[[i]], b[[i]], sprintf("%s[[%d]]", path, i), acc, exact)
    return(acc)
  }
  if (is.factor(a)) a <- as.character(a)
  if (is.factor(b)) b <- as.character(b)
  if (length(a) != length(b) || !identical(dim(a), dim(b))) {
    acc$where <- c(acc$where, sprintf("%s (size %s vs %s)", path,
                                      paste(if (is.null(dim(a))) length(a) else dim(a), collapse = "x"),
                                      paste(if (is.null(dim(b))) length(b) else dim(b), collapse = "x")))
    return(acc)
  }
  if (is.numeric(a) && is.numeric(b)) {
    av <- as.numeric(a); bv <- as.numeric(b)
    nam <- xor(is.na(av), is.na(bv))
    dd <- abs(av - bv)
    m <- if (any(!is.na(dd))) max(dd, na.rm = TRUE) else NA_real_
    acc$maxabs <- max(c(acc$maxabs, m), na.rm = TRUE)
    acc$where <- c(acc$where, sprintf("%s (%d of %d differ, max |d| %s%s)", path,
                                      sum(dd > 0, na.rm = TRUE) + sum(nam), length(av), format(signif(m, 3)),
                                      if (any(nam)) paste0(", ", sum(nam), " NA/non-NA") else ""))
  } else {
    neq <- sum(xor(is.na(a), is.na(b)) | (!is.na(a) & !is.na(b) & as.character(a) != as.character(b)))
    acc$nonnum <- TRUE
    acc$where <- c(acc$where, sprintf("%s (%d of %d differ)", path, neq, length(a)))
  }
  acc
}

# --- 4. one pair ------------------------------------------------------------------------------------------
read_any <- function(p, ext) switch(ext,
  rds = readRDS(p),
  csv = utils::read.csv(p, check.names = FALSE, stringsAsFactors = FALSE),
  tsv = utils::read.delim(p, check.names = FALSE, stringsAsFactors = FALSE),
  txt = readLines(p, warn = FALSE))
compare_pair <- function(reg, arc) {
  ext <- tolower(tools::file_ext(reg))
  res <- list(status = NA_character_, stripped = "", elements = "", n_elements = NA_integer_,
              max_abs_diff = NA_real_, note = "")
  if (!file.exists(reg)) { res$status <- "missing"; return(res) }
  if (identical(unname(tools::md5sum(reg)), unname(tools::md5sum(arc)))) {
    res$status <- "identical"; res$note <- "byte-identical"; return(res)
  }
  a <- tryCatch(read_any(reg, ext), error = function(e) e)
  b <- tryCatch(read_any(arc, ext), error = function(e) e)
  if (inherits(a, "error") || inherits(b, "error")) {
    res$status <- "could not be read"
    res$note <- paste(c(if (inherits(a, "error")) paste("regenerated:", conditionMessage(a)),
                        if (inherits(b, "error")) paste("archived:", conditionMessage(b))), collapse = "; ")
    return(res)
  }
  seen_reset(); sa <- san(a)
  seen_reset(); sb <- san(b)
  rm(a, b)
  if (identical(sa, sb)) {
    res$status <- "identical"; res$note <- "contents identical; the files differ in their bytes"
    return(res)
  }
  ta <- strip_ts(sa); tb <- strip_ts(sb)
  res$stripped <- paste(sort(unique(c(ta$found, tb$found))), collapse = "; ")
  if (isTRUE(all.equal(ta$x, tb$x, tolerance = TOL, check.attributes = FALSE))) {
    res$status <- "equal within tolerance"
    if (identical(ta$x, tb$x)) {
      res$note <- "identical once the stripped fields are removed"
    } else {   # name the elements that are not identical and the largest absolute difference
      acc <- diff_walk(ta$x, tb$x, "", list(where = character(0), maxabs = -Inf, nonnum = FALSE), exact = TRUE)
      res$n_elements <- length(acc$where)
      res$elements <- paste(utils::head(sub("^\\$", "", acc$where), 12), collapse = "; ")
      if (length(acc$where) > 12) res$elements <- paste0(res$elements, "; ... (", length(acc$where), " in all)")
      res$max_abs_diff <- if (is.finite(acc$maxabs)) acc$maxabs else NA_real_
      res$note <- if (length(acc$where)) "all.equal TRUE; not identical in the elements named" else
        "all.equal TRUE; identical() FALSE in attributes only"
    }
    return(res)
  }
  acc <- diff_walk(ta$x, tb$x, "", list(where = character(0), maxabs = -Inf, nonnum = FALSE))
  res$status <- "differs"
  res$n_elements <- length(acc$where)
  res$elements <- paste(utils::head(sub("^\\$", "", acc$where), 12), collapse = "; ")
  if (length(acc$where) > 12) res$elements <- paste0(res$elements, "; ... (", length(acc$where), " in all)")
  res$max_abs_diff <- if (is.finite(acc$maxabs)) acc$maxabs else NA_real_
  res
}

# --- 5. run -------------------------------------------------------------------------------------------------
message(nrow(pairs), " pairs")
rows <- lapply(seq_len(nrow(pairs)), function(i) {
  p <- pairs[i, ]
  t0 <- Sys.time()
  r <- compare_pair(p$regenerated, p$archived)
  if (r$status == "missing") r$note <- p$reason_missing
  w <- p$writer
  expected <- if (!is.na(p$reason_missing)) "missing (did not complete)" else
    if (!is.na(w) && w == UNSEEDED_RESAMPLING) "within the resampling tolerance (fgsea multilevel, no seed; item 6)" else
    if (!is.na(w) && w %in% SEEDED_RESAMPLING) "identical (resampled, seeded, whole script ran)" else "identical"
  message(sprintf("%3d %-60s %-24s %5.1fs", i, p$rel, r$status, as.numeric(Sys.time() - t0, units = "secs")))
  gc(verbose = FALSE)
  data.frame(writer = w, regenerated = sub(paste0(ROOT, "/"), "", p$regenerated),
             archived = sub(paste0(ARCH, "/"), "archive/", p$archived), kind = tolower(tools::file_ext(p$rel)),
             status = r$status, stripped = r$stripped, elements_differing = r$elements,
             n_elements_differing = r$n_elements, max_abs_diff = r$max_abs_diff, expected = expected,
             note = r$note, stringsAsFactors = FALSE)
})
res <- do.call(rbind, rows)
dir.create(dirname(OUT_CSV), recursive = TRUE, showWarnings = FALSE)
utils::write.csv(res, OUT_CSV, row.names = FALSE)
message("\n", paste(capture.output(print(table(res$status))), collapse = "\n"))
message("written ", OUT_CSV)
