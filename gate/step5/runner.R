# Step 5 runner: run_all.R's stages with one log per script.
#   Rscript gate/step5/runner.R <tag> all [--fresh]
#   Rscript gate/step5/runner.R <tag> <script> [<script> ...]
# A script is R/<name>.R or scripts/<name>.R, or a bare name found in either.
# --fresh empties output/derived, output/panels and source_data/*.csv first, then
# verifies the downloads and seeds the checkpoints exactly as run_all.R does.
# The script orders are read from run_all.R itself (R_ORDER, PANEL_ORDER, CSV, PDF).
# Each run appends "end<TAB>script<TAB>exit<TAB>seconds" to output/logs/status.tsv
# (the build's log, which gate/compare_objects.R reads to attribute writers) and to
# output/step5/logs/<tag>/status.tsv.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 2, file.exists("run_all.R"))
tag <- args[1]; what <- setdiff(args[-1], "--fresh"); fresh <- "--fresh" %in% args
RSCRIPT <- file.path(R.home("bin"), "Rscript")
logdir <- file.path("output", "step5", "logs", tag)
dir.create(logdir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path("output", "logs"), recursive = TRUE, showWarnings = FALSE)

ra <- parse("run_all.R", keep.source = FALSE)
env <- new.env()
for (e in ra) if (is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]]) &&
                  as.character(e[[2]]) %in% c("R_ORDER", "PANEL_ORDER", "CSV", "PDF")) eval(e, env)

if (fresh) {
  unlink(file.path("output", "derived"), recursive = TRUE)
  unlink(file.path("output", "panels"), recursive = TRUE)
  unlink(list.files("source_data", pattern = "\\.csv$", full.names = TRUE))
  stopifnot(system2(RSCRIPT, c(file.path("data", "fetch_external.R"), "--verify"),
                    stdout = file.path(logdir, "00_fetch_verify.log"),
                    stderr = file.path(logdir, "00_fetch_verify.log")) == 0)
  for (d in c(file.path("output", "derived", "docs"), file.path("output", "panels"), "source_data"))
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
  metabric <- file.path("data", "external", "menegollo_biclusters",
                        c("METABRIC_DATA.RData", "METABRIC_starting_data_final_corr_groups.Rdata"))
  seeds <- c("reframe_supp3.rds", "biogenesis_discrimination.rds", "myc_mito_centrality.rds",
             "attenuation_decomposition.rds", "attenuation_mechanism.rds",
             "mtdna_axis_and_coupling_null.rds", "machinery_and_priming.rds")
  if (!all(file.exists(metabric))) seeds <- c(seeds, "e41_metabric_ladder.rds")
  seeds <- seeds[file.exists(file.path("data", "checkpoints", seeds))]   # those still shipped
  for (f in seeds) stopifnot(file.copy(file.path("data", "checkpoints", f),
                                       file.path("output", "derived", f), overwrite = TRUE, copy.mode = FALSE))
  message("seeded: ", paste(seeds, collapse = ", "))
}

full_route <- file.exists(file.path("data", "external", "menegollo_biclusters", "METABRIC_DATA.RData"))
resolve <- function(s) {
  s <- sub("\\.R$", "", s)
  if (file.exists(paste0(s, ".R"))) return(paste0(s, ".R"))
  for (d in c("R", "scripts")) { p <- file.path(d, paste0(s, ".R")); if (file.exists(p)) return(p) }
  stop("no script ", s)
}
paths <- if (identical(what, "all")) {
  c(file.path("R", paste0(setdiff(env$R_ORDER, if (!full_route) "x41_metabric_ladder"), ".R")),
    file.path("scripts", paste0(env$PANEL_ORDER, ".R")))
} else vapply(what, resolve, character(1))

failed <- character(0)
for (p in paths) {
  nm <- tools::file_path_sans_ext(basename(p))
  t0 <- Sys.time()
  ex <- system2(RSCRIPT, p, stdout = file.path(logdir, paste0(nm, ".log")),
                stderr = file.path(logdir, paste0(nm, ".log")))
  dur <- round(as.numeric(Sys.time() - t0, units = "secs"))
  line <- sprintf("%s\t%s\t%d\t%ds", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), nm, ex, dur)
  cat(line, "\n", sep = "", file = file.path("output", "logs", "status.tsv"), append = TRUE)
  cat(line, "\n", sep = "", file = file.path(logdir, "status.tsv"), append = TRUE)
  message(line)
  if (ex != 0) failed <- c(failed, p)
}
if (identical(what, "all")) {
  want <- c(file.path("source_data", paste0(env$CSV, ".csv")), file.path("output", "panels", paste0(env$PDF, ".pdf")))
  message("== ", sum(file.exists(want[seq_along(env$CSV)])), " of ", length(env$CSV), " source_data CSVs, ",
          sum(file.exists(want[-seq_along(env$CSV)])), " of ", length(env$PDF), " panel PDFs")
  absent <- want[!file.exists(want)]
  if (length(absent)) message("!! missing: ", paste(absent, collapse = ", "))
}
if (length(failed)) message("!! failed: ", paste(failed, collapse = ", "))
message("runner done: ", tag)
