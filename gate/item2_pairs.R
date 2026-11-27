# Attribute every file under output/derived/ to the transplanted script that wrote it
# (build run windows from output/logs/status.tsv, two concurrent chains) and map it to
# its archived counterpart. Writes output/gate/item2_pairs.csv.
suppressPackageStartupMessages(library(dplyr))
ROOT <- "/Users/gs/code/myc_oxphos_paper"; WS <- "/Users/gs/work/myc_consolidation/archive"
st <- read.delim(file.path(ROOT, "output/logs/status.tsv"), header = FALSE,
                 col.names = c("end", "script", "exit", "dur"), stringsAsFactors = FALSE)
st$end <- as.POSIXct(st$end, tz = "")
st$dur <- as.numeric(sub("s$", "", st$dur))
st <- st[!is.na(st$dur), ]
st$start <- st$end - st$dur
st$repo <- ifelse(grepl("^v", st$script), "myc_human_validation",
           ifelse(grepl("^x|^fig4|^edfig6", st$script), "myc_human_exploratory", "myc_mouse"))
fl <- read.delim(file.path(ROOT, "output/gate/derived_files.txt"), sep = "|", header = FALSE,
                 col.names = c("mtime", "size", "path"), stringsAsFactors = FALSE)
fl$mtime <- as.POSIXct(fl$mtime, format = "%Y-%m-%dT%H:%M:%S", tz = "")
fl$rel <- sub("^output/derived/", "", fl$path)
SEEDED <- c("reframe_supp3.rds", "biogenesis_discrimination.rds", "myc_mito_centrality.rds",
            "attenuation_decomposition.rds", "attenuation_mechanism.rds",
            "mtdna_axis_and_coupling_null.rds", "machinery_and_priming.rds", "e41_metabric_ladder.rds")
CACHE <- c("tcga_brca_star_counts.rds" = "myc_human_validation/data/raw/tcga_brca_expression/tcga_brca_star_counts.rds",
           "mc3_brca_subset.rds" = "myc_human_validation/data/raw/tcga_pancanatlas/mc3_brca_subset.rds",
           "firehose/all_thresholded.by_genes.txt" = "myc_human_validation/data/raw/gistic_tcga_brca/firehose/all_thresholded.by_genes.txt")
REPOS <- c("myc_mouse", "myc_human_exploratory", "myc_human_validation")
cand <- function(rel) {
  if (rel %in% names(CACHE)) return(file.path(WS, CACHE[[rel]]))
  out <- c(file.path(WS, REPOS, "results", rel), file.path(WS, REPOS, "outputs", rel))
  out[file.exists(out)]
}
# scripts' text, for a literal check of the basename
txt <- sapply(st$script, function(s) {
  f <- if (file.exists(file.path(ROOT, "R", paste0(s, ".R")))) file.path(ROOT, "R", paste0(s, ".R")) else file.path(ROOT, "scripts", paste0(s, ".R"))
  paste(readLines(f, warn = FALSE), collapse = "\n") })
rows <- lapply(seq_len(nrow(fl)), function(i) {
  r <- fl[i, ]; cs <- cand(r$rel)
  arepo <- if (length(cs)) sub("/.*", "", sub(paste0(WS, "/"), "", cs)) else character(0)
  win <- st[r$mtime >= st$start - 2 & r$mtime <= st$end + 1, ]
  if (length(arepo) && nrow(win) > 1) { w2 <- win[win$repo %in% arepo, ]; if (nrow(w2)) win <- w2 }
  if (nrow(win) > 1) { # several in one chain window edge: prefer the one naming the file
    hit <- vapply(win$script, function(s) grepl(basename(r$rel), txt[[s]], fixed = TRUE) ||
                    grepl(tools::file_path_sans_ext(basename(r$rel)), txt[[s]], fixed = TRUE), logical(1))
    if (any(hit)) win <- win[hit, ][1, ] else win <- win[nrow(win), ]
  }
  writer <- if (nrow(win)) win$script else NA_character_
  basis <- if (nrow(win)) "run window" else NA_character_
  if (is.na(writer)) { # outside every window (e.g. the item-9 renv re-run of fig1e): literal match
    hit <- names(txt)[vapply(txt, function(t) grepl(basename(r$rel), t, fixed = TRUE), logical(1))]
    if (length(hit) == 1) { writer <- hit; basis <- "literal name" }
  }
  # pick the counterpart in the writer's repo when several exist
  wrepo <- if (!is.na(writer)) st$repo[st$script == writer][1] else NA
  arc <- if (length(cs) > 1 && !is.na(wrepo) && any(arepo == wrepo)) cs[arepo == wrepo][1] else if (length(cs)) cs[1] else NA_character_
  data.frame(regenerated = r$path, rel = r$rel, ext = tolower(tools::file_ext(r$rel)), size = r$size,
             mtime = format(r$mtime, "%H:%M:%S"), writer = writer, basis = basis, writer_repo = wrepo,
             archived = if (is.na(arc)) NA_character_ else sub(paste0(WS, "/"), "archive/", arc),
             n_candidates = length(cs), seeded = basename(r$rel) %in% SEEDED & !grepl("/", r$rel),
             stringsAsFactors = FALSE)
})
P <- do.call(rbind, rows)
write.csv(P, file.path(ROOT, "output/gate/item2_pairs.csv"), row.names = FALSE)
cat("files:", nrow(P), " with counterpart:", sum(!is.na(P$archived)), " seeded:", sum(P$seeded),
    " no writer:", sum(is.na(P$writer)), " multi-candidate:", sum(P$n_candidates > 1), "\n")
print(table(P$ext, !is.na(P$archived)))
cat("\nno writer:\n"); print(P[is.na(P$writer), c("rel", "mtime")])
cat("\nmulti-candidate:\n"); print(P[P$n_candidates > 1, c("rel", "writer", "archived")])
cat("\nwriter repo != archived repo:\n"); print(P[!is.na(P$archived) & !is.na(P$writer_repo) & !startsWith(sub("archive/", "", P$archived), P$writer_repo), c("rel", "writer", "archived")])
cat("\ndata files without counterpart:\n"); print(P[is.na(P$archived) & P$ext %in% c("rds","csv","txt","tsv","md") & !P$seeded, c("rel", "writer")], row.names = FALSE)
