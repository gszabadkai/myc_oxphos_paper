# Mitochondrial respiration constrains MYC-driven mammary tumourigenesis: analysis code

The code and data that regenerate the 33 computational panels of the paper (Fig. 1b–i,
3g–i, 4e–i; Extended Data Fig. 1–3, 5d and 6) from their entry points: the mouse RNA-seq
count matrices, committed here, and the public human cohorts, downloaded. The 44 analysis
scripts in `R/` compute the quantities; the 30 panel scripts in `scripts/`, named for their
panels (`fig3i.R`, `fig4hi.R` and `edfig6ab.R` serve two each), draw them and write the data
each panel plots to `source_data/<panel>.csv`. 28 panels are drawn in R; five are drawn in
GraphPad Prism from the values their scripts write (1b (ii), which also has an R export,
3g right, 3h right (*Cdkn2a*), 3i left and 3i right). The bench panels are not here. One more
script, `scripts/supp_table4_coverage.R`, writes Supplementary Table 4: for each human cohort
and scored gene set, the genes scored and those found through the symbol map
(`source_data/supp_table4_coverage.csv`).

## Provenance

The code was transplanted from four repositories, each frozen at a tag:

- `myc_mouse` (https://github.com/gszabadkai/myc_mouse.git), tag `paper-final`, commit `76e832ff5565c8e97c36318d1fa7cb4fea542637`;
- `myc_human_exploratory` (https://github.com/gszabadkai/myc_human_exploratory.git), tag `paper-final`, commit `2c49de2fcf61371871c0aa0e3ce6144777a1bf6e`;
- `myc_human_validation` (https://github.com/gszabadkai/myc_human_validation.git), tag `paper-final`, commit `d3ac60ec06c8e07df0626cbc063a52186ee167c5`;
- `mammary_geneset_library` (https://github.com/gszabadkai/mammary_geneset_library.git), tag `v1.0`, commit `cbd8f16d2b0f95c5d4e86bed6aa112e42538a34b` (gene-set files only; cited as v1.0.1, its first public release, which holds the same gene sets).

It was then cut to what the published panels need and tidied. Every edit is recorded:
the transplant in `docs/build/transplant_notes.md`, the cut in `docs/build/prune_notes.md`,
the tidying in `docs/build/tidy_notes.md`; `docs/build/script_map.csv` maps every script to
its source and gives the run order. After each stage the outputs were compared with the
archived outputs of the original analysis and with the published figures (`docs/gate.md`,
`docs/gate_step5.md`, `docs/gate_step6.md`), and at the end with the manuscript as submitted
(`docs/gate_final.md`). One change to the analysis followed, on
2026-11-26: the neoadjuvant scores now resolve gene symbols through the MitoCarta3.0
synonym map, as the TCGA-BRCA and SCAN-B scores always did, which moves Fig. 4h and ED Fig.
6a (the sensitivity check: `docs/sensitivity/2026-11-26_symbol_matching/`; the change, and
its comparison with the state before it, in `docs/build/tidy_notes.md`, its section of that
date). A final pass on 2026-11-27 changed names and data handling and no computed value: the
Fig. 4 letters below; the MitoCarta workbooks fetched from the Broad Institute, the same in
every cell as the copies the analysis was built with; the CollecTRI MYC edges committed, and
the orthotopic count matrix cut to the 49 tumours analysed; one file no script read removed;
and the third-party gene sets cut to those whose scores a script reads (the MYC compendium to
`MYC_UP.V1_UP`, the RCDdb cell-death lists removed), which changed no plotted value
(`docs/build/tidy_notes.md`, its two sections of that date). The Methods were checked against
the code sentence by sentence (`docs/2026-11-27_methods_check.md`).

The Fig. 4 panels carry the manuscript's letters since 2026-11-27: the BCL-2 family heatmap
is 4e, the *BBC3*:*BCL2L1* slopes 4f, copy number 4g, pCR 4h and METABRIC 4i. The records
written before then (the gate reports, the build notes up to that date, the inventory, the
sensitivity check) letter them one later, 4f to 4j (`docs/panels.md`, v5).

## How to run

```
git clone https://github.com/gszabadkai/myc_oxphos_paper.git && cd myc_oxphos_paper
Rscript -e 'renv::restore()'
Rscript run_all.R 2>&1 | tee run_all.log
```

`run_all.R` fetches the open downloads missing from `data/external/`
(`data/fetch_external.R`), verifies every file present against `data/checksums.txt`, runs
the analysis scripts in the order of the script map and then the panel scripts and the table
script, and checks that all 34 `source_data/` files (the 33 panels' and Supplementary Table
4) and 29 panel PDFs (`output/panels/`) exist. It exits
non-zero if a script fails or an output is missing. With the downloads in place it takes
about 16 minutes on the author's machine (Apple silicon). The downloads take about 0.6 GB,
the outputs under `output/` about 0.8 GB.

Every open download is fetched by the script, the two MitoCarta3.0 workbooks from the Broad
Institute's file URLs; the files served on 2026-11-27 equal, cell for cell, the copies the
analysis was built with (`data/README.md`, section 8). The CollecTRI network is not a download:
its 891 MYC edges, the only rows the scripts read, are committed, cut from the table as
OmniPath served it on 2026-08-28 (`data/collectri_human/`; `data/README.md`, section 2).

### Two routes

- **Checkpoint route**, without METABRIC: `R/x41_metabric_ladder.R` is skipped and its
  output, `e41_metabric_ladder.rds`, is copied from `data/checkpoints/`; everything else
  runs. Every comparison in `docs/` ran this route.
- **Full route**, with the two METABRIC files in `data/external/menegollo_biclusters/`:
  METABRIC itself is controlled access (Synapse `syn1757063`) and the second file is the
  compile output of Menegollo et al. 2024, from the authors. X41 then runs and writes the
  object itself. This repository has never run the full route.

`R/x41_metabric_ladder.R` stays as it was transplanted (steps 5 and 6 removed its comments
and nothing else): its input is controlled access, so it cannot run in this build, and no
change to it could be rerun and compared with what it wrote, as every other script's changes
were (`docs/build/prune_notes.md`, `docs/build/tidy_notes.md`). On the checkpoint route
Fig. 4i is drawn from the shipped checkpoint: a table of the 1,981 patients with the scores
and the clinical and survival variables the models use (among the scores, z-scores of
*MCL1* and *BCL2L1* expression), not the expression matrix (`data/README.md`, section 3).

### In a container

The `Dockerfile` builds the environment from scratch on `rocker/r-ver:4.6.1`: the system
libraries the packages of `renv.lock` need, then `renv::restore()`, then the repository.
`data/external/` is mounted, and the default command is `Rscript run_all.R`:

```
docker build -t myc_oxphos_paper .
mkdir -p data/external
docker run --rm -v "$PWD/data/external:/myc_oxphos_paper/data/external" \
  myc_oxphos_paper 2>&1 | tee run_all.log
```

`.github/workflows/reproduce.yml` does the same on a GitHub-hosted runner, started by hand
only (`workflow_dispatch`); it compares the `source_data/` it writes with the committed files
and keeps the log and `source_data/` as artifacts.

The container has been built from scratch and run from empty twice, with Docker Desktop on the
author's machine (`docs/gate_container.md`), last on 2026-11-27 on the code of the final pass:
on `rocker/r-ver:4.6.1` (Ubuntu 24.04, arm64; the same base image both times), `renv::restore()`
built 167 of the lockfile's 174 packages from source, the other seven being already in place at
their recorded versions; `renv::status()` found the library consistent with `renv.lock`; and
`run_all.R` ran the checkpoint route to the end in 21 minutes
(`docs/consolidation/step6b_container_build.log`, `step6b_container_run.log`). The image is
`sha256:093cd62cc23dde621fbd2deb40ea4f772151e7c0d7f8f7599ef469de5b9e22c1`. Against the author's
run of the same code, 5 of the 34 `source_data/` files are byte-identical and the other 29 equal
within 1e-8, no value more than 1.8e-9 from the author's; the 29 panel PDFs are pixel-identical
at 300 dpi, and identical in their bytes but for their creation dates.

## What is committed, downloaded and regenerated

| | what | where |
|---|---|---|
| committed | 24 entry points: the two mouse count matrices (`FULL.DAT.csv`, 24 mice; `orthotopic_series/salmon.merged.gene_counts.tsv`, the 49 orthotopic tumours analysed) and the sample table; the gene-set library files (taken at `v1.0`, cited as v1.0.1); the cached ortholog table; the MSigDB Hallmark GMTs; two human MYC signatures, the reference (67 genes) and `MYC_UP.V1_UP`, and the consolidated cell-death list; the CollecTRI MYC regulon; the TCGA clinical tables | `data/` |
| committed | one checkpoint: the per-patient METABRIC table behind Fig. 4i (scores, clinical and survival variables), for readers without access | `data/checkpoints/` |
| committed | the data each panel plots, and Supplementary Table 4 (the genes scored per cohort and set) | `source_data/` |
| downloaded | 19 files: TCGA-BRCA expression (UCSC Xena GDC hub, and one GDC file for the gene annotation), PanCanAtlas purity and leukocyte fraction, ISAR-corrected GISTIC calls, GEO series (SCAN-B GSE202203; GSE194040, GSE164458, GSE25066), MitoCarta3.0; METABRIC by access | `data/external/` |
| regenerated | every intermediate object, among them the cohort expression matrices (TCGA-BRCA and SCAN-B, 76 to 228 MB each) and the neoadjuvant cohort object; the panel PDFs; `source_data/` | `output/`, `source_data/` |

Sources, releases, retrieval dates, checksums and licences: `data/README.md`.

## The mouse and human sides are not alike

The mouse analysis runs from count matrices committed here; nothing downstream of them is
shipped pre-computed, and its one download is the mouse MitoCarta3.0 workbook. The human
analysis cannot start that way. Its cohort matrices are too large to commit and are
downloaded from GDC, UCSC Xena and GEO, and METABRIC is controlled access, so a reader
without access draws Fig. 4i from a shipped per-patient table rather than from the
expression data. The ortholog table behind the mouse gene symbols is a BioMart
query cached on 2026-02-07 whose Ensembl release was not recorded.

## Reproducibility

The shipped code gives the same output on every run: the seeds the original scripts set are
carried with their values; where a script's draws depended on what had run before them, it
sets its seed before each draw (`R/m43`, `m52`, `m54`, `m56`); the fgsea calls behind ED1c,
unseeded in the original analysis, are seeded (`set.seed(42)` before each call). No script
resamples in parallel; fgsea spreads its multilevel step over BiocParallel workers with one
seed for all of them, so its results do not depend on the number of cores. Since ED1c was
seeded, every run from empty on the author's machine has given byte-identical `source_data/`
(`docs/build/tidy_notes.md`), and the container run of 2026-11-27, on another system and
another BLAS, gives the same values to within 1e-8 and the same panels pixel for pixel
(above, and `docs/gate_container.md`).

Against the manuscript as submitted on 2026-11-27 (`docs/gate_final.md`), all 33 panels are,
at every level checked, what this code gives: the data each plots; the panel in the final
figure file, restyled there and drawn mark for mark as the code draws it; for the five panels
drawn in Prism, the Prism sheet, equal to the digit; and every number the text, the legends,
the Methods and Supplementary Table 4 quote (182 of 182). Among them are the six panels replaced
from this code for the final figures, which the figure files carry as the code draws them: 1f,
1i and 3i left, whose resampling was seeded in the consolidation (the 1i legend reads the code's
permutation P = 0.081; the 3i left sheet holds the code's intervals as distances, and the final
Fig. 3 draws them); ED1c, whose fgsea calls were seeded; and 4h and ED6a, whose neoadjuvant
scores were harmonised on 2026-11-26.

The deviations recorded at the earlier gates (`docs/gate_step6.md`) are closed by the final
figures. The remaining differences from the archived objects of the original analysis are in
objects no panel draws (`docs/gate_step6.md`, "Objects").

## Known limits

Three gene-naming limits are known and left as they are.

- **Five MitoCarta3.0 genes survive the MitoCarta removal in two MYC sets**, which carry them
  under names the removal list (MitoCarta3.0's own symbols, `R/v04`) does not: ADCK3 (COQ8A),
  C10orf2 (TWNK), MTERFD1 (MTERF3) and SLMO1 (PRELID3A) in MYC_UP.V1_UP, and PHB1 (PHB) in
  the Hallmark MYC set. Their MitoCarta-stripped variants (`R/x02`) keep the five, but none of
  them is in the TCGA-BRCA or SCAN-B matrix under those names, so none is scored.
- **Three CollecTRI targets drop out of the regulon score on renaming.** `R/v04` renames
  BMAL1, G6PC1 and NHERF2 to MitoCarta3.0's symbols ARNTL, G6PC and SLC9A3R2, under which both
  matrices carry them, while `R/x02` matches the network's edges by CollecTRI's names; so the
  three are missing from the MYC regulon score (ED Fig. 6a and 6c) in TCGA-BRCA and SCAN-B. In
  SCAN-B three more drop out the same way: x02's symbol map renames EPRS1, H2AZ1 and STING1 to
  the matrix's EPRS, H2AFZ and TMEM173.
- **The mouse symbol table holds only genes with a human orthologue.** `data/ortholog_table.rds`
  holds only the mouse genes with a one-to-one or one-to-many human orthologue, so 4,400 of the
  18,523 genes the MEC analysis tests have no symbol in it, three OXPHOS subunits among them
  (*Atp5mc1*, *Atp5mg* and *Cox7b*), and the immune composite that adjusts Fig. 1i's ratio is
  built from six genes (*Lyz2* and *H2-Aa*, two of the eight `R/m42` and `R/m48` list, have no
  symbol). In Fig. 1d's sets, the expression measure and the tumour mitoPPS (`R/m32`, `m40`,
  `m52`), *Nudt8* is read through MitoCarta3.0's identifier for it, ENSMUSG00000024869, which
  Ensembl 115 assigns to another gene (*Gm49405*). Extending the table changed no conclusion
  (`docs/sensitivity/2026-11-27_mouse_symbols/`).

## Environment

- R 4.6.1, Bioconductor 3.23, `renv` 1.3.1. `renv.lock` records 174 packages: the 27
  packages the code calls directly, named in `DESCRIPTION` (snapshot type "explicit"), and
  their recursive dependencies; among them DESeq2 1.52.0, IHW 1.40.0, fgsea 1.38.0,
  GSVA 2.6.15, decoupleR 2.17.0, survival 3.8-9 and org.Mm.eg.db 3.23.0.
- `renv::restore()` installs them from CRAN and Bioconductor 3.23 and needs network
  access. Packages without a binary of the recorded version build from source, which needs
  C, C++ and Fortran compilers, cmake, and the system libraries the `Dockerfile` lists.
- The container: `Dockerfile`, on `rocker/r-ver:4.6.1`.
- `gate/check_lockfile.R` fails if `renv.lock` records a package as built by r-universe (a
  `Remote*` or `Config/pak/sysreqs` field, or a repository on r-universe): `renv::snapshot()`
  on the author's machine records such fields from its r-universe builds, and with them
  `renv::restore()` in the container left the library out of sync with the lockfile.
- `renv.lock` records the environment of this reproduction, not that of the original
  analysis. Two differences show in the archived objects, and neither reaches a drawn value
  (`docs/gate.md`): **DESeq2** 1.48.2 made the archived objects and 1.52.0 these, so the
  DESeq2 objects differ in their recorded version and in details of the dispersion fit
  (the iteration counts of 24 to 54 genes), every estimate within 1e-8; **MSigDB**: the
  original scripts read the Hallmark sets through `msigdbr` at run time, and the mouse
  side's archived gene-set list differs from release 2026.1.Hs in two sets
  (BILE_ACID_METABOLISM, 7 of 112 genes; MITOTIC_SPINDLE, 12 of 199). The shipped code reads
  the Hallmark sets from the two GMTs below and does not use `msigdbr`. What else the archive
  records of the original environment (`docs/2026-11-27_methods_check.md`, h): R 4.6.1
  throughout; the validation runs of 28 to 31 August 2026 used **GSVA 2.6.2** (2.6.15 here; the
  run from empty is identical with either) and Apple's Accelerate BLAS (R's own here); the ED5d
  object was made with the versions of this reproduction.

## Data and software to cite

- The gene-set library: `mammary_geneset_library` v1.0.1,
  https://github.com/gszabadkai/mammary_geneset_library, DOI: 10.5281/zenodo.24608994. The
  files were taken at `v1.0` (commit `cbd8f16`); v1.0.1, the first public release, holds the
  same gene sets, and its `outputs/` the same ten GMTs (the same SHA-256, checked 2026-11-27).
  From it come the files under `data/genesets_from_library/` and the two human MYC
  signatures: the reference signature and `MYC_UP.V1_UP`, the one signature kept, on
  2026-11-27, of the MYC signature compendium (the consolidated cell-death list comes from
  `myc_mouse`).
- The reference MYC signature, the Felsher integrative signature of 67 genes: Sullivan et al.,
  *Oncogene* 41:4960–4970 (2022), doi:10.1038/s41388-022-02458-9.
- The comparator MYC signature `MYC_UP.V1_UP`: Bild et al., *Nature* 439:353–357 (2006),
  doi:10.1038/nature04296, one of the MSigDB oncogenic signatures, as the MYC signature
  compendium of Sullivan et al. gives it.
- MSigDB Hallmark: release **2026.1.Hs**, written to `data/msigdb_hallmark_human.gmt` and
  `data/msigdb_hallmark_mouse.gmt` on 2026-11-14 with `msigdbr` **26.1.0** (the mouse sets
  mapped from human by msigdbr, babelgene 22.9).
- The ortholog table, `data/ortholog_table.rds`: Ensembl BioMart,
  `biomaRt::useMart("ensembl", dataset = "mmusculus_gene_ensembl")`, queried and cached on
  2026-02-07; **the Ensembl release was not recorded**. It holds the mouse genes with a
  one-to-one or one-to-many human orthologue (19,275), so 4,400 of the 18,523 genes the MEC
  analysis tests have no symbol in it (`docs/2026-11-27_methods_check.md`, i).
- The cohorts and resources, with their papers and accessions: `data/README.md`.
- The packages: `renv.lock`.

## Code availability

This repository, https://github.com/gszabadkai/myc_oxphos_paper, version 1.0.0, archived at
Zenodo, DOI: 10.5281/zenodo.24609229.

## Licence

The code is under the MIT licence (`LICENSE`). The files under `data/` keep the terms of
their sources, given file by file in `data/README.md`. To cite this repository, see
`CITATION.cff`.
