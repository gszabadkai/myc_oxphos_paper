# Container run — gate

Two runs, each of the image of `Dockerfile` built from scratch with Docker Desktop on the
author's machine, run on the checkpoint route from empty, and compared with the author's run of
the same code: on **2026-11-27**, on the code of the final pass (below), and on 2026-11-18, on the
code of that day (the record after it, as written then). The comparison with the archive and the
published panels is not repeated here: what the container has to reproduce is the author's run,
whose relation to the manuscript is in `docs/gate_final.md`.

## The run of 2026-11-27

Built and run 2026-11-27 (the final pass, part 2, item 4), on the code and data of `3828aaf`
with the records of `87122b3`: the tree of `87122b3` exported with `git archive` into scratch and
built there, so that the build saw what a fresh clone holds and nothing else. The outputs are
compared with the author's run from empty of `3828aaf` (`output/reference_final/`; its
`source_data/` is the committed one).

| | |
|---|---|
| Image | `myc_oxphos_paper:latest`, **`sha256:093cd62cc23dde621fbd2deb40ea4f772151e7c0d7f8f7599ef469de5b9e22c1`** (its manifest list; config `sha256:4b7bed6ecd97e4618cc8423d12cb3d2bfc9401fa6654c01b0e825a32074004d3`), linux/arm64, 4.64 GB, created 2026-11-27 02:54:41 UTC |
| Build | `docker build --no-cache`, 02:45:42 to 02:55:24 (Docker Desktop 29.9.3), on `rocker/r-ver:4.6.1@sha256:780bc87219250a6dfffef6c812999731986fd94d8d5f7e572d1157c923d1b4bb`, the base of 2026-11-18, as the tag still resolves: the system libraries of the `Dockerfile`, then `renv::restore()`, which downloaded 167 packages in 90 s and built them from source in 340 s, the other 7 of the lockfile's 174 in place at their versions; `renv::status()`: "No issues found -- the project is in a consistent state." (`docs/consolidation/step6b_container_build.log`). `Dockerfile`, `renv.lock`, `DESCRIPTION`, `.Rprofile` and `renv/` unchanged since the image of 2026-11-18 |
| Run | `docker run` with `data/external/` mounted and two empty folders mounted at `output/` and `source_data/`, so that it ran from empty: 42 of 42 present downloads verified, the two METABRIC files absent, the checkpoint route; the 43 analysis scripts and the 31 in `scripts/` from 02:57:05 to 03:17:41, every one exit 0; 34 of 34 source-data files, 29 of 29 panel PDFs, 82 files under `output/derived/`, as in the author's run; exit 0 at 03:17:51 (`docs/consolidation/step6b_container_run.log`) |
| Plotting data | 34 `source_data/` files against the committed ones: 5 byte-identical (ED2b, 3h right, 3i left, 3i right and Supplementary Table 4); the other 29 equal within 1e-8 column by column, no text value differing and no missing value appearing or disappearing. Largest absolute difference 1.8e-9, largest relative 3.8e-9 (both ED2c), leaving aside two means of residuals in 4f (`mean_x_resid`, `mean_y_resid`) that are zero by construction (about 1e-17 in both runs); over the rest of 4f the largest relative difference is 3.1e-14 |
| Images | 29 panel PDFs against the author's: pixel-identical at 300 dpi, the same size; identical in their bytes but for their creation dates |

The two environments differ as on 2026-11-18 (below): Ubuntu 24.04.5 and OpenBLAS 0.3.26 in the
container, macOS and R's own BLAS on the author's machine; the same packages at the versions of
`renv.lock`. The SummarizedExperiment/HDF5Array import warning of 2026-11-18 appears again, 35
times, and moves nothing. The outputs differ from those of 2026-11-18 only where the code and
data changed since (the symbol map of 2026-11-26, the final pass); the container reproduces the
author's run of today's code as it reproduced that day's.

Commands, from the repository root (scratch in `output/scratch_final/item4/`; `container_run/`
there holds the run's `output/` and `source_data/`):

```
git archive HEAD | tar -x -C output/scratch_final/item4/src
(cd output/scratch_final/item4/src && docker build --no-cache --progress=plain -t myc_oxphos_paper:latest .)
docker run --rm -v "$PWD/data/external:/myc_oxphos_paper/data/external" \
  -v "$PWD/output/scratch_final/item4/container_run/output:/myc_oxphos_paper/output" \
  -v "$PWD/output/scratch_final/item4/container_run/source_data:/myc_oxphos_paper/source_data" \
  myc_oxphos_paper:latest
GATE_REF_SOURCE_DATA=source_data GATE_NEW_SOURCE_DATA=output/scratch_final/item4/container_run/source_data \
  GATE_OUT=output/scratch_final/item4/cmp/source_data.csv Rscript gate/item3_compare.R
GATE_REF_PANELS=output/reference_final/panels GATE_NEW_PANELS=output/scratch_final/item4/container_run/output/panels \
  GATE_SCRATCH=output/scratch_final/item4/cmp GATE_OUT=output/scratch_final/item4/cmp/panels.csv Rscript gate/item4_images.R
Rscript gate/step5/compare_panels.R output/scratch_final/item4/container_run/output/panels \
  output/scratch_final/item4/cmp/panels_bytes.csv
```

## The run of 2026-11-18

Run 2026-11-18 (`docs/consolidation/STEP6_RUN.md`, section 6a.2): the image of `Dockerfile`,
built from scratch with Docker Desktop on the author's machine, ran `run_all.R` on the
checkpoint route, and its outputs are compared here with the author's run of the same code.
The comparison with the archive and the published panels is not repeated: what the container
has to reproduce is the author's run, whose relation to the published panels is in
`docs/gate_step6.md`.

| | |
|---|---|
| Build | 2026-11-18, on `rocker/r-ver:4.6.1` (Ubuntu 24.04, arm64, R 4.6.1): the system libraries of the `Dockerfile`, then `renv::restore()`, which built 167 packages of `renv.lock` from source; `renv::status()` consistent (`docs/consolidation/step6_container_build3.log`) |
| Run | `Rscript run_all.R`, checkpoint route, `data/external/` mounted; 00:52 to 01:13, every script exited 0; 33 of 33 source-data files, 29 of 29 panel PDFs (`docs/consolidation/step6_container_run.log`) |
| Plotting data | 33 `source_data/` files against the author's: identical 4, equal within 1e-8 29, differ 0. Largest absolute difference 1.8e-9, largest relative 3.8e-9 (both ED2c), leaving aside two means of residuals in 4g that are zero to machine precision |
| Images | 29 panel PDFs: pixel-identical at 300 dpi; identical bytes but for their creation dates |

### Build

Three builds, all logged:

- `step6_container_build.log` (2026-11-17) stopped in `renv::restore()`. Two causes: downloads
  of large tarballs were cut off at R's 60-second default, and four of the seven records
  `renv.lock` held from r-universe named versions it no longer serves, since it keeps only
  current ones. Fixed by `51b52ee` (timeout, `curl`) and `b300e98` (the seven re-recorded
  from Bioconductor 3.23).
- `step6_container_build2.log` (2026-11-18): every package restored, then `renv::status()`
  found seven records out of sync, their versions unchanged. They still carried r-universe's
  Remote fields. Fixed by `6865249`.
- `step6_container_build3.log` (2026-11-18): the restore and the status check pass. The image,
  `myc_oxphos_paper:latest`, is `49c94d337739`, created 00:49 GMT, from the code and lockfile
  of `6865249`. `f6bd2ee`, the commit after it, adds only the second build's log.

The third build:

- Base image `rocker/r-ver:4.6.1@sha256:780bc87219250a6dfffef6c812999731986fd94d8d5f7e572d1157c923d1b4bb`:
  Ubuntu 24.04.5 LTS (noble), aarch64; R 4.6.1 (2026-06-24); BLAS and LAPACK from OpenBLAS
  0.3.26.
- The system libraries the `Dockerfile` lists, from Ubuntu's archive (that layer was cached
  from the earlier builds).
- `renv` 1.3.1, bootstrapped by `renv/activate.R`. `renv::restore()` downloaded 167 packages
  from CRAN and Bioconductor 3.23 in 37 s and built every one from source in 350 s
  (`MAKEFLAGS=-j$(nproc)`).
- The other seven of the lockfile's 174 were already in place at their recorded versions,
  which the image shows: `renv` itself; `BiocManager`, which `renv` installs into the project
  library to reach Bioconductor; and boot, codetools, lattice, mgcv and nnet, which come with
  R 4.6.1. MASS, Matrix, nlme and survival also come with R, at earlier versions, and were
  built at the recorded ones.
- `renv::status()`: "No issues found -- the project is in a consistent state."

The run:

- `docker run` of the image with `data/external/` mounted. 58 of 58 downloads present and
  verified; the two METABRIC files absent, so X41 was skipped and `e41_metabric_ladder.rds`
  seeded from `data/checkpoints/`.
- The 43 analysis scripts and the 30 panel scripts ran in the same order as in the author's
  run, from 00:52 to 01:13 (about 21 minutes; 16 on the author's machine).
- It wrote 33 of 33 source-data files, 29 of 29 panel PDFs, and the same 82 files under
  `output/derived/` as the author's run.

### Plotting data

`gate/item3_compare.R` in reference mode compares each file of `container_run/source_data/`
(the container's) with the same file of `source_data/` (the author's run), column by column.
Numeric columns pass if equal within 1e-8 (`all.equal`); text columns must match exactly. The
relative difference is |container − author| / |author|. In every file the columns and rows
are the same, no text value differs, and no missing value appears or disappears.

| panel | file | cells differing | largest absolute difference | largest relative difference | result |
|---|---|---|---|---|---|
| 1b (ii) | `fig1b_ii.csv` | 10 of 72 | 1.1e-11 | 5.5e-15 | equal within 1e-8 |
| 1d | `fig1d.csv` | 291 of 6,208 | 7.3e-13 | 1.5e-11 | equal within 1e-8 |
| 1e | `fig1e.csv` | 22 of 99 | 3.0e-15 | 4.3e-14 | equal within 1e-8 |
| 1f | `fig1f.csv` | 435 of 5,586 | 8.2e-13 | 8.5e-10 | equal within 1e-8 |
| 1g | `fig1g.csv` | 128 of 384 | 7.6e-11 | 1.7e-9 | equal within 1e-8 |
| 1h | `fig1h.csv` | 259 of 496 | 8.8e-11 | 8.3e-10 | equal within 1e-8 |
| 1i | `fig1i.csv` | 53 of 286 | 1.0e-14 | 7.0e-13 | equal within 1e-8 |
| ED1a | `edfig1a.csv` | 80 of 160 | 6.0e-12 | 2.4e-10 | equal within 1e-8 |
| ED1b | `edfig1b.csv` | 5,096 of 7,944 | 2.6e-10 | 6.2e-10 | equal within 1e-8 |
| ED1c | `edfig1c.csv` | 298 of 17,320 | 1.0e-14 | 1.0e-14 | equal within 1e-8 |
| ED2b | `edfig2b.csv` | 0 of 110 | 0 | 0 | identical |
| ED2c | `edfig2c.csv` | 941 of 8,217 | 1.8e-9 | 3.8e-9 | equal within 1e-8 |
| ED2d | `edfig2d.csv` | 1,174 of 2,288 | 1.1e-12 | 8.5e-10 | equal within 1e-8 |
| ED2e | `edfig2e.csv` | 1,174 of 2,288 | 1.1e-12 | 8.5e-10 | equal within 1e-8 |
| ED2f | `edfig2f.csv` | 172 of 1,001 | 5.1e-15 | 3.0e-13 | equal within 1e-8 |
| ED2g | `edfig2g.csv` | 315 of 1,144 | 1.1e-14 | 4.0e-13 | equal within 1e-8 |
| ED3a | `edfig3a.csv` | 110 of 217 | 8.5e-11 | 1.5e-10 | equal within 1e-8 |
| ED3b | `edfig3b.csv` | 56 of 162 | 6.0e-15 | 2.1e-13 | equal within 1e-8 |
| ED3c | `edfig3c.csv` | 320 of 680 | 3.2e-10 | 3.6e-10 | equal within 1e-8 |
| 3g (right) | `fig3g_right.csv` | 11 of 14 | 9.9e-13 | 9.9e-15 | equal within 1e-8 |
| 3h (right, *Cdkn2a*) | `fig3h_right.csv` | 0 of 28 | 0 | 0 | identical |
| 3i (left) | `fig3i_left.csv` | 0 of 40 | 0 | 0 | identical |
| 3i (right) | `fig3i_right.csv` | 0 of 28 | 0 | 0 | identical |
| ED5d | `edfig5d.csv` | 89 of 525 | 2.5e-14 | 9.8e-11 | equal within 1e-8 |
| 4f | `fig4f.csv` | 55 of 864 | 3.0e-15 | 4.4e-13 | equal within 1e-8 |
| 4g | `fig4g.csv` | 32 of 552 | 1.0e-14 | 3.9 (see below) | equal within 1e-8 |
| 4h | `fig4h.csv` | 38 of 132 | 1.9e-13 | 1.0e-13 | equal within 1e-8 |
| 4i | `fig4i.csv` | 7 of 272 | 1.0e-14 | 4.8e-15 | equal within 1e-8 |
| 4j | `fig4j.csv` | 7 of 204 | 9.9e-14 | 4.2e-15 | equal within 1e-8 |
| ED6a | `edfig6a.csv` | 1 of 450 | 1.0e-15 | 1.8e-15 | equal within 1e-8 |
| ED6b | `edfig6b.csv` | 42 of 240 | 1.0e-15 | 2.6e-14 | equal within 1e-8 |
| ED6c | `edfig6c.csv` | 3 of 896 | 1.0e-15 | 3.3e-15 | equal within 1e-8 |
| ED6d | `edfig6d.csv` | 211 of 1,440 | 3.9e-14 | 5.0e-11 | equal within 1e-8 |

"Cells" counts every entry of the table, text and empty ones included.

4g's relative difference of 3.9 comes from `mean_x_resid`, a mean of regression residuals that
is zero by construction: 2.2e-17 in the container against −7.8e-18 here. `mean_y_resid` is
the same case (−1.4e-17 and −9.4e-17). These four values differ by at most 8.1e-17. Over the
file's other values the largest relative difference is 3.1e-14 (`p`).

The resampled panels reproduce as the rest do. 1f, 1i and 3i left are identical or equal
within 1e-8, and so is ED1c, whose seeded fgsea gives NES equal to within 1.0e-14. The
resampling gives the same draws on both machines.

### Images

`gate/item4_images.R` in reference mode rasterises each PDF of `container_run/output/panels/`
(the container's) and the same PDF of `output/panels/` (the author's run) at 300 dpi and
counts the pixels whose RGB values differ. Each PDF has one page, and each pair has the same
size.

| panel | file | size at 300 dpi (px) | pixels differing | result |
|---|---|---|---|---|
| 1b (ii) | `fig1b_ii.pdf` | 354 × 333 | 0 | pixel-identical |
| 1d | `fig1d.pdf` | 1,179 × 708 | 0 | pixel-identical |
| 1e | `fig1e.pdf` | 921 × 646 | 0 | pixel-identical |
| 1f | `fig1f.pdf` | 1,179 × 658 | 0 | pixel-identical |
| 1g | `fig1g.pdf` | 779 × 658 | 0 | pixel-identical |
| 1h | `fig1h.pdf` | 613 × 658 | 0 | pixel-identical |
| 1i | `fig1i.pdf` | 658 × 658 | 0 | pixel-identical |
| ED1a | `edfig1a.pdf` | 942 × 754 | 0 | pixel-identical |
| ED1b | `edfig1b.pdf` | 683 × 683 | 0 | pixel-identical |
| ED1c | `edfig1c.pdf` | 1,321 × 942 | 0 | pixel-identical |
| ED2b | `edfig2b.pdf` | 683 × 471 | 0 | pixel-identical |
| ED2c | `edfig2c.pdf` | 2,075 × 542 | 0 | pixel-identical |
| ED2d | `edfig2d.pdf` | 708 × 658 | 0 | pixel-identical |
| ED2e | `edfig2e.pdf` | 1,346 × 658 | 0 | pixel-identical |
| ED2f | `edfig2f.pdf` | 2,017 × 529 | 0 | pixel-identical |
| ED2g | `edfig2g.pdf` | 2,017 × 529 | 0 | pixel-identical |
| ED3a | `edfig3a.pdf` | 1,013 × 517 | 0 | pixel-identical |
| ED3b | `edfig3b.pdf` | 1,013 × 529 | 0 | pixel-identical |
| ED3c | `edfig3c.pdf` | 1,013 × 1,083 | 0 | pixel-identical |
| ED5d | `edfig5d.pdf` | 617 × 1,013 | 0 | pixel-identical |
| 4f | `fig4f.pdf` | 1,033 × 688 | 0 | pixel-identical |
| 4g | `fig4g.pdf` | 488 × 533 | 0 | pixel-identical |
| 4h | `fig4h.pdf` | 471 × 546 | 0 | pixel-identical |
| 4i | `fig4i.pdf` | 750 × 646 | 0 | pixel-identical |
| 4j | `fig4j.pdf` | 804 × 613 | 0 | pixel-identical |
| ED6a | `edfig6a.pdf` | 1,008 × 767 | 0 | pixel-identical |
| ED6b | `edfig6b.pdf` | 1,021 × 696 | 0 | pixel-identical |
| ED6c | `edfig6c.pdf` | 1,029 × 954 | 0 | pixel-identical |
| ED6d | `edfig6d.pdf` | 2,125 × 1,100 | 0 | pixel-identical |

The four Prism-drawn panels (3g right, 3h right, 3i left and right) have no R export; their
values are in the table above. Compared byte for byte (`gate/step5/compare_panels.R`), all 29
PDFs are identical once their creation and modification dates are removed.

### The two environments

| | author's run | container |
|---|---|---|
| system | macOS 27.2, arm64 | Ubuntu 24.04.5 LTS, aarch64 |
| R | 4.6.1, CRAN's macOS build | 4.6.1, `rocker/r-ver` |
| BLAS, LAPACK | R's own (`libRblas`, `libRlapack`) | OpenBLAS 0.3.26 |
| packages | the project library: the 174 of `renv.lock` at its versions; BiocGenerics, BiocVersion and DelayedArray still r-universe builds of those versions | the 174 of `renv.lock`, built from the sources it names |

The differences in the plotted data are at the level of floating-point rounding, and none
changes a drawn pixel.

The container's log carries a warning the author's runs do not. It appears 35 times, when
SummarizedExperiment or HDF5Array loads: "replacing previous import
‘S4Arrays::makeNindexFromArrayViewport’ by ‘DelayedArray::makeNindexFromArrayViewport’".
Both libraries export that function under both names, with the same arguments and body. R
warns when the two are not `identical()`, and only in the container are they not. Nothing in
the tables above moves with it.

### How this was made

- **The container's outputs.** `container_run/` (gitignored) holds the run's `output/` and
  `source_data/`, every file dated within the run (00:52 to 01:13).
- **The author's run.** The checkpoint route from empty, 2026-11-17 23:51 to 2026-11-18 00:08
  (`output/step6/logs/u1_run_all.log`; `docs/build/tidy_notes.md`, the rerun after the
  r-universe records were re-recorded). Its `source_data/` is byte-identical to the committed
  files; `output/panels/` holds its PDFs. Between that run and the image's commit nothing
  changed under `R/`, `scripts/`, `run_all.R`, `data/` or `gate/`, nor `DESCRIPTION`,
  `.Rprofile` or `renv/`; `renv.lock` lost only the Remote fields of seven records, versions
  unchanged.
- **Commands**, from the repository root. The folder options and item 3's relative difference
  were added for this comparison (`b103e64`):

  ```
  GATE_REF_SOURCE_DATA=source_data GATE_NEW_SOURCE_DATA=container_run/source_data \
    GATE_OUT=output/step6/container/source_data.csv Rscript gate/item3_compare.R
  GATE_REF_PANELS=output/panels GATE_NEW_PANELS=container_run/output/panels \
    GATE_SCRATCH=output/step6/container GATE_OUT=output/step6/container/panels.csv \
    Rscript gate/item4_images.R
  Rscript gate/step5/compare_panels.R container_run/output/panels \
    output/step6/container/panels_bytes.csv
  ```

- **Images.** `magick` with Ghostscript, 300 dpi, flattened on white, exact RGB bitmaps, as in
  steps 4 to 6. The side-by-sides are scratch, in `output/step6/container/images/`.
