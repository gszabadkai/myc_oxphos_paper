# Prune notes (step 5)

Every cut made in step 5 (`docs/consolidation/STEP5_RUN.md`), script by script: what was
removed and from which lines, the rerun, and what the comparison found. The rule for every
cut is delete, rerun, compare; a cut that moves anything its phase does not say to expect is
reverted, and the entry says why.

## How the comparisons were made

- **Reference.** `output/reference_step4/` (gitignored), a copy of `output/derived/`,
  `output/panels/` and `source_data/` as the build left them, taken before the first cut
  (409, 26 and 30 files; every file's MD5 equal to the original's).
- **Objects.** `gate/compare_objects.R`, unchanged, run on `output/derived/` with
  `MYC_ARCHIVE=output/step5/ref_as_archive`: a folder of symbolic links that lays
  `output/reference_step4/derived/` out as the archive is laid out, each file at the archived
  path its step 4 pair had in `docs/gate/objects.csv` (built by `gate/step5/make_ref_shim.R`;
  `tables/E44_scale_check.csv`, which had no archived counterpart, is placed among X44's
  tables). The script then pairs every regenerated data file (`.rds`, `.csv`, `.tsv`, `.txt`)
  with its reference copy and reports identical, equal within 1e-8 (time stamps stripped),
  differs, or missing. Its `archived` column names the reference file in its archive form.
  A self-test (the reference against itself) gave 207 of 207 identical.
- **Plotting data.** `gate/item3_compare.R` with
  `GATE_REF_SOURCE_DATA=output/reference_step4/source_data`: a mode added in phase A that
  takes that folder as the reference for every panel, skips the comparisons that read the
  archive or the Prism sheets (kept for the final comparison) and writes to `GATE_OUT`
  instead of `docs/gate/source_data.csv`. Without the variable the script does what it did
  in step 4.
- **Panels.** `gate/step5/compare_panels.R`: each `output/panels/*.pdf` against the
  reference, byte for byte once `/CreationDate` and `/ModDate` are removed, else rasterised
  at 300 dpi with `gate/raster_lib.R` and the differing pixels counted.
- **Elements.** `gate/step5/compare_subset.R`: every data file still written under
  `output/derived/` against the reference's copy, element by element, reporting identical,
  identical in every element it still holds (with the elements the cuts removed named), or
  differs (where). This is the phase C reading of "identical": what a cut removes is gone,
  what remains is unchanged.
- **Assertion logs (an expected class of change; the author's ruling, after phase A).** X45
  to X49 and the seven human panel scripts record each check they run as a row of an
  assertion log, saved in their object (`$assertions`) and as `tables/E*_assertions.csv`.
  An assertion log records a check, not an analysis, so when a check goes its row goes. These
  rows are listed per phase below rather than reverted; a log left empty goes with its CSV,
  since no panel reads it.
- **Files.** The list of files under `output/derived/` against the reference's, for files
  written or no longer written.
- **Runs.** `gate/step5/runner.R`: `run_all.R`'s stages (verify the downloads, seed the
  checkpoints, `R/` in map order, then `scripts/`), each script in its own `Rscript`, one log
  per script under `output/step5/logs/<run>/`, and a status line appended to
  `output/logs/status.tsv`, from which `gate/compare_objects.R` attributes writers.

The step 5 tooling is under `gate/step5/` (`runner.R`, `make_ref_shim.R`, `compare_panels.R`,
`compare_subset.R`, and `compare_phase.sh`, which runs every comparison above for one phase);
what it writes is scratch under `output/step5/`.

Line numbers are those of the file before the cut: for phase A, the step 4 state (`46251e9`).

---

## Phase A — enabling cuts

Rerun: the whole pipeline from an empty `output/derived/`, `output/panels/` and
`source_data/` (`runner.R phaseA all --fresh`: downloads verified, the eight checkpoints
seeded as `run_all.R` seeds them on the checkpoint route, then the 46 `R/` scripts in map
order, x41 skipped as on the checkpoint route, and the 30 panel scripts). Every script exited
0 except `scripts/edfig1c.R` (below). Compared with the reference as above.

**Result.** 33 `source_data/` files and 29 panel PDFs (after the ED1c reruns below).

- Objects (`gate/compare_objects.R` against the reference): 207 pairs; 138 identical,
  62 equal once their time stamps are set aside (`built` 43, `analysis_date` 12,
  `prov$built` 3, `run_info$built`, `frozen_at`, `generated`, `meta$date` 1 each; nothing else
  differs in any of them), 7 differ:
  - `fgsea_percategory.rds` (script 20): NES and P of every row, as any rerun of the unseeded
    fgsea gives (decision 6; seeded in phase B).
  - `e53_half_width_ed_panels.rds` and `tables/E53_assertions.csv` (edfig6ab): the assertion
    log has 42 rows instead of 43; `e56_quadrant_configuration_fifteen_genes.rds` and
    `tables/E56_assertions.csv` (edfig6d): 23 instead of 25; `e57_outcome_forest_panels.rds`
    and `tables/E57_assertions.csv` (fig4ij): 75 instead of 80. The rows that are gone are
    exactly the checks removed above (the E48 copy check; the ruling-and-declaration check and
    the E34/E50 copy check; the ruling's four answers, the E54 and E45 copy checks, E45's
    text and E52's colours), and every remaining row is identical to the reference's. Every
    other element of the three objects is identical.
  - `dds_group_run.rds`, now written by M03 alone, is byte-identical to the reference (A04's).
  `gate/step5/compare_subset.R` (every element still written against the reference's) gives
  the same 7, and 208 identical.
- Plotting data (`gate/item3_compare.R`, reference mode): 29 byte-identical; ED1c differs
  (NES, P; script 20 unseeded); 4f, 4g and ED6c new (no reference).
- Panels: 25 identical, bytes aside from their dates; ED1c differs (5.3% of pixels, its NES);
  4f, 4g and ED6c new.
- Files: new are the nine outputs the guards blocked (`e50_…`, `e52_…`, `e55_…` and their six
  tables), the figure copies those three scripts write under `figures/` and `docs/figures/`
  (34 files), and `session_info_20261116.rds`, which V00 names by the run date
  (`session_info_20261114.rds` is accordingly not written).
- The three newly drawn panels against the gate's run with the guard skipped
  (`output/gate/sbx/e49_tagged`, step 4 item 1): `fig4f.csv`, `fig4g.csv`, `edfig6c.csv` and
  the tables `E50_heatmap_cells.csv`, `E52_slopes_and_p.csv`, `E55_raw_correlations.csv`
  byte-identical; the three PDFs identical, bytes aside from their dates.

**ED1c in the fresh run.** Script 20's fgsea returned NA for the NES and P of one set
(`CDC_PRODEATH_APOPTOSIS`, 433 genes, on the 6W ranking), and `scripts/edfig1c.R` stopped at
its axis check (`top > bottom`). A second rerun of script 20 gave the same NA; a third gave
none, and ED1c drew. The input was not the cause: `interaction_results.rds` is byte-identical
to the reference. Neither was phase A: with the gate's seed 101 inserted as the gate's item 6
did (sandbox `output/step5/sbx/m20test`), script 20 reproduces the gate's seed-101 run
(`output/gate/sbx/tol_101`) exactly with the old and the new `m00`, under the system library
and under `renv`. The NA is a draw of the unseeded fgsea; in step 4 none of eleven runs drew
it, here two of three did. Phase B's seed makes the outcome fixed.

**Not as the phase expected.** Two things move that "identical except the nine outputs"
does not cover. ED1c moves because script 20 has no seed until phase B; any rerun moves it.
The three assertion logs lose the rows of the checks this phase removes (E53: 1, E56: 2,
E57: 5); not reverted, and accepted by the author as the expected class of change above.

**For the reproducibility statement.** Unseeded, script 20's fgsea returned NA for the NES
and P of `CDC_PRODEATH_APOPTOSIS` at 6W in two of three runs of this phase (none of eleven
in step 4), and ED1c's script then stops.

### `scripts/fig4f.R` (E50)

- 153–163: the E49 digest constants `E49_DIGESTS` and their comment (the guard; not re-pinned).
- 248–253: `GOT49` and the guard's assertion that E49's object matches the committed digests.
- `.assert()` stays: the script's other 47 checks use it.

### `scripts/fig4g.R` (E52)

- 78–79: the paths of the E52 and E51 rulings.
- 91–97: `E49_DIGESTS` and its comment.
- 154–158: the check that the colours are named in E51's ruling (reads the ruling only).
- 160–162: the 26-mm check's reads of the E52 ruling and its stop-if-missing (`file.exists`)
  removed from the condition; `SIDE == 26` stays, so the check's row is unchanged.
- 171–176: `GOT49` and the E49 guard.

### `scripts/fig4h.R` (E54)

- 83–84: the paths of the two E54 rulings.
- 170–172, 174–176: the two size checks' reads of the rulings and their `file.exists` removed
  from the conditions; `AXIS_MM == 26` and `round(CIRCLE_MM, 2) == 1.05` stay (rows unchanged).

### `scripts/fig4ij.R` (E57)

- 103–107: the paths of the two E57 rulings and of E45's, E52's and E54's scripts.
- 115: `HERE_ENV`, used only by the copy checks.
- 453–458: the read of the ruling, the check of its four answers, the read of the amendment.
- 460–464: the amendment check's reads of the amendment removed from the condition; the
  black-text and connector conditions stay (row unchanged).
- 466–467: the keys check's reads of the ruling removed from the condition; the key-text
  condition stays (row unchanged).
- 471–529: the source-text checks: `.from_script()`, `.same()`, `.copied()`, the checks that
  E54's 42 constants and helpers and E45's 12 are copied object for object, the read of E45's
  script and the check that every title and cue is E45's, character for character, and the
  read of E52's `COH_COL` and its check.

### `scripts/edfig6ab.R` (E53)

- 83–84: the paths of E48's script and of the E53 ruling.
- 189–191: the half-width check's read of the ruling and its `file.exists` removed from the
  condition; `W_MAX_MM == 88` stays (row unchanged).
- 192–219: the read of E48's script and the check that 20 lines copied from it are there.

### `scripts/edfig6c.R` (E55)

- 69–70: the paths of E50's script and of the E55/E56 ruling.
- 82–89: `E49_DIGESTS`, `E48_DIGESTS` and their comment.
- 159–190: the check of the ruling's "All seven columns", the read of E50's script and the check
  that 26 lines copied from it are there.
- 200–205: `GOT49`, `GOT48` and the guard. The guard is one statement checking E49's and E48's
  digests together; it goes whole, E48's half included.

### `scripts/edfig6d.R` (E56)

- 76–79: the paths of E34's and E50's scripts, the ruling and the declaration.
- 191–195: the check that the ruling and the declaration exist and carry three phrases.
- 196–224: the reads of E34's and E50's scripts and the check that 22 lines copied from them
  (8 and 14) are there.

### `R/helpers/m00_setup_packages.R`

- 32–47: install-on-missing: the CRAN loop, the BiocManager install and the Bioconductor loop.
  The `library()` loops that follow load the same packages in the same order.

`R/helpers/x00_setup_packages.R` and `R/helpers/v00_setup_packages.R` install nothing: each
checks that its packages are present and stops naming any that is missing ("Nothing is
auto-installed"). There is no install-on-missing to cut; the checks are left for phase C.

### `R/m04a_group_comparison.R` (A04)

- 1–66: the script removed. Its two group columns in `combined_df_annotated*` are read by
  nothing, and in the build it stopped at line 61 before writing them. `run_all.R` (line 73)
  no longer runs it; `docs/build/script_map.csv` marks its row as removed. Before stopping it
  had rewritten `dds_group_run.rds` (line 20) with the `DESeq()` fit M03 writes at its line 252,
  so that file is now M03's.

---

## Phase B — seeds

Decision 6 as measured by the gate. Scripts 43, 52, 54 and 56 keep their own seed values
(1, 1, 54, 56); only the placement changes, from once at the top of the script to immediately
before each resampling call. Script 20 had none; it gets `set.seed(42)`, the value script 58
sets before its own fgsea call, checked to give no NA (all 4,330 NES and P are numbers).
Line numbers are those of the phase A files (`b057b12`).

| script | resampling, in run order | reaches | a planned phase C cut before it? | placement |
|---|---|---|---|---|
| 20 | fgsea, one call per ranking x category | ED1c (the 6W and 12W rankings) | yes: the three rankings ED1c does not draw | `set.seed(42)` before every call |
| 43 | `wt_null`, 2,000 matched draws x 11 arms | no panel (54's control 4 only) | none | the top seed, moved to it: draws unchanged |
| 43 | `paired_null`, 2,000 paired draws x 3 | 1f bracket P (first pair) | yes: `wt_null` | `set.seed(1)` before it |
| 43 | `tradeoff_perm`, 5,000 shuffles per outcome x axis | no panel | yes | `set.seed(1)` before each |
| 54 | `arm_null`, 2,000 matched draws x 11 arms | 1f, the filled and open points | none: nothing random runs before it | the top seed, moved to it: draws unchanged |
| 54 | `perm_int`, covariates none, then epi + imm, 5,000 each | 1i, the legend's permutation P | yes: the unadjusted run | `set.seed(54)` inside `perm_int`, before each run |
| 56 | control rows, 2,000 draws x 3 arms | no panel | none | the top seed, moved to it: draws unchanged |
| 56 | `window_null`, 2,000 draws x 2 arms | 1f, carnitine shuttle and fatty acid oxidation rows | yes: the control rows | `set.seed(56)` before it |
| 52 | `boot_diff`, 5,000 resamples a call; 5 rulers x 6 contrasts, mitoPPS last | 3i left (mitoPPS, 4 contrasts) | yes: the four other rulers, two contrasts | `set.seed(1)` inside `boot_diff`, before each bootstrap |

E47, E48 and 58 already seed per cell or per call: unchanged.

### `R/m20_fgsea_percategory.R`

- after 120: `set.seed(42)` immediately before the fgsea call in `run_one()`.

### `R/m43_substrate_specificity_and_tradeoff.R`

- 47: `set.seed(1)` removed from the top; after 201: `set.seed(1)` before `wt_null`;
  after 226: before `paired_null`; after 371: inside `tradeoff_perm`, before each null.

### `R/m52_orthotopic_escape_series.R`

- 98: `set.seed(1)` removed from the top; after 345: `set.seed(1)` as the first line of
  `boot_diff()`, before its resampling.

### `R/m54_two_timeline_verification.R`

- 100: `set.seed(54)` removed from the top; after 432: before `arm_null`; after 705: inside
  `perm_int()`, before its permutations.

### `R/m56_window_and_chain_statistics.R`

- 68: `set.seed(56)` removed from the top; after 144: before the control rows (`ctrl`);
  after 164: before `window_null`.

**Rerun.** Scripts 20, 43, 52, 54, 56, 57 and 58 in map order, then `fig1f`, `fig1i`,
`edfig1c`, `edfig3b`, `fig3g_right`, `fig3h_right`, `fig3i`, `edfig5d` (`runner.R phaseB`);
every script exited 0, scripts 54 and 56 passing their own Monte Carlo agreement checks.

**Comparison with the step 4 state.**

- Plotting data: 1f (4 values: the WT and MYC+ percentiles of the two rows from 56), 3i left
  (`ci_high` and `err_plus` of Bcl-xL vs EV and NTPgc1a vs NTEV) and ED1c (NES, P) move; 4f,
  4g, ED6c as in phase A; the other 26 byte-identical. 1i's CSV holds the mice and the fitted
  lines, which do not resample: identical; its permutation P is in `$coupling_perm`.
- Panels: ED1c differs (3.6% of pixels); every other panel identical, bytes aside from their
  dates, 1f included (both moved rows stay open: within the central 95%).
- Objects: beyond phase A's seven, the resampled elements and what copies them:
  `substrate_specificity_tradeoff.rds` (`paired_null`, `tradeoff_perm`),
  `two_timeline_verification.rds` (`coupling_perm` only), `window_and_chain_statistics.rds`
  (`window_null` only), `orthotopic_escape_series.rds` (`rulers` 9 of 30 intervals,
  `p53_panel`, `twelve_constructfree`, `verdict`), `orthotopic_section3_panels.rds`
  (`summary_numbers`, `fig3i`, `eda_strip`), the values table
  `natmetab/Fig3/Fig3i_prism_mitopps_contrast.csv`, two of 57's CSVs, and
  `fgsea_percategory.rds`. Unchanged where the seed was moved to an unchanged position:
  54's `arm_null`, 43's `wt_null`, 56's control rows, and everything 58 writes.

**Tolerance**, the phase B value against the archived value in SD units of the gate's five
seeded reruns (`docs/gate/tolerance.csv`; `output/step5/phaseB/tolerance.csv`):

| panel | quantities | moved | largest difference | beyond 3 SD |
|---|---|---|---|---|
| 1f | 17 (16 percentiles, the bracket P) | 4 | -4.25 SD | 1: fatty acid oxidation, MYC+ |
| 1i | 4 (permutation P and null median, two models) | 4 | -1.53 SD | 0 |
| 3i left | 16 (interval ends and distances, 4 arms) | 4 | -1.94 SD | 0 |
| ED1c | 1,732 NES (866 sets x 2 ages) | 1,732 | 15.97 SD | 227 (median 1.23 SD) |

- 1f, the one quantity beyond 3 SD: the MYC+ percentile of fatty acid oxidation is 72.25,
  archived 75.65 (-3.4 points; SD of the five reruns 0.80, binomial Monte Carlo SD for 2,000
  draws 0.96, so -3.5 on that scale). The archived value is itself 3.2 SD above the five
  reruns' mean (73.08; range 72.0 to 74.05), and the new value is inside their range. The
  drawn mark is unchanged (open in both). The bracket P stays 0.
- 1i: the legend's P = 0.085 (epi + imm) becomes 0.0814 (-0.97 SD); the shipped code prints
  P = 0.081.
- 3i left: Bcl-xL vs EV's upper end 0.0869 becomes 0.0609 (-1.94 SD), NTPgc1a vs NTEV's
  0.1162 becomes 0.1155; the lower ends are unchanged.
- ED1c: |difference| median 0.020 NES, max 0.142; against the ten-run SD (five seeded, five
  unseeded) median 1.14 SD, max 8.13, 78 of 1,732 beyond 3 SD. Programme medians: 2 of 26
  beyond 3 SD (Apoptosis at 12W, 6.1; Curated mitochondrial at 6W, -3.3). Row order: one
  near-tied pair differs from the archived order (E2F / cell cycle and Mitochondrial
  metabolism & dynamics), as the gate found such pairs swap from run to run.

`output/reference_phaseB/` holds this state (`derived/`, `panels/`, `source_data/`) for the
phase C comparisons.

### Moved under the shipped code

What a reader of the figures would see change; the candidates for re-export at step 6. The
author accepted the 1f move: the archived value is the outlier, not the new one.

- **1f, percentiles:** fatty acid oxidation, MYC+, 75.65 -> 72.25 (-4.25 SD; -3.5 on the
  binomial Monte Carlo SD); carnitine shuttle, MYC+, 76.40 -> 77.40 (+2.48 SD); fatty acid
  oxidation, WT, 99.95 -> 100.00 (+0.77 SD); carnitine shuttle, WT, 85.55 -> 85.45
  (-0.23 SD). Every mark is drawn as before (open).
- **1i, legend P:** 0.085 -> 0.081 (0.0846 -> 0.0814, -0.97 SD).
- **3i left, Bcl-xL upper end:** +0.087 -> +0.061 (0.0869 -> 0.0609, -1.94 SD).
- **ED1c, row order:** one near-tied pair, E2F / cell cycle and Mitochondrial metabolism &
  dynamics, in the other order (6W medians 2.093, archived 2.082, +2.40 SD, and 2.069,
  archived 2.091, -2.07 SD); the NES differ from the archived by a median of 1.23 SD.

---

## Phase C — dead code

**Status: done, 2026-11-16, in two sessions.** The first stopped at the author's request;
the second made V11's comparison, redid the helper cuts and fig4f's last cut, and ran the
whole pipeline from empty.

- *Every script*, in the map's order, V04 to M58 and then the 30 panel scripts, cut, rerun
  on its own and compared with `output/reference_phaseB/` (the entries below); X41 not cut
  (a question below); then the helpers (`R/helpers/`, below).
- *Reverted under the comparison rule.* V11's argument checks inside `build_state()` (the
  saved function changed) and `run_all.R`'s `output/derived/docs/` (needed on a fresh
  clone); see V11 and `data/`, `run_all.R`, below.
- *Made just before the stop, reverted there unverified, and redone after it with their
  reruns and comparisons:* the helper cuts and fig4f's last cut (`.fig_base()`, under the
  human panel scripts). The cut files of the stop (`output/step5/unverified_at_stop/`) were
  read again as proposals; one was changed (the empty loop in `reconcile_gene_symbols.R`).
- *The whole pipeline from empty* (below): identical to phase B in everything it still
  writes; the assertion logs gone (the accepted class of change; listed at the end).

Script by script in the map's order; "needed" is what lies on a path to a panel's output file
(its PDF export, its `source_data/` file, a Prism values table) or to a number its legend
quotes (the lookups of `gate/item5_quoted.R`). For each script the elements of its saved
objects that a needed statement downstream reads were found first (downstream first, from
the panel scripts back), its saved lists were cut to those elements, and then every top-level
statement on no path to what remains was cut (a backward slice over the script's top-level
statements, `output/step5/slice.R`, then checked by the rerun), with the diagnostics inside
the statements that stay (`message()`, `cat()`, `stopifnot()`, `.stop_if()`, `.assert()`,
and `if` blocks holding nothing else). After its cuts each script was rerun on its own and
its outputs compared with `output/reference_phaseB/`: identical, or identical in every
element they keep (`gate/step5/compare_subset.R`). Downstream scripts were rerun in their
own turn, after their own cuts; then the whole pipeline ran from empty (below).
Line numbers are those of the phase B files (`d02e7f7`); "kept" names what
each script still writes.

Three rules beyond the slice, applied throughout:
- *Rows and columns.* Where a reader takes some rows or columns of a saved table, the rest
  were cut where they come from (an element of a vector or list removed, never a filter
  added). `gate/step5/compare_subset.R` accepts a table as "identical, trimmed" only when
  every row it keeps equals a reference row on every column it keeps, in the reference's
  order. A source-data file that carries a whole upstream table is a reader of all its
  columns: the source-data comparison is the check (it caught one cut, M42, restored).
- *Branches no input takes.* An `if` whose branch the shipped data never enter (a cache that
  is never present, a duplicate that never occurs, a package version that is not the
  locked one) keeps only the branch that runs, unindented; the evidence is named per script
  (the phase B logs print each branch's message when it runs).
- *Seeds.* A `set.seed()` that seeded only a cut resampling goes with it; the phase B seed
  placed immediately before each kept resampling call stays, so no kept draw moves. A
  script-level seed with nothing random left after it goes.

Two faults in the cutting tools were found by the reruns and fixed before going on: the
slicer did not count a `<<-` inside `local()` as a definition (V12's GPL96 header read), and
the line cutter deleted a whole line where two statements shared it (`k <- match(...);
stopifnot(...)` in fig1f and edfig1a); both scripts were cut again from their phase B text.
A third (an empty cut list written as an empty file) emptied X02 once; it was restored from
its phase B text and cut again. After the per-script passes, every script was sliced once
more on its output statements, which removed the definitions the inner cuts had left
unused, and empty loops were removed.

### `R/v04_snapshot_human_genesets.R` (V04)

Kept: `g1_overlap_audit.rds` with `estimators_raw` (Felsher, CollecTRI MYC: X02 reads both),
`estimators_stripped` (V06, V07, V13, V16 and X41 read Felsher's) and `reference_sets`
(MitoCarta, X02's strip set).
- 50, 60–100: the opening message; the sheet 4 read and its padding filter (they fed only
  the MitoCarta pathway sets below); the shape checks of the snapshots.
- 145, 155–156, 170–189: in `.harmonise()`, the per-symbol report and the status vectors
  that only fed it, and the collapse note; it returns the genes.
- 196–206: `.split_genes()` and `.pathway_genes()` with its not-found stop.
- 214–225: the reference sets other than MitoCarta (the OXPHOS umbrella and subunits, the
  mtDNA-encoded genes, Hallmark E2F and G2M: no reader) and their check; with them the
  Hallmark read (`msigdbr()`, which phase C would otherwise have replaced by the GMT).
- 234–254: the stimulation and inhibition flags and the stimulatory CollecTRI set; the MYC
  edge notes.
- 264–354: the harmonisation report, the overlap audits, the strip summary and their printing.
- 361–376: the saved `audit`, `strip_summary`, `harmonisation_report`, `meta`.
- 380–442: the two CSV tables, the closing messages, the sandbox.
- Rerun: `g1_overlap_audit.rds` identical in what it keeps.

### `R/v01_fetch_tcga_expression.R` (V01)

Kept: `tcga_brca_vst.rds` (`mat`, `sample_map`), `tcga_brca_linear.rds` (`mat`).
- 44, 47–49, 52: the opening message, the download folder's creation, the cache path, the G1
  correlation path.
- 86–143, 145–174: the Xena checksum constant and the presence check; the cache: the read of
  an existing `tcga_brca_star_counts.rds` and its write (the build from the Xena matrix now
  runs every time; its body is unindented); inside it, the averaged-column notes, the
  integrality stop, the annotation check and the memory release.
- 180–185, 188: the matched-id message, the 95% stop, the annotation check.
- 221–224, 229–233, 239, 245–246, 250–254, 261: messages and guards through the sample
  selection (sample types, the averaged-column flags and notes, duplicates).
- 273–274, 284, 297, 302, 308–309, 312: checks and messages through the gene selection.
- 324–330, 337–430: the scale and range checks, messages, the QC table; the saved
  `scale`, `consumer`, `built`, and the linear object's `sample_map` (V03 reads the VST
  object's).
- 433–507: G1's correlation criterion (the coherence of the Felsher set against 1,000 random
  sets, its seed and `g1_correlation_criterion.rds`), the closing messages, the sandbox.
- Rerun: both objects identical in what they keep (removed `scale`, `consumer`, `built`, and
  the linear object's `sample_map`).

### `R/v02_fetch_tcga_genomics.R` (V02)

Kept: `tcga_brca_genomics.rds` with `mutations` (TP53), `purity` (purity) and `leukocyte`,
the three tables V03 joins and reads.
- 25, 32–68: the opening message; the RPPA, arm-call and cache paths; the presence and
  byte-size checks of the five PanCanAtlas files.
- 82–83: the release of the VST object.
- 133–154: PIK3CA and PTEN from the stratum genes and the seven mutation genes carried only
  for later checks (`EXTRA_GENES`): V03 no longer derives anything from them; the MC3
  cache: the read of an existing `mc3_brca_subset.rds` and its write (the MAF is read every
  time; the body is unindented); messages.
- 156–163, 166, 170–197: FILTER, frequency and coverage messages, the TCGA range warning;
  the extra genes in the two mutation loops.
- 215–216: ploidy and genome doublings from the ABSOLUTE table (purity stays).
- 219–223, 242–243: messages.
- 252–300: the RPPA table, read and reshaped; the arm-level aneuploidy table (Taylor 2018),
  read, subset and joined: no reader uses its columns.
- 307–314: the saved `mc3_covered`, `aneuploidy`, `rppa`, `rules`, `built`.
- 317–362: the mutation-status CSV, messages, the sandbox.
- **Left in, with a question:** the MC3 MAF read. The phase C list expected it to go, and
  the inventory chain names only V02's purity, leukocyte fraction and aneuploidy. In the code,
  V02's TP53 calls become V03's `TP53_status`, one of the Block C variables whose complete
  cases V09 uses as its z-scale reference set (`Z_REF`), and V11 carries that z-scale into
  the frozen TCGA state X34 reads. The numbers do not depend on it: all 938 tumours complete
  on PAM50, purity and leukocyte fraction also have a TP53 call and a plate, and the state is
  a median split. But removing the read means altering V03 and V09, not cutting them.
- Rerun: `tcga_brca_genomics.rds` identical in what it keeps (removed `mc3_covered`,
  `aneuploidy`, `rppa`, `rules`; nine `*_mut` columns; `ploidy`, `genome_doublings`).

### `R/v03_build_covariate_table.R` (V03)

Kept: `tcga_brca_covariates.rds` with `covariates`, cut to the columns read downstream:
`patient`, `sample_id`, `plate`, `TP53_mut`, `purity`, `leukocyte_fraction`, `cnv_MCL1`,
`cnv_BCL2L1`, `TP53_status`, `buffer_MCL1`, `buffer_BCL2L1`, `BUFFER`, `PAM50`, `er_call`.
- 19, 28–36: the opening message; the sample-map stop, the patient check, the memory release.
- 50, 58–64: the aliquot table's prefilter to the kept samples (the plate join is a left
  join on them) and the two-aliquot branch, which no sample takes.
- 67: the aliquot barcode column.
- 69–70, 76–79: a message; the genomics presence stop.
- 85–88: the arm-level aneuploidy and MC3-coverage joins (V02 no longer saves them).
- 97: MYC, BBC3, BAX, PTEN, TP53 and PIK3CA from the GISTIC genes (MCL1 and BCL2L1, which
  BUFFER is built from, stay).
- 99–104, 113, 117, 121–125, 135: in `.read_gistic_subset()`, the file branch, the label,
  the duplicate check and the message; the Firehose (sensitivity) read and its `cnvfh_`
  columns.
- 148–170: `PIK3CA_altered`, `PTEN_altered`, `PI3K_pathway_intact`, `MYC_amp`, `BBC3_loss`
  (V09's models and V06's copy-number estimator read them; both are cut).
- 183–198: the PR and HER2 calls and TNBC status, the cBioPortal aneuploidy score and
  fraction genome altered; a message.
- 206–223, 234–240: the coverage table and its printing; the Block C complete-case flag
  (V11 read it for counts it no longer saves; V09 computes its own); the sample-set
  reconciliation.
- 245–248: the saved `coverage`, `block_c_vars`, `gistic_isar`, `gistic_firehose`, `built`.
- 250–294: the two CSV tables, the closing message, the sandbox.
- Rerun: `tcga_brca_covariates.rds` identical in what it keeps. V01 was rerun first with
  `sample_map` restored to its VST object.

### `R/v05_gate_cnv_cooccurrence.R` (V05)

Kept: `g2_cnv_cooccurrence.rds` with `cooccurrence` and `stratified`, cut to what
`scripts/fig4h.R` draws from its frozen copy: the ISAR tests of MCL1 and BCL2L1 against MYC
in the tiers `primary` and `sensitivity_fga`, their PAM50 strata, and the columns it reads
(the keys, `n`, `n_both`, the adjusted odds ratio with its interval and P, the covariate).
- 31, 43–44, 52–53, 77–80: the opening message, the cohort-size and receptor checks.
- 60, 64–73: the receptor calls and TNBC status (the TNBC strata go, below).
- 90–97, 119–121: in `.read_gistic()`, the file branch (only the Firehose read took it), the
  label and the message.
- 102–116, 123–128: the Firehose (source B) sensitivity run: the extraction from the tarball,
  the read and its shape checks.
- 151–176, 181–218: in `.build_calls()`, the label and expected-size arguments, the duplicate,
  gene, value and cytoband checks; the Firehose calls and the A/B patient overlap.
- 231–233, 241: the two rules no drawn pair uses (`le_neg1`, `le_neg2`) and the stops.
- 245–287: the alternative rules and the frequency grid.
- 313–315, 324, 338–358: in `.test_pair()`, the unadjusted Fisher test, the term check, the
  CMH test by aneuploidy tertile, and the columns nothing reads (`exposure`, `n_exposure`,
  `n_partner`, `unadj_or`, `unadj_p`, `n_adj`, `cmh_or`, `cmh_p`, `passes`).
- 365: BBC3 from the partners (fig4h draws BCL2L1 and MCL1).
- 376–402: the BAX regional control, the gene-by-threshold grid, the Firehose sensitivity rows.
- 411–430: the within-tier BH column (`adj_p_bh`) and the printing.
- 445–449, 453–454: in `.stratified()`, the under-20 skip (no PAM50 stratum is under 20) and
  its `skipped` column.
- 458–461: the TNBC strata.
- 465–578: Breslow–Day, the subtype enrichment, the BBC3 deep-deletion look, the verdict.
- 584–593: the saved `freq_grid`, `homogeneity`, `enrichment`, `bbc3_deep`, `verdict`,
  `thresholds`, `samples`, `generated`.
- 597–661: the four CSV tables, the closing messages, the sandbox.
- Rerun: `g2_cnv_cooccurrence.rds` identical in what it keeps: 4 of 29 `cooccurrence` rows
  and 10 of 21 `stratified` rows, each equal to its phase B row on every column kept, in the
  same order. Fig. 4h's twelve rows are among them; `scripts/fig4h.R` still reads the frozen
  copy (`data/from_validation_g2/`), which is unchanged.

### `R/v06_score_myc_activity.R` (V06)

Kept: `tcga_brca_myc_scores.rds` with `estimators` (`patient`, `M_a`: V09 and V11 read
`M_a`; X02 read `M_b` only to check its own regulon score against it).
- 33, 36, 42–47: the decoupleR attach; the opening message, the scale stop, a message.
- 51–69: the unstripped Felsher set and both CollecTRI sets, the G1 size checks; messages.
- 71–86: in `.gsva_score()`, the label and the per-set messages; the unstripped Felsher set
  from the GSVA call (GSVA scores each set on its own).
- 89–104: `M_a_raw`.
- 106–163: M-b, the CollecTRI MYC regulon scored by ULM (the network read and both
  scores); M-c, the MYC copy-number call and amplification read from V03.
- 167–169, 172–201: the five columns above in `est`; the concordance table, its rules and
  printing.
- 207–215: the saved `concordance`, `gsva_raw`, `network`, `rules`, `built`.
- 218–260: the two CSV tables, the closing message, the sandbox.
- Rerun: `tcga_brca_myc_scores.rds` identical in what it keeps (removed four elements and
  `M_a_raw`, `M_b`, `M_b_raw`, `M_c_call`, `M_c_amp`).

### `R/v07_score_mitochondrial.R` (V07)

Kept: `tcga_brca_mito_scores.rds` with `gsva_arms`, `mitopps_arms`, `gsva_cov`, `arm_sets`,
`covariate_sets`, `mito_paths`, `arm_universe_path`.
- 70–88, 97–101, 108–116: the opening message; the matched-null constants and folder, the
  small-set flag; `.slug()` and `.rho()`.
- 119–141: the scale stops and the matrix checks.
- 153–177: the MitoCarta sheet checks; the read of the curated metabolic list
  (`data/genesets_metabolic_human/`), which only the second opinion below used.
- 182, 184–230: the Felsher size check; Hallmark E2F and G2M read from
  `data/msigdb_hallmark_human.gmt` instead of `msigdbr()` (phase C's replacement); the size
  checks.
- 248–265: in `.build_symbol_map()`, the status vector and the report (the map stays).
- 271, 285–300: a message; the mtDNA checks and counts.
- 336–434: the arm specification table; the per-complex nesting check; the curated
  second opinion (reported, never used).
- 442, 445–450: `PROLIF_SHARED` and the D7 nine-gene check.
- 468–476, 481–525, 529: the harmonisation report; the coverage table and the small-set
  stop; the pin check.
- 531–556: in `.gsva_batch()`, the label, the set-size and dropped-set messages.
- 559–582, 614–632, 639–642: messages and the positivity stops.
- 651–674, 685: the universe-wide mitoPPS matrix, its identity check against the
  definitional form; the arm-set check.
- 705–988: the canonical-value check of the arms; the content and z-mean instruments; the
  correlation summary against MYC, purity and leukocyte fraction; the expression-matched
  null (2,000 sets per arm in `output/derived/mito_null/`, which V09 read only for its null
  tests) and its manifest; the wide score table.
- 991–1029: the saved `scores`, `content_arms`, `zmean_arms`, `mitopps_universe`,
  `pathway_scores`, `arms`, `arm_pathways`, `coverage`, `arm_summary`, `harmonisation`,
  `null_manifest`, `rules`, `built`.
- 1033–1135: the three CSV tables, the closing messages, the sandbox.
- Rerun: `tcga_brca_mito_scores.rds` identical in what it keeps; the per-arm null files are
  no longer written.

### `R/v08_score_priming.R` (V08): removed

Its one product, `tcga_brca_priming.rds`, was read by V09 (the BH3-priming endpoints of the
Block C models, which reach no panel; V09's z-scale, below, does not use them) and by V11
(MCL1 and BCL2L1 expression for the expression-tertile BUFFER, which the frozen TCGA state
no longer carries: X34 reads the GISTIC BUFFER). `run_all.R` loses it from `R_ORDER` and
`docs/build/script_map.csv` notes the removal.

### `R/v09_interaction_models.R` (V09)

Kept: `block_c_models.rds` with `zscale`, cut to the entries of `M_a` and of every arm on
both instruments (V11 reads `M_a` and the OXPHOS-subunits arm).
- 46–77: the opening message; the constants of the endpoints, limbs, plate pooling, nulls
  and decision rule.
- 80, 85–107: the priming read; the arm and patient checks, the null-tested arm list.
- 111–125: in the analysis frame, the columns only the models used (ER, PIK3CA, PI3K,
  `MYC_amp`, `M_b`, the priming endpoints, the proliferation covariates, the factor
  conversions).
- 135–158: the M2 and M3 analysis sets, the set covariates, the plate map.
- 166–175, 182 (in the loops): `.zfix()` and the z-scaled copies of the scores (only the
  constants are saved); `M_b`'s constants.
- 182–536: the fitting machinery, the ladder, the expression-matched null (it read V07's
  null files), the paired null.
- 539–623: the decision rule and its printing; the saved `coefficients`, `null`,
  `paired_null`, `decision`, `b_null`, `plate_keep`, `set_sizes`, `spec`, `built`.
- 627–704: the four CSV tables, the closing messages, the sandbox.
- Rerun: `block_c_models.rds` identical in what it keeps (removed eight elements and
  `zscale$M_b`).

### `R/v11_build_state_variable.R` (V11)

Kept: `state_definition.rds` with `build_state`, `spec$levels` and `tcga$state` (`patient`,
`MYC`, `OX_gsva`, `OX_mitopps`, `BUFFER_gistic`: what X34's constructor reads).
- 112–113, 131–136, 145: the opening message; the contrast, direction and BUFFER constants;
  a message.
- 148, 154–174: the priming read; the patient checks.
- **Reverted:** 182–194, the argument checks inside `build_state()` (`stop()` on a wrong
  type, length or level count). The function is saved in `state_definition.rds`, so the cut
  changed a saved element (its body), which the phase does not expect, though the function
  returned the same values. Restored; the saved function is identical to phase B's.
- 218–237, 240–273: `buffer_from_expression()` (V13 no longer calls it, below) and its
  environment; the environment and free-variable checks; `DEFINITION_SOURCE` (the deparsed
  text the readers compared against: a check, cut with them).
- 281–293, 305–319: the PAM50, ER and Block C columns of the frame; the priming join; the
  missing-key stop in `.apply_z()`; the expression-tertile BUFFER; the Block C index and
  its count check; the two STATE columns per BUFFER form (X34 rebuilds the state itself).
- 324–452: the cell counts, the PAM50 and ER composition, the instrument agreement, the
  BUFFER calibration.
- 455–506: the saved `buffer_from_expression`, `definition_source`, every `spec` field but
  `levels`, every `tcga` field but `state`, the state's MCL1 and BCL2L1 expression,
  expression BUFFER and STATE columns; `no_outcome_data`, `frozen_at`.
- 509–578: the two CSV tables, the closing messages, the sandbox.
- Rerun before the revert: `state_definition.rds` identical in what it keeps except
  `build_state`. After the revert: V04 to V11 rerun with the committed helpers
  (`runner.R phaseC_v11cmp`; the interrupted whole run of the stop had run V11 with the cut
  helpers, still in place then, so its run did not count) and compared:
  `state_definition.rds` identical in what it keeps, `build_state` included (its deparsed
  body equal to phase B's), and the objects of V04 to V09 identical in what they keep.

### `R/v12_fetch_neoadjuvant_cohorts.R` (V12)

Kept: `neoadjuvant_cohorts.rds` with `cohorts`, each cohort's `expr` and `pheno` (V13 and
X39 read these two).
- 66, 73, 83–110, 114, 119–164: the opening message; the GEO base URL; the size floors of
  the seven inputs and the expected counts; the identifier-match floor; the critical genes,
  forbidden columns, the presence and size checks.
- 200–212, 273–283: in the series-matrix helpers, the line budget and its stop; the
  accession, title and characteristics checks.
- 311–346: in `.match_ids()` and `.align_pheno()`, the label, the candidate printing, the
  match score and the floor; the duplicate and alignment checks.
- 363–401: in `.read_matrix_tsv()` and `.numeric_matrix()`, the labels, the layout message,
  the layout and width stops, the numeric-column check.
- 407–441: `.assert_log2()` and its scale table; the I-SPY2 dimension check.
- 445–449, 475–476, 497–525, 533–538: messages and the cohort label arguments; the pCR
  count check; in `.pcr01()`, the unrecognised-value stop.
- 549–581, 592–613, 624–627: the BrighTNess and GSE25066 checks and messages; the GPL96
  marker and column checks; the multi-mapping count.
- 639–758: the GSE25066 forbidden-column and endpoint checks, the combined phenotype table,
  the scale table, the critical-gene and gene-set coverage (it read V07's arm sets and G1's
  Felsher set only for this).
- 762–803: in the saved object, each cohort's `scale`, `platform`, `note`, `role`; the
  saved `pheno`, `scale`, `coverage`, `join_keys`, `rules`, `built`.
- 806–862: the CSV tables, the closing messages, the sandbox.
- Rerun: `neoadjuvant_cohorts.rds` identical in what it keeps.

### `R/v13_outcome_models.R` (V13)

Kept: `h4_outcome_models.rds` with `frames`, each cohort's frame cut to the columns X39, X40
and X43 read (`cohort`, `sample_id`, `pcr`, `subtype`, `treatment`, `MYC`, `OX`,
`BUFFER_c`).
- 75–104: the opening message; the negative-control arm, interval, coverage, prediction and
  primary-cohort constants.
- 107, 111–124: the read of V11's state definition (the frames no longer carry STATE); the
  cohort and definition checks.
- 127–154: the assembly-factor set; the Felsher size check; the three-cohort gene
  intersection.
- 158–182: in `.impute()` and `.score_cohort()`, the label, messages and checks.
- 184–209: the intersection-restricted ("[int3]") sets, the set-size and GSVA-drop stops, the
  coverage table (GSVA scores each set on its own; the two pinned universe sets stay).
- 213–236: a message; the coverage table; the sample-order check.
- 250–259: in `.build()`, the assembly-factor score, the separate MCL1 and BCL2L1 z-scores,
  the expression BUFFER and STATE (through V11's two functions).
- 264–674: the "[int3]" frames; the F1 primary models, the meta-analysis, the specificity
  battery, the secondary and treatment-descriptive models, slopes, the declared directions,
  the BUFFER limbs, their printing.
- 677–705: the saved `coefficients`, `meta`, `specificity`, `secondary`, `meta_secondary`,
  `treatment_descriptive`, `slopes`, `coverage`, `declared`, `buffer_limbs`, `scores`,
  `frames_int3`, `spec_cohorts`, `spec_rules`, `built`.
- 708–769: the CSV tables, the closing messages, the sandbox.
- Rerun: `h4_outcome_models.rds` identical in what it keeps (the frames lose `OX_neg`,
  `z_MCL1`, `z_BCL2L1`, `BUFFER_bin`, `STATE`).

### `R/v16_fetch_scanb.R` (V16)

Kept: `scanb_vst.rds` and `scanb_linear.rds` (`mat`), `scanb_pheno.rds` (`pheno`,
`symbol_map`).
- 88, 95, 107–136, 151–199: the opening message; the GEO base URL; the size floors of the
  three inputs and the expected counts; the identifier floor, critical genes and coverage
  floor; the presence, size and checksum checks.
- 226–238, 295–305: in the series-matrix helpers, the line budget and its stop; the
  accession, title and characteristics checks.
- 325–391: in `.match_ids()`, `.read_matrix_tsv()` and `.numeric_matrix()`, the labels, the
  candidate printing and match score, the layout message, the layout and width stops, the
  numeric-column check.
- 400–486: messages; the sample-count and forbidden-column checks; the needed-column check;
  the PAM50 count.
- 492–508: the case token and the duplicate-case branch, which no case takes (no duplicate
  token among the 3,207).
- 513–552: messages and the shape, range and NA checks of the count matrix.
- 561–576: the unusable-symbol and duplicate-symbol branches, which no row takes (none of
  the 19,644 rows has an unusable or repeated symbol), and the renaming they fed.
- 582–600: the rounding statistics and their stops.
- 611–652: messages; the duplicate-sample check; the unmatched-sample branch, which no column
  takes (all 3,207 match); the alignment check.
- 657–665, 670–788: the size factors; the scale and range checks; the critical-gene and
  mtDNA coverage; the set-size, set-presence and MitoCarta column checks.
- 810–827: in `.build_symbol_map()`, the status vector and the report.
- 832–952: the symbol report, the set coverage before and after harmonisation and the
  coverage-floor warning, the PAM50 complete cases, the provenance list and the fence
  checks.
- 954–975: the saved `scale`, `consumer`, `pheno` and `prov` of both matrices; the saved
  `prov`, `coverage`, `critical`, `size_factors`, `mt_found`, `symbol_report`.
- 977–1036: the CSV tables, the closing messages, the sandbox.
- Rerun: the three objects identical in what they keep (`pheno` loses `case_token`).

### `R/x01_load_and_assert.R` (X01)

Kept: `frames.rds` with `frames`.
- 36–61: the opening message and the presence checks of the inputs.
- 63–66, 68–131: the reads used only by checks (V06's estimators, both matrices, G1, the
  SCAN-B linear matrix) and the checks: the snapshot's identity, scale, gene and sample
  counts, the anchor values against V07's arm summary.
- 134–176: the patient and sample checks, the anchor table.
- 182–211: in `.harmonise_pam50()`, the label and the unknown-level check.
- 224–253: the frame checks and their messages.
- 256–268: the saved `anchor`, `cohorts`, `provenance`, `built`.
- 271–310: the CSV table, the closing messages, the sandbox.
- Rerun: `frames.rds` identical in what it keeps.

### `R/x02_score_cohorts.R` (X02)

Kept: `scanb_scores.rds` (`gsva_arms`, `gsva_cov`, `gsva_new`, `mitopps_arms`,
`M_b_variants`), `new_set_scores.rds` (`tcga_gsva_new`, `tcga_M_b_variants`),
`set_definitions.rds` (`myc_sets`, `arm_sets`, `cov_sets`; X41, on the METABRIC route,
reads `myc_sets` and `arm_sets`).
- 46, 55–68: the opening message; the mtDNA and expected-count constants; the reads used
  only by checks (the TCGA linear matrix, V06's estimators, the SCAN-B phenotype).
- 71–97, 107–132: the scale and MitoCarta checks, the stripped CollecTRI set; messages; the
  set-count stop.
- 134–135: Hallmark MYC V1, E2F and G2M read from `data/msigdb_hallmark_human.gmt` instead
  of `msigdbr()` (phase C's replacement).
- 142–263: the size checks of the Felsher, MitoCarta and proliferation references; the
  identity checks of the stripped Felsher and CollecTRI sets against G1; the CDC row check.
- 287–349: printing; the TANG names and `huge` flag; messages.
- 394–408: in `.build_symbol_map()`, the status vector, the reachable count and the
  report.
- 418–446: `.check_symbol_map()`.
- 458–496: the `likelihood` column of the network; in `.ulm()`, `.ulm_variants()` and
  `.gsva_batch()`, the labels, messages and the dropped-set check.
- 509–569: messages; the symbol-map calls and the agreement with V16's map; the OXPHOS
  coverage check; the positivity stop.
- 583–615: the canonical-value check and the content and z-mean instruments.
- 625–676: the SCAN-B `log2(MYC)`; the TCGA linear matrix; the symbol-map call; the TCGA
  `log2(MYC)`; the M-b agreement with V06's.
- 678–815: the coverage table and its warning; the saved `content_arms`, `zmean_arms`,
  `mitopps_universe`, `log2MYC`, `symbol_map`, `symbol_report`, `scale`, `built`;
  `tcga_log2MYC`, `tcga_symbol_map`, `note`, `built`; `myc_panel`, `myc_base`,
  `collectri_sets`, `strip_refs`, `cdc_sets`, `cdc_table`, `tang_sets`, `tang_table`,
  `family_labels`, `bcl2_family`, `coverage`, `floors`, `rules`, `built`.
- 817: the closing messages and the sandbox.
- Rerun: the three objects identical in what they keep.

### `R/x34_quadrant_configuration.R` (X34)

Kept: `e34_quadrant_configuration.rds` with `groups` (the m1 and m3 fits of all tumours:
X46 and ED6d read these) and `analysis_frames`.
- What goes: the opening message and the CSV path; the declaration checks of the gene sets
  and signs; the verdict constants; the frozen-constructor checks against its recorded
  source and its stored levels (V11 no longer saves either); the new-set read and the
  agreement of the frozen MYC and OXPHOS scores with this repo's; the resolved-symbol
  checks; the memory release; the sample-count checks; in `.build_quadrant()`, the stored
  STATE argument and the Q3/Q4 assertion record built from it (an assertion log, below),
  the instrument-agreement stop; the `raw_` copies of every readout in the frames; the
  SCAN-B purity check; the model labels; the per-subtype m2 fits (no panel reads them);
  the contrasts, the cell reading (`.read_cell()`) and the fit table; the verdict, the
  readout summary and their printing; the saved `verdict`, `reading`, `reading_rule`,
  `verdict_cells`, `readout_summary`, `contrasts`, `fits`, `quadrant`, `counts`, `spec`,
  `built`; the CSV, the closing messages, the sandbox.
- Lines removed or replaced: 112–113, 116–125, 135, 142, 147, 160–185, 187–191, 194–202,
  206, 211–212, 221–224, 227–231, 235–245, 250–254, 265–267, 273, 282, 284, 288–291,
  296–298, 300, 303, 309–316, 326–336, 338–339, 341, 346–349, 351–362, 370–408, 412, 423,
  425, 438, 444, 446, 448–461, 465, 468, 470–472, 517–528, 530, 537–541, 551–561, 571–580,
  586–815, 818–822, 824–830, 833–890, 893–951.
- Rerun: `e34_quadrant_configuration.rds` identical in what it keeps (`groups`: 480 of
  1,680 rows, the m2 rows gone).

### `R/x39_prepare_and_gate.R` (X39)

Kept: `e39_prepare_and_gate.rds` with `frame`, `prolif` and `gate` (X40, X43 and X48 read
these; `gate` cut to its MYC-versus-proliferation row per cohort, which X48 reads).
- What goes: the opening message and the gate CSV; the DRFS, ER-count, recovery and band
  constants and `.band()`; `.stop_if()` and every check; the DRFS event and time columns
  (no reader); the ER counts and the HER2 drop count; in `.impute()` and
  `.score_prolif()`, the label, the unused phenotype read and the gene count; the OXPHOS
  audit; the gate's other two pairs and its `band` column; the printing; the saved
  `set_sizes`, `er_counts`, `er_declared`, `subtype_470`, `her2_dropped`, `recovery`,
  `ox_audit`, `gate_bands`, `spec`, `built`; the closing messages, the sandbox.
- Lines removed or replaced: 59–61, 70, 85–101, 104, 109–114, 117–127, 131, 136–141,
  146–149, 152–160, 164–201, 206–207, 211–223, 228–255, 259–280, 285, 289–290, 298, 300,
  305–309, 311–316, 327–330, 332–333, 345–365, 369, 372–374, 379–395, 397, 400–404, 406–441,
  443–474.
- Rerun: `e39_prepare_and_gate.rds` identical in what it keeps (the frame also loses the
  five columns V13 no longer writes; `gate`: 3 of 9 rows).

### `R/x40_ladder.R` (X40)

Kept: `e40_ladder.rds` with `pcr` and `meta`, cut to rungs m0 and m1 and the columns X45
reads.
- What goes: the opening message; the DRFS, ER and partition constants; the survival
  attach; the input checks; the spine audit's OX row, `n` and `action`; the VIF caveat,
  `.vif_ox()` and `.vif_measure()`; in `.tidy_ox()`, the endpoint and set labels, P and
  the VIF and term columns; rungs m2 and m3; in `.meta()`, the single-cohort branch (three
  cohorts always) and the P, Q and tau-squared columns; the sign and summary columns; the
  DRFS ladder, the proportional-hazards checks, RMST, the ER-stratified fits, the ESR1
  cost, the discordant tumours, the sign pair, the reading table, their printing; the
  six CSV tables; the saved `audit`, `partition_tab`, `drfs`, `ph`, `ph_ox_fails`,
  `rmst_note`, `er_stratified`, `esr1_cost`, `discordant`, `er_pos_words`, `sign_pair`,
  `reading_table`, `rungs`, `spec`, `built`; the closing messages, the sandbox.
- Lines removed or replaced: 55, 58–59, 77–79, 83–90, 95–97, 106, 115–125, 138–140, 142–143,
  145–184, 198–213, 215, 217, 220–221, 223, 226–230, 238–245, 251, 253, 255–257, 263, 273,
  277–296, 301–305, 308–552, 555–556, 558–625, 627–663.
- Rerun: `e40_ladder.rds` identical in what it keeps (`pcr`: 6 of 12 rows, `meta`: 2 of 4).

### `R/x43_retrieve_proliferation_coefficient.R` (X43)

Kept: `e43_proliferation_coefficient.rds` with `fits`, `prolif_focused` and `meta` (X44
reads the fits; X45 the table and the pooled proliferation row).
- What goes: the opening message; the reproduction constants and `.pr()`; the E40 read and
  every check; the METABRIC "ER-neg (ER.Expr)" stratum (no panel draws it); the audit's
  `n` and `action`; the dropped-level record (the levels are still dropped); the VIF
  vectors, `car::vif()` and the warning catcher (the fits are made bare: the catcher only
  muffled and counted warnings); in `.coef_matrix()`, the family label, the statistic, P
  and the interval flag; the model information's omitted terms and term list; in the
  proliferation table, the standard errors, P, the flags, the VIFs, the effects and the
  scale label; the pooled OX row; in `.meta()`, the single-cohort branch and the P, Q and
  tau-squared columns; the sign and summary columns; the reproduction check against E40;
  the printing; the saved `coefficient_matrix`, `vif_vectors`, `fit_digests`,
  `reproduction_check`, `audit`, `model_info`, `dropped_levels`, `other_warnings`,
  `vif_no_intercept_warnings`, `reading_rule`, `frames_used`, `spec`, `built`; the closing
  messages, the sandbox.
- Lines removed or replaced: 76–78, 81, 101, 105–106, 108–112, 118, 120–121, 123, 127–132,
  139–140, 147–148, 159–161, 170–184, 187, 189–190, 197, 203–208, 213–214, 219–221, 236–251,
  254, 258–260, 262–263, 267–284, 290, 296, 299–300, 302–304, 306–308, 314, 323–325, 328,
  330–331, 339–409, 411, 413–483, 487–494, 500, 502, 504–506, 510, 514–520, 523–630,
  633–636, 638, 640–736, 738–782.
- Rerun: `e43_proliferation_coefficient.rds` identical in what it keeps (the fits' stored
  data lose the frame columns cut upstream; `prolif_focused`: 7 of 8 rows).

### `R/x44_contrast_test.R` (X44)

Kept: `e44_contrast_test.rds` with `pcr`, `metabric` and `meta`, cut to the columns X45
reads.
- What goes: the opening message; the expected fit count and `.pr()`; the fit checks; the
  "ER-neg (ER.Expr)" set (X43 no longer fits it); in `.linear_contrast()`, the component
  coefficients, their covariance and correlation, the naive SE and its ratio, the flags, z,
  P, the component intervals and their gap; the join of the model information (`n`,
  `events`); the scale check, the component check against E43, the preconditions; in
  `.meta()`, the single-cohort branch and the P, Q and tau-squared columns; the sign and
  summary columns; the difference of pooled estimates; the printing; the saved
  `contrasts`, `component_check`, `preconditions`, `scale_check`, `reading_rule`,
  `diff_of_pooled_forbidden`, `spec`, `built`; the closing messages, the sandbox.
- Lines removed or replaced: 92–94, 107, 113, 115–125, 127–131, 133–162, 175–176, 178–179,
  182–201, 207, 216–277, 280–287, 290–345, 349–356, 362, 364, 366–368, 372–446, 449,
  452–556, 558–576.
- Rerun: `e44_contrast_test.rds` identical in what it keeps (`metabric`: 4 of 5 rows).

### `R/x45_fig4_human_panels.R` (X45)

Kept: `e45_fig4_human_panels.rds` with `plot_frame`, `contrast_column`, `rows` (what
`scripts/fig4ij.R` draws).
- What goes: the patchwork attach; the opening message; the E41 read; the figure paths and
  the drawing constants; the forbidden METABRIC row; `.pr()`, `.stop_if()` and
  `.assert()` with every check and its record (an assertion log, below); the reads of
  E39's gate and E41's correlations; the bracket check; the exposure correlations; the
  legend draft; the script's own drawing of the two forests (PNG and PDF, never a panel
  output: fig4ij draws the panel); the four CSV tables; the saved `exposure_rho`,
  `bracket_check`, `assertions`, `legend_draft`, `figure_files`, `spec`, `built`; the
  closing messages, the sandbox.
- Lines removed or replaced: 86, 89–93, 95, 102–107, 125, 129–132, 138–158, 160–162,
  173–194, 196, 199–206, 210–217, 220, 227–236, 253, 255–258, 271–276, 294–301, 305–312,
  330–355, 359–361, 388–461, 471–473, 480–784, 792–795, 800–851, 853–881.
- Rerun: `e45_fig4_human_panels.rds` identical in what it keeps.

### `R/x46_fig4_quadrant_heatmap.R` (X46)

Kept: `e46_fig4_quadrant_panels.rds` with `heatmap_cells` and `strip` (what ED6d reads).
- What goes: the patchwork attach; the opening message; the figure paths and drawing
  constants; the checks and their record; the E34 contrasts and agreement it re-read; the
  sign check; the script's own heatmap drawing; the saved `contrasts_e34`,
  `agreement_e34`, `sign_check`, `analysis_n`, `assertions`, `legend_draft`,
  `figure_files`, `spec`, `built`; the closing messages, the sandbox.
- Lines removed or replaced: 68, 71–73, 78–89, 97, 105–107, 123–126, 129–156, 158, 163–194,
  207–210, 218–581, 585–657, 659–660.
- Rerun: `e46_fig4_quadrant_panels.rds` identical in what it keeps.

### `R/x47_mutual_adjustment.R` (X47)

Kept: `e47_mutual_adjustment.rds` with `results`, `coefficient_matrix`, `vcov`, `frame`,
`gates$g3` and the C displays (what X48 and X49 read once their checks are cut).
- What goes: the patchwork attach; the opening message; the E10 and set-definition paths
  and the read of `data/checkpoints/machinery_and_priming.rds` (E10), which fed only the
  selection-rule check (`gates$rules`); the figure paths and labels; the checks of the
  inputs and the presence loop; the G1, G2 and G4 gates and the margins; rung m0 (no reader
  looks it up: 816 fits become 544); in `.score()`, the variance check; the VIF table and
  `car::vif()`; the fit digests and the stored S6 fits; P and t in the coefficient matrix;
  `n`, P and the MYC-to-OX ratio in `results`; the stored bootstrap replicates and, in
  the section 9 table, `n`, the seed, the bootstrap SE and the steeper flag; the verdict,
  labels, primary cells, ladder, ratio, D1 and D2 tables and their printing; the A and B
  displays and the script's own drawing; the CSV tables; the saved `verdict`, `labels`,
  `primary_cells`, `ladder`, `ratio`, `d1_leakage`, `d2_rungs`, `bcl2l1_bbc3`,
  `steeper_licensed`, `boot_replicates`, `vif`, `fit_digests`, `legend_draft`,
  `assertions`, `figure_files`, `spec`, `fits_S6`, `built`, and the gates and displays not
  named above; the closing messages, the sandbox.
- Lines removed or replaced: 76, 79–82, 85, 88, 91–95, 112–114, 130–137, 142, 144–146, 152,
  156, 160–174, 180, 188, 190–193, 199, 201, 204–296, 300–301, 304–305, 311, 315–317,
  331–351, 354, 356, 376–386, 409–438, 459–462, 464–475, 490, 493–502, 506–508, 518–519,
  522–527, 530–551, 556, 558, 563–564, 569–681, 684, 702–705, 715, 718, 721–723, 726–919,
  935–1064, 1067–1073, 1076–1079, 1081–1086, 1089–1090, 1092–1134, 1136–1176.
- Rerun: `e47_mutual_adjustment.rds` identical in what it keeps (`results`: 544 of 816
  rows, `coefficient_matrix`: 4,624 of 5,440, the m0 entries of `vcov` gone).

### `R/x48_separation_and_fig4g.R` (X48)

Kept: `e48_separation_and_fig4g.rds` with `coefficients`, `c3` (its m3 rows) and the
displays `ed_a`, `ed_a_e39`, `ed_b_coefficients`, `ed_b_difference`.
- What goes: the patchwork attach; the opening message; the figure paths, labels and
  drawing constants; `.stop_if()`, `.assert()` and every check with its record; the
  digest gate (`.ga2()`) against E47's fit digests; the C1 TP53 fits and the read of
  V03's covariate table that fed them; the C4 fits without purity and leukocyte fraction;
  the m1 rows of C3 (they reproduced E47's section 9) and its seed, bootstrap SE and
  steeper columns; the stored m3 bootstrap replicates; the labels, primary cells,
  agreement, nine-gene tally, nesting, part B, part C2 and sensitivity tables; the
  layouts 1 to 3, the ED c, d and S1 displays and the script's own drawing; the CSV
  tables; every other saved element; the closing messages, the sandbox.
- Lines removed or replaced: 81, 84–87, 90, 92–93, 96–106, 117, 129–130, 137, 140–142, 146,
  159–162, 164–176, 183–192, 197–201, 203, 205–207, 209–212, 216–244, 254–256, 260, 284–294,
  297, 308, 327–363, 375–380, 387, 390–539, 544–568, 570–620, 623–638, 640–669, 672–717,
  724, 729, 737–741, 751–752, 754–768, 771, 775–776, 780–795, 809–1437, 1443–1446,
  1457–1505, 1512–1518, 1549–1890, 1893–1897, 1899–1907, 1909–1925, 1927–2022, 2024–2036.
- Rerun: `e48_separation_and_fig4g.rds` identical in what it keeps (`c3`: 4 of 8 rows).

### `R/x41_metabric_ladder.R` (X41): not cut

X41 runs only on the METABRIC route (controlled access); in this build it is skipped and its
output is seeded from `data/checkpoints/`. A cut there cannot be rerun or compared, so
under the hard stop it is left as transplanted, and so are the inputs it reads: V04's
stripped Felsher set, X02's `myc_sets`, `arm_sets` and `cov_sets`, V16's symbol map.

### `R/x49_signature_and_fig4g.R` (X49)

Kept: `e49_signature_and_fig4g.rds` with `all_readouts_m3`, `raw_correlations` and `fig1i`
(what 4f, 4g and ED6c read).
- What goes: the patchwork attach; the opening message; the figure paths, labels and
  drawing constants; `.stop_if()`, `.assert()` and every check with its record; the digest
  gate (`.ga1()`) against E47's fit digests; the expression percentiles and the memory
  releases in `.log2_genes()`; the stored effector coefficient matrix, covariance
  matrices, VIFs (`car::vif()`), digests and fits; the placement rule, the binding code,
  the gates A3, B1, B2 and C1; the displays and the script's own drawing; the CSV tables;
  every other saved element; the closing messages, the sandbox.
- Lines removed or replaced: 86, 89–92, 98–115, 122, 128–131, 139–140, 154–157, 164–178,
  180–208, 210–214, 217, 219–228, 234, 242–247, 250–256, 260, 264–310, 314, 335–344, 373,
  378, 384–442, 446–468, 473, 475–477, 484–501, 506–509, 511, 514–519, 526–531, 535–548,
  556–570, 578–583, 589, 600–610, 622–645, 649–651, 654–655, 663–669, 677–687, 699, 712–725,
  742–745, 747–749, 768–1927, 1930–1932, 1934–1943, 1945–1946, 1948–2016, 2018–2049.
- Rerun: `e49_signature_and_fig4g.rds` identical in what it keeps.

### `R/m01_load_data.R` (M01)

Kept: `count_matrix.rds`, `coldata.rds`, `dds_int.rds`.
- 38–167: the gene-set list (MitoCarta pathways from `data/mitocarta_pathways.csv`, the MYC
  signatures mapped through the ortholog table, which this script would also have fetched
  from biomaRt into `data/` had it been absent, the Felsher signature, the apoptosis sets,
  the Hallmark sets from `msigdbr()`), its messages and `gene_sets_list.rds`: M37 and M44
  read it only for analyses no panel reaches (below).
- Rerun: the three objects identical.

### `R/m03_deseq_results_qc.R` (M03)

Kept: `interaction_results.rds` with the five unshrunken results (`*_raw`).
- 20–49: the QC folder; the coefficient printing.
- 88–248: the ashr-shrunken results (`lfcShrink()`, phase C's named cut); the group model
  (`~ group`) and its raw and shrunken results; the MA plots; the summary table and its
  CSV.
- 251–252: `dds_int_run.rds`, which M02a overwrites before anything reads it, and
  `dds_group_run.rds`.
- 257–273: the five `*_shrunk` elements; `group_results`.
- 276–551: `group_results.rds`; the extended QC (dispersion, Cook's distance, p-value
  histograms, independent-filtering and timepoint LFC comparisons) and its objects
  `extended_qc_summary.rds` and `lfc_comparison_timepoint.rds`; the closing messages.
- Rerun: `interaction_results.rds` identical in what it keeps.

### `R/m02a_deseq_interaction_model.R` (M02a)

Kept: `dds_int_run.rds`; `combined_df_annotated.rds` with `gene` and `mgi_symbol` (M32,
M42, M44, M48 and M55 read only these two columns).
- 18–20, 24–40: the other three raw contrasts, their ashr-shrunken versions and the four
  thresholded tests (the 6-week shrunken result stays: its row names are the table's
  genes).
- 43–61, 63–77: the fold-change, baseMean and P columns and the ten threshold, statistic
  and SE columns; the unshrunken table.
- 80–81, 85: its symbol join and `combined_df_annotated_raw.rds` (no reader).
- Rerun: `combined_df_annotated.rds` identical in what it keeps (and `dds_int_run.rds`
  identical).

### `R/m03a_lfc_classification.R` (M03a): removed

It added classification columns to `combined_df_annotated.rds` (no row changes) and wrote two
count tables; nothing reads either. `run_all.R` loses it from `R_ORDER` and
`docs/build/script_map.csv` notes the removal.

### `R/m08_mitoPPS_analysis.R` (M08)

Kept: `mitopps_scores.rds` with `mitopps_scores`, `mitopps_pairwise`, `gene_to_pathway`,
`pathway_levels`, `pathway_tier1_map`, `mtdna_genes_separated`, `mtdna_pathway_name`.
- What goes: the figure folders and checks of the inputs; the pathway count; the branch for
  a MitoCarta sheet without a hierarchy column, which the shipped sheet has, and the empty
  branch for no mtDNA genes (both bodies that run are kept, unindented); the record of the
  pathways the mtDNA split touched; messages; the raw-score annotation, group means,
  ANOVAs and raw pairwise tests; the PCA, heatmaps, dot plots and scatter plots; the
  summary CSVs; the saved `raw_pathway_scores`, `raw_group_means`, `mitopps_group_means`,
  `raw_anova`, `mitopps_anova`, `raw_pairwise`, `pca_raw`, `pca_mitopps`, `n_pathways`,
  `n_mitocarta_genes_found`, `apoptosis_pro_genes`, `apoptosis_anti_genes`,
  `analysis_date`, `description`.
- Lines removed or replaced: 60–61, 66–73, 110, 114–120, 139–142, 152–175, 208, 215–269,
  297, 327–334, 358–371, 398, 400–402, 420, 430, 452, 460, 481–484, 504, 511–583, 611–615,
  624–1188, 1191–1207, 1209–1233, 1238–1261.
- Rerun: `mitopps_scores.rds` identical in what it keeps.

### `R/m15_gsva_scoring.R` (M15)

Kept: `gsva_scores.rds` with `scores`, `set_meta`, `sample_meta`, `expr_mat`, `pathways`.
- 59–62, 82, 92–100, 112, 127–129: the GMT-count and duplicate checks; the symbol-collapse
  counts and messages.
- 144–162: the branch for a GSVA without `gsvaParam()`, which the locked GSVA has (the
  `gsvaParam()` body is kept, unindented).
- 167–168, 181–192: a message; the saved `n_sets_scored`, `n_symbols_collapsed`,
  `input_scale`.
- 195–236: the closing message, the sandbox.
- Rerun: `gsva_scores.rds` identical in what it keeps.

### `R/m20_fgsea_percategory.R` (M20)

Kept: `fgsea_percategory.rds` with `fgsea`, the rows of the two genotype rankings (`myc_6W`,
`myc_12W`) that ED1c draws.
- 46, 76–78: the GMT-count check; a message.
- 70–73: the timepoint and interaction rankings (each fGSEA call is seeded on its own since
  phase B, so the two kept rankings do not move).
- 101–111: Hallmark read from `data/msigdb_hallmark_mouse.gmt` instead of `msigdbr()`
  (phase C's replacement; the GMT holds each set's genes once, where `msigdbr()`'s split
  repeated a gene in nine sets, and fGSEA matches each gene once either way).
- 137–170: messages; the per-run summary; the preview plot and its folder.
- 177–222: the saved `summary`, `params`, `notes`; the closing message, the sandbox.
- Rerun: `fgsea_percategory.rds` identical in what it keeps (1,732 of 4,330 rows), the
  Hallmark rows included.

### `R/m21_ap6_permutation_null.R` (M21): removed

Its permutation null (`ap6_permutation_null.rds`) was read only by `scripts/edfig1c.R`,
which printed its z-scores for the legend; the legend quotes none of them (`docs/gate.md`,
item 2), so the read goes with ED1c's cuts, below. `run_all.R` loses it from
`R_ORDER` and `docs/build/script_map.csv` notes the removal.

### `R/m32_mito_content_proxies.R` (M32)

Kept: `mito_content_proxies.rds` with `shares` and `share_stats`, cut to the four modules
Fig. 1d draws and the gate quotes (mass markers without chaperones, nuclear MitoCarta,
nuclear OXPHOS, biogenesis), and `share_stats` to the mtDNA-excluded denominator the panel
reads.
- What goes: the reads of the out-of-map checkpoints `attenuation_decomposition.rds`,
  `biogenesis_discrimination.rds` and `reframe_supp3.rds` (reconciliation tables only); the
  other 27 modules of the roster and the three mass-marker arms and the 12-gene set with
  chaperones; the `share_all` statistics; the group means, per-gene mass markers, mass
  coherence, mtDNA machinery, leave-one-out sensitivity, rebuilt total, mt dominance,
  reconciliation and verdict; the figures; messages and checks; the saved `panels`,
  `mass_roster`, `share_group_means`, `mass_per_gene`, `mass_coherence`,
  `mtdna_machinery_genes`, `mtdna_core_vs_compartment`, `qc`, `loo_sensitivity`,
  `total_mito_rebuilt`, `mt_dominance`, `reconciliation`, `verdict`, `notes`; the closing
  messages, the sandbox.
- Lines removed or replaced: 132–133, 136, 156–160, 170–172, 178–179, 212, 235, 237–238,
  240–244, 246–273, 276, 282–286, 291–293, 321–348, 378, 412–847, 852–934, 936–1008.
- Rerun: `mito_content_proxies.rds` identical in what it keeps (`shares`: 96 of 768 rows,
  `share_stats`: 4 of 64).

### `R/m37_pathway_loading_and_technical_resolution.R` (M37)

Kept: `pathway_loading.rds` with `mito_classification` (ED2c reads its `set` and `class3`).
- What goes: the read of the out-of-map checkpoint `myc_mito_centrality.rds`, whose `$panel`
  only reordered the samples into the order they already have (its 24 mice equal the GSVA
  score columns, the expression columns and the sample table, in order: checked), and the
  three reorders; the read of `mtdna_axis_and_coupling_null.rds` (`$panel_share`) and the
  technical second lens built from it (the endothelial and dissociation-stress anchors, the
  residuals on them, its PC1, `lambda_tech` and `r2_removed_by_tech`), which the
  classification never carried; `abs_load`; messages and checks; the dimensionality,
  gene-axis, batch-identifiability, overcorrection, loading, enrichment, library-coverage
  and gate analyses (and the read of `gene_sets_list.rds` inside them); the figures; the
  saved elements other than `mito_classification`; the closing messages, the sandbox.
- Lines removed or replaced: 51–52, 58, 60, 66–73, 79–84, 87–90, 92–93, 120–122, 132–342,
  346–347, 351–355, 359–360, 367–399, 402–432, 465–1019, 1024–1080, 1082–1136.
- Rerun: `pathway_loading.rds` identical in what it keeps.

### `R/m40_background_vs_myc_decomposition.R` (M40)

Kept: `background_vs_myc.rds` with `ruler`.
- 63–67: the script-level `set.seed(1)` and constants: it seeded only the bootstraps and
  nulls cut below (nothing kept draws a random number).
- 74–85: the reads of the out-of-map checkpoints `attenuation_mechanism.rds` and
  `attenuation_decomposition.rds` and of the run DESeq2 object (reconciliation only).
- 94–95, 110–111: baseMean; a message.
- 139–448: the ruler summaries, the regressions, their bootstrap and permutation nulls, the
  shared and split runs.
- 450–688: the geometry and its null, the reconciliation, the state table, the artifact
  ledger; the saved elements other than `ruler`.
- 691–738: the closing messages, the sandbox.
- Rerun: `background_vs_myc.rds` identical in what it keeps.

### `R/m42_priming_arm_and_teb_substrate.R` (M42)

Kept: `priming_arm_teb.rds` with `machinery`, `priming`, `exclusions` (the p53-axis and
PUMA-input tables, whose genes M55 reads) and `axis_scores` (`sample`, which M54 reads).
- What goes: the script-level `set.seed(1)` (it seeded only the nulls and permutations cut
  below) and the gene-symbol helper it no longer calls; the other four exclusion tables
  and the retention column of the kept two; the four axes (OXPHOS level, TEB, and the
  mitoPPS OXPHOS and redox scores with the read of `mitopps_scores.rds` behind them, whose
  presence check, column check and priming ratio go too), the group column and the null
  filter; messages and
  checks; the pair and single-gene nulls, the PUMA and biogenesis TF analyses, the
  coupling null, the TEB signatures, MEC states, substrate markers, the two-ruler tables,
  the coincidence analysis, the axis permutation, the substrate magnitude, the purity
  tables; the saved elements other than the four; the closing messages, the sandbox.
- Lines removed or replaced: 55, 57–60, 69–70, 88–94, 181–183, 201, 243–353, 357–412,
  424–425, 429–439, 461–484, 515–595, 597–739, 741–772, 775–831.
- Rerun: `priming_arm_teb.rds` identical in what it keeps. (A first pass also cut the
  composition-adjusted pair fits, which no script names; ED3b's source data carries them
  through M54's `ratios`, so the source-data comparison flagged it and they were restored.)

### `R/m43_substrate_specificity_and_tradeoff.R` (M43)

Kept: `substrate_specificity_tradeoff.rds` with `comparator`, `paired_null` (its
OXPHOS-versus-proliferation row, which Fig. 1f draws) and `defs` (`arms`, `prolif_sets`,
`n_set_draws`; M54, M56 and the gate read these).
- What goes: the priority comparator; the single-set WT null and the within-WT analysis,
  with the phase B seed placed before the null (`set.seed(1)`: the seed before the paired
  null stays); the paired nulls of OXPHOS against nucleotide metabolism and the mitoribosome
  (drawn after the kept pair, so its draws do not move); the buffer, ambient and trade-off
  analyses and the trade-off permutation (with its seed); messages and checks; the saved
  elements other than the three; the closing messages, the sandbox.
- Lines removed or replaced: 48, 68, 74–75, 82–87, 103–119, 145–147, 152, 167–182, 198–210, 
  212–222, 224–226, 244–456, 458–472, 475–528.
- Rerun: `substrate_specificity_tradeoff.rds` identical in what it keeps (`paired_null`: 1 of 3 rows).

### `R/m44_collapse_module_and_ownership.R` (M44)

Kept: `collapse_module_ownership.rds` with `collapse_genes` and `defs` (the fitted global
rate and the three floors: ED1b, M55 and the gate read these).
- What goes: both script-level `set.seed(1)` (they seeded only the nulls cut below); the
  read of `gene_sets_list.rds` and the analyses on it (ownership, shortlists, WT content,
  core decomposition, leading-edge content and overlaps, the pre-specified positions, the
  collapse fGSEA, the pre-registered results, the mechanism genes and groups); messages and
  checks; the saved elements and `defs` fields other than the kept ones; the closing
  messages, the sandbox.
- Lines removed or replaced: 86–89, 93–114, 120, 122–128, 133–137, 142, 146–423, 465–468, 
  498–523, 525–766, 769–858.
- Rerun: `collapse_module_ownership.rds` identical in what it keeps.

### `R/m48_gate_model_mouse_verification.R` (M48)

Kept: `gate_model_verification.rds` with `scores`, cut to what M54 reads: `X$ox_ppd`,
`Y$PUMA`, `epi`, `imm`, `group`, `tp`, `myc`.
- What goes: the script-level `set.seed(1)` (it seeded only the permutations cut below)
  and the gene-symbol helper it no longer calls; the MitoCarta sets, the relative OXPHOS
  ruler and the other six OXPHOS-family rulers with `relify()`, the proliferation
  composite, the four MYC estimators and `strip()`, the other eight priming ratios; the
  control, separability, estimator, axis, model-form, simple-slope, gene-gate, calibration,
  endpoint, buffer, within-timepoint and power analyses, the verdict; messages and checks;
  the saved elements other than `scores`; the closing messages, the sandbox.
- Lines removed or replaced: 117, 119–139, 143–144, 152, 160, 165–170, 172–178, 183,
  187–218, 220–223, 225, 228–235, 237–242, 244–248, 251–565, 568–579, 582–651.
- Rerun: `gate_model_verification.rds` identical in what it keeps. (A first pass also cut
  `group` and `tp` from `scores`; M54 reads both, for the within-timepoint shuffle of 1i's
  permutation and for the coupling table, so they were restored and M48 rerun before M54.)

### `R/m52_orthotopic_escape_series.R` (M52)

Kept: `orthotopic_escape_series.rds` with `sample_table`, `rulers` (the mitoPPS OXPHOS
ruler on the four contrasts M57 draws) and `params$NBOOT`.
- What goes: the four transcript rulers (`ox_lvl`, `ox_rel`, `ox_mt`, `ox_den`) and the
  composites and sets behind them; the two contrasts no panel reads (Pgc1a+Bcl-xL against EV,
  NTEV against EV); every bootstrap is seeded inside `boot_diff()` since phase B, so the
  kept intervals do not move; the load control, reference table, set sizes, scoring set,
  within-series contrasts, the gate and its control, the material axes, the mitoPPS matrix,
  the escape table, the p53 panel, the twelve-gene tables, the C2 analysis and its
  diagnostic, the verdict; messages and checks; the saved elements and `params` fields
  other than the kept ones; the closing messages, the sandbox.
- Lines removed or replaced: 100–101, 109–126, 131, 133, 155–183, 199, 207–208, 211–213, 
  215–219, 233–266, 281–342, 365–368, 370–371, 395–401, 403–405, 414–554, 556–616, 619–668.
- Rerun: `orthotopic_escape_series.rds` identical in what it keeps (`rulers`: 4 of 30 rows).

### `R/m54_two_timeline_verification.R` (M54)

Kept: `two_timeline_verification.rds` with `ratios`, `ratio_line`, `arm_null`,
`coupling_interaction` and `coupling_perm` (their ox_ppd, epi-plus-immune rows: what Fig. 1i
draws and the legend quotes), `coupling_panel`, `coupling_lines`, `params` (`NSET`,
`NBIN`, `target_ratio`).
- What goes: the unadjusted 5,000-permutation run (phase C's named cut) and the unadjusted
  interaction fit; the `ox_rel` and `redox_ppd` axes; each permutation null is seeded
  inside `perm_int()` since phase B, so the kept run does not move; the identity checks,
  four-gene table, checks 1 and 2, the ratio range, residuals and band, the retention
  provenance, the arm content and mitoPPS tables, the diagonal and plane limits, the
  coupling fits, decomposition, correlations and timepoint split, the old Fig. 2I, the
  script 43 trade-off; the rebuild of M48's simple slopes (a check); messages; the saved
  elements and `params` fields other than the kept ones; the closing messages, the
  sandbox.
- Lines removed or replaced: 103–106, 108–131, 136–137, 139, 147, 150, 160–295, 298–323, 
  332–344, 391, 395–396, 404–419, 452–533, 537–552, 557–652, 657–658, 669–694, 715, 722–725, 
  755–867, 870–887, 890–932.
- Rerun: `two_timeline_verification.rds` identical in what it keeps (`coupling_interaction`:
  1 of 6 rows, `coupling_perm`: 1 of 2).

### `R/m55_departure_from_myc_fade.R` (M55)

Kept: `departure_from_myc_fade.rds` with `band`, `rosters` and `defs` (`rate`,
`band_q`, `band_q99`: Fig. 1g, 1h, ED3a, ED3c and the gate read these).
- What goes: messages and checks; the gene-level table (`genes`: kept as a working object,
  not saved); the notes and the other `defs` fields; the closing messages, the sandbox.
- Lines removed or replaced: 89–90, 97–111, 119, 128–145, 165–177, 186–187, 199–206, 
  219–220, 227–228, 232, 263–280, 282–318, 321–349.
- Rerun: `departure_from_myc_fade.rds` identical in what it keeps.

### `R/m56_window_and_chain_statistics.R` (M56)

Kept: `window_and_chain_statistics.rds` with `window_null` (Fig. 1f's carnitine-shuttle and
fatty-acid-oxidation rows).
- What goes: the control rows (phase C's named cut: the null of the three control arms)
  with the phase B seed placed before them (`set.seed(56)`; the seed before the window
  null stays, so its draws do not move); the reads of M43's arm table, M42's axis scores
  and M54's tolerance; the values, tests and Welch comparison; messages and checks; the
  saved elements other than `window_null`; the closing messages, the sandbox.
- Lines removed or replaced: 74–80, 82, 84–87, 93–100, 106, 141–164, 173–233, 235–319, 
  322–343.
- Rerun: `window_and_chain_statistics.rds` identical in what it keeps.

### `R/m57_section3_panel_readout.R` (M57)

Kept: `orthotopic_section3_panels.rds` with `per_animal` (`animal_id`, `arm`,
`Ppargc1a_cpm`) and `summary_numbers` (`route`, `arm`, `control` and the mitoPPS
contrast: what Fig. 3i's source data are built from); `57_fig3g_ppargc1a_prism.csv` (the
values Fig. 3g right reads).
- What goes: the script-level `set.seed(1)` (it seeded only the bootstraps cut below) and
  the gene-symbol helper it no longer calls; the DESeq2 normalisation, the MitoCarta sets,
  the OXPHOS rulers, the mitochondrial share and the log-scale gene values; M52's mitoPPS
  matrix, escape table, p53 panel and C2 diagnostic (M52 no longer saves them) and the
  columns they filled; the plate, series and other gene columns of `per_animal` and its
  within-arm z-scores; the transcript-ruler, share and Bbc3 columns of `summary_numbers`;
  in `pick()`, the gene-table branch and the missing-row return (every looked-up row is
  there); the per-animal long CSV and the three other CSVs; the rebuild and manifest
  checks, the construct, outlier, Bbc3, composition and Myc analyses, the drawings; the
  check inside `cpm_of()`; the saved elements other than the two; the closing messages,
  the sandbox. The output folder's creation stays where it was (the slicer, which follows
  names, would have cut it).
- Lines removed or replaced: 102, 104–107, 117–122, 125, 127–139, 144, 146, 154, 158, 
  161–239, 250, 252, 256–257, 259–270, 273, 276–278, 284, 290–313, 316–317, 326, 328, 
  335–339, 342–347, 351–462, 467–718, 720–920, 924–1123.
- Rerun: `orthotopic_section3_panels.rds` identical in what it keeps; `57_fig3g_ppargc1a_prism.csv` identical.

### `R/m58_orthotopic_tf_activity.R` (M58)

Kept: `orthotopic_tf_activity.rds` with `sample_table`, `genes` (`spec`, `module_order`,
`readout`, `set_test`) and `heatmap` (`genes`, `sig`): what ED5d and the gate read.
- What goes: the script-level `set.seed(42)` (the set test seeds itself before each
  fGSEA call; nothing before it draws a random number); the transcription-factor activity
  (the CollecTRI mouse network from `data/external/collectri_mouse/`, the UniProt name
  table `data/collectri_mouse/uniprot_accessions_2026-11-07.tsv`, the ULM fits, their
  panel and the Twist1 look); the construct, composition and per-animal CPM tables; the
  module sources and summary; messages and checks; the saved `params`, `genes_fitted`,
  `genes_into_ulm`, `de`, `constructs`, `network`, `ulm`, `panel`, `twist1`,
  `composition`, `versions`, `notes` and the other `genes` and `heatmap` fields; the
  closing messages, the sandbox.
- Lines removed or replaced: 123, 128–129, 133–138, 141–146, 165–167, 169–184, 193, 198, 
  200–221, 229, 262–448, 467–480, 492, 505–545, 560, 583–589, 592–596, 598–620, 623–701.
- Rerun: `orthotopic_tf_activity.rds` identical in what it keeps.

### The mouse panel scripts (`scripts/`)

Each keeps the statements its panel PDF (drawn by `save_panel()` and copied to `output/panels/`)
and its `source_data/` file need. `scripts/fig3g_right.R` (two lines) has nothing to cut. Per
script, what goes besides the sandbox, and the lines removed or replaced:
- `scripts/fig1b_ii.R`: the gene-id, group, axis-top and label-room checks; the group means
  used only by a check; the legend printing. Lines: 51, 57, 71–73, 85, 99, 117, 143–161.
- `scripts/fig1d.R`: the frame, facet, tick and height checks; the ruler-row check; the
  legend printing. Lines: 73–101, 119, 126, 164, 195, 202–225.
- `scripts/fig1e.R`: the match check; the named-row flag; the legend printing and the ED2
  row check. Lines: 59, 63–66, 113–129.
- `scripts/fig1f.R`: the match checks (the matches stay; the column cuts leave the
  assignments), the consistency checks against M54, M56 and M43, the label and lead checks;
  the priority rows drawn nowhere; the legend printing. Lines: 82, 92, 102, 105–106,
  110–112, 115, 121–122, 126, 131, 148–157, 189, 206, 225, 259–280.
- `scripts/fig1g.R`: the group, family and role checks; the per-gene group lookup used only
  by the legend; the legend printing. Lines: 51, 55, 59, 74–79, 119–120.
- `scripts/fig1h.R`: the row and band checks; the beyond-scale list; the legend printing.
  Lines: 44–48, 56–57, 104–122.
- `scripts/fig1i.R`: M54's coupling fits and the slopes read from them (legend only); the R2
  and range checks; the legend printing. Lines: 39–45, 47–54, 58, 68, 108–114.
- `scripts/edfig1a.R`: the network check; the interaction lookup (the 6W and 12W ones stay;
  column cut); the legend printing. Lines: 37, 43–44, 78–98.
- `scripts/edfig1b.R`: the ranking and rate checks; the hidden-point count; the free-fit
  comparison and the legend printing. Lines: 37–38, 44, 48, 76–95.
- `scripts/edfig1c.R`: the column and programme checks; the legend numbers (the age
  agreement, the medians and M21's AP6 z-scores, printed only). Lines: 40, 78–79, 112–163.
- `scripts/edfig2b.R`: the provenance and category checks; the read of M37's classification
  for the legend; the legend printing (with the read of `gsva_scores.rds$n_sets_scored`).
  Lines: 35–36, 52–55, 63, 68, 97–114.
- `scripts/edfig2c.R`: the sample, point, gap, width, loading and label checks; M37's PCA
  variance for comparison; an unused axis limit; the separation P-values and the printing of
  the named sets. Lines: 42, 59–68, 74, 79–81, 115, 132, 141, 168–170, 188–195, 204–208.
- `scripts/edfig2d.R`: the read of M40's regressions and the slope and R2 check against
  them; the row checks; the legend printing. Lines: 30, 32, 35–38, 46, 79–95.
- `scripts/edfig2e.R`: the row and correlation checks; the legend printing. Lines: 28, 54,
  68–82.
- `scripts/edfig2f.R`: the row, consistency, count, anchor and width checks; the legend
  printing. Lines: 53, 63–64, 69, 80, 114, 122–140.
- `scripts/edfig2g.R`: the row, consistency, count, anchor and width checks; the legend
  printing. Lines: 47, 56, 61, 73, 107, 115–135.
- `scripts/edfig3a.R`: the omitted rows used only by the legend; the row and band checks;
  the beyond-scale list; the legend printing. Lines: 44–45, 49–52, 60–61, 93–103.
- `scripts/edfig3b.R`: M54's ratio line and the slope check against it; the target row used
  only by the legend; the legend printing. Lines: 45, 47–48, 51, 59–64, 102–111.
- `scripts/edfig3c.R`: the row and band checks; the legend printing. Lines: 47–54, 97–103.
- `scripts/fig3h_right.R`: the series labels and the reference table; the count-matrix,
  group and length checks; the control table; the DESeq2 normalised counts and their table
  (never exported); the per-arm medians, the M52 p53-panel comparison and the reminder
  (printed only); the Prism files written to `output/derived/` besides the source data.
  Lines: 68–69, 80–86, 91, 93, 106, 111, 115–124, 134–140, 143, 145, 156–169, 171–229.
- `scripts/fig3i.R`: the route check; the transcript-ruler contrast and the per-animal
  mitoPPS, ruler and mitochondrial-share tables it wrote to `output/derived/natmetab/`
  (Prism working files, not panel outputs: the source data are the values tables of record),
  and the legend printing. Lines: 73–77, 107–125, 128–155.
- `scripts/edfig5d.R`: the order, gene, frame and size checks; the legend printing. Lines:
  71–79, 98–99, 156, 163–182.
- Rerun: all 23 run; the 20 mouse panel PDFs and 24 source-data files identical to phase B
  (PDFs byte-identical once their creation dates are set aside), after one correction
  upstream (M42, above: ED3b's source data).

### The human panel scripts (`scripts/`)

Each first lost what phase C's planning trims named (only the PDF that is copied to
`output/panels/` is written; `fig4f.R` draws only ED-f's panel: Fig. 4f), then was sliced on
its PDF loop, its `file.copy()` and its `source_data/` writes. Common to all seven: the
presence loop over the packages they read back with (its body was the check), the opening
message, the script's own result object (`e5x_*.rds`) and assertion table, `.stop_if()`,
`.assert()` and every check with its record, the PNG and the second (documentation) copy of
every file and the PNG drafts of each panel, the read-back of the written files (PDF text,
fonts, boxes, colours; PNG pixels), the digests and the sandbox.
Per script, what else goes, and the lines removed or replaced:
- `scripts/fig4f.R`: the E49 assertion count and per-panel row checks; the limit rule and
  the palette checks; the layout's cell, gap, font, value, label and colour-bar assertions;
  the SVG writer and its comparisons; ED-g and ED-h re-coloured (no panel of this
  repository) and the heatmap-cells table. Lines: 127–132, 134–137, 140, 156, 158, 175–176,
  185–186, 213, 218–228, 233–235, 237–253, 258, 267–278, 283–303, 310–316, 354–375, 430,
  485–487, 493–500, 505–519, 521–524, 529–544, 548–553, 569–576, 578–589, 591–597, 606–620,
  661–913, 919–923, 926, 929–934, 937–942, 951–1409, 1415, 1417–1483. Last, after the
  stop and redone with its own rerun: `.fig_base()` reduced to the branch every call takes
  (its `dir` is always `DIR_FIGURES`; the documentation copies under `DIR_DOC_FIGURES` went
  above), and with it `DIR_DOC_FIGURES` and `FIG_DATE`, which only the other branch used.
  Lines: 141–142, 916–917 (replaced). Rerun (`runner.R phaseC_fig4f`): `fig4f.pdf` identical
  to phase B, bytes aside from its dates; `fig4f.csv` byte-identical; the drawn file keeps its
  name.
- `scripts/fig4g.R`: E51's digests and the checks against them (deciles, residual counts,
  the fit's shared design); the margin, key and fit-to-axis checks and the page-overrun
  printing; the PNG label variant and the PNG branch of `.panel()`. Lines: 65–70, 72–74,
  78–79, 81–82, 91–95, 122, 124, 131–153, 155–162, 166–169, 175–189, 212–251, 258, 279, 293,
  320, 348, 360–362, 372–378, 385–387, 411–414, 419, 421–430, 433, 493–494, 503–513,
  515–522, 527, 534–779, 781–811.
- `scripts/fig4h.R`: the frozen copy's md5 check against `data/from_validation_g2/README.md`
  (the copy itself is read, as before); the row, slot, key and page checks; the PNG branch
  of `.x_title()`. Lines: 71–76, 78–79, 83–84, 86–87, 94–113, 151–152, 155–179, 185, 189,
  214–242, 249, 263, 291, 324–325, 334–338, 368–370, 374, 422, 424–435, 448–459, 461–468,
  473, 479–714, 716–740.
- `scripts/fig4ij.R`: E45's digests and the checks against them (marks, intervals); the
  layout overlap checks and the per-panel page printing; the PNG branch of the label
  hyphenation. Lines: 91–96, 98–99, 103–104, 106–107, 116–120, 141–142, 150–153, 201–211,
  216, 230, 289–438, 440–458, 460–465, 468–481, 485–487, 497, 609–669, 671, 723, 735,
  739–742, 745–746, 750–769, 771–774, 776–780, 791–1060, 1070–1102, 1105–1129.
- `scripts/edfig6ab.R`: E48's digests; the band labels; the 6a and 6b row checks; the margin
  and width checks; the drawn-content checks (`.check_drawn()`). Lines: 71–76, 78–79, 83–84,
  86–87, 98–103, 108, 110–111, 119–120, 142, 174–194, 196–209, 215–216, 221–234, 237–251,
  258, 272, 293, 321, 346–349, 390, 398–399, 401–411, 416–418, 484–497, 499–502, 518, 589,
  592–614, 627–640, 642–647, 650–655, 661, 670–901, 907–948.
- `scripts/edfig6c.R`: E48's and E49's row and value checks and the legend numbers. Lines:
  56–61, 63–64, 69–70, 72–73, 88, 113, 126, 134, 137–155, 158–164, 168–174, 176–198,
  204–210, 247–258, 343–412, 449–454, 456–461, 464–615, 618–629, 631–654.
- `scripts/edfig6d.R`: E34's, E46's and the expression path's reproduction gates (G1, G2)
  and their records; the group-mean comparisons with E34 and E46. Lines: 62–67, 69–71,
  76–77, 79–80, 89–94, 147, 175–192, 195–208, 215, 221–223, 226–227, 234, 238, 242–248,
  257–262, 302, 311–313, 316–326, 328–335, 337–347, 355–357, 362–367, 387–405, 409–417,
  423–429, 466–476, 615–655, 708–713, 715–720, 723–909, 911–935.
- Rerun: all seven run; their nine panel PDFs and nine source-data files identical to
  phase B (PDFs byte-identical once their creation dates are set aside).

### Helpers (`R/helpers/`)

Cut after the per-script passes. First made just before the stop and reverted there, since
no rerun had used them (every per-script rerun above ran with the phase B helpers); redone
after it from the cut files of the stop (`output/step5/unverified_at_stop/`), read again as
proposals, with one change (`reconcile_gene_symbols.R`, below). The helpers had not changed
since phase B, so the line numbers are those of `d02e7f7`.
- `_style.R`: the presence check of its five packages; every top-level `stopifnot()` (type
  sizes, colour tables) and the two tint checks; inside `save_panel()`, the argument check,
  the panel checks (`check_panel()` and the natural-size refusal), the two debugging
  options (`natmetab.capture`, `natmetab.dry_run`) and its message; the other functions'
  argument checks; then every definition nothing uses any more: `NM_LINE_PRISM`, `NM_MAX_W`,
  `NM_ED_MAX_W`, `NM_MAX_H`, `nm_widths`, `FILL_ALPHA`, the construct and background colour
  tables, `seq_cols`, `scale_fill_seq()`, `check_panel()` and the three helpers only it
  called; the sandbox. Lines: 28–32, 46, 55–59, 76, 79–86, 100, 110–111, 129–131, 138–149,
  166–167, 170–175, 183, 196, 239–241, 262, 293, 300–304, 333, 372–375, 413, 450, 468, 496,
  501–555, 557–566, 568–607, 609–612, 629–631, 648, 662, 674, 701–702, 740–752, 754–756,
  759–766, 772, 779–791.
- `v00_setup_packages.R`: the package checks (`.check_packages()`, its two lists and the
  deferred-package note); the `options(stringsAsFactors = FALSE)`, a no-op under R 4.6.1;
  the per-session `sessionInfo()` record (`session_info_<date>.rds`, which nothing reads);
  the closing message; the sandbox; every constant nothing reads (the `EXPECT_*` counts, the
  Firehose paths, `DIR_PANCANATLAS`, `G1_MIN_SIGNATURE_SIZE`, `G2_ALT_RULE`, `G2_ALPHA`);
  the folders no validation script writes to (`DIR_OUTPUTS`, `DIR_TABLES`); `stringr` and
  `ggplot2` from the attached packages. Lines: 22 (replaced), 25–27, 32, 34–45, 47–48,
  55–62, 67, 87–88, 104–107, 109–110, 115, 127 (replaced), 136–137, 140–145, 150, 153–157,
  159–160, 162–163, 192–197, 207, 214–221, 223, 228–243.
- `x00_setup_packages.R`: the package checks (`.check_packages()` and its two lists); the
  closing message; the sandbox; every constant nothing reads (`DIR_OUTPUTS`,
  `PATH_TCGA_MYC`, the `EXPECT_*` counts, the MYC set names and suffixes, `EXPECT_TANG`,
  `EXPECT_ANCHOR`, `ANCHOR_TOL`); `stringr` from the attached packages. `DIR_TABLES` stays:
  X41 writes to it. Lines: 18 (replaced), 32–33, 35–43, 45–46, 56, 67, 93 (replaced),
  105–108, 110–117, 146, 149–152, 159–165, 170–174, 191, 196–206.
- `m00_setup_packages.R`: from the attached packages, the twenty no mouse script calls and
  a duplicate `readr` (`stringr`, `forcats`, `ggstatsplot`, `pheatmap`, `RColorBrewer`,
  `gridExtra`, `reshape2`, `ggrepel`, `msigdbr`, `apeglm`, `biomaRt`, `ComplexHeatmap`,
  `circlize`, `PoiClaClu`, `limma`, `edgeR`, `variancePartition`, `gprofiler2`,
  `singscore`, `decoupleR`). Lines: 6–9 (replaced), 12, 19–22 (replaced), 24, 26–29
  (replaced). (Attachments that no script needs but that the stop's cut kept go in phase D.)
- `mitopps.R`: `.mitopps_universe()` (no caller) and `.mitopps_query()`'s two argument
  checks. Lines: 29–40, 47–50.
- `reconcile_gene_symbols.R`: `recon_to_current()` (no caller) and, in `.recon_build()`, the
  loop that checked its three packages; the cut of the stop removed the check and left the
  loop empty, and the loop goes whole. Lines: 35–39, 94–99.
- `gene_matrix.R`: nothing.

**Checked before the rerun** (`output/step5/helpers_c/`), since a helper's cut reaches every
script that sources it, X41 included, which cannot run here:
- Every unqualified name each script uses, resolved on the search path the phase B helper
  builds and on the one the cut helper builds, with the scripts' own attachments: four
  resolve elsewhere, each to the same object or as a column: `%>%` (decoupleR's re-export,
  then magrittr's) and `.data` (ggplot2's, then dplyr's), both the same object;
  `as.matrix` (variancePartition's S4 generic, then IRanges', both over
  `base::as.matrix`); `set_name` in M15, a column inside `dplyr` verbs.
- No script, X41 included, uses a definition the cuts remove. X41 calls `car::`, `GSVA::`
  and `survival::` qualified and attaches `survival` itself, so it does not rest on the
  namespaces x00's package check loaded; nor does any script on `patchwork` or `ggpubr`,
  which `_style.R`'s presence loop loaded (called only qualified, every `+` after the
  `wrap_plots()` that loads `patchwork`).

**Rerun:** the whole pipeline from empty with the cut helpers (`runner.R phaseC_helpers all
--fresh`): all 73 scripts exited 0; the 33 source-data files byte-identical to phase B, the
29 panel PDFs identical bytes aside from their dates, every object still written identical
(6) or identical in every element it keeps (47), none differing, none new. The one output
the helper cuts stop writing is `session_info_20261116.rds`.

### `data/`, `run_all.R`

- The seven out-of-map checkpoints leave `data/checkpoints/`, with their lines in
  `data/checksums.txt` and their rows in `data/README.md`: `reframe_supp3.rds`,
  `biogenesis_discrimination.rds`, `attenuation_decomposition.rds` (read by M32 and M40
  only for reconciliation), `myc_mito_centrality.rds` and `mtdna_axis_and_coupling_null.rds`
  (M37), `attenuation_mechanism.rds` (M40), `machinery_and_priming.rds` (X47's selection
  rule). `run_all.R` no longer seeds them.
- Four downloads leave `data/fetch_external.R`, `data/checksums.txt` and
  `data/README.md`: the Firehose GISTIC tarball (V05's sensitivity run, V03's `cnvfh_`
  columns), the PanCanAtlas arm calls and the RPPA table (V02), and the CollecTRI mouse
  network (M58's transcription-factor activity). With the last, the OmniPath organism
  10090 leaves the fetch script.
- `data/README.md`: the counts (78 lines: 46 entry points, 11 checkpoints, 21 downloads) and
  the note on caches, which the scripts no longer write.
- **Reverted:** `output/derived/docs/` cut from the folders `run_all.R` creates (nothing
  writes there). Creating it is also what creates `output/derived/`, into which the
  checkpoint route seeds `e41_metabric_ladder.rds` on a fresh clone; without it the copy
  fails and `run_all.R` stops. The step 5 runner creates the folder itself, which hid this
  from the reruns; found on reading the diff, and restored.
- Left in, under the hard stop (`data/` changes only as above), and named as questions
  below: the entry points nothing reads any more, `data/mitocarta_pathways.csv` (M01's gene-set
  list), `data/genesets_metabolic_human/gs_metabolic_human.csv` (V07's second opinion),
  `data/collectri_mouse/uniprot_accessions_2026-11-07.tsv` (M58's network names); and
  `data/checkpoints/tcga_brca_priming.rds`, the reader-check copy of V08's output, with
  the other reader-check checkpoints of the human side, which still hold every element
  their producers saved before phase C.

### The whole pipeline from empty

As a fresh clone runs it: `output/derived/`, `output/panels/` and `source_data/*.csv`
deleted, then `Rscript run_all.R` itself, not the step 5 runner, which creates
`output/derived/` on its own and so hid the `run_all.R` fault above (output:
`output/step5/logs/phaseC_final_run_all.log`). Downloads verified, `e41_metabric_ladder.rds`
seeded (checkpoint route), the 43 `R/` scripts in map order with X41 skipped, then the 30
panel scripts: every script exited 0, and `run_all.R` reported 33 of 33 source-data files
and 29 of 29 panel PDFs and exited 0. Against `output/reference_phaseB/`
(`gate/step5/compare_phase.sh phaseC_final`):
- `source_data/`: 33 of 33 byte-identical.
- Panels: 29 of 29 identical, bytes aside from their dates.
- Objects (`gate/step5/compare_subset.R`): of the 53 data files still written, 6 identical
  and 47 identical in every element they keep; none differs; nothing new. 172 data files of
  phase B (370 files of every kind) are no longer written: the outputs the cuts above
  removed.

### Assertion logs that go

Every check went, and with it every assertion log, which therefore ends empty: the logs of
X45–X49 (`tables/E45_assertions.csv` to `E49_assertions.csv`, 27, 19, 33, 175 and 192 rows,
and the `assertions` element of each result) and of the seven human panel scripts
(`tables/E50_assertions.csv`, `E52`–`E57`: 115, 36, 42, 28, 19, 23 and 75 rows, with the
result objects `e50_*.rds`, `e52_*.rds` to `e57_*.rds` the scripts wrote beside their
panels), 784 rows in all; and X34's four Q3/Q4 assertion rows (`$quadrant$asserts`). No
panel read any of them, so the CSVs go with the rows.

### Reverted so far (phase C)

- M42: the composition-adjusted pair fits; ED3b's source data carry them through M54.
- V01: the VST object's `sample_map`; V03's plate join reads it.
- M48: `group` and `tp` in `scores`; M54 reads both.
- V11: the argument checks inside `build_state()`, which is saved in `state_definition.rds`.
- `run_all.R`: `output/derived/docs/` among the folders it creates; creating it creates
  `output/derived/`, which the checkpoint route seeds into.
- At the stop, unverified: the helper cuts and the last cut in `scripts/fig4f.R`; both redone
  after it with their reruns and comparisons (above).
- Tool faults, each script cut again from its phase B text: V12, X02, fig1f, edfig1a (above).

### Questions left open (phase C)

- **The MC3 MAF read (V02).** Kept; see V02 above.
- **X41 (METABRIC).** Not cut, not even its `if (FALSE)` block (1336–1391): it cannot run
  here, so no cut could be rerun and compared. Its inputs are kept (V04's stripped Felsher
  set; X02's `myc_sets`, `arm_sets`, `cov_sets`; V16's symbol map), and
  `R/helpers/x00_setup_packages.R` keeps `DIR_TABLES`, which only X41 writes to.
- **Entry points nothing reads now**, kept under the hard stop: `data/mitocarta_pathways.csv`,
  `data/genesets_metabolic_human/gs_metabolic_human.csv`,
  `data/collectri_mouse/uniprot_accessions_2026-11-07.tsv`.
- **The human reader-check checkpoints** (`data/checkpoints/`: `tcga_brca_*`,
  `block_c_models`, `state_definition`, `g1_overlap_audit`, `h4_outcome_models`,
  `scanb_pheno`) are not seeded by `run_all.R`; they ship so a reader can check intermediate
  values. They now hold elements the code no longer writes, and `tcga_brca_priming.rds` is
  the output of V08, which is gone. Kept under the hard stop; re-export or removal is a
  step 6 choice.
- **M02a keeps one ashr shrinkage** (`myc_6W_log2FC`) only because its row names are the
  gene column of `combined_df_annotated.rds`; replacing it by the unshrunken result's
  identical row names would alter a statement, not cut it.
- **`stopifnot(file.copy(...))`** in the panel scripts is kept as written in step 3 (the copy
  is the panel's output line).
- **`docs/build/decisions.md`**, named in the step 5 prompt's reading list, does not exist.

---

## Phase D — the text

**Status: done, 2026-11-16.** The whole pipeline from empty is identical to the end of phase C,
byte for byte in every data file; `renv.lock` 333 -> 187 packages; the archive comparison
passes 29 panels and records 4 deviations, none failing (`docs/gate_step5.md`).

Two parts, then one whole run from empty compared with the end of phase C, then
`renv::snapshot()`, then the archive comparison (`docs/gate_step5.md`). The reference is
`output/reference_phaseC/` (gitignored), a copy of `output/derived/`, `output/panels/` and
`source_data/` made after the phase C commit (82, 29 and 33 files, every MD5 equal to the
originals). Line numbers are those of the phase C files (`2c553a1`).

### Package attachments nothing uses (the author's ruling, before the snapshot)

"A `library()` or `requireNamespace()` call for a package the script no longer uses is dead
code and goes before the snapshot, so that the recorded set is what the code needs." Use was
settled name by name (`output/step5/phaseD/`): each script's attach sequence (its helper's,
then its own calls) built in a fresh R session, and every name the script and the helpers it
sources use resolved on it. An attachment is used when a name resolves to an object that it
brings onto the search path (itself or a `Depends` of it) and that no remaining attachment
provides. Then every script's new sequence was resolved against its phase C sequence: each
name resolves to the same object (a function by the namespace that defines it, so the
re-exported `%>%` and `.data` count once), except `stat` in M20 and `fill` in fig4f, edfig6ab
and fig4ij, which are columns inside `dplyr` verbs. Removing `AnnotationDbi` as well would
have turned `sample` in five resampling scripts (M08, M43, M52, M54, M56) from its S4 generic
into `base::sample`; it stays.
- `m00_setup_packages.R`: a second `"here"` (after `library(here)`), `readr`, `magrittr`,
  `ggplot2`, `grid`, `ggbeeswarm`, `patchwork`; `ashr` (DESeq2's `lfcShrink(type = "ashr")`
  loads it itself, with `requireNamespace()`), `fgsea` and `GSVA` (called `fgsea::`, `GSVA::`),
  `org.Mm.eg.db` (`AnnotationDbi`, its `Depends`, is attached by name next). Lines: 5, 6
  (replaced), 7–10, 17 (replaced), 18–20.
- `v00_setup_packages.R`: `here`, `tibble`, `tidyr`, `readr`, `readxl`, `purrr`; `dplyr`
  stays. Lines: 21–22 (replaced).
- `x00_setup_packages.R`: the same and `ggplot2`; `dplyr` stays. Lines: 17–18 (replaced).
- Calls in the scripts that repeat a helper's attachment (no-ops): `library(dplyr)` in X39,
  X40, X43 to X49 and the seven human panel scripts, `library(ggplot2)` in six of these,
  `library(readxl)` and `library(splitstackshape)` in M08. Calls for a package used only with
  `::`: `library(GSVA)` in X02, X39, V06, V07 and V13; `library(survival)` in X43 (it fits
  with `survival::coxph()`). Each call went with the `suppressPackageStartupMessages()` that
  held only it. Lines: M08 59–61; X02 44; X39 54–57; X40 53–55; X43 71–74; X44 85; X45 84–86;
  X46 66–68; X47 74–76; X48 79–81; X49 84–86; V06 31–33; V07 66–68; V13 73; fig4f 126; fig4g
  61–64; fig4h 67–70; fig4ij 87–90; edfig6ab 67–70; edfig6c 52–55; edfig6d 58–61.
- Kept although no name resolves to it: `library(survival)` in X44. X44 calls `stats::vcov()`
  on the coxph fits it reads from X43's object, and without the survival namespace loaded
  there is no `vcov` method for them (its own comment said as much). X41 untouched, as in
  phase C (it cannot run here).
- Kept as used: `data.table` (V01, V02, V03, V05), `SummarizedExperiment` and `DESeq2` (V01,
  V16), `DESeq2` (fig1b_ii), `ggplot2` (`_style.R`); in the helpers, m00's `here`, `dplyr`,
  `tibble`, `tidyr`, `purrr`, `readxl`, `splitstackshape`, `DESeq2`, `IHW`, `AnnotationDbi`,
  and v00's and x00's `dplyr`.

### Comments

Every comment in the 82 files of `R/`, `R/helpers/`, `scripts/` and `run_all.R` removed, and
one opening line put in their place (`output/step5/opening_lines.tsv`): what an `R/` script
writes, what a panel script draws or writes, what a helper provides, what `run_all.R` does.
`output/step5/strip_comments.R` finds the comments with R's parser (a `#` inside a string is
untouched), drops the lines they leave empty and runs of blank lines, and writes nothing
unless every expression is identical before and after (deparsed without source references)
and no comment is left but the opening line. All 82 passed, first on copies, then in place
(each identical to its copy). The opening lines were checked against the phase C run: every
file one names is written and appears in its script's code, and each of the 53 data files
the pipeline writes is named by exactly one opening line. Not touched: `data/fetch_external.R`
(the hard stop on `data/`) and `gate/` (tooling).

### The whole pipeline from empty

As at the end of phase C: `output/derived/`, `output/panels/` and `source_data/*.csv` deleted,
then `Rscript run_all.R` (`output/step5/logs/phaseD_run_all.log`), here with `R_PROFILE_USER`
set to `output/step5/ns_profile.R`, which activates renv as the project `.Rprofile` does and,
at the exit of each R process, writes the namespaces it had loaded (for the snapshot below;
it touches nothing a script computes). Every script exited 0; `run_all.R` reported 33 of 33
source-data files and 29 of 29 panel PDFs and exited 0. Against `output/reference_phaseC/`:
- the same 82 files written, none more, none fewer;
- `source_data/`: 33 of 33 byte-identical;
- panels: 29 of 29 identical, bytes aside from their dates;
- data files: 53 of 53 byte-identical (`gate/step5/compare_strict.R`, which compares whole
  files and counts attributes; `compare_subset.R` agrees, 53 identical).

### `renv.lock`

`renv/settings.json` sets the snapshot type to "all", which records every package in the
project library: a plain `renv::snapshot()` would have kept all 333. The "implicit" type scans
the code, but it cannot see a package attached through a helper's vector
(`for (pkg in cran_packages) library(pkg, character.only = TRUE)`) or loaded by name inside
another package (`ashr`, by DESeq2's `lfcShrink()`), and would have dropped them. Recorded
instead, as the author agreed: `renv::snapshot(packages = <the set>)`, the set being every
namespace a script of the run above had loaded at its exit (138, of which 125 are not base
packages; `output/step5/phaseD/ns/`), with what the run cannot exercise: X41 on the full
route (`dplyr`, `tibble`, `readr`, `here`, `GSVA`, `car`, `survival`) and
`data/fetch_external.R`'s fetch mode (`here`, `digest`), all of which the run had loaded
anyway. renv adds their recursive dependencies.
- **333 -> 187 packages.** Every record kept is identical to its record before (version,
  source, hash); R 4.6.1 and Bioconductor 3.23 unchanged. The 146 dropped are packages that
  no process of the run loaded and no recorded package depends on, among them `msigdbr`,
  `limma`, `edgeR`, `apeglm`, `biomaRt`, `ComplexHeatmap`, `variancePartition`,
  `TCGAbiolinks`, `OmnipathR`, `ggstatsplot`, `pheatmap`, `reshape2`; the list is
  `output/step5/phaseD/renv_dropped.txt`.
- The tooling under `gate/` needs nothing outside the set (`magick`, `dplyr`, `tibble`).
- `renv::status()` now reports the 146 as installed but not recorded: the project library
  still holds them, and the snapshot type "all" counts every installed package as used. A
  later plain `renv::snapshot()` would record them again (a question below).

### The archive comparison

STEP4_RUN.md items 2 to 5 with the gate scripts, against the archive, on the outputs of the run
above: `docs/gate_step5.md` and `docs/gate_step5/`. 33 panels: pass 29, with a recorded
deviation 4 (1f, 1i, 3i left, ED1c: the phase B draws, and step 4's Prism entry in 3i left),
fail 0. Changes to the gate tooling, each leaving its step 4 behaviour as it was:
- `gate/item3_compare.R`, `item4_images.R`, `item4_finalize.R`, `item5_quoted.R`: `GATE_DIR`
  (default `docs/gate`) for what they write, and `GATE_SCRATCH` (default `output/gate`) for
  item 4's raw table; item 4's finalizer writes its step 4 readings of ED1c, 4f, 4g and ED6c
  only into `docs/gate`; item 5 reads 4f's, 4g's and ED6c's values from `source_data/` when
  the shipped code has written them, and labels them so.
- `gate/step5/compare_subset.R`: an optional tolerance (the archive reading: 1e-8, as
  `gate/compare_objects.R`), below which an element counts as equal ("equal within
  tolerance"); without it the script does what it did.
- New: `gate/step5/compare_strict.R` (the phase D comparison), `make_arch_shim.R` (the archive
  laid out as `output/derived/` is, for the element reading), `status_from_log.R` (a
  `run_all.R` run's status lines, from which `compare_objects.R` attributes writers),
  `panel_summary.R` (the per-panel lines `docs/gate_step5.md` was written from).

### Questions left open (phase D)

- **`renv/settings.json`** keeps the snapshot type "all": a plain `renv::snapshot()` would
  record the whole project library again (333), and `renv::status()` reports the project out
  of sync, and R says so at start-up, until the library is cleaned or the type changed. Left
  as it is: a choice for step 6.
- **X41** has its comments stripped (parse tree unchanged) and nothing else: its
  `library(dplyr)` (a no-op after x00) and `library(survival)` stay, as every statement of it
  did in phase C, since it cannot run here. Its packages are in the lockfile.
- **`data/fetch_external.R`** keeps its comments (the hard stop on `data/`).
