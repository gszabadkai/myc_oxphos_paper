# Step 4 — gate

Run 2026-11-15/16, one session, following `docs/consolidation/STEP4_RUN.md`. It compares what
the transplant produces with what the published panels were made from, at four levels, for the
33 code panels of `docs/panels.md`. Nothing under `R/`, `scripts/`, `data/` or `source_data/` was
edited; every run that needed a changed seed, a skipped guard or a swapped object ran in a
sandbox under `output/gate/` (gitignored), described under "How this was made".

| | |
|---|---|
| Panels | 33: pass 28, pass with a recorded deviation 4 (3i left, 4f, 4g, ED6c), fail 1 (ED1c) |
| Objects compared | 225 pairs: identical 128, equal within tolerance 62, differ 16, missing 19 (`docs/gate/objects.csv`) |
| Plotting data | 30 `source_data/` files: 19 identical and 10 equal within 1e-8 (max 1.0e-9) to the archived frames, ED1c differs (unseeded); 4f, 4g, ED6c, which the build does not write: identical in both E49 states; Prism sheets: 5 of 5 equal (`docs/gate/source_data.csv`) |
| Images | 29 exports: 28 pixel-identical at 300 dpi, ED1c 4.76% of pixels (`docs/gate/images.csv`, `docs/gate/images/`) |
| Quoted values | 65 numbers from the legends: all equal to the printed precision, regenerated and archived (`docs/gate/quoted_values.csv`) |
| Tolerance | 1f, 1i, 3i left, 4g, ED6b, ED5d: regenerated = archived exactly (0 SD); ED1c: median 1.66 SD, max 19.3 SD (`docs/gate/tolerance.csv`) |

## Panels

"Objects" names the saved objects the panel script reads and their status in
`objects.csv`; "within tolerance" there means all.equal at 1e-8 after the named time stamp is
stripped. "Plotting data" is `source_data/<panel>.csv` against the same panel script run on the
archived objects it reads (sandbox `arch_inputs`), so the archived frame goes through the same
plotting code; for Prism-drawn panels also against the Prism sheet. "Image" is the rasterised
panel PDF against the archived export. ✓ means every quoted number matches.

| panel | class | objects | plotting data | image | quoted values | tolerance | verdict | deviation and reason |
|---|---|---|---|---|---|---|---|---|
| 1b (ii) | Prism | `dds_int_run` and `interaction_results` differ only outside the drawn values (DESeq2 1.48.2 → 1.52.0 metadata and dispersion iteration counts; ashr-shrunken LFCs) | identical; Prism sheet equal to the digit (24 values, 1 decimal) | R export identical | n = 6 ✓ | — | pass | — |
| 1d | R | `mito_content_proxies` identical; `background_vs_myc` within tolerance | within 1e-8 (max 1.9e-12) | identical | 12, 1,126, 155, 314, 143, n = 6 ✓ | — | pass | — |
| 1e | R | `background_vs_myc` within tolerance | identical | identical | n = 6 ✓ | — | pass | — |
| 1f | R | `background_vs_myc`, 43, 54, 56, `mitopps_scores` within tolerance; every draw reproduced | within 1e-8 (max 2.2e-12) | identical | 143, 2,000, 2,000 ✓ | 0 SD (seeded); percentile SD ≤ 1.16 points; filled/open unchanged in all 5 runs; bracket P 0 in all runs | pass | — |
| 1g | R | `gsva_scores` identical; `departure_from_myc_fade` differs in two undrawn percentile ranks | within 1e-8 (max 3.0e-13) | identical | 24 mice ✓ | — | pass | — |
| 1h | R | `departure_from_myc_fade` as 1g | within 1e-8 (max 2.4e-10) | identical | 0.49, 8,774, P 0.05/0.01 ✓ | — | pass | — |
| 1i | R | `two_timeline_verification` within tolerance | identical | identical | +0.78, s.e. 0.25, P 0.0052, P 0.085, 5,000, n = 12 ✓ | 0 SD; permutation P SD 0.0033 | pass | — |
| ED1a | R | `interaction_results` differs only in the shrunken LFCs, not drawn | within 1e-8 (max 1.6e-11) | identical | "no comparison reached P < 0.05" ✓ | — | pass | — |
| ED1b | R | `collapse_module_ownership` within tolerance (max 2.5e-6) | within 1e-8 (max 1.0e-9) | identical | 2,648; 0.1, 0.2, 20 ✓ | — | pass | — |
| ED1c | R | `fgsea_percategory` differs: NES and P of all 4,330 rows (no seed); set sizes and leading edges identical | differs: NES max 0.19 | 4.76%: points shift, two pairs of rows swap | 866, 816, 50 ✓ | median 1.66 SD, max 19.3; 435 of 1,732 NES beyond 3 SD | **fail** | NES differ from the archived by more than 3 SD of the rerun spread for a quarter of the sets; fgsea multilevel without a seed (see "ED1c") |
| ED2b | R | `pathway_loading`, `gsva_scores` identical | identical | identical | 986 ✓ | — | pass | — |
| ED2c | R | `gsva_scores`, `pathway_loading` identical | identical | identical | 885 ✓ | — | pass | — |
| ED2d | R | `background_vs_myc` within tolerance | within 1e-8 (max 2.8e-12) | identical | 143 ✓ | — | pass | — |
| ED2e | R | `background_vs_myc` within tolerance | within 1e-8 (max 2.8e-12) | identical | 143 ✓ | — | pass | — |
| ED2f | R | `mitopps_scores`, `background_vs_myc` within tolerance | identical | identical | 143, seven ✓ | — | pass | — |
| ED2g | R | `mitopps_scores`, `background_vs_myc` within tolerance | identical | identical | 143; "no WT change reached it" ✓ | — | pass | — |
| ED3a | R | `departure_from_myc_fade` as 1g | within 1e-8 (max 2.2e-10) | identical | n = 6 ✓ | — | pass | — |
| ED3b | R | `two_timeline_verification` within tolerance | identical | identical | 0.43, 24 mice ✓ | — | pass | — |
| ED3c | R | `departure_from_myc_fade` as 1g | within 1e-8 (max 7.8e-10) | identical | n = 6 ✓ | — | pass | — |
| 3g (right) | Prism | script 57's values table identical; `orthotopic_escape_series` within tolerance | identical; archived values table identical; Prism sheet equal to the digit | — | n = 7 ✓ | — | pass | — |
| 3h (right, *Cdkn2a*) | Prism | values table identical | identical; archived values table identical; Prism sheet equal (28 values) | — | n = 7, four groups ✓ | — | pass | — |
| 3i (left) | Prism | `orthotopic_section3_panels`, `orthotopic_escape_series` within tolerance; values table identical | identical; archived values table identical; Prism sheet equal after converting the Bcl-xL row's interval ends to distances | — | 5,000, n = 7 ✓ | 0 SD; interval-end SD ≤ 0.013 | pass with deviation | Prism's Bcl-xL row holds the interval ends (+0.087, −0.05), the other rows distances; Prism draws them as distances from the value |
| 3i (right) | Prism | as 3i left; values table identical | identical; archived values table identical; re-exported Prism sheet equal to the digit (28 values, 4 decimals) | — | n = 7 ✓ | — | pass | — |
| ED5d | R | `orthotopic_tf_activity` within tolerance | identical | identical | 35, 21, NES +0.90 (P 0.61), +0.84 (P 0.70) ✓ | 0 SD; NES SD 0.0077, P SD ≤ 0.018 | pass | — |
| 4f | R | `e49` differs (binding codes); `e50` missing (guard) | no `source_data` file. Archived E49: identical to the archived frames and to `E50_heatmap_cells.csv`. Tagged E49, guard skipped: the same, byte for byte | archived E49: identical; tagged E49: identical | 15 genes, n 938 / 3,143 ✓ | — | pass with deviation | the tagged code stops at the E49 digest guard; with either E49 object the panel equals the archived export (see "E49") |
| 4g | R | `e49` differs (binding codes); `e52` missing (guard) | no `source_data` file. Both E49 states identical to the archived frames and to `E52_slopes_and_p.csv` | both states identical | n 938 / 3,143 ✓ | 0 SD; slope-interval SD ≤ 0.0025 | pass with deviation | as 4f |
| 4h | R | the committed frozen G2 copy is read; the regenerated `g2_cnv_cooccurrence` within tolerance (`generated`); `e54` within tolerance | identical | identical | n = 1,043 ✓ | — | pass | — |
| 4i | R | `e45`, `e57` within tolerance | identical | identical | — | — | pass | — |
| 4j | R | `e45`, `e57` within tolerance; `e41` seeded from `data/checkpoints/` (x41 not run: checkpoint route) | identical | identical | — | — | pass | — |
| ED6a | R | `e48`, `e39`, `e53` within tolerance | identical | identical | n 938 / 3,143, seven measures, three cohorts ✓ | — | pass | — |
| ED6b | R | `e48`, `e47`, `e53` within tolerance | identical | identical | (n as in ED6a) ✓ | 0 SD; interval-end SD ≤ 0.0025 | pass | — |
| ED6c | R | `e49` differs (binding codes); `e48` within tolerance; `e55` missing (guard) | no `source_data` file. Both E49 states identical to the archived frames and to `E55_raw_correlations.csv` | both states identical | 16 rows, seven measures ✓ | — | pass with deviation | as 4f |
| ED6d | R | `e34`, `e46`, `e56` and the validation matrices within tolerance | identical | identical | four groups, 15 genes ✓ | — | pass | — |

3i (right): the first comparison was against a wrongly exported sheet (tumour volumes); the re-exported *Ppargc1a* sheet matches 28 of 28 values.

The quoted values include "n = 6 mice per group", checked once on the 24-mouse sample table
that every mouse MEC panel shares, and the thresholds the legends print (0.05, 0.01, 0.1, 0.2,
20), checked against the constants the scripts hold.

## E49

**a. What differs.** `output/derived/e49_signature_and_fig4g.rds` against
`archive/myc_human_exploratory/results/e49_signature_and_fig4g.rds`, element by element: 21 of
26 elements are identical. The five that are not:

- `binding_code`: rows BID, BIK and BMF, all four columns. Archived `binds_BCL2L1`/`binds_MCL1`
  NA/NA and `source`, `verified_by` empty for all three; regenerated BID TRUE/TRUE, BIK
  TRUE/FALSE, BMF TRUE/FALSE, with the citations. The other four rows are the same.
- `displays`: only the `bind` frame of each of the six heatmaps (`fig4g_a`, `fig4g_b`,
  `ed_e_a`, `ed_e_b`, `ed_f_a`, `ed_f_b`), 8 rows archived, 14 regenerated. The 8 archived rows
  are unchanged; the 6 added rows are BID, BIK and BMF at x = 49.5 (the BCL-xL column: all
  three filled) and at x = 58.5 (the MCL-1 column: BID filled, BIK and BMF open). Every other
  frame in `displays` is identical.
- `assertions`: column `n_compared` in 7 of 192 rows: row 6, "every verified row names its
  source and who verified it", 4 → 7; rows 47, 59, 72, 84, 97 and 109, "binding marks only on
  verified BH3-only rows, filled = binds", 8 → 14. `pass` is TRUE in all 192 rows of both.
- `fits_effectors`: only the environments of the model terms and model frames; all.equal is
  TRUE and every number is identical.
- `built`: 2026-11-03 13:05:54 GMT archived, 2026-11-14 23:57:06 GMT regenerated.

So the difference is the BH3 binding codes of BID, BIK and BMF and what is derived from them.
E50's guard holds digests of `displays` and `assertions`, E52's and E55's of `assertions`;
`binding_code` itself is not guarded.

**b. The two states.** fig4f, fig4g and edfig6c were run in two sandboxes:
"archived", with the archived E49 object in `output/derived/` (the guard passes), and "tagged",
with the regenerated object and the guard condition replaced by `TRUE` in a patched copy of each
script (one line each; the E48 check in edfig6c kept).

- Numerically: `fig4f.csv`, `fig4g.csv` and `edfig6c.csv` are byte-identical between the two
  states, and equal the archived-input runs byte for byte. The tables the scripts write,
  `E50_heatmap_cells.csv`, `E52_slopes_and_p.csv` and `E55_raw_correlations.csv`, are
  byte-identical between the states and to the archived tables. The saved objects
  (`e50_…`, `e52_…`, `e55_…`): archived state equal to the archived objects within tolerance
  (`run_info$built`); tagged state the same, except that in `e50_…` and `e52_…` the guard's
  assertion row records in `detail` the digests that did not match ("displays, assertions";
  "assertions").
- Visually: the three PDFs rasterised at 300 dpi are pixel-identical between the states
  (`docs/gate/images/e49_*_archived_vs_tagged.png`) and to the archived exports (item 4). The
  PDF files differ only in `/CreationDate` and `/ModDate`.

None of the three scripts draws from the elements that differ: E50 leaves the binding code to
Illustrator (its header, item 3) and reads `displays` for the guard, the row order and the
drawn cells; E52 reads `fig1i` and `all_readouts_m3`; E55 reads `raw_correlations` and
`displays$ed_h_raw`.

**c. The published 4f.** `$WS/figures/NM_Fig4.pdf` (modified 2026-11-07, after `adda767`), panel
f rasterised at 600 dpi: no binding code is shown for BID, BIK or BMF, nor for any other gene.
There are no binding marks or binding columns on the panel or in its key, so the codes are
neither blank nor filled; they are absent. Beside the cells the panel carries the four group
labels, a bracket joining BID and BBC3, BAD, BIK, MCL1 and BCL2L1 to the Signature row, and the
colour bar ("standardised β", −0.6 to +0.6). The 4f legend mentions no binding code.

The decision on the state the shipped code reproduces is the author's. Both states draw 4f, 4g and
ED6c identically to the published exports; the rows above record both.

## ED1c

ED1c's NES come from `R/m20_fgsea_percategory.R`, `fgsea::fgsea(eps = 0)` (multilevel) with no
seed anywhere on the path.

- **What differs.** NES and P of all 4,330 rows of `fgsea_percategory.rds` (five rankings, two
  drawn). Set sizes and leading edges are identical in every row, so the ranking and the sets
  are the same and only fgsea's random normalisation differs. Drawn NES: |Δ| median 0.025,
  95th percentile 0.11, max 0.19.
- **Image.** 4.76% of pixels: every point shifts, and two pairs of rows, ordered by the 6W
  median, swap (Curated mitochondrial / OXPHOS; Mitochondrial metabolism & dynamics / E2F / cell
  cycle). The archived export is pixel-identical to the same code drawn from the archived object.
- **Tolerance (decision 6).** Script 20 run five times with seeds 101, 202, 303, 404 and 505
  (patched copy: `set.seed()` after the setup line). Per set, SD of NES median 0.0155 (max 0.097).
  Regenerated minus archived in SD units: **median 1.66, 95th percentile 6.4, max 19.3; 435 of
  1,732 NES beyond 3 SD** (6W 145 of 866, 12W 290 of 866). The programme medians: 4 of 26 beyond
  3 SD (Curated mitochondrial at 6W and 12W, MSigDB Hallmarks and OXPHOS at 6W).
- **Sensitivity.** Five further runs, unseeded as the build ran it, widen the spread: SD median
  0.0197 over all ten; then median 1.41, 95th percentile 4.5, max 6.9, 288 of 1,732 beyond 3 SD.
  The reruns differ from one another by up to 0.24 (median 0.017); the regenerated and archived
  by up to 0.19 (median 0.025). Each run shifts as a whole (mean |NES| 2.064 to 2.084 across the
  ten runs; regenerated 2.088, archived 2.073), because the normalisation is shared by sets of a
  size, so a per-set SD from five runs is itself unstable.
- **Row order.** Neither the archived nor the regenerated order recurs in any of the ten reruns.
  Three pairs of near-tied rows change places from run to run (rows 1–2, 3–4, 6–7, top down);
  the other seven rows hold their places in every run.

The number for the reproducibility statement, with the protocol's five seeded runs: the
regenerated ED1c NES differ from the archived by a median of 1.66 SD (max 19.3 SD). Step 5 seeds
the panel; the statement quotes the number re-measured then.

## Deviations

Recorded, each with its reason; the author accepts them into the README or returns them to step 5.

- **3i (left):** Prism's Bcl-xL row holds the interval ends (ci_high 0.087, −ci_low 0.05, typed
  to 3 and 2 decimals) where the other three rows hold the distances the CSV gives; after
  conversion they equal the code's numbers. Prism draws ± entries as distances from the value,
  so as entered the Bcl-xL bar runs from −0.071 to +0.066 instead of the interval −0.050 to
  +0.087.
- **4f, 4g, ED6c:** the tagged code stops at the E49 digest guard (digests committed at
  `a63ef6c`, before `adda767` filled in the BID, BIK and BMF binding codes). With either E49
  object the panels, their data and the scripts' tables equal the archived exports exactly.

Failed:

- **ED1c:** fgsea multilevel without a seed; the regenerated NES lie beyond 3 SD of the rerun
  spread for 435 of 1,732 sets (288 of 1,732 against ten reruns), and three pairs of near-tied
  rows change order between runs.

## Objects

`gate/compare_objects.R` pairs each data file (`.rds`, `.csv`, `.txt`) under `output/derived/`
with its archived counterpart by the transplant's layout (`results/<x>`, `outputs/<sub>/<x>`, and
the three caches under validation `data/raw/`), attributes it to the script that wrote it (the
build's run log and the file's time stamp), and adds the outputs of scripts that did not complete.
The `expected` column is what the design predicts before looking: identical, except script 20's
output. Time stamps stripped: `built` (43), `analysis_date` (12), `run_info$built` (4),
`prov$built` (3), `frozen_at`, `generated`, `meta$date` (1 each).

Resampled objects: every seeded draw is reproduced exactly. 52, 58, E47 and E48 differ only in
their time stamp; 43, 54 and 56 also in deterministic upstream values at ≤ 5.5e-10; 21's z-scores
by ≤ 5.9e-7, from observed values differing by 7.7e-9; script 20 differs (ED1c).

The 16 that differ:

| object | writer | what differs | reaches a panel? |
|---|---|---|---|
| `dds_int.rds` | m01 | `metadata$version`: DESeq2 1.48.2 archived, 1.52.0 regenerated | no |
| `dds_int_run.rds`, `dds_group_run.rds` | m02a, m04a | the same, and dispersion iteration counts (`dispGeneIter`, `dispIter`) of 24 to 54 genes; every estimate within 1e-8 | no |
| `interaction_results.rds`, `group_results.rds` | m03 | ashr-shrunken LFCs and their priors (max 1.4e-4 and 6.8e-4); the unshrunken results within tolerance | no (the panels use the unshrunken results) |
| `combined_df_annotated.rds` | m03a | A04 stopped before writing it, so A04's two group columns are absent; the shrunken LFC columns as above | no (readers use `gene` and `mgi_symbol`) |
| `combined_df_annotated_raw.rds` | m02a | A04's two group columns absent | no |
| `gene_sets_list.rds` | m01 | membership of two Hallmark sets read through `msigdbr` (BILE_ACID_METABOLISM 7 of 112 genes, MITOTIC_SPINDLE 12 of 199) | no |
| `set_definitions.rds` | x02 | one text field (`rules$prolif_disjoint`) counts 97 shared genes where the archived says 96 | no |
| `fgsea_percategory.rds` | m20 | NES and P, no seed | ED1c |
| `ap6_permutation_null.rds` | m21 | z-scores, max 5.9e-7 | no (ED1c legend numbers, none quoted) |
| `departure_from_myc_fade.rds` | m55 | `pct_abs_z` of Atp6v0c and Usp24 swap (their z differ by 1e-7) | no |
| `e44_contrast_test.rds` | x44 | `scale_check` present only in the regenerated object; every shared element equal | no |
| `tcga_brca_mito_scores.rds` | v07 | `null_manifest`: file paths (the transplant's) and the `rebuilt` flag (the archived run reused 12 cached nulls) | no |
| `e49_signature_and_fig4g.rds`, `tables/E49_assertions.csv` | x49 | the binding codes (see "E49") | no drawn value |

The 19 missing: the ten `E41_*.csv` tables of x41, not run on the checkpoint route (its object is
seeded); the nine outputs of fig4f, fig4g and edfig6c, which stop at the guard (compared from the
item-1 sandboxes, above).

## Comparisons not made

- Images under `output/derived/` other than the 29 panel exports (124 PDFs and 68 PNGs in all:
  diagnostic figures and the copies the human scripts write): item 2 compares data objects only.
- The eight objects seeded from `data/checkpoints/` (seven out-of-map objects and
  `e41_metabric_ladder.rds`): copies, not regenerated; x41 itself was not run, so 4j rests on the
  seeded METABRIC object.
- Three regenerated files have no archived counterpart and are not pairs:
  `session_info_20261114.rds`, `tables/E44_scale_check.csv`,
  `docs/2026-10-28_section3_panel_readout.md`.

## How this was made

- **Sandboxes.** `output/gate/sbx/<name>/` holds APFS clones of `R/`, `data/`, `docs/`,
  `scripts/` and, where needed, `output/derived/`, with a `.here` file so that `here::here()`
  resolves to it and every read and write stays inside: `e49_archived`, `e49_tagged` (item 1);
  `arch_inputs`, whose `output/derived/` holds the archive's `results/` and `outputs/` of the three
  repositories (item 3); `tol_101` to `tol_505` and `tolu_1` to `tolu_5` (item 6). R 4.6.1 with
  the system library the build used (DESeq2 1.52.0, fgsea 1.38.0, GSVA 2.6.2, IHW 1.40.0,
  msigdbr 26.1.0, as in `renv.lock`).
- **Patches, all in sandbox copies.** Item 1, tagged: the E49 digest condition set to `TRUE` in
  fig4f.R (line 252), fig4g.R (175), edfig6c.R (204). Item 6: `set.seed(<seed>)` in place of the
  seed lines of m43 (47), m54 (100), m56 (68), m52 (98) and m58 (484), a `set.seed()` added
  after m20's setup line (31), and `PROJECT_SEED <- seed * 10` after the setup lines of x47 (71)
  and x48 (77); then m57, x49 and the panel scripts fig1f, fig1i, fig3i, edfig1c and edfig5d ran
  unchanged.
- **Images.** `magick` 2.9.1 (ImageMagick 6.9.13) with Ghostscript 10.08.0, 300 dpi, flattened
  on white, compared as exact RGB bitmaps (a pixel differs if any channel differs); every
  regenerated page had the archived page's size. Side-by-sides: archived | regenerated |
  differing pixels in red.
- **Scripts.** `gate/compare_objects.R` (item 2) is committed. The scripts that made the other
  files are scratch in `output/gate/` and not committed: `item1/e49_*.R`, `item3_compare.R`,
  `item4_images.R`, `item4_finalize.R`, `raster_lib.R`, `item5_quoted.R`, `item6_tolerance.R`, `mk_sbx.sh`,
  `tol_run.sh`, `tolu_run.sh`.
