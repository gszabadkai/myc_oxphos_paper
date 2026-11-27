# Step 6 — gate

Run 2026-11-17, at the end of step 6a's tidy session (`docs/consolidation/STEP6_RUN.md`, section
6a.1), on the code as committed with its seven changes (`a5f4b29`): the four comparisons of
`docs/consolidation/STEP4_RUN.md`, items 2 to 5, made by the same scripts (`gate/`, unchanged
since step 5), against the same archive, for the 33 code panels. Every change since step 5,
with its rerun and its comparison with the frozen step 5 state, is in
`docs/build/tidy_notes.md`; this report reads the result against what the published panels were
made from.

| | |
|---|---|
| Panels | 33: pass 29, pass with a recorded deviation 4 (1f, 1i, 3i left, ED1c), fail 0 |
| Objects compared | 71 pairs (`docs/gate_step6/objects.csv`): identical 3, differ 49, missing 19. Element by element (`objects_elements.csv`), the 52 present: identical in every element they keep 39 (3 whole), equal within 1e-8 in every element they keep 5, differ 8 (2 DESeq2 metadata, as in step 4; 6 the phase B draws) |
| Plotting data | 33 `source_data/` files against the same panel scripts run on the archived inputs: 21 identical, 9 equal within 1e-8 (max 1.0e-9), 3 differ (1f, ED1c, 3i left: the phase B draws); Prism sheets: 4 of 5 equal to the digit, 3i left differs; archived values tables: 3 of 4 identical, 3i left differs (`source_data.csv`) |
| Images | 29 exports: 28 pixel-identical at 300 dpi, ED1c 3.92% of pixels (`images.csv`, `images/`) |
| Quoted values | 65 numbers from the legends: 64 equal to the printed precision; 1i's P = 0.085 is now 0.081 (`quoted_values.csv`) |
| Tolerance | from phase B, which nothing since has moved (every resampled object of this run byte-identical to step 5's): 1f max 4.25 SD (one quantity beyond 3 SD), 1i 1.53, 3i left 1.94; ED1c median 1.23 SD, max 15.97, 227 of 1,732 NES beyond 3 SD (`docs/gate_step5/tolerance.csv`, `tolerance_ed1c_sets.csv`); 4g, ED6b, ED5d identical to the archived (0 SD) |

Against step 5 (`docs/gate_step5.md`): every verdict as it was, and every comparison.
`source_data.csv` and `quoted_values.csv` are identical to step 5's; `images.csv` is identical
but for the folder of its side-by-sides, which are pixel-identical; `objects.csv` and
`objects_elements.csv` are identical but for the two objects change 1 trimmed further, whose
lists of elements cut grew (`tcga_brca_covariates.rds`: `TP53_mut`, `TP53_status`;
`tcga_brca_genomics.rds`: `mutations`) and whose statuses did not change. 4h now reads V05's
regenerated object instead of the committed frozen copy of the archived one, and is identical
as before.

## Panels

"Objects" names the saved objects the panel script reads and how each compares with its
archived counterpart element by element (`objects_elements.csv`): "kept" means in every element
it still holds, the rest having been cut in phase C, or in step 6a, as read by nothing on the
panel's path. "Plotting data" is `source_data/<panel>.csv` against the same panel script run on
the archived objects it reads (step 4's sandbox `arch_inputs`), and for Prism-drawn panels also
against the Prism sheet and the archived values table. "Image" is the rasterised panel PDF
against the archived export. ✓ means every quoted number matches.

| panel | class | objects | plotting data | image | quoted values | tolerance | verdict | deviation and reason |
|---|---|---|---|---|---|---|---|---|
| 1b (ii) | Prism | `dds_int_run` differs only in DESeq2 1.48.2 → 1.52.0 metadata and dispersion iteration counts (as in step 4); `interaction_results` within tolerance, kept | identical; Prism sheet equal to the digit | R export identical | n = 6 ✓ | — | pass | — |
| 1d | R | `mito_content_proxies` identical, kept; `background_vs_myc` within tolerance, kept | within 1e-8 (max 1.9e-12) | identical | 12, 1,126, 155, 314, 143, n = 6 ✓ | — | pass | — |
| 1e | R | `background_vs_myc` within tolerance, kept | identical | identical | n = 6 ✓ | — | pass | — |
| 1f | R | `background_vs_myc` within tolerance, kept; `mitopps_scores` identical, kept; 43's `paired_null`, 54's and 56's resampled elements differ (phase B) | differs: 4 percentiles (max 3.4 points); every other value within 1e-8, as at step 4 | identical | 143, 2,000, 2,000 ✓ | max 4.25 SD; one quantity beyond 3 SD (fatty acid oxidation, MYC+); bracket P 0 | pass with deviation | reseeded in phase B (54, 56, 43: `set.seed()` before each draw); every mark drawn as published; the one percentile beyond 3 SD accepted at phase B (the archived value is itself 3.2 SD from the reruns' mean) |
| 1g | R | `gsva_scores` identical, kept; `departure_from_myc_fade` within tolerance, kept | within 1e-8 (max 3.0e-13) | identical | 24 mice ✓ | — | pass | — |
| 1h | R | `departure_from_myc_fade` within tolerance, kept | within 1e-8 (max 2.4e-10) | identical | 0.49, 8,774, P 0.05/0.01 ✓ | — | pass | — |
| 1i | R | `two_timeline_verification` differs only in `coupling_perm` (phase B) | identical | identical | +0.78, s.e. 0.25, P 0.0052, 5,000, n = 12 ✓; P 0.085 now 0.081 | legend P −0.97 SD; max −1.53 SD | pass with deviation | reseeded in phase B (54's `perm_int`): the legend's permutation P 0.0846 → 0.0814, printed 0.081 |
| ED1a | R | `interaction_results` within tolerance, kept | within 1e-8 (max 1.6e-11) | identical | "no comparison reached P < 0.05" ✓ | — | pass | — |
| ED1b | R | `collapse_module_ownership` within tolerance, kept | within 1e-8 (max 1.0e-9) | identical | 2,648; 0.1, 0.2, 20 ✓ | — | pass | — |
| ED1c | R | `fgsea_percategory` differs: NES and P of the 1,732 rows kept (the 6W and 12W rankings) | differs: NES max 0.21 | 3.92%: points shift; one near-tied pair of rows in the other order | 866, 816, 50 ✓ | median 1.23 SD, max 15.97; 227 of 1,732 NES beyond 3 SD (78 against all ten reruns) | pass with deviation | seeded in phase B (`set.seed(42)` before each fgsea call); the archived NES are one unseeded draw; recorded and reported at phase B |
| ED2b | R | `pathway_loading`, `gsva_scores` identical, kept | identical | identical | 986 ✓ | — | pass | — |
| ED2c | R | `gsva_scores`, `pathway_loading` identical, kept | identical | identical | 885 ✓ | — | pass | — |
| ED2d | R | `background_vs_myc` within tolerance, kept | within 1e-8 (max 2.8e-12) | identical | 143 ✓ | — | pass | — |
| ED2e | R | `background_vs_myc` within tolerance, kept | within 1e-8 (max 2.8e-12) | identical | 143 ✓ | — | pass | — |
| ED2f | R | `mitopps_scores` identical, kept; `background_vs_myc` within tolerance, kept | identical | identical | 143, seven ✓ | — | pass | — |
| ED2g | R | `mitopps_scores` identical, kept; `background_vs_myc` within tolerance, kept | identical | identical | 143; "no WT change reached it" ✓ | — | pass | — |
| ED3a | R | `departure_from_myc_fade` within tolerance, kept | within 1e-8 (max 2.2e-10) | identical | n = 6 ✓ | — | pass | — |
| ED3b | R | `two_timeline_verification`: the elements ED3b reads identical (it differs only in `coupling_perm`) | identical | identical | 0.43, 24 mice ✓ | — | pass | — |
| ED3c | R | `departure_from_myc_fade` within tolerance, kept | within 1e-8 (max 7.8e-10) | identical | n = 6 ✓ | — | pass | — |
| 3g (right) | Prism | script 57's values table identical; `orthotopic_escape_series` differs only in `rulers` (3i left's draws) | identical; archived values table identical; Prism sheet equal to the digit | — | n = 7 ✓ | — | pass | — |
| 3h (right, *Cdkn2a*) | Prism | read from the entry-point counts | identical; archived values table identical; Prism sheet equal (28 values) | — | n = 7, four groups ✓ | — | pass | — |
| 3i (left) | Prism | `orthotopic_section3_panels` (`summary_numbers`) and `orthotopic_escape_series` (`rulers`) differ (phase B) | differs: Bcl-xL vs EV upper end 0.0869 → 0.0609 and NTPgc1a vs NTEV 0.1162 → 0.1155, in the values table and against the Prism sheet; every other value equal | — | 5,000, n = 7 ✓ | max −1.94 SD | pass with deviation | reseeded in phase B (52's `boot_diff`); and step 4's: Prism's Bcl-xL row holds the interval ends (returned to the manuscript at step 4) |
| 3i (right) | Prism | `orthotopic_section3_panels`: `per_animal`, which 3i right reads, identical | identical; archived values table identical; Prism sheet equal to the digit (28 values) | — | n = 7 ✓ | — | pass | — |
| ED5d | R | `orthotopic_tf_activity` identical, kept | identical | identical | 35, 21, NES +0.90 (P 0.61), +0.84 (P 0.70) ✓ | 0 SD | pass | — |
| 4f | R | `e49` identical, kept (the binding codes, which differed at step 4, are among the elements cut) | identical | identical | 15 genes, n 938 / 3,143 ✓ | — | pass | — |
| 4g | R | `e49` identical, kept | identical | identical | n 938 / 3,143 ✓ | 0 SD | pass | — |
| 4h | R | `g2_cnv_cooccurrence` (V05's object, which the panel reads since step 6a) identical, kept | identical | identical | n = 1,043 ✓ | — | pass | — |
| 4i | R | `e45` identical, kept | identical | identical | — | — | pass | — |
| 4j | R | `e45` identical, kept; `e41` seeded from `data/checkpoints/` (x41 not run: checkpoint route) | identical | identical | — | — | pass | — |
| ED6a | R | `e48`, `e39` identical, kept | identical | identical | n 938 / 3,143, seven measures, three cohorts ✓ | — | pass | — |
| ED6b | R | `e48`, `e47` identical, kept | identical | identical | (n as in ED6a) ✓ | 0 SD | pass | — |
| ED6c | R | `e49`, `e48` identical, kept | identical | identical | 16 rows, seven measures ✓ | — | pass | — |
| ED6d | R | `e34`, `e46` and the validation matrices identical, kept | identical | identical | four groups, 15 genes ✓ | — | pass | — |

The quoted values include "n = 6 mice per group", checked once on the 24-mouse sample table that
every mouse MEC panel shares (the 1b (ii) row of `quoted_values.csv`), as in step 4.

## Deviations

The four of step 5, unchanged in every number; recorded, each with its reason; the author
accepts them into the README or returns them.

- **1f:** four percentiles of the matched-null ranks move with phase B's seeds: fatty acid
  oxidation, MYC+, 75.65 → 72.25 (−4.25 SD; −3.5 on the binomial Monte Carlo SD), carnitine
  shuttle, MYC+, 76.40 → 77.40, fatty acid oxidation, WT, 99.95 → 100.00, carnitine shuttle,
  WT, 85.55 → 85.45. Every mark is drawn as published (open). The one value beyond 3 SD was
  accepted at phase B: the archived value is itself 3.2 SD from the mean of the five reruns.
- **1i:** the legend's permutation P (epi + imm), 0.085, is 0.081 from the shipped code (0.0846
  → 0.0814, −0.97 SD). The drawn mice and lines do not resample and are identical.
- **3i (left):** two deviations. Phase B's: the bootstrap upper end of Bcl-xL vs EV, 0.0869 →
  0.0609 (−1.94 SD), and of NTPgc1a vs NTEV, 0.1162 → 0.1155; the lower ends and the values are
  unchanged. And step 4's, unchanged: Prism's Bcl-xL row holds the interval ends where the
  others hold distances, so the published Bcl-xL bar is misdrawn (returned to the manuscript).
- **ED1c:** fgsea is seeded (`set.seed(42)` before each call), so the panel reproduces exactly
  from the shipped code; the published NES are one unseeded draw. Regenerated minus archived:
  median 1.23 SD of the five seeded reruns, max 15.97, 227 of 1,732 NES beyond 3 SD (78 of 1,732
  against all ten reruns, seeded and unseeded); programme medians 2 of 26 beyond 3 SD. One
  near-tied pair of rows (E2F / cell cycle; Mitochondrial metabolism & dynamics) in the other
  order. These are the numbers reported at phase B; nothing since moved them.

None failed.

## Objects

`gate/compare_objects.R` pairs each data file still written under `output/derived/` with its
archived counterpart: 71 pairs (`objects.csv`), 52 present and 19 missing. Its rule reads a
trimmed object as "differs", since the elements cut are missing from it; the element-by-element
reading is `gate/step5/compare_subset.R` against the archive laid out as `output/derived/` is
(`gate/step5/make_arch_shim.R`, from the same pairs), at the same tolerance (all.equal, 1e-8,
attributes aside, time stamps stripped): `objects_elements.csv`. Of the 52: 3 identical whole
(`coldata`, `count_matrix`, script 57's values table), 36 identical in every element they keep,
5 equal within 1e-8 in every element they keep (`background_vs_myc`, `collapse_module_ownership`,
`departure_from_myc_fade`, `interaction_results`, `priming_arm_teb`; all within tolerance at
step 4), and 8 that differ, as at step 5:

| object | writer | what differs | reaches a panel? |
|---|---|---|---|
| `dds_int.rds` | m01 | `metadata$version`: DESeq2 1.48.2 archived, 1.52.0 regenerated (as in step 4) | no |
| `dds_int_run.rds` | m02a | the same, the dispersion function and dispersion iteration counts (as in step 4) | no |
| `fgsea_percategory.rds` | m20 | NES and P of the 1,732 rows kept (seeded, phase B) | ED1c |
| `substrate_specificity_tradeoff.rds` | m43 | `paired_null` (reseeded, phase B) | 1f (bracket P, 0 in both) |
| `two_timeline_verification.rds` | m54 | `coupling_perm` (reseeded, phase B) | 1i (legend P) |
| `window_and_chain_statistics.rds` | m56 | `window_null` (reseeded, phase B) | 1f (four percentiles) |
| `orthotopic_escape_series.rds` | m52 | `rulers`: 4 of the 30 rows kept, two of whose upper interval ends moved with phase B's seed | 3i left |
| `orthotopic_section3_panels.rds` | m57 | `summary_numbers$mitopps_hi`, copied from m52 | 3i left |

Where a trimmed table's kept rows also moved (`fgsea`, `rulers`, `paired_null`,
`coupling_perm`), the reading names the row counts instead of the elements cut.

Two of the 36 hold fewer elements than at step 5, both from change 1, and still equal the
archive in every element they keep: `tcga_brca_genomics.rds` (V02) no longer has `mutations`,
and `tcga_brca_covariates.rds` (V03) no longer has `TP53_mut` and `TP53_status`. M02a's
`combined_df_annotated.rds`, which change 3 now builds from the unshrunken result, is identical
in every element it keeps, as at step 5.

The 19 missing: the ten `E41_*.csv` tables of x41, not run on the checkpoint route, as in step
4; and the nine outputs of fig4f, fig4g and edfig6c that phase C cut (each script's result
object, assertion table and one values table: `E50_heatmap_cells.csv`,
`E52_slopes_and_p.csv`, `E55_raw_correlations.csv`), which no panel reads.

Objects that phase C or step 6a stopped writing altogether are not pairs; the cuts and changes
are listed per script in `docs/build/prune_notes.md` and `docs/build/tidy_notes.md`.

## Comparisons not made

- `e41_metabric_ladder.rds`, seeded from `data/checkpoints/` (checkpoint route): a copy, not
  regenerated; x41 was not run, so 4j rests on the seeded METABRIC object, as in steps 4 and 5.
- The item-1 rows of `source_data.csv` (the E50, E52 and E55 tables from step 4's
  `e49_archived` and `e49_tagged` sandboxes) repeat step 4's comparisons of those sandboxes;
  the shipped code no longer writes those tables.
- Images under `output/derived/` other than the 29 panel exports (the drawing copies the panel
  scripts write before copying them to `output/panels/`): item 4 compares the exports.
- Tolerance (item 6) was not rerun: every resampled object of this run is byte-identical to
  step 5's, which carry phase B's draws, so step 5's readings stand.

## How this was made

- **The code and its outputs.** The step 6a commit `a5f4b29`, run from empty by plain
  `Rscript run_all.R` (`output/derived/`, `output/panels/` and `source_data/*.csv` deleted first;
  the project library as change 7 left it, 180 packages, equal to `renv.lock`): every script
  exited 0, 33 of 33 `source_data/` files and 29 of 29 panel PDFs. Against the frozen step 5
  state (`output/reference_step5/`): the same 82 files; 51 of 53 data files byte-identical and
  the other two identical in every element they keep (change 1's trims); every source-data file
  identical; every PDF identical bytes aside from its dates. R 4.6.1; the package versions are
  those of `renv.lock` (unchanged for every package it keeps).
- **Scripts.** `gate/compare_objects.R` (item 2), `gate/item3_compare.R` (item 3),
  `gate/item4_images.R` and `gate/item4_finalize.R` with `gate/raster_lib.R` (item 4),
  `gate/item5_quoted.R` (item 5), as committed at step 5, with `GATE_DIR=docs/gate_step6` and,
  for item 4, `GATE_SCRATCH=output/step6/gate6`; the element reading by
  `gate/step5/make_arch_shim.R` and `gate/step5/compare_subset.R` (tolerance 1e-8). The commands
  are `output/step6/gate6.sh` (scratch). `gate/item3_compare.R` still describes 4h's input as the
  frozen copy, its step 4 text.
- **Writers.** `compare_objects.R` attributes each file from the run log
  `output/logs/status.tsv`; `run_all.R` writes none, so the run's lines were added from its own
  log (`gate/step5/status_from_log.R`).
- **References.** The archive (`$WS/archive/`, read only), the Prism CSVs
  (`$WS/figures/prism_csv/`, read only), and step 4's sandboxes under `output/gate/sbx/`
  (`arch_inputs`: the panel scripts of step 3 run on the archived objects; `e49_*`), unchanged
  since step 4.
- **Images.** `magick` with Ghostscript, 300 dpi, flattened on white, exact RGB bitmaps, as in
  steps 4 and 5. Side-by-sides: archived | regenerated | differing pixels in red.
