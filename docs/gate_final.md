# Final gate — the manuscript as submitted

Run 2026-11-27, the final pass, part 2, item 3, and brought up to date the same day by the
closing session (items 1 and 2): the 33 code panels as this repository draws them,
`output/reference_final/` (the run from empty of `3828aaf`; `docs/build/tidy_notes.md`, part 2),
against the manuscript as submitted: the final figure files
(`~/work/myc_consolidation/figures/final_2026-11-27/`, ED Fig. 1 and Fig. 4 as re-exported at
09:57 and 09:58), the Prism exports (`figures/prism_csv/`, for 3i left the sheet dated
2026-11-27) and the numbers the text, the legends, the Methods and Supplementary Table 4 quote
(`manuscript/2026-11-27_nat_metab_tab_v2.md`, saved 09:51 UTC). Everything outside this
repository was read only. The tables are in `docs/gate_final/`; the side-by-side images, which
hold crops of the figures, stay in scratch (`output/scratch_final/item3/sbs/`, and for the two
re-exported files `output/scratch_closing/item1/sbs/`), as the figures are never committed.

| | |
|---|---|
| Panels | 33: **exact at every level, all 33** |
| Plotted data | 34 `source_data/` files of the run from empty against `output/reference_final_b/`: all byte-identical (`tidy_notes.md`, part 2) |
| Images | 29 panel PDFs found in the 8 final figure files; 28 drawn there in R, 1b (ii) drawn there by Prism. The vector marks of all 28 matched within 0.3 pt where the figure keeps them as vectors, the rest seen by eye; every heatmap's restyled colours rank as the code's; ED1c's rasterised points are the shipped panel's, row by row |
| Prism-drawn panels | 5 sheets, 18 comparisons, every value equal to the digit; 3i left's sheet holds distances in every row, and the final Fig. 3 draws them (every point and interval end within 0.0013) |
| Quoted values | 182 numbers and statements of the text, legends, Methods and Supplementary Table 4 (the snapshot of 09:51): **all 182 match** |

## The six replaced panels

The six panels to be replaced from the shipped code for the final figures (1f, 1i, ED1c, 4h,
ED6a, and 3i left through Prism), all six now the shipped versions. ED1c and 4h were not at the
first reading, whose files are described in brackets:

| panel | final figure file | the shipped version? | how told |
|---|---|---|---|
| 1f | `NM_Fig1.pdf`, 26 Nov 23:31 | yes | the shipped and the earlier export draw it identically (`docs/gate_step6.md`); the figure's vector marks match the code's (92, the rest rasterised in the figure and seen to match), the fill states and "P < 0.0005" as the code draws them |
| 1i | `NM_Fig1.pdf` | yes | all 65 marks within 0.3 pt; drawn identically by both versions; the legend's permutation P is the shipped 0.081 |
| ED1c | `NM_Extended_Data_Fig1.pdf`, 27 Nov 09:57 | yes | the two near-tied rows in the shipped order, "E2F / cell cycle" above "Mitochondrial metabolism & dynamics"; placed at 99.9%; the rasterised points of all 13 rows closer to the shipped panel than to the archived (unseeded) export, 2.4% of the panel's pixels differing against 3.3% (`edfig1c_rows.csv`). [The file of 16 Oct 10:40, byte-identical to the earlier `figures/NM_Extended_Data_Fig1.pdf`, placed at 96.7%: the archived order, and its points closer to the archived export in 9 rows and near ties in 4, 4.2% of pixels against 4.9%] |
| 4h | `NM_Fig4.pdf`, 27 Nov 09:58 | yes | all 45 marks within 0.3 pt; every label the shipped one: GSE194040 1.70 (1.27, 2.29), GSE164458 2.10 (1.44, 3.07), GSE25066 2.38 (1.42, 3.98), pooled 1.93 (1.56, 2.38); "I² 53%, 0%, 67%" (`fig4h_labels.csv`). [The file of 23 Nov 23:46 predated the change of 26 November: every ratio label the earlier one (1.72 (1.28, 2.31), 2.07 (1.42, 3.04), 2.40 (1.44, 4.00), 1.93 (1.56, 2.39)), "I² 49%, 0%, 67%", and 14 of the 45 marks elsewhere, the pooled unadjusted OXPHOS mark among them (fixed effect, where the code draws random effects)] |
| ED6a | `NM_Extended_Data_Fig6.pdf`, 27 Nov 00:18 | yes | the neoadjuvant row reads GSE194040 0.78 (the shipped 0.780; the earlier figure 0.79); all 48 marks within 0.3 pt |
| 3i left | `NM_Fig3.pdf`, 27 Nov 00:15 | yes | measured from the figure's vector paths, y axis calibrated on its ticks: every point and interval end within 0.0013 of the code's (the Bcl-xL bar −0.0505 to +0.0605, the code −0.0502 to +0.0609). The earlier figure drew the Bcl-xL upper end at +0.066 and stopped its axis at −0.05, clipping the Bcl-xL and *p19arf* KO lower ends (`fig3i_left_drawn.csv`) |

## a. Images

Each panel PDF was found in its figure file from the words the two share
(`pdftotext -bbox`), then placed exactly from the graphics: every line or box of the panel at
least 5 pt long votes, with the figure's paths of the same length near it, for a scale and an
offset (`pdftocairo -svg`; parts placed separately are fitted in turn). At that placement a
panel's mark (path, or subpath of a compound path) counts as found when a path of the figure
has the same bounding box within 0.3 pt, or for a marker of under 4 pt the same centre; colour is
not compared. Each panel and the figure's region were then rasterised at 300 dpi side by side
and looked at, all 29. For the heatmaps the colours were compared tile by tile: each fill as a
signed intensity (green +, brown or black −; 1 − lightness), and the rank correlation of the
code's and the figure's (`heatmap_colours.csv`). Locations, scales and counts:
`placements.csv`.

The figures were restyled after export, as the plan expected (`CONSOLIDATION_myc_v4.md`,
decision 5): colours and palettes, fonts, moved keys and titles, a comma. None of that is a
difference in what is drawn, and the table below records it only where it affects the count of
marks found. Every figure places its panels at 99.9% but ED2f and ED2g (104.9%); the earlier ED
Fig. 1 placed ED1c at 96.7%, the re-export at 99.9%. The panels of the two re-exported files, ED
Fig. 1 (ED1a–c) and Fig. 4 (4e–4i), were placed and matched again in them
(`gate/final/run_reexports.sh`): ED1a, ED1b, 4e–4g and 4i as at the first reading, 4e's colours
again 0.990.

| panel | figure, place (pt) | marks found | what the figure changed, or holds otherwise | result |
|---|---|---|---|---|
| 1b (ii) | Fig. 1 | — | the figure draws 1b right in Prism, from the values of the Prism sheet (level b); the R export is not used | pass (level b) |
| 1d | Fig. 1, (273.4, 238.9) | 238 of 524 | the lower strip's points rasterised; WT colours | pass |
| 1e | Fig. 1, (45.6, 424.8) | 57 of 57 | | pass |
| 1f | Fig. 1, (276.9, 419.9) | 92 of 372 | the right-hand scatter rasterised; WT colours | pass |
| 1g | Fig. 1, (44.9, 601.7) | 115 of 115 | palette (65 tiles, rank correlation 1.000); every printed value the code's | pass |
| 1h | Fig. 1, (245.7, 603.7) | 49 of 49 | fill palette | pass |
| 1i | Fig. 1, (399.1, 601.9) | 65 of 65 | colours; the y-axis label's comma removed | pass |
| ED1a | ED Fig. 1, (55.9, 59.8) | 67 of 67 | | pass |
| ED1b | ED Fig. 1, (315.7, 59.8) | 21 of 2,647 | the 2,648 points rasterised | pass |
| ED1c | ED Fig. 1, (58.3, 257.1) | 24 of 1,756 | its points rasterised, and row by row the shipped panel's (above) | pass |
| ED2b | ED Fig. 2, (266.9, 54.7) | 33 of 33 | colours | pass |
| ED2c | ED Fig. 2, (55.0, 178.5) | 991 of 991 | colours | pass |
| ED2d | ED Fig. 2, (48.5, 318.7) | 184 of 184 | | pass |
| ED2e | ED Fig. 2, (225.0, 318.6) | 58 of 344 | points rasterised | pass |
| ED2f | ED Fig. 2, (43.4, 495.5), 104.9% | 475 of 475 | colours | pass |
| ED2g | ED Fig. 2, (42.4, 648.3), 104.9% | 476 of 476 | colours | pass |
| ED3a | ED Fig. 3, (48.5, 67.6) | 40 of 40 | palette (13 tiles, 1.000) | pass |
| ED3b | ED Fig. 3, (304.9, 67.6) | 50 of 50 | | pass |
| ED3c | ED Fig. 3, (40.6, 215.1) | 56 of 56 | | pass |
| 3g right, 3h right, 3i left, 3i right | Fig. 3 | — | drawn in Prism (level b); 3i left also measured in the figure | pass (level b) |
| ED5d | ED Fig. 5, (88.8, 210.2) | 117 of 117 | palette (109 tiles, 1.000) | pass |
| 4e | Fig. 4, (35.3, 205.3) | 96 of 107 | palette (96 tiles, 0.990, no tile changes side); the key moved out; every printed value the code's | pass |
| 4f | Fig. 4, (264.0, 220.6) | 46 of 46 | | pass |
| 4g | Fig. 4, (414.5, 212.1) | 33 of 36 | the key's markers moved out of the panel, the gene labels shifted left | pass |
| 4h | Fig. 4, (36.6, 429.6) | 45 of 45 | header "Cohort (n / pCR)" restyled; every label the code's | pass |
| 4i | Fig. 4, (238.0, 437.9) | 28 of 30 | title, key and "n / BC deaths" moved; every label the code's | pass |
| ED6a | ED Fig. 6, (45.0, 40.8) | 48 of 48 | the shipped tile (0.78) | pass |
| ED6b | ED Fig. 6, (306.8, 50.1) | 94 of 94 | colours | pass |
| ED6c | ED Fig. 6, (43.0, 266.5) | 228 of 235, in three parts | the cohort titles removed and the row groups closed up; palette (224 tiles paired by their row labels, 1.000) | pass |
| ED6d | ED Fig. 6, (43.0, 517.7) | 331 of 331 | palette (240 tiles, 1.000) | pass |

Where marks are not found, it is because the figure rasterised them (1d's strip, 1f's
scatter, ED1b, ED1c, ED2e: points drawn with transparency, which the export flattened to an
image) or moved them (keys, titles, ED6c's row groups). At the first reading, ED1c and 4h were
also drawn in another version (above).

## b. Prism-drawn panels

The code's table (`output/reference_final/source_data/`) against the Prism export, value by
value at the precision the sheet prints (Prism exports nine significant digits; a trailing zero
is padding). `prism.csv`.

| panel | sheet | compared | result |
|---|---|---|---|
| 1b (ii) | `fig1b.csv` | 4 groups × 6 mice, one decimal | equal to the digit |
| 3g (right) | `fig3g.csv` | EV and PGC-1α columns, 7 tumours each (8 and 9 significant digits); its Ndi1 and Nrf1 columns belong to no code panel | equal to the digit |
| 3h (right, *Cdkn2a*) | `fig3h.csv` | 4 groups × 7 tumours, two decimals | equal to the digit |
| 3i (left) | `fig3i_left_2026-11-27.csv` | 4 arms: the difference, the distance above, the distance below | equal to the digit; **every row holds distances** (the Bcl-xL row +0.0815 / −0.0295, where its interval ends are +0.0609 / −0.0502) |
| 3i (right) | `fig3i_right.csv` | 4 arms × 7 tumours, four decimals | equal to the digit |

The earlier sheet, `fig3i_left.csv`, held the Bcl-xL row as interval ends (0.0870, 0.0500)
and the NTPgc1a upper distance of the earlier resampling (0.0632); the sheet of 2026-11-27
replaces it, and the final Fig. 3 draws it (above).

## c. Quoted values

`quoted_values.csv`: 182 rows, each the quoted text, the value printed, the value the code
gives, its object, and whether the quoted words stand verbatim in the snapshot of 09:51
(`text_v2`: 128 do; the other 54 name a passage, such as a table cell, a claim or a drawn mark).
Text 19, legends 73, Methods 47 (with Fig. 4h's three pooled marks against the pooling rule),
Statistics and reproducibility 8, Supplementary Table 4 35 (the 18 gene counts among them);
numbers at their printed precision,
statements ("no comparison reached P < 0.05", the pooling rule, the package versions) as claims.
Among them, beyond the legends of the earlier gates: 4,081 tumours and 1,935 patients
(abstract); 885 sets and 77% of the variance; Myc's 20–33% (2^β − 1 of the four modules: 20.0,
26.5, 32.2, 32.6%); "five times" (OXPHOS −0.2548 against proliferation −0.0472, 5.4); eleven of
the twelve BCL-2 genes in MitoCarta3.0 (all but BMF); the pooled odds ratio 0.85; the 13 mtDNA
genes; the bins, draws and thresholds of the Methods; the cohort sizes and the 157 and 64
excluded; the NES spread's median SD 0.02.

The first reading quoted the snapshot of 00:45: 173 rows, 172 matching, the one difference being
the text's pooled ratio of proliferation to OXPHOS odds ratios, "1.93; 95% CI, 1.56–2.39", where
the code gives 1.93 (1.56, 2.38) since 2026-11-26. The snapshot of 09:51 differs from it by the
ten edits its header lists; a word diff finds nothing else. The edits change two rows: the pooled
interval's upper end, now 2.38, and the composite claim, which now names the six immune genes the
code uses. They add nine: 84 of the 87 OXPHOS subunits (Fig. 1e); the 18,523 tested genes, the
4,400 of them outside the symbol table and the three OXPHOS subunits among those (Methods); the
subtypes drawn and Normal-like's 35 (Fig. 4g); log2(normalised count + 1) (the ratios); and the
three sets of Supplementary Table 4. The other 171 rows give the values they gave. **All 182
match.**

## d. The 33 panels by level

"Data" is the panel's `source_data/` file in the run from empty against
`output/reference_final_b/` (item 1); "image" the panel against the final figure (a); "Prism"
the code's table against the export (b); "quoted" the numbers of its legend and of the text and
Methods that rest on it (c). All 33 are exact at every level; for ED1c and 4h the image is the
re-export of 27 November.

| panel | drawn | data | image | Prism | quoted | verdict |
|---|---|---|---|---|---|---|
| 1b (ii) | Prism | identical | Prism graph in the figure | equal | n = 6 ✓ | pass |
| 1d | R | identical | same marks | — | 12, 1,126, 155, 314, 143, n = 6; 20–33% ✓ | pass |
| 1e | R | identical | same marks | — | n = 6; 84 of the 87 OXPHOS subunits ✓ | pass |
| 1f | R | identical | same marks; shipped | — | 2,000, 2,000, 143; "five times" ✓ | pass |
| 1g | R | identical | same marks and values | — | 24 ✓ | pass |
| 1h | R | identical | same marks | — | 0.49, P 0.05 / 0.01, 8,774, 0.2, 20 ✓ | pass |
| 1i | R | identical | same marks; shipped | — | +0.78, 0.25, 0.0052, 0.081, 5,000, n = 12; the six immune genes ✓ | pass |
| ED1a | R | identical | same marks | — | no comparison < 0.05 (smallest 0.061) ✓ | pass |
| ED1b | R | identical | same (rasterised points) | — | 2,648, 0.1, 0.2, 20 ✓ | pass |
| ED1c | R | identical | same (rasterised points, row by row); shipped, re-exported | — | 866, 816, 50 ✓ | pass |
| ED2b | R | identical | same marks | — | 986, nine categories ✓ | pass |
| ED2c | R | identical | same marks | — | 885 (twice), 77% ✓ | pass |
| ED2d | R | identical | same marks | — | 143 ✓ | pass |
| ED2e | R | identical | same (rasterised points) | — | 143 ✓ | pass |
| ED2f | R | identical | same marks | — | 143, seven ✓ | pass |
| ED2g | R | identical | same marks | — | 143, no WT change ✓ | pass |
| ED3a | R | identical | same marks | — | — | pass |
| ED3b | R | identical | same marks | — | 0.43, eight ratios, 24; log2(count + 1) ✓ | pass |
| ED3c | R | identical | same marks | — | — | pass |
| 3g (right) | Prism | identical | Prism | equal | n = 7 ✓ | pass |
| 3h (right, *Cdkn2a*) | Prism | identical | Prism | equal | n = 7, four groups ✓ | pass |
| 3i (left) | Prism | identical | Prism; drawn values measured equal; shipped | equal; distances | 5,000, n = 7 ✓ | pass |
| 3i (right) | Prism | identical | Prism | equal | n = 7 ✓ | pass |
| ED5d | R | identical | same marks | — | 35, 21, +0.90 (0.61), +0.84 (0.70) ✓ | pass |
| 4e | R | identical | same marks and values | — | 15, six, 938, 3,143; twelve, eleven ✓ | pass |
| 4f | R | identical | same marks | — | n as in e ✓ | pass |
| 4g | R | identical | same marks | — | 1,043; four subtypes drawn, Normal-like's 35 ✓ | pass |
| 4h | R | identical | same marks and labels; shipped, re-exported | — | three cohorts; 1,935, 0.85, 1.93 (1.56–2.38) ✓ | pass |
| 4i | R | identical | same marks and labels | — | 1,981 ✓ | pass |
| ED6a | R | identical | same marks; shipped | — | 938, 3,143, seven measures, three cohorts ✓ | pass |
| ED6b | R | identical | same marks | — | — | pass |
| ED6c | R | identical | same marks, three parts | — | 16 rows, seven measures ✓ | pass |
| ED6d | R | identical | same marks | — | 15 genes, four groups ✓ | pass |

The Methods and legend sentences that `docs/2026-11-27_methods_check.md` found to differ from the
code are worded to match it in the snapshot of 09:51 (that document, k). Among them is 1e's
legend, which now says that its gene counts are those of the expression measure and that the
priority score uses the genes with a mapped symbol.

## How this was made

- `gate/final/run.sh` runs the whole gate in order. Placement and marks: `gate/final/locate.R`
  (text), `gate/final/marks.py` (graphics); the
  side-by-sides `gate/final/crops.R`; heatmap colours `gate/final/tilecolours.py`,
  `tilecolours_rows.py` (ED6c, rows paired through their labels); 3i left's drawn values
  `gate/final/svg_segments.py`, `fig3i_left_vector.R`; Prism `gate/final/prism.R`; quoted
  values `gate/final/quoted.R`. Poppler 26.07 (`pdftotext`, `pdftocairo`), Ghostscript through
  `magick`, R 4.6.1, Python 3 (standard library). They were run from `output/scratch_final/item3/`,
  which they write; the tables were copied here.
- The closing session: `gate/final/run_reexports.sh` repeats part a for the panels of the two
  re-exported files, then compares ED1c with both versions row by row (`edfig1c_rows.R`, with the
  earlier ED Fig. 1 as a control) and reads 4h's labels (`fig4h_labels.R`). It was run from
  `output/scratch_closing/item1/`. `gate/final/quoted.R`, in its v2 edition, quotes the snapshot of
  09:51 and was run from `output/scratch_closing/item2/`.
- The figure files' dates and hashes against the earlier ones (`figures/`): Figs. 1, 3 and 4 and
  ED Figs. 1 and 6 changed. ED Fig. 1 and Fig. 4 are compared as re-exported on 27 November (09:57,
  sha256 `3b70ada2…c7dae5`; 09:58, `ec36227f…92a04c`). ED Figs. 2, 3 and 5 are byte-identical to
  the earlier files. Figs. 1 and 3 and ED Fig. 6 draw as at the first reading (identical SVG
  renderings).
