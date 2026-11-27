# Mouse gene symbols: the gap in the BioMart table, a sensitivity run, and the six-gene signature rule

2026-11-27, on `53b39d8` (main, level with origin). Scratch only: no tracked file was changed and
nothing was committed. Everything is under `output/scratch_mouse_symbols/`: the scripts in `scripts/`,
the tables in `tables/`, the two sandboxes in `boxes/`, the logs in `logs/`. Everything outside the
repository was only read.

## How the comparison was made

- **Two sandboxes, one change.** `boxes/shipped` and `boxes/extended` are the committed tree
  (`git archive HEAD`: `R/`, `scripts/`, the mouse entry points) plus MitoCarta3.0 (checksum
  verified). Each runs the mouse chain of `run_all.R`: its 19 `m` scripts in map order, then its 23
  mouse panel scripts, each in its own `Rscript` process with the repo's renv and `here()` pinned to
  the sandbox (`scripts/run_in.R`, `run_chain.sh`). Both ran without a failure (07:20:50 to 07:25:13).
- **The control reproduces the reference.** The shipped sandbox reproduced `output/reference_final`
  exactly: all 24 mouse source-data files byte-identical, all 20 mouse panel PDFs identical once the
  PDF dates are removed. So every difference below comes from the table and nothing else.
- **The extended table.** `data/ortholog_table.rds` gets one row appended for every tested gene the
  table lacks, with the MGI symbol from a source already on this machine. The table's own 19,772 rows
  are kept first and unchanged, so every lookup that takes the first match still finds them. The
  sources are:
  - the count file's own gene names (tumours only; the MEC matrix carries gene and transcript IDs only);
  - then `org.Mm.eg.db` 3.23.0, the lockfile's version (Entrez Gene of 2026-03-18; the first symbol,
    as `R/m58` maps).
- **One table per data set.** The MEC scripts see the table extended by the MEC genes (21,392 rows).
  `R/m52`, the only tumour script that reads the table, sees the table extended by the tumour genes
  (24,208 rows). A shared table would let one data set's added rows shadow the MitoCarta3.0 and alias
  matches the other relies on: a symbol first matched to an MEC-only ID would be lost in the tumours.
- **Collisions.** 14 added MEC genes take a symbol that already names another tested gene. 12 share
  it with a gene in the table: among them both *Pakap* rows and three MitoCarta3.0 genes, *Gcat*,
  *Pde2a* and *Timm10b*, whose old and new Ensembl IDs are both in the Ensembl 95 matrix. The other
  two, both *Lilrb4a*, share it only with each other. Among the tumour rows there are 51, nearly all
  *Gm* and pseudogene names. The code resolves duplicates as it always does: the highest mean or
  |statistic| per symbol, or the first row.
- **Cross-checks.** The gene counts behind the set tables (`scripts/set_genes.R`) were recomputed
  independently. They equal the pipeline's own counts in both sandboxes: fgsea's `size` for all 866
  ED1c sets and `R/m40`'s `n_genes` for all 144 pathways (`scripts/crosscheck.R`).

## 1. Extent

| data (genes tested) | tested | no table symbol | count file's own name | org.Mm.eg.db | own and org differ | given a symbol | none in either | MitoCarta3.0 IDs among them |
|---|---|---|---|---|---|---|---|---|
| MEC (Ensembl 95), the genes DESeq2 tests | 18,523 | 4,400 (23.8%) |    0 | 1620 (21 with >1) |   0 | 1,620 | 2,780 | 23 |
| tumours (Ensembl 115), the genes R/m52 scores (49 tumours) | 15,788 | 3,041 (19.3%) | 3010 | 1509 (32 with >1) |  95 | 3,015 |    26 | 21 |
| tumours, the genes R/m58 tests (21 tumours) | 17,973 | 4,470 (24.9%) | 4419 | 1996 (38 with >1) | 126 | 4,430 |    40 | 20 |
| tumours, either (the rows added to the tumour table) | 17,985 | 4,476 (24.9%) | 4425 | 1998 (38 with >1) | 127 | 4,436 |    40 | 21 |

- **MEC.** 4,400 of the 18,523 tested genes have no symbol in the table; 1,620 of them have one in
  `org.Mm.eg.db`. The other 2,780 have none in either source.
- **MitoCarta3.0 genes in the MEC gap.** 23 are MitoCarta3.0 genes by Ensembl ID, and 20 of them get
  a symbol. Three get none: MitoCarta's ID for *Nudt8*, *Timm8a1* and *Tmlhe*. *Timm8a1* is in no
  MitoPathway, and *Nudt8* is reached through another tested ID (ENSMUSG00000110949, below), so
  *Tmlhe* is the one MitoPathway gene this gap still costs.
- **Tumours.** The count file names nearly all the gap genes. Where it and `org.Mm.eg.db` both have a
  name they differ for 95 (`R/m52`'s genes), and the count file's name was taken. The count file
  names MitoCarta3.0's own IDs for *Nudt8* and *Pde2a* as *Gm49405* and *Gm45837*: in Ensembl 115
  those IDs belong to other genes.
- **Gene tables.** Every gap gene with its candidate symbols is in `tables/extent_genes_*.csv`.

### Genes each figure set loses to the gap, by name

- **MitoPathways, mitoPPS (`R/m08`; Fig. 1e, 1f, ED2d–g; the OXPHOS priority of Fig. 1i).**
  `R/m08` maps IDs to symbols through the table alone, so 38 of the 149 pathways lose genes. The
  extension restores all of them:

  | MitoPathway | genes | lost in shipped (gained) |
  |---|---|---|
  | Mitochondrial central dogma | 229 → 230 | Nsun4 |
  | mtRNA metabolism | 75 → 76 | Nsun4 |
  | mt-rRNA modifications | 16 → 17 | Nsun4 |
  | Translation | 154 → 155 | Nsun4 |
  | Mitochondrial ribosome assembly | 23 → 24 | Nsun4 |
  | Protein import, sorting and homeostasis | 84 → 87 | Afg3l1, Timm8a2, Tomm5 |
  | Protein import and sorting | 46 → 48 | Timm8a2, Tomm5 |
  | TOM | 8 → 9 | Tomm5 |
  | Protein homeostasis | 51 → 53 | Afg3l1, Timm8a2 |
  | Proteases | 28 → 29 | Afg3l1 |
  | Chaperones | 16 → 17 | Timm8a2 |
  | OXPHOS | 149 → 152 | Atp5mc1, Atp5mg, Cox7b |
  | OXPHOS subunits | 84 → 87 | Atp5mc1, Atp5mg, Cox7b |
  | Complex IV | 44 → 45 | Cox7b |
  | CIV subunits | 16 → 17 | Cox7b |
  | Complex V | 22 → 24 | Atp5mc1, Atp5mg |
  | CV subunits | 17 → 19 | Atp5mc1, Atp5mg |
  | Metabolism | 417 → 423 | Acot2, Aldh9a1, Cbr2, Fdxr, Glrx2, Nudt8 |
  | Lipid metabolism | 109 → 111 | Acot2, Fdxr |
  | Cholesterol, bile acid, steroid synthesis | 10 → 11 | Fdxr |
  | Amino acid metabolism | 78 → 79 | Aldh9a1 |
  | GABA metabolism | 5 → 6 | Aldh9a1 |
  | Metals and cofactors | 110 → 113 | Fdxr, Glrx2, Nudt8 |
  | Coenzyme A metabolism | 4 → 5 | Nudt8 |
  | Heme synthesis and processing | 14 → 15 | Fdxr |
  | Fe-S cluster biosynthesis | 22 → 23 | Fdxr |
  | Fe-S-containing proteins | 30 → 31 | Glrx2 |
  | Vitamin metabolism | 46 → 48 | Fdxr, Glrx2 |
  | Vitamin C metabolism | 1 → 2 | Glrx2 |
  | Vitamin D metabolism | 3 → 4 | Fdxr |
  | Detoxification | 45 → 47 | Aldh9a1, Glrx2 |
  | ROS and glutathione metabolism | 25 → 27 | Aldh9a1, Glrx2 |
  | Signaling | 43 → 44 | Ifi27 |
  | Immune response | 4 → 5 | Ifi27 |
  | Mitochondrial dynamics and surveillance | 97 → 100 | Atp5mg, Ifi27, Septin4 |
  | Apoptosis | 30 → 32 | Ifi27, Septin4 |
  | Cristae formation | 10 → 11 | Atp5mg |
  | Apoptosis-PRO | 23 → 25 | Ifi27, Septin4 |

  Still unscored after the extension:
  - *Tmlhe* (carnitine synthesis and transport, metals and cofactors, metabolism), whose Ensembl 95
    ID has no symbol in either source.
  - *Htd2* (type II fatty acid synthesis, lipid metabolism, metabolism), unscored in both runs for
    another reason: the table gives its tested ID the symbol *Rpp14*. The two genes share one locus.
- **The expression measure (`R/m40`: Fig. 1d's 143 pathway changes, the gene counts printed in
  Fig. 1e, the expression axis of 1f, ED2d–e) and Fig. 1d's four sets (`R/m32`).** No gene is lost:
  these scripts fall back on MitoCarta3.0's IDs and on aliases. But *Nudt8* is read from MitoCarta's
  ID, ENSMUSG00000024869, which has no symbol in `org.Mm.eg.db` and belongs to *Gm49405* in
  Ensembl 115. With the extension it is read from ENSMUSG00000110949, the ID that `org.Mm.eg.db` and
  the Ensembl 115 count file call *Nudt8*:

  | set | genes | shipped reads | extended reads |
  |---|---|---|---|
  | Metabolism | 424 → 424 | [ENSMUSG00000024869] | Nudt8 |
  | Metals and cofactors | 114 → 114 | [ENSMUSG00000024869] | Nudt8 |
  | Coenzyme A metabolism | 5 → 5 | [ENSMUSG00000024869] | Nudt8 |

- **The tumour mitoPPS (`R/m52`; Fig. 3i left).** The same *Nudt8* switch, and nothing else. The
  OXPHOS subunits are unchanged:

  | set | genes | shipped reads | extended reads |
  |---|---|---|---|
  | Metabolism | 419 → 419 | [ENSMUSG00000024869] | Nudt8 |
  | Metals and cofactors | 113 → 113 | [ENSMUSG00000024869] | Nudt8 |
  | Coenzyme A metabolism | 5 → 5 | [ENSMUSG00000024869] | Nudt8 |

- **Every gene named in the mouse code.** That is 168 genes, among them the Bcl-2 family lists of
  Fig. 1g, 1h and ED3a–c, the nine ratios and Fig. 1i's pair, checked by the route each script
  takes (`tables/named_genes.csv`). Four are lost and the extension restores them:
  - *Lyz2* and *H2-Aa*, two of the eight immune markers in `R/m42` and `R/m48`. The immune composite
    is the mean of **6**, not 8, genes in the shipped code. It adjusts Fig. 1i's ratio and the
    adjusted columns of ED3b's source data. The epithelial composite has all 7.
  - *Ifi27* and *Septin4*, from the Apoptosis-PRO list `R/m08` adds.

  No Bcl-2 family gene is lost.
- **Library sets of Fig. 1f (`R/m54`, `m56`).** Proliferation goes from 731 to 732 genes: it gains
  *H4c14* and *H4c3* and drops ENSMUSG00000060981, a histone ID it had reached through an alias.
  The other rows keep their genes.
- **Library sets of ED1c (`R/m20`, fgsea).** 292 of the 866 drawn sets gain genes, most of them
  mammary-development sets: *MG_ALV_SAEKI_GSVA* +35 (463 → 498), *TFT_E2F1_CHIPATLAS* +30,
  *MG_MNEC_C3_HENRY* +29, *MG_HS_C2_GARCIASOLA* +28. The OXPHOS sets gain *Atp5mc1*, *Atp5mg* and
  *Cox7b*: *MITOCARTA_OXPHOS_SUBUNITS* 84 → 87, *METAB_OXPHOS_HALLMARK* 196 → 199,
  *METAB_OXPHOS_KEGG* 88 → 91, and *METAB_OXPHOS_REACTOME* 78 → 79 (*Cox7b* only). Every set's lost
  genes, by name, are in `tables/set_genes_summary.csv` (`figure` = "m20 fgsea (ED1c)").
- **GSVA sets of ED2c (`R/m15`).** 240 sets gain genes. Three reach GSVA's five-gene minimum and
  enter the PCA: *MITOCARTA_COENZYME_A_METABOLISM*, *CORE_MITO_AND_MITOCARTA_APOPTOSIS_PRO* and
  *MITOCARTA_IMMUNE_RESPONSE*.
- **The ED5d signature (22 genes) and its 35 genes.** None is lost. `R/m58` maps through
  `org.Mm.eg.db`, not the table, and none of the 35 is in the table's gap; *Lyz2*, a compartment
  marker, is, but `org.Mm.eg.db` maps it.

## 2. The sensitivity run, in one view

- **Source data.** Of the 24 mouse files, 11 are byte-identical in the two runs: 1b (ii), 1g, 1h,
  ED1a, ED2b, ED3a, ED3c, 3g right, 3h right, 3i right and ED5d. The other 13 change
  (`tables/compare_source_data.csv`; every changed cell, shipped beside extended, in
  `tables/compare_cells.csv`; every moved row in `tables/compare_order.csv`).
- **Panels.** Of the 20 mouse PDFs, ten are identical: the eleven files above (less the three Prism
  tables) plus ED1b and ED3b, whose drawn values do not change. The other ten change: 1d, 1e, 1f, 1i,
  ED1c and ED2c–g (`tables/compare_panels.csv`).

## 3. Panel by panel, shipped → extended

Rules applied as the panel scripts apply them (`scripts/panel_stats.R`; `tables/panel_values.csv`,
`panel_marks.csv`, `panel_order.csv`).

**Fig. 1b (ii), 1g, 1h; ED1a, ED2b, ED3a, ED3c; 3g right, 3h right, 3i right; ED5d.** The same genes,
IDs and values, and identical panels.

**Fig. 1d.**
- **Four sets.** Unchanged in genes: 12 mass markers, 1,126 nuclear MitoCarta3.0 genes, 155 nuclear
  OXPHOS genes and 314 biogenesis genes. The nuclear MitoCarta3.0 share moves through *Nudt8*'s ID:
  no mouse's share moves by more than 0.0006 on the panel's axis, where the values lie between about
  2 and 5. The bracket P for that set, 0.00739, is still printed as 0.0074; the other three are
  unchanged.
- **143 pathway changes.** Three move:
  - Coenzyme A metabolism (5 genes, one of them *Nudt8*): 6W 0.379 → 0.445, 12W 0.191 → 0.331;
  - metals and cofactors: 0.367 → 0.370 and 0.179 → 0.186;
  - metabolism: 0.385 → 0.386 and 0.213 → 0.215.

  The medians move from 0.429 to 0.430 (6W) and from 0.227 to 0.229 (12W).

**Fig. 1e.** The genes in the labels are unchanged; under the extension the mitoPPS behind every row
is scored on exactly the genes the label counts. Marks: two symbols at 12W go from filled to open.
Order (group, then the 6W change): unchanged.

| row | label (expression genes) | mitoPPS genes | 6W change | 6W BH P | 6W mark | 12W change | 12W BH P | 12W mark |
|---|---|---|---|---|---|---|---|---|
| Mitochondrial translation | 155 | 154 → 155 | 0.117 → 0.115 | 0.0418 → 0.0421 | filled | 0.048 → 0.048 | 0.2901 → 0.2970 | open |
| Mitochondrial transcription |   9 | 9 | 0.192 → 0.194 | 0.0301 → 0.0288 | filled | 0.103 → 0.106 | 0.1581 → 0.1435 | open |
| Chaperones |  17 | 16 → 17 | 0.265 → 0.266 | 0.0387 → 0.0387 | filled | 0.189 → 0.191 | 0.0147 → 0.0262 | filled |
| Serine metabolism |   4 | 4 | 0.212 → 0.213 | 0.0158 → 0.0179 | filled | 0.167 → 0.170 | 0.0317 → 0.0349 | filled |
| Folate and 1C metabolism |  21 | 21 | 0.090 → 0.091 | 0.0304 → 0.0288 | filled | 0.056 → 0.059 | 0.1711 → 0.1515 | open |
| OXPHOS subunits |  87 | 84 → 87 | 0.112 → 0.113 | 0.2739 → 0.2819 | open | 0.069 → 0.071 | 0.1751 → 0.1680 | open |
| Dynamics and surveillance | 100 | 97 → 100 | -0.156 → -0.159 | 0.0276 → 0.0258 | filled | -0.143 → -0.141 | 0.0491 → 0.0540 | **filled → open** |
| Fission |  15 | 15 | -0.202 → -0.200 | 0.0158 → 0.0179 | filled | -0.113 → -0.110 | 0.0799 → 0.0860 | open |
| Apoptosis |  32 | 30 → 32 | -0.247 → -0.253 | 0.0426 → 0.0421 | filled | -0.236 → -0.232 | 0.0558 → 0.0558 | open |
| Calcium homeostasis |  22 | 22 | -0.075 → -0.074 | 0.0265 → 0.0258 | filled | -0.049 → -0.047 | 0.0204 → 0.0323 | filled |
| SLC25A carriers |  47 | 47 | -0.113 → -0.112 | 0.0311 → 0.0302 | filled | -0.102 → -0.099 | 0.0491 → 0.0540 | **filled → open** |

**Fig. 1f.**
- **Rows.** Only Proliferation changes: 731 → 732 genes; expression change −0.0472 → −0.0479 (WT)
  and −0.1494 → −0.1501 (MYC+); WT percentile among the random sets 1.70 → 0.95, still outside
  2.5–97.5, so still filled. The other five rows keep their genes, values and fills, and the order is
  unchanged.
- **Bracket and text.** The bracket stays P < 0.0005. The text's "five times greater" becomes 5.32
  (was 5.40).
- **Scatter of the 143 pathways.** Every priority change (y) moves, the largest being Immune response
  in WT, 0.110 → −0.014. Three expression changes (x) move, those of the *Nudt8* pathways. The
  printed r stays 0.79 (WT, 0.792 → 0.791) and 0.86 (MYC+, 0.858 → 0.862). The three named pathways
  move by at most 0.0015 in priority.

**Fig. 1i.**
- **Mice.** Every mouse's OXPHOS priority (x, z-scored) moves, by at most 0.062. Every adjusted ratio
  (y) moves, by at most 0.167, because the immune composite now has its 8 genes. The unadjusted
  ratios are unchanged.
- **Lines and panel label.** Fit lines: WT from (−1.397, −0.384)–(1.448, −0.237) to
  (−1.363, −0.370)–(1.448, −0.223); MYC+ from (−0.748, −0.584)–(2.936, 2.474) to
  (−0.724, −0.567)–(2.949, 2.449). The printed MYC+ R² goes from 0.73 to 0.74.
- **Legend.** Difference in slope +0.78 → **+0.77**, s.e. 0.25 (0.245 → 0.246), P = 0.0052 →
  **0.0059**, permutation P = 0.081 → **0.084**.

**ED1b.** The drawn values are unchanged. In the source data, 127 of the 216 genes listed without a
name gain one; the panel prints no gene names.

**ED1c.**
- **Sets.** Still 866 (816 + 50). 292 change their genes; the same sizes apply in both contrasts.
- **NES.** The median |change| is 0.027 (6W) and 0.028 (12W). Five sets change sign:
  - *MG_HS_C2_GARCIASOLA*, 6W: −1.25 → +1.05, the largest change (156 → 184 genes);
  - *APOP_MODULATION_WP*, 6W: +0.73 → −0.95;
  - *MG_CLUSTER_VI_PAL2017*, 12W: −0.95 → +0.87;
  - *MG_TEB_VS_DUCTAL_HS_GRAY_DN*, 12W: −0.96 → +0.93;
  - *HALLMARK_HEME_METABOLISM*, 12W: −0.90 → +0.84.
- **Marks.** None: points are coloured by contrast only. Sets with within-category BH P < 0.05, which
  are not drawn, go from 697 to 705 (6W) and from 653 to 660 (12W).
- **Order.** Programmes are ordered by the median 6W NES. OXPHOS (2.415 → 2.443) and curated
  mitochondrial (2.432 → 2.427) swap the top two rows; the other eleven keep their places.

**ED2c.**
- **Sets.** 885 → **888** (the three sets above).
- **Shares.** PC1 76.54% → 76.65% (printed 77), PC2 8.03% → 7.91% (printed 8).
- **Labelled sets, rank by |PC1 loading|.** OXPHOS 114 → 117, MYC (Felsher) 304 → 306, MYC V1
  358 → 357, cell cycle 409 → 408, E2F targets 450 → 447, glutathione 585 → 590. Their loadings move
  by at most 0.002.
- **The axis is still led by mitochondrial sets.** The top 20 loadings are all constructed
  mitochondrial sets in both runs; the top 100 are 94 constructed mitochondrial, 5 MitoCarta3.0 and
  1 other in both. Group means move by at most 0.04.

**ED2d.** 143 pathways. The printed slope stays 0.64 (0.644 → 0.643); the printed R² goes from
**0.79 to 0.82**. The largest change of any point is Immune response at 6W, +0.373 → +0.130: the
pathway grows from 4 to 5 genes with *Ifi27* (mean normalised count 427, beside *C1qbp* 830, *Mavs*
222, *Nlrx1* 193 and *Acod1* 7).

**ED2e.** The printed r goes from **−0.02 to −0.04** (left) and from **0.69 to 0.72** (right).

**ED2f, ED2g.** Stars: ED2f 33 → 36, ED2g 10 → 8. ED2g's legend claim that no WT change reached
BH P < 0.05 still holds (smallest WT BH P 0.120 → 0.107).

| panel | pathway | change |
|---|---|---|
| ED2f | Fe-S cluster biosynthesis (BH P 0.0525 -> 0.0421) | star gained |
| ED2f | Protein import, sorting and homeostasis (BH P 0.0525 -> 0.0479) | star gained |
| ED2f | Signaling (BH P 0.0525 -> 0.0479) | star gained |
| ED2g | Cholesterol, bile acid, steroid synthesis (BH P 0.0363 -> 0.0995) | star lost |
| ED2g | Chaperones (BH P 0.0443 -> 0.0520) | star lost |

Order: 81 of the 143 pathways change rank in ED2f and 94 in ED2g. The seven top-level MitoPathways,
circled and named, move by at most 2 ranks in ED2f and 6 in ED2g. The largest moves:

| panel | pathway | rank |
|---|---|---|
| ED2g | Immune response | 13 → 89 |
| ED2g | mt-rRNA modifications | 93 → 67 |
| ED2f | Immune response | 2 → 25 |
| ED2g | Apoptosis-PRO | 33 → 48 |
| ED2g | Mitochondrial ribosome assembly | 65 → 52 |
| ED2f | GABA metabolism | 115 → 103 |
| ED2f | TOM | 43 → 32 |
| ED2f | Vitamin D metabolism | 51 → 41 |
| ED2f | Mitochondrial ribosome assembly | 66 → 76 |
| ED2f | mt-rRNA modifications | 103 → 113 |

**ED3b.** The drawn ratios, the 0.43 line and the filled marks (6W P < 0.05) are unchanged. The
source data's composite-adjusted columns, which are not drawn, change because the immune composite
gains *Lyz2* and *H2-Aa*. None of them crosses 0.05:

| ratio | 6W effect, adjusted | P | interaction, adjusted | P  |
|---|---|---|---|---|
| Bax:Bcl2l1 | 0.851 → 0.854 | 0.0001 → 0.0001 | -0.319 → -0.331 | 0.1846 → 0.1766 |
| Bbc3:Bcl2l1 | 0.605 → 0.602 | 0.0018 → 0.0023 | -0.613 → -0.622 | 0.0170 → 0.0174 |
| Bcl2l11:Bcl2l1 | 0.053 → 0.065 | 0.7862 → 0.7521 | -0.068 → -0.098 | 0.8042 → 0.7349 |
| Bak1:Bcl2l1 | 0.590 → 0.592 | 0.0190 → 0.0201 | -0.373 → -0.383 | 0.2633 → 0.2547 |
| Bid:Bcl2l1 | 0.848 → 0.873 | 0.0132 → 0.0125 | -0.417 → -0.458 | 0.3504 → 0.3127 |
| Bmf:Bcl2l1 | 0.188 → 0.166 | 0.5094 → 0.5573 | -0.350 → -0.331 | 0.3868 → 0.4079 |
| Pmaip1:Bcl2l1 | 0.002 → -0.005 | 0.9940 → 0.9808 | 0.523 → 0.501 | 0.0790 → 0.1177 |
| Bax:Mcl1 | 0.404 → 0.402 | 0.0218 → 0.0236 | 0.031 → 0.027 | 0.8916 → 0.9071 |
| Bbc3:Mcl1 | 0.158 → 0.151 | 0.3161 → 0.3414 | -0.263 → -0.264 | 0.2391 → 0.2389 |

**Fig. 3i left** (drawn in Prism from this table; the OXPHOS-subunit genes are unchanged, the
mitoPPS moves through *Nudt8*'s ID):

| arm | control | difference of medians | 95% interval | excludes 0 |
|---|---|---|---|---|
| BclxL | EV | -0.0207 → -0.0206 | -0.0502 to 0.0609 → -0.0499 to 0.0606 | no → no |
| KOPgc1a | KOEV | 0.0711 → 0.0711 | -0.0644 to 0.1054 → -0.0645 to 0.1049 | no → no |
| NTPgc1a | NTEV | 0.0530 → 0.0531 | 0.0304 to 0.1155 → 0.0305 to 0.1155 | yes → yes |
| Pgc1a_BclxL | BclxL | 0.5699 → 0.5703 | 0.4746 to 0.6218 → 0.4747 to 0.6219 | yes → yes |

**ED5d, beyond the table.** `R/m58` does not read the table, so the sensitivity leaves ED5d
identical. `R/m58` has a gap of its own: 2,488 of its 17,973 tested genes have no `org.Mm.eg.db`
symbol, and 2,448 of those have a name in the count file. None of them is one of the 35 genes or a
compartment marker. A separate run, `boxes/m58_filled`, gave those 2,448 their count-file names, a
change to `R/m58`'s map that is outside the requested one. The drawn values stay identical; the
legend's set test moves:
- against Bcl-xL + EV: NES +0.90 → +0.92, P = 0.61 → 0.57;
- against EV + EV: NES +0.84 → +0.86, P = 0.70 → 0.65.

### Every quoted number of the mouse panels, text and Methods, side by side

From the final gate's list (`gate/final/quoted.R`, read from each sandbox:
`scripts/quoted_box.R`; `tables/quoted_side_by_side.csv`).

| where | quoted | printed | shipped | extended | as printed |
|---|---|---|---|---|---|
| Main (Fig. 1a-c paragraph) | reduced to around half | 0.5 | 0.4872 | 0.4872 | yes |
| Main (Fig. 1d-f paragraph) | Across 885 gene sets | 885 | 885 | 888 | **no** |
| Main (Fig. 1d-f paragraph) | a single axis carried 77% of the variance | 77 | 76.54 | 76.65 | yes |
| Main (Fig. 1d-f paragraph) | Myc raised mitochondrial content by 20-33% (lower end) | 20 | 19.99 | 19.99 | yes |
| Main (Fig. 1d-f paragraph) | Myc raised mitochondrial content by 20-33% (upper end) | 33 | 32.63 | 32.63 | yes |
| Main (Fig. 1d-f paragraph) | the reduction was five times greater than the decline in the proliferative signature | 5 | 5.399 | 5.317 | yes |
| Fig. 1b legend | n = 6 mice per group | 6 | 6 | 6 | yes |
| Fig. 1d legend | 12 mitochondrial mass markers | 12 | 12 | 12 | yes |
| Fig. 1d legend | 1,126 nuclear MitoCarta3.0 genes | 1126 | 1,126 | 1,126 | yes |
| Fig. 1d legend | 155 nuclear OXPHOS genes | 155 | 155 | 155 | yes |
| Fig. 1d legend | 314 mitochondrial biogenesis genes | 314 | 314 | 314 | yes |
| Fig. 1d legend | each of 143 nuclear MitoPathways | 143 | 143 | 143 | yes |
| Fig. 1f legend | 2,000 random gene sets | 2000 | 2,000 | 2,000 | yes |
| Fig. 1f legend | 2,000 paired draws of matched sets | 2000 | 2,000 | 2,000 | yes |
| Fig. 1f legend | 143 nuclear MitoPathways | 143 | 143 | 143 | yes |
| Fig. 1g legend | z-scored per gene across all 24 mice | 24 | 24 | 24 | yes |
| Fig. 1h legend | 0.49 times the 6W log2 fold change | 0.49 | 0.4872 | 0.4872 | yes |
| Fig. 1h legend | P = 0.05 | 0.05 | 0.05000 | 0.05000 | yes |
| Fig. 1h legend | P = 0.01 | 0.01 | 0.01000 | 0.01000 | yes |
| Fig. 1h legend | among the 8,774 genes | 8774 | 8,774 | 8,774 | yes |
| Fig. 1h legend | /log2 fold change/ >= 0.2 | 0.2 | 0.2000 | 0.2000 | yes |
| Fig. 1h legend | mean normalised count >= 20 | 20 | 20 | 20 | yes |
| Fig. 1i legend | Difference in slope, +0.78 | +0.78 | 0.7788 | 0.7688 | **no** |
| Fig. 1i legend | (s.e. 0.25) | 0.25 | 0.2452 | 0.2461 | yes |
| Fig. 1i legend | P = 0.0052 (two-sided t-test) | 0.0052 | 0.005232 | 0.005857 | **no** |
| Fig. 1i legend | P = 0.081 (one-sided, against 5,000 permutations) | 0.081 | 0.08140 | 0.08400 | **no** |
| Fig. 1i legend | 5,000 permutations | 5000 | 5,000 | 5,000 | yes |
| Fig. 1i legend | n = 12 mice per genotype | 12 | 12 | 12 | yes |
| ED Fig. 1a legend | No comparison reached P < 0.05 (independent hypothesis weighting-adjusted) | No comparison reached P < 0.05 (independent hypothesis weighting-adjusted) | — | — | yes |
| ED Fig. 1b legend | the 2,648 genes changed by Myc at 6W | 2648 | 2,648 | 2,648 | yes |
| ED Fig. 1b legend | IHW-adjusted P < 0.1 | 0.1 | 0.1000 | 0.1000 | yes |
| ED Fig. 1b legend | /log2 fold change/ >= 0.2 | 0.2 | 0.2000 | 0.2000 | yes |
| ED Fig. 1b legend | mean normalised count >= 20 | 20 | 20 | 20 | yes |
| ED Fig. 1c legend | 866 gene sets | 866 | 866 | 866 | yes |
| ED Fig. 1c legend | 816 from the custom gene-set library | 816 | 816 | 816 | yes |
| ED Fig. 1c legend | 50 MSigDB Hallmarks | 50 | 50 | 50 | yes |
| ED Fig. 2b legend | number of gene sets per category (986 sets) | 986 | 986 | 986 | yes |
| ED Fig. 2c legend | 885 sets (PCA) | 885 | 885 | 888 | **no** |
| ED Fig. 2c legend | of the 885 sets, ranked | 885 | 885 | 888 | **no** |
| ED Fig. 2d legend | 143 nuclear MitoPathways | 143 | 143 | 143 | yes |
| ED Fig. 2e legend | 143 nuclear MitoPathways | 143 | 143 | 143 | yes |
| ED Fig. 2f legend | 143 nuclear MitoPathways | 143 | 143 | 143 | yes |
| ED Fig. 2g legend | 143 nuclear MitoPathways | 143 | 143 | 143 | yes |
| ED Fig. 2f legend | the seven top-level MitoPathways | 7 | 7 | 7 | yes |
| ED Fig. 2g legend | no WT change reached it (adjusted P < 0.05) | no WT change reached it (adjusted P < 0.05) | — | — | yes |
| ED Fig. 3b legend | multiplied by 0.43 | 0.43 | 0.4291 | 0.4291 | yes |
| ED Fig. 3b legend | excluding Bbc3:Bcl2l1 (the ratios fitted) | 8 | 8 | 8 | yes |
| ED Fig. 3b legend | across 24 mice | 24 | 24 | 24 | yes |
| Fig. 3g legend | n = 7 randomly chosen tumours per group | 7 | 7 | 7 | yes |
| Fig. 3h legend | Cdkn2a mRNA (n = 7 tumours per group | 7 | 7 | 7 | yes |
| Fig. 3h legend | in the four groups shown | 4 | 4 | 4 | yes |
| Fig. 3i legend | 5,000 bootstrap resamples | 5000 | 5,000 | 5,000 | yes |
| Fig. 3i legend | n = 7 tumours per arm in both | 7 | 7 | 7 | yes |
| ED Fig. 5d legend | Expression of 35 genes | 35 | 35 | 35 | yes |
| ED Fig. 5d legend | z-scored per gene across the 21 tumours | 21 | 21 | 21 | yes |
| ED Fig. 5d legend | normalised enrichment score +0.90 against Bcl-xL + EV | +0.90 | 0.8985 | 0.8985 | yes |
| ED Fig. 5d legend | (P = 0.61) against Bcl-xL + EV | 0.61 | 0.6078 | 0.6078 | yes |
| ED Fig. 5d legend | normalised enrichment score +0.84 against EV + EV | +0.84 | 0.8394 | 0.8394 | yes |
| ED Fig. 5d legend | (P = 0.70) against EV + EV | 0.70 | 0.6980 | 0.6980 | yes |
| Methods, RNA-seq | The 24 MEC samples | 24 | 24 | 24 | yes |
| Methods, RNA-seq | (six mice per age and genotype) | 6 | 6 | 6 | yes |
| Methods, RNA-seq | retaining genes with at least 10 counts in at least four samples | retaining genes with at least 10 counts in at least four samples | — | — | yes |
| Methods, gene sets | 986 sets | 986 | 986 | 986 | yes |
| Methods, gene sets | in nine categories | 9 | 9 | 9 | yes |
| Methods, gene sets | multilevel method (eps = 0, sets of 10 to 500 genes) | multilevel method (eps = 0, sets of 10 to 500 genes) | — | — | yes |
| Methods, gene sets | the 50 MSigDB Hallmark sets | 50 | 50 | 50 | yes |
| Methods, PCA | (885 sets) | 885 | 885 | 888 | **no** |
| Methods, PCA | four mitochondrial gene sets | 4 | 4 | 4 | yes |
| Methods, mitoPPS | the 13 mtDNA-encoded genes | 13 | 13 | 13 | yes |
| Methods, mitoPPS | 143 nuclear MitoPathways | 143 | 143 | 143 | yes |
| Methods, random sets | 2,000 random gene sets | 2000 | 2,000 | 2,000 | yes |
| Methods, random sets | 20 equal-sized bins | 20 | 20 | 20 | yes |
| Methods, random sets | 2,000 paired draws | 2000 | 2,000 | 2,000 | yes |
| Methods, attenuation | IHW-adjusted P < 0.1 | 0.1 | 0.1000 | 0.1000 | yes |
| Methods, attenuation | absolute log2 fold change of at least 0.2 | 0.2 | 0.2000 | 0.2000 | yes |
| Methods, attenuation | mean normalised count of at least 20 | 20 | 20 | 20 | yes |
| Methods, ratios | nine pro-apoptotic to anti-apoptotic Bcl-2 family gene pairs | 9 | 9 | 9 | yes |
| Methods, ratios | over the eight ratios other than Bbc3:Bcl2l1 | 8 | 8 | 8 | yes |
| Methods, ratios | epithelial (7 genes) and immune (8 genes) marker composites | epithelial (7 genes) and immune (8 genes) marker composites | — | — | yes |
| Methods, ratios | 5,000 permutations | 5000 | 5,000 | 5,000 | yes |
| Methods, orthotopic | seven randomly selected tumours per group | 7 | 7 | 7 | yes |
| Methods, orthotopic | The analyses used 49 tumours | 49 | 49 | 49 | yes |
| Methods, orthotopic | 5,000 bootstrap resamples | 5000 | 5,000 | 5,000 | yes |
| Methods, orthotopic | the 21 tumours of the vector series | 21 | 21 | 21 | yes |
| Methods, orthotopic | at least 10 counts in at least two tumours | at least 10 counts in at least two tumours | — | — | yes |
| Methods, orthotopic | the 22-gene signature | 22 | 22 | 22 | yes |

## 4. The six-gene signature rule

The Methods: "The signature comprised the six MitoCarta3.0 members of the twelve whose partial
Spearman correlation with OXPHOS at fixed proliferation, averaged over the two cohorts, was at least
0.20 in absolute value."

**Method.** Computed from `R/x47`'s saved frame (`output/reference_final/derived/
e47_mutual_adjustment.rds`, the tumours it analyses: TCGA-BRCA 938, SCAN-B 3,143), with the twelve
as `R/x47:22-24` names them. The partial Spearman is computed from each cohort's Spearman matrix and
cross-checked by correlating rank residuals (equal to 1e-10). The sentence does not say which OXPHOS
score it means, so both are given (`scripts/signature.R`, `tables/signature_rule.csv`).

**OXPHOS level** (GSVA score of the OXPHOS subunits): the rule returns exactly `R/x47:26`'s six, with
its signs.

| gene | group | MitoCarta3.0 | TCGA-BRCA | SCAN-B | mean | rule | code's six |
|---|---|---|---|---|---|---|---|
| BAD | BH3-only | yes | +0.527 | +0.483 | +0.505 | in | in (+1) |
| BCL2L1 | anti-apoptotic | yes | +0.427 | +0.348 | +0.387 | in | in (+1) |
| BIK | BH3-only | yes | +0.334 | +0.216 | +0.275 | in | in (+1) |
| BBC3 | BH3-only | yes | +0.370 | +0.170 | +0.270 | in | in (+1) |
| MCL1 | anti-apoptotic | yes | -0.237 | -0.289 | -0.263 | in | in (-1) |
| BMF | BH3-only | no | -0.208 | -0.225 | -0.217 | out | — |
| BID | BH3-only | yes | +0.324 | +0.091 | +0.208 | in | in (+1) |
| BCL2L11 | BH3-only | yes | -0.327 | -0.021 | -0.174 | out | — |
| BCL2 | anti-apoptotic | yes | -0.162 | -0.075 | -0.119 | out | — |
| PMAIP1 | BH3-only | yes | -0.159 | -0.060 | -0.109 | out | — |
| BCL2L2 | anti-apoptotic | yes | -0.138 | -0.007 | -0.072 | out | — |
| BCL2A1 | anti-apoptotic | yes | -0.011 | -0.106 | -0.058 | out | — |

**OXPHOS priority** (mitoPPS): the rule returns four. *BID* (0.179) and *BIK* (0.155) fall below
0.20.

| gene | group | MitoCarta3.0 | TCGA-BRCA | SCAN-B | mean | rule | code's six |
|---|---|---|---|---|---|---|---|
| BAD | BH3-only | yes | +0.449 | +0.422 | +0.435 | in | in (+1) |
| BCL2L1 | anti-apoptotic | yes | +0.332 | +0.304 | +0.318 | in | in (+1) |
| MCL1 | anti-apoptotic | yes | -0.223 | -0.254 | -0.238 | in | in (-1) |
| BBC3 | BH3-only | yes | +0.294 | +0.159 | +0.227 | in | in (+1) |
| BID | BH3-only | yes | +0.292 | +0.065 | +0.179 | out | in (+1) |
| BCL2L11 | BH3-only | yes | -0.294 | -0.023 | -0.159 | out | — |
| BIK | BH3-only | yes | +0.243 | +0.067 | +0.155 | out | in (+1) |
| BMF | BH3-only | no | -0.107 | -0.058 | -0.082 | out | — |
| BCL2L2 | anti-apoptotic | yes | -0.136 | -0.006 | -0.071 | out | — |
| BCL2 | anti-apoptotic | yes | -0.098 | -0.034 | -0.066 | out | — |
| BCL2A1 | anti-apoptotic | yes | +0.070 | +0.006 | +0.038 | out | — |
| PMAIP1 | BH3-only | yes | -0.085 | +0.018 | -0.034 | out | — |

**Margins and the membership test.**
- *BID* passes by 0.008 (TCGA-BRCA +0.324, SCAN-B +0.091), and *BCL2L11* is the nearest member below
  (−0.174).
- *BMF* has |mean| 0.217 and is excluded only because it is not a MitoCarta3.0 member. That matches
  the sentence's "MitoCarta3.0 members" and the text's "six of the eleven mitochondrial family
  members".

**Wording.** "with the OXPHOS level score (GSVA of the OXPHOS subunits)" would make the sentence
exact.

## For the author

- **Methods, Bcl-2 family ratios.** "epithelial (7 genes) and immune (8 genes) marker composites":
  the shipped code builds the immune composite from 6 genes (*Lyz2* and *H2-Aa* have no symbol in the
  table). Write "immune (6 genes)", or change the code. The extended run, which has all 8 together
  with the extended mitoPPS, gives the Fig. 1i numbers above; it does not separate the two effects.
- **Methods, BCL-2 family models.** Name the OXPHOS score in the signature rule (level).
- **This sensitivity.** It changes no conclusion (below). If the code were changed to close the gap,
  these would follow:
  - Fig. 1i's legend: +0.77, P = 0.0059, permutation P = 0.084, and MYC+ R² 0.74;
  - "885 sets" becomes 888 (text, ED2c legend twice, Methods);
  - Fig. 1e: two open symbols at 12W;
  - ED2d R² 0.82; ED2e r −0.04 and 0.72;
  - ED2f gains three stars and ED2g loses two;
  - ED1c's top two programmes swap places.

---

Conclusions: none drawn from a mouse panel changes. What changes is marks at the BH P = 0.05 line (two Fig. 1e symbols at 12W open, 0.049 → 0.054; three ED2f stars gained, 0.0525 → 0.042–0.048; two ED2g stars lost, 0.044 → 0.052 and, the one clear move, *Cholesterol, bile acid, steroid synthesis* 0.036 → 0.100), legend numbers (Fig. 1i +0.78 → +0.77, P = 0.0052 → 0.0059, permutation P = 0.081 → 0.084; 885 → 888 sets), panel labels (ED2d R² 0.79 → 0.82; ED2e r −0.02 → −0.04, 0.69 → 0.72; 1i R² 0.73 → 0.74; 1f "Proliferation (731)" → "(732)") and ED1c's top-two programme order. Every claim the text and legends make from Fig. 1d–i, 3g–i and ED Figs. 1–3 and 5d still holds.
Largest change: among plotted values, the 6W NES of *MG_HS_C2_GARCIASOLA* in ED1c, −1.25 → +1.05 (it gains 28 genes); among the mitoPPS, Immune response at 6W, +0.373 → +0.130 (ED2f rank 2 → 25); among quoted statistics, Fig. 1i's P = 0.0052 → 0.0059 (and the PCA's 885 → 888 sets).
Signature rule: it reproduces exactly the six genes and their signs (BBC3, BID, BIK, BAD, BCL2L1, MCL1) when OXPHOS is the level score (GSVA), with BID passing at 0.208; with OXPHOS priority (mitoPPS) it returns only four.
