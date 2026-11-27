# Panel manifest

Seed file for `myc_oxphos_paper`. Built from the figure legends of the Nat Metab
draft (`11.8.26_MK_Myc_Paper`, tab "Nat metab version"), 2026-11-08.

v2, 2026-11-12: aligned with the consolidation plan
(`docs/consolidation/CONSOLIDATION_myc_v4.md`). The figure tables, scope, code
standard and `data/` policy are unchanged. The session mechanics moved to the
plan, which now owns the workspace and the fence; the inventory record gains a
`drawn` field.

v3, 2026-11-13: Extended Data Fig. 5 added from the final assembled figure and
its legend; 33 code panels. Reconciled against the legends of the Nat Metab tab
at the Doc revision of 2026-11-13 10:59 UTC (snapshot
`~/work/myc_consolidation/manuscript/2026-11-13_nat_metab_tab.md`): no
differences in panels, lettering, content or class.

v3.1, 2026-11-13: the combined summary gains a seventh part, the shared
objects behind the orthotopic tumour panels.

v4, 2026-11-14: the inventory (`docs/<date>_pipeline_summary.md`, three notes
under `docs/inventory/`) filled the `script` column; the three `?` cells are
settled from it; the entry points the chains actually terminate at are added
to "What goes in `data/`"; the open items are closed; manuscript actions
extended.

v4.1, 2026-11-16: manuscript actions from the gate (3i left, ED1c).

v4.2, 2026-11-26: manuscript action from the symbol map in the neoadjuvant
scores (4i, ED6a).

v5, 2026-11-27: the Fig. 4 code panels take the manuscript's letters, each one
letter earlier.

| panel | until v4.2 | from v5 |
|---|---|---|
| BCL-2 family heatmap | 4f | 4e |
| *BBC3*:*BCL2L1* vs OXPHOS priority | 4g | 4f |
| *BCL2L1* and *MCL1* with *MYC* amplification | 4h | 4g |
| pCR odds ratios | 4i | 4h |
| METABRIC hazard ratios | 4j | 4i |

The bench panels before them, 4a–4e until v4.2, become 4a–4d, as the code
panels' letters imply (not checked against the manuscript here). The panel
scripts, `source_data/` and the panel PDFs carry the new letters
(`scripts/fig4ij.R` is now `scripts/fig4hi.R`), and so do `run_all.R`, the
READMEs, the script map and the workflow; the gate scripts read folders
written before the change under the old names (`gate/panel_names.R`). The
version entries above and the records of earlier steps (`docs/gate*`, the
build notes before 2026-11-27, `docs/inventory/`, the pipeline summary, the
rulings, the sensitivity check) keep the old letters. The rest of this file
uses the new ones, but for the names of source scripts and objects
(`E50_fig4g_in_fig1g_style.R` and E50's `fig4g` variant,
`e49_signature_and_fig4g.rds`), which keep the letters of the source
repositories.

v5.1, 2026-11-27: the data of the same pass (`docs/build/tidy_notes.md`, last
section). The orthotopic count matrix holds the 49 tumours analysed; the
CollecTRI MYC regulon ships as its 891 edges; the MitoCarta workbooks are
fetched from the Broad Institute; the library is cited as v1.0.1. No computed
value moved.

v5.2, 2026-11-27: against the manuscript as submitted (`docs/gate_final.md`,
`docs/2026-11-27_methods_check.md`). Every code panel letter of the legends and
Methods is the one below, and so are the bench letters 4a–4d; the legend's 4d is
lung colonisation by EV or Ndi1 cells over 21 days (bioluminescence), not
"representative lungs". Of the manuscript actions below: 3i left and ED6a are
done (the final figures draw the code's values); **4h and ED1c are not**: their
final figure files carry the earlier versions, and the text still quotes the
pooled contrast's interval as 1.56–2.39 (the code: 1.56–2.38).

v5.3, 2026-11-27: 4h and ED1c are done as well. The final figure files
re-exported on 27 November, `NM_Extended_Data_Fig1.pdf` (09:57) and
`NM_Fig4.pdf` (09:58), draw the shipped panels, and the text (the snapshot of
09:51 UTC) quotes the pooled contrast's interval as 1.56–2.38
(`docs/gate_final.md`, closing session). Their two manuscript actions below
are marked done.

Every panel of the final manuscript appears below, marked `code` or `bench`.
Only `code` rows enter this repository. A panel not listed here does not enter
this repository, whatever exists for it in the source repos.

The `script` column names a panel's plotting script, and the inventory session
fills it alongside the chain of analysis behind it. Rows marked `?` are settled
by the session where its `output file` and `visual match` checks can settle
them, and by the author otherwise.

---

## Scope

Three layers sit between raw sequencing and a published panel.

| layer | example | in this repo |
|---|---|---|
| raw reads to counts | nf-core, STAR, RSEM | no, cited in Methods with versions and settings |
| counts to derived quantities | DESeq2 contrasts, gene-set scoring, mitoPPS, model fits, resampling | yes |
| derived quantities to panel | the plotting call | yes |

The middle layer is the custom code a journal's code-availability policy is
about, and it holds this paper's non-obvious decisions: the mitoPPS
implementation with its two modifications to MitoCarta, the
distance-from-the-attenuation-line statistic, the empirical tests against
matched random sets, the bootstrap across arms, and the six-gene composite.
None of these can be rebuilt from a Methods paragraph, so none can be left out.

Entry points differ by side. Mouse analysis starts from the committed count
matrix. Human analysis starts from a documented download and access step,
because those matrices are too large to commit and METABRIC is controlled
access. Committed derived scores let the panels run either way.

## How the code is written

Not as the scripts that did the analysis. As the minimum that produces the
published quantity, and then the panel.

- One script per panel for the plotting layer, named for the panel.
- Analysis scripts named for what they compute, shared where several panels
  rest on one computation.
- One opening line stating what a script produces. Nothing else by way of
  comment.
- No rationale, no interpretation, no discussion of results, no alternatives
  considered, no superseded code, no `if (FALSE)` sandbox blocks.
- No exploratory branches, no diagnostics, no gates, no checks that do not
  change the output.

If a line can be deleted and the output is unchanged, delete it.

## What goes in `data/`

Two kinds of file, and the difference decides whether this repository is worth
cloning.

**Entry points** are what the analysis starts from: the mouse count matrix, the
GMTs and the gene-to-pathway mapping. These commit, so the mouse analysis runs
from counts and nothing downstream of them is shipped pre-computed.

The inventory found the chains terminating at four more files that the list
above did not name. They are entry points and commit alongside the others,
each with its date and, where one exists, its checksum:

- the second mouse count matrix, `salmon.merged.gene_counts.tsv` (the 49
  orthotopic tumours analysed, cut in v5.1 from the 67 sequenced; 3g right,
  3h right, 3i, ED5d);
- the mouse ortholog table cached from a BioMart query on 2026-02-07, with no
  Ensembl release pinned, which 16 mouse panels rest on; the cached table is
  the entry point, and the README says the release is unrecorded;
- the MSigDB Hallmark sets, read at run time through `msigdbr` on both sides
  with no version in the code; they ship as a GMT written once from the
  installed package, with the msigdbr version and MSigDB release recorded,
  and the scripts read the file;
- the CollecTRI MYC regulon from OmniPath (2026-08-28, SHA-256 pinned), on
  ED6a and ED6c and under the validation scores; its 891 MYC edges ship
  (v5.1), their inclusion confirmed by the CollecTRI principal investigators.

`org.Mm.eg.db`, read by the mouse symbol helper, is a Bioconductor annotation
package; the lockfile pins it.

**Checkpoints** are saved outputs of the analysis, shipped only where the entry
point cannot be obtained freely. The human per-sample analysis table and the
GISTIC calls are checkpoints, because those cohort matrices are large and
METABRIC is controlled access, so without them a reader cannot draw Fig. 4 at
all.

Commit an entry point wherever one can be committed, and a checkpoint only
where it cannot. The asymmetry between the mouse and the human side is real,
and it goes in the README rather than being smoothed over.

Referenced rather than committed: expression matrices for the five human
cohorts, FASTQs, and the MitoCarta source workbook. The derived mapping ships
in place of the workbook, which avoids the redistribution question.

Anything genuinely too large goes to Zenodo with a DOI, never Git LFS, whose
bandwidth quota breaks the public cloning this repo exists to allow. Read the
METABRIC access terms before committing anything derived from it.

## Run order

Three stages, so that what a reader runs is what the analysis did.

1. `R/`, the analysis scripts, from the entry points in `data/`, writing
   derived quantities to `output/`.
2. `scripts/`, the panel scripts, reading `output/` where the analysis ran and
   `data/` where only a checkpoint exists, and each writing the data it plots
   to `source_data/<panel>.csv`.
3. The gate, comparing `source_data/` and `output/` against the saved objects
   the published figures were built from, or the Prism values for a
   Prism-drawn panel.

## Session inputs

The published figure PDFs and `NM_all_figs.prism` live outside the repository,
read-only, in `~/work/myc_consolidation/figures/`. This repository becomes
public, and the figures are not code, so they are never committed.

The manuscript is read from a dated snapshot of the Nat Metab tab, in
`~/work/myc_consolidation/manuscript/`, exported from the Doc and cut at the
tab boundary. The Doc carries superseded complete drafts in later tabs; the
cut keeps them out, and no session can reach the Doc, which keeps the standing
rule that no session edits it.

Each inventory note records the date of the manuscript revision it read, so the
record stays interpretable once the Doc has moved on.

## The inventory session

One session covering all three source repos in order, `myc_mouse`, then
`myc_human_exploratory`, then `myc_human_validation`. It verifies its own
output against the checks below and ends with one combined summary.

The session reads code from `~/work/myc_consolidation/src/` (clones at the
tags) and saved objects from `~/work/myc_consolidation/archive/` (the
gitignored `data/`, `outputs/` and `results/`, copied once), never from the
working copies. Both trees are read-only at the filesystem level and denied to
Claude Code's edit tools (plan, decisions 4 and 12). The read-only instruction
stays in the prompt as well, so that an attempted write fails loudly rather
than passing unseen.

### Record, one row per panel

| field | content |
|---|---|
| panel | ID from the tables below |
| panel script | the script that draws it, or that computes the values handed to Prism |
| drawn | R or Prism |
| output file | the figure file that script writes; for a Prism-drawn panel, the values table |
| Prism sheet | for a Prism-drawn panel, the sheet of `NM_all_figs.prism` holding its values |
| upstream | the scripts that produced its inputs, in order |
| inputs | files read at each step |
| entry point | the earliest file that can be committed or downloaded |
| method | one factual sentence per upstream step |
| visual match | yes, partial or no, against the published panel |
| status | resolved, ambiguous or not found |

The `upstream` field is why the session walks back from each panel instead of
forward through the pipeline. Only the steps a panel depends on are recorded,
and the rest of each source repo stays out.

`output file` and `visual match` settle provenance mechanically where a panel
has several candidate scripts. Both establish that a script draws this panel's
shape, not that it produced this panel's numbers, so a row stays ambiguous
wherever two candidates differ in a parameter rather than in appearance.

### Checks the session runs on its own output

- every panel marked `code` in this file has a row, with `drawn` filled
- every named script exists in its repo
- every upstream chain terminates at a declared entry point
- every method field holds one sentence per step, and no field is empty
- no method sentence carries a result, a significance claim or an
  interpretation
- every output file named is present on disk
- no script appears under two different names

Failures are listed, not fixed.

## The combined summary

`docs/<date>_pipeline_summary.md`, written last. This is the build plan for
this repository and the document the author reads.

1. **Analysis scripts to transplant.** The distinct set across all three repos,
   each with its repo, its one-sentence method, the panels resting on it and
   its entry point. The length of this list is the real size of the build.
2. **Panel scripts.** One line per panel, with the analysis output it reads
   and whether the panel is drawn in R or in Prism.
3. **Entry points.** What commits to `data/`, and what is downloaded instead.
4. **Checkpoints.** What ships pre-computed, and why the entry point above it
   cannot be obtained freely.
5. **Ambiguous rows.** Each naming its candidates and the parameter they differ
   on.
6. **Not found.** Panels no script was reached for.
7. **Shared objects.** The orthotopic tumour panels (3g right, 3h right, 3i,
   ED5d) and whether their chains share one DESeq2 object, as the chains show.

Nothing in the summary is a recommendation. It records what exists.

---

## Figure 1

| panel | content | class | repo | script |
|---|---|---|---|---|
| 1a | model schematic, anti-YFP sections, %Ki-67 and %CC3 | bench | — | — |
| 1b (i) | nuclear Myc intensity, immunofluorescence | bench | — | — |
| 1b (ii) | *Myc* mRNA, DESeq2-normalised counts, Wald + IHW | code | myc_mouse | `figures/natmetab/fig1b_myc_transcript.R` |
| 1b (iii) | immunoblots, Myc and OXPHOS subunits | bench | — | — |
| 1c | MycER: %CC3, %BrdU, E-cadherin sections | bench | — | — |
| 1d | transcriptome fraction of four mitochondrial sets; 143 MitoPathway log₂FC | code | myc_mouse | `figures/natmetab/fig1d_mito_content.R` |
| 1e | mitoPPS, Myc+ vs WT, selected MitoPathways, Welch + BH | code | myc_mouse | `figures/natmetab/fig1e_myc_reallocation.R` |
| 1f | 6W→12W within genotype: set scores vs 2,000 random sets; expression vs priority, 143 pathways | code | myc_mouse | `figures/natmetab/fig1f_window_reallocation.R` |
| 1g | Bcl-2 family, group means z-scored across 24 mice | code | myc_mouse | `figures/natmetab/fig1g_bcl2_heatmap.R` |
| 1h | Bcl-2 family ranked by distance from the 0.49 attenuation line, empirical P | code | myc_mouse | `figures/natmetab/fig1h_bcl2_fade.R` |
| 1i | *Bbc3*:*Bcl2l1* vs OXPHOS priority, genotype × priority model, 5,000 permutations | code | myc_mouse | `figures/natmetab/fig1i_coupling.R` |

## Extended Data Figure 1

| panel | content | class | repo | script |
|---|---|---|---|---|
| ED1a | Myc/Max/Mxd network, log₂FC with 95% CI, DESeq2 Wald | code | myc_mouse | `figures/natmetab/edfig1a_myc_network.R` |
| ED1b | 12W vs 6W log₂FC for 2,648 genes, fit through origin | code | myc_mouse | `figures/natmetab/edfig1b_myc_effect_rescaled.R` |
| ED1c | fGSEA NES, 866 sets, on the Wald statistic, both ages | code | myc_mouse | `figures/natmetab/edfig1c_nes_by_programme.R` |
| ED1d | MycER transgene schematic | bench | — | — |

## Extended Data Figure 2

| panel | content | class | repo | script |
|---|---|---|---|---|
| ED2a | RNA-seq design and DESeq2 contrasts, schematic | bench | — | — |
| ED2b | gene-set library composition, 986 sets by category | code | myc_mouse | `figures/natmetab/edfig2b_geneset_library.R`; library snapshot as input |
| ED2c | PCA of per-mouse set scores, 885 sets, PC1 loadings | code | myc_mouse | `figures/natmetab/edfig2c_pathway_axis.R` |
| ED2d | mitoPPS 12W vs 6W, 143 pathways | code | myc_mouse | `figures/natmetab/edfig2e_myc_reallocation_ages.R` |
| ED2e | priority change, WT timeline vs Myc effect, both panels | code | myc_mouse | `figures/natmetab/edfig2d_window_independent.R` |
| ED2f | 143 pathways ranked by Myc effect at 6W, joined to 12W | code | myc_mouse | `figures/natmetab/edfig2f_reallocation_ranked.R` |
| ED2g | as ED2f, ranked by the WT 6W→12W change | code | myc_mouse | `figures/natmetab/edfig2g_reallocation_window_ranked.R` |

## Extended Data Figure 3

| panel | content | class | repo | script |
|---|---|---|---|---|
| ED3a | downstream apoptotic genes, distance from the attenuation line | code | myc_mouse | `figures/natmetab/edfig3a_fade_downstream.R` |
| ED3b | Bcl-2 family expression ratios, age × genotype model | code | myc_mouse | `figures/natmetab/edfig3b_ratio_expected.R` |
| ED3c | *Bbc3* regulators, signed distance, *Trp53* targets and other inducers | code | myc_mouse | `figures/natmetab/edfig3c_puma_regulators.R` |

## Figure 2 and Extended Data Figure 4

All bench. Immunoblots, apoptosis percentages, confluency, RT–qPCR, OCR, TMRM,
Perceval, NAD(P)H redox. No scripts.

## Figure 3

Every transcript measurement from 3g onwards comes from one orthotopic tumour
RNA-seq dataset. The *Ppargc1a* values in 3g and 3i are the same data, shown
first for one arm and then across arms. RT–qPCR in this figure is confined to
the cultured cells of 3f.

| panel | content | class | repo | script |
|---|---|---|---|---|
| 3a–3f, 3j | apoptosis, immunoblots, cell RT–qPCR, tumour volumes | bench | — | — |
| 3g (left, middle) | tumour volume, immunoblots | bench | — | — |
| 3g (right) | *Ppargc1a* per tumour, EV vs Pgc-1α, RNA-seq | code | myc_mouse | `scripts/57_section3_panel_readout.R` |
| 3h (left, middle) | tumour volume, immunoblots | bench | — | — |
| 3h (right, PUMA) | PUMA protein, immunoblot quantification | bench | — | — |
| 3h (right, *Cdkn2a*) | *Cdkn2a* per tumour, four groups, RNA-seq | code | myc_mouse | `figures/natmetab/cdkn2a_prism_table.R` |
| 3i (left) | OXPHOS priority across three arms, difference of medians, 5,000 bootstraps | code | myc_mouse | `figures/natmetab/fig3i_prism_tables.R` (values table); upstream `scripts/57_section3_panel_readout.R` ← `scripts/52_orthotopic_escape_series.R` |
| 3i (right) | *Ppargc1a* per tumour, three arms, RNA-seq | code | myc_mouse | `figures/natmetab/fig3i_prism_tables.R`; same data as 3g right |

## Figure 4

| panel | content | class | repo | script |
|---|---|---|---|---|
| 4a–4d | bioluminescence, tumour volume, lung area, representative lungs | bench | — | — |
| 4e | 15 BCL-2 genes and the signature, standardised coefficients, both cohorts | code | human_exploratory | `scripts/E50_fig4g_in_fig1g_style.R` (panel `ed_f`); fits in E47, re-read through E48 and E49 |
| 4f | *BBC3*:*BCL2L1* vs OXPHOS priority, adjusted, both cohorts | code | human_exploratory | `scripts/E52_puma_bclxl_panel_26mm.R`; slopes and decile means from E49, the stored interval from E48's bootstrap |
| 4g | *BCL2L1* gain and *MCL1* amplification with *MYC*, GISTIC, two covariates | code | human_validation | `myc_human_exploratory/scripts/E54_myc_coamplification_panel.R`; G2 objects, frozen at d3ac60e |
| 4h | pCR odds ratios, three cohorts, meta-analysis | code | human_exploratory | `scripts/E57_outcome_forest_panels.R` |
| 4i | METABRIC hazard ratios by stratum | code | human_exploratory | `scripts/E57_outcome_forest_panels.R` |

## Extended Data Figure 5

Final; rows added 2026-11-13 from the assembled figure and its legend. Panel d
draws on the orthotopic tumour RNA-seq dataset of Fig. 3g to 3i, seven tumours
per group, 21 in all.

| panel | content | class | repo | script |
|---|---|---|---|---|
| ED5a | spontaneous lung metastasis, % lung area, three groups, one-way ANOVA + Tukey | bench | — | — |
| ED5b | representative lungs | bench | — | — |
| ED5c | circulating tumour cells, fraction, three groups, one-way ANOVA + Tukey | bench | — | — |
| ED5d | 35 PGC-1α-linked genes, group means of variance-stabilised expression z-scored across 21 tumours; Wald + IHW marks; the signature as a set by fGSEA on the Wald statistic, NES and P quoted in the legend | code | myc_mouse | `figures/natmetab/edfig5d_invasion_genes.R` |
| ED5e | immunoblots, Twist1, Mmp9, Mmp2 | bench | — | — |

## Extended Data Figure 6

| panel | content | class | repo | script |
|---|---|---|---|---|
| ED6a | Spearman correlations among OXPHOS, MYC and proliferation scores, all cohorts | code | human_exploratory | `scripts/E53_half_width_ed_panels.R` |
| ED6b | *BCL2L1* and *BBC3* on OXPHOS with MYC fixed, and the difference, bootstrap intervals | code | human_exploratory | `scripts/E53_half_width_ed_panels.R` |
| ED6c | unadjusted correlations, 15 genes and the signature, seven measures | code | human_exploratory | `scripts/E55_raw_correlations_heatmap.R` |
| ED6d | 15 genes across four MYC × OXPHOS groups, both OXPHOS splits | code | human_exploratory | `scripts/E56_quadrant_configuration_fifteen_genes.R` |

---

## Counts

| repo | code panels |
|---|---|
| myc_mouse | 24 |
| myc_human_exploratory | 8 |
| myc_human_validation | 1 |
| **total** | **33** |

## mammary_geneset_library

Contributes no panel of its own. It supplies the GMTs that ED1c, ED2b and ED2c
read, and those GMTs ship into `data/` as files rather than as a build. Cite it
in the README and in Methods as v1.0.1, its first public release (DOI to be
added), which holds the same gene sets as tag `v1.0`, commit `cbd8f16`, the
files were taken from (v5.1), and describe the library's construction in two
or three sentences of Methods. It gets no inventory session.

## To resolve before copying

All resolved.

- 2026-11-13: Extended Data Figure 5 is final and its rows are above.
- 2026-11-14, from the inventory: the orthotopic tumour panels share no DESeq2
  object. They share one count file (`salmon.merged.gene_counts.tsv`) and, for
  3g right, 3i and ED5d, script 52's sample-to-arm table; ED5d has the series'
  one `DESeq()` fit (script 58), 3i left a size-factor-only DESeqDataSet in
  script 52, the two *Ppargc1a* panels and *Cdkn2a* counts per million with no
  DESeq2 model.
- 2026-11-14, from the inventory: 4e draws E47's fits as re-read through E48
  and E49 (drawing script E50, panel `ed_f`; its `fig4g` variant uses a
  different MYC score and is separated by the visual match); 4f draws E49's
  slopes and decile means with E48's bootstrap interval (drawing script E52;
  E51 has the same numbers in another layout).

Two scripts carry the other panel's letter: `edfig2e_myc_reallocation_ages.R`
draws ED2d and `edfig2d_window_independent.R` draws ED2e. The build names
panel scripts for the panel, which resolves it.

## Manuscript actions arising

- Methods must describe the orthotopic tumour RNA-seq, which underpins Fig. 3g,
  3h, 3i and ED5d rather than a single panel.
- The ED5 legend carries two placeholders to fill: the stain in b, and n for
  the blots in e.
- Methods must also state how the seven tumours per group were selected for
  sequencing, since 3g calls them randomly chosen.
- Data availability: this dataset carries more of the paper than the current
  draft of that statement implies.
- Two legends differ from the code (inventory, 2026-11-13). Fig. 1i: the model
  adjusts for epithelial and immune composites; the legend says immune. ED3b:
  the 0.43 slope is fitted over eight ratios; the legend says "all ratios".
- Fig. 4e is drawn from the Felsher reference score (`M_a`); the human
  datasets audit of 2026-11-11 says MYC_UP.V1_UP. Correct the audit and keep
  Methods on Felsher.
- Fig. 3i left (gate, 2026-11-16): in the Prism sheet the Bcl-xL row was
  entered as interval ends where the other rows hold distances, so the
  published bar runs from −0.071 to +0.066 instead of −0.050 to +0.087. The
  code is right; re-enter the row as distances (fixed in the live Prism file
  2026-11-16) and re-export the panel for the composite.
- ED1c (gate, 2026-11-16): fgsea's multilevel normalisation is random and the
  script set no seed, so the NES differ between runs by a median of 0.02 and
  up to 0.2, and three near-tied programme rows can reorder. The shipped code
  seeds the call; Methods states the spread, and the legend may note that
  near-tied rows are ordered by one run. Whether to also raise `nPermSimple`
  is open.
  Done, 2026-11-27: the final ED Fig. 1, re-exported at 09:57, draws the
  shipped, seeded panel: the near-tied rows in the shipped order, and the
  points of all 13 rows closer to the shipped panel than to the archived,
  unseeded export (`docs/gate_final.md`). Methods states the spread (a median
  SD of 0.02, up to 0.24); the legend adds no note on the order, and
  `nPermSimple` was left at fgsea's default.
- Fig. 4h (pCR) and ED Fig. 6a (2026-11-26): re-export both from `e63eaaf`
  on. From that commit the neoadjuvant scores (`R/v13`, `R/x39`) resolve gene
  symbols through the MitoCarta3.0 synonym map, built against each cohort's
  own matrix, as the TCGA-BRCA and SCAN-B scores always did. Without it the
  OXPHOS-subunit score had lost every complex V gene in I-SPY2, BrighTNess
  and Hatzis, whose matrices carry them under their pre-2018 names: of 89
  genes it scored 69, 69 and 57, now 88, 88 and 74 (Supplementary Table 4,
  `source_data/supp_table4_coverage.csv`). Every 4h mark moves slightly and
  none changes side of 1 or crosses P = 0.05. The pooled unadjusted OXPHOS
  mark crosses the declared I² threshold (48.8% → 53.1%) and is now drawn as
  random effects, OR 1.055 (0.951, 1.170) → 1.083 (0.926, 1.268); the
  legend's I² sentence becomes "(53%, random effects; 0%, fixed effect; 67%,
  random effects)". The contrast labels move in the second decimal (pooled
  1.93 (1.56, 2.39) → 1.93 (1.56, 2.38)). In ED6a only I-SPY2's reference
  MYC vs proliferation tile changes its label, 0.79 → 0.78. The analysis:
  `docs/sensitivity/2026-11-26_symbol_matching/`.
  Done, 2026-11-27: ED6a since v5.2; 4h in the final Fig. 4, re-exported at
  09:58, all 45 marks within 0.3 pt of the shipped panel and its labels the
  shipped ones, pooled 1.93 (1.56, 2.38) and "I² 53%, 0%, 67%"
  (`docs/gate_final.md`); the text quotes 1.56–2.38. In place of the I²
  sentence above, the legend refers to the I² printed in the panel, and
  Methods gives the rule (fixed effect below 50%, DerSimonian–Laird random
  effects otherwise).
