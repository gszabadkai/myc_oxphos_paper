# Symbol matching in the neoadjuvant scores: sensitivity check

2026-11-26. Scratch work under `output/scratch_symbol_check/`. No tracked file, `R/`,
`scripts/`, `data/`, `source_data/` or `output/derived/` was modified; nothing was committed.

**The question.** The neoadjuvant scoring (`R/v13_outcome_models.R`, `R/x39_prepare_and_gate.R`,
reused by `R/x40_ladder.R`) matches gene sets to the I-SPY2, BrighTNess and Hatzis matrices
by exact symbol, without the MitoCarta synonym map that `R/v07` (validation script 07, section
2) applies to TCGA and script 16 to SCAN-B. Without it, the OXPHOS-subunit score in those cohorts
misses all 19 complex V genes, which the matrices carry under their pre-2018 names (17 of the 19
in Hatzis). What changes if the map is applied?

**The answer.** Fig. 4i and the neoadjuvant tiles of ED Fig. 6a move slightly, and no conclusion
drawn from them changes. Fig. 4j does not move (METABRIC already applies SCAN-B's map, and its
only unscored complex V gene, ATP5F1E, is not in the matrix under any name). The largest change in
a plotted estimate is the pooled OXPHOS (unadjusted) mark of Fig. 4i, OR 1.055 (0.951, 1.170) →
1.083 (0.926, 1.268). Most of that is a change of pooling model: its I² crosses x45's 50% switch
(48.8% → 53.1%), so it is drawn as random effects rather than fixed effect. On fixed effect it
moves only 1.055 → 1.059.

## How it was run

Four sandboxes, each a root of its own (a `.here` file), run one script per `Rscript` process as
`run_all.R` does, from the repo root so the repo's renv is active (R 4.6, GSVA 2.6.15).
`common/run_in.R` is the runner; `common/run_chain.sh` runs the chain.

| sandbox | contents | inputs |
|---|---|---|
| `pipe_shipped/` | byte copies of `R/v13`, `x39`, `x40`, `x43`, `x44`, `x45`, `x48`, `scripts/fig4ij.R`, `scripts/edfig6ab.R` and the two setup helpers | copies of `neoadjuvant_cohorts.rds`, `tcga_brca_mito_scores.rds`, `g1_overlap_audit.rds`, `set_definitions.rds`, `e41_metabric_ladder.rds` (the shipped checkpoint), `e47_mutual_adjustment.rds` from `output/derived/` |
| `pipe_harmonised/` | the same, with the edits below in `v13` and `x39` | the same |
| `h4_published/` | validation script 13 at `paper-final` (`d3ac60e`), the only place the A2 intersection (int3) sensitivity exists (the shipped v13 pruned it), and its setup file | copies of the archive's `results/` objects script 13 reads |
| `h4_harmonised/` | the same, with the edit below in script 13 | the same |

**The edits, in full** (`diff` of each pair of sandboxes):

```
v13:  + source(here::here("R", "helpers", "v07_symbol_map.R"))
      - present <- lapply(SETS_FULL, function(g) intersect(g, rownames(M)))
      + .remap  <- .symbol_remap_for(rownames(M), unlist(SETS_FULL, use.names = FALSE))
      + present <- lapply(SETS_FULL, function(g) intersect(.remap(g), rownames(M)))
x39:  + source(here::here("R", "helpers", "v07_symbol_map.R"))
      - present <- intersect(PD, rownames(M))
      + .remap  <- .symbol_remap_for(rownames(M), PD)
      + present <- intersect(.remap(PD), rownames(M))
script 13: as v13, and the int3 line becomes intersect(intersect(.remap(g), INT3), rownames(M))
```

`common/v07_symbol_map.R` is `R/v07_score_mitochondrial.R` lines 27–55 copied verbatim
(`.syn_map`, `.build_symbol_map`, and v07's `.remap`). The only difference is that
`MATRIX_SYMBOLS` is each cohort's own matrix after the 5%-NA gene drop (the matrix GSVA receives).
Each script builds its map over the sets it scores, as v07 does: OXPHOS subunits and Felsher M-a
in v13, PROLIF_DISJOINT in x39, and also the assembly factors in script 13. In both H4 sandboxes the
setup file's package check drops `limma` and `msigdbr`: neither is in the repo's renv, and script 13
uses neither. Nothing else differs.

**Checks.**
- `pipe_shipped` reproduces `output/derived/`'s `h4_outcome_models`, `e39`, `e40`, `e43`, `e44`,
  `e45` and `e48` byte for byte. It also reproduces `source_data/fig4i.csv`, `fig4j.csv`,
  `edfig6a.csv` and `edfig6b.csv` exactly.
- `h4_published` reproduces the archive's `h4_coefficients`, `h4_meta`, `h4_declared` and
  `h4_coverage` tables with maximum difference 0.
- The maps are robust. One joint vocabulary over all four sets gives the same resolution for every
  set and cohort. No two set genes reach the same matrix row. On every gene that both this map and
  SCAN-B's resolve, they agree. None of the 106 rows the map adds is constant in its cohort
  (minimum SD 0.0075), so GSVA scores all of them.
- The guard holds: the 114 files in `output/derived/` (top level), `output/panels/` and
  `source_data/` have the same SHA-256 after every run as before (`common/guard_*.sha256`), and
  `git status` is clean.

## 1. What the map resolves, per cohort and set

No set behind an "OXPHOS priority" is scored in these cohorts: mitoPPS does not exist there (H4
amendment A1; all three are deposited on a log scale and scored by GSVA only). The one other
MitoPathway set scored in them is the assembly-factor control, in script 13 only, and it is
included below.

| cohort | set | full | shipped | harmonised | gained | complex V | still absent after the map |
|---|---|---|---|---|---|---|---|
| I-SPY2 | OXPHOS subunits | 89 | 69 | 88 | 19 | 0 -> 19 | COX8C |
| I-SPY2 | OXPHOS assembly factors | 68 | 57 | 68 | 11 |  |  |
| I-SPY2 | Felsher M-a | 61 | 57 | 61 | 4 |  |  |
| I-SPY2 | PROLIF_DISJOINT | 318 | 305 | 317 | 12 |  | PRP4K |
| BrighTNess | OXPHOS subunits | 89 | 70 | 89 | 19 | 0 -> 19 |  |
| BrighTNess | OXPHOS assembly factors | 68 | 65 | 68 | 3 |  |  |
| BrighTNess | Felsher M-a | 61 | 58 | 61 | 3 |  |  |
| BrighTNess | PROLIF_DISJOINT | 318 | 311 | 316 | 5 |  | PRP4K, PTTG3P |
| Hatzis | OXPHOS subunits | 89 | 57 | 74 | 17 | 0 -> 17 | ATP5MD, ATP5MF, COX4I2, COX6B2, COX7B2, COX8C, NDUFA11, NDUFA12, NDUFB10, NDUFB9, NDUFC2, NDUFS5, NDUFS8, NDUFV3, UQCRH |
| Hatzis | OXPHOS assembly factors | 68 | 34 | 35 | 1 |  | ACAD9, ATPAF1, ATPSCKMT, CEP89, CMC1, COA5, COA6, COA8, COX14, COX16, COX17, COX18, COX19, DMAC1, FMC1, FOXRED1, LYRM7, NDUFAF2, NDUFAF6, NDUFAF8, PET100, PET117, PNKD, RAB5IF, SCO1, SDHAF2, SDHAF4, SMIM20, TIMM21, TIMMDC1, TMEM126A, UQCC2, UQCC3 |
| Hatzis | Felsher M-a | 61 | 44 | 47 | 3 |  | CCT3, CMSS1, EIF4A1, GEMIN5, GNL3, NIFK, NOB1, NOP56, NOP58, PABPC4, POLR1A, UCK2, UTP4, WDR75 |
| Hatzis | PROLIF_DISJOINT | 318 | 293 | 302 | 9 |  | BCL3, BRMS1L, CIT, DKC1, HSPA8, LYAR, MMS22L, NAA38, PHF5A, PMS2, POLE4, PRP4K, SRSF2, TCF19, UBE2T, WDR90 |

Genes the map resolved (current symbol → the matrix's symbol):

| cohort | set | n | resolved (current -> matrix symbol) |
|---|---|---|---|
| I-SPY2 | Felsher M-a | 4 | POLR1G->CD3EAP, UTP4->CIRH1A, VARS1->VARS, EEF1AKNMT->METTL13 |
| I-SPY2 | OXPHOS assembly factors | 11 | ATPSCKMT->FAM173B, COA8->APOPT1, DMAC1->TMEM261, DMAC2->ATP5SL, FMC1->C7orf55, NDUFAF8->C17orf89, PET117->CSRP2BP, RAB5IF->C20orf24, SDHAF3->ACN9, SDHAF4->C6orf57, UQCC3->C11orf83 |
| I-SPY2 | OXPHOS subunits | 19 | ATP5F1A->ATP5A1, ATP5F1B->ATP5B, ATP5F1C->ATP5C1, ATP5F1D->ATP5D, ATP5F1E->ATP5E, ATP5IF1->ATPIF1, ATP5MC1->ATP5G1, ATP5MC2->ATP5G2, ATP5MC3->ATP5G3, ATP5MD->USMG5, ATP5ME->ATP5I, ATP5MF->ATP5J2, ATP5MG->ATP5L, ATP5MPL->C14orf2, ATP5PB->ATP5F1, ATP5PD->ATP5H, ATP5PF->ATP5J, ATP5PO->ATP5O, DMAC2L->ATP5S |
| I-SPY2 | PROLIF_DISJOINT | 12 | CNOT9->RQCD1, H2AX->H2AFX, H2AZ1->H2AFZ, JPT1->HN1, MRE11->MRE11A, H2AZ2->H2AFV, H2BC12->HIST1H2BK, KMT5A->SETD8, KNL1->CASC5, MAP3K20->ZAK, NSD2->WHSC1, TENT4A->PAPD7 |
| BrighTNess | Felsher M-a | 3 | POLR1G->CD3EAP, VARS1->VARS, EEF1AKNMT->METTL13 |
| BrighTNess | OXPHOS assembly factors | 3 | ATPSCKMT->FAM173B, COA8->APOPT1, RAB5IF->C20orf24 |
| BrighTNess | OXPHOS subunits | 19 | ATP5F1A->ATP5A1, ATP5F1B->ATP5B, ATP5F1C->ATP5C1, ATP5F1D->ATP5D, ATP5F1E->ATP5E, ATP5IF1->ATPIF1, ATP5MC1->ATP5G1, ATP5MC2->ATP5G2, ATP5MC3->ATP5G3, ATP5MD->USMG5, ATP5ME->ATP5I, ATP5MF->ATP5J2, ATP5MG->ATP5L, ATP5MPL->C14orf2, ATP5PB->ATP5F1, ATP5PD->ATP5H, ATP5PF->ATP5J, ATP5PO->ATP5O, DMAC2L->ATP5S |
| BrighTNess | PROLIF_DISJOINT | 5 | H2AX->H2AFX, H2AZ1->H2AFZ, H2AZ2->H2AFV, H2BC12->HIST1H2BK, TENT4A->PAPD7 |
| Hatzis | Felsher M-a | 3 | POLR1G->CD3EAP, VARS1->VARS, EEF1AKNMT->METTL13 |
| Hatzis | OXPHOS assembly factors | 1 | DMAC2->ATP5SL |
| Hatzis | OXPHOS subunits | 17 | ATP5F1A->ATP5A1, ATP5F1B->ATP5B, ATP5F1C->ATP5C1, ATP5F1D->ATP5D, ATP5F1E->ATP5E, ATP5IF1->ATPIF1, ATP5MC1->ATP5G1, ATP5MC2->ATP5G2, ATP5MC3->ATP5G3, ATP5ME->ATP5I, ATP5MG->ATP5L, ATP5MPL->C14orf2, ATP5PB->ATP5F1, ATP5PD->ATP5H, ATP5PF->ATP5J, ATP5PO->ATP5O, DMAC2L->ATP5S |
| Hatzis | PROLIF_DISJOINT | 9 | H2AX->H2AFX, H2AZ1->H2AFZ, JPT1->HN1, MRE11->MRE11A, H2AZ2->H2AFV, H2BC12->HIST1H2BK, MAP3K20->ZAK, NSD2->WHSC1, TENT4A->PAPD7 |

The intersection sets (int3, script 13): script 13's rule (apply the map, then intersect with the
string intersection of the three matrices) and a gene-identity rule (a gene counts if its mapped
symbol is in all three matrices) differ only for the assembly factors (33 against 35), and no model
uses that set.

| set | full | shipped | harmonised, script 13's rule | harmonised, gene-identity rule |
|---|---|---|---|---|
| OXPHOS subunits [int3] | 89 | 57 | 74 | 74 |
| OXPHOS assembly factors [int3] | 68 | 33 | 33 | 35 |
| Felsher M-a [int3] | 61 | 44 | 47 | 47 |

**A correction to the premise.** COX8C is missing only in I-SPY2 and Hatzis, and the map does not
recover it there (no synonym of it is in either matrix). BrighTNess already scored it (its shipped
70 = 89 − 19). In Hatzis 17 of the 19 complex V genes come back. ATP5MD and ATP5MF are not in the Hatzis
matrix under any MitoCarta name.

## 2. METABRIC

x41 resolves symbols directly, then through SCAN-B's `symbol_map`, then through one declared alias
(PRP4K → PRPF4B). v07's map built against METABRIC's own matrix (`common/metabric_check.R`, on the
archived `METABRIC_DATA.RData`, read-only) gives the same genes for OXPHOS and the MYC set. For
proliferation it gives one fewer, because PRP4K's alias is not among MitoCarta's synonyms:

| set | n | x41 (shipped) | v07 map, METABRIC's own matrix | genes where they differ |
|---|---|---|---|---|
| FELSHER__MITOSTRIP | 61 | 59 | 59 |  |
| OXPHOS subunits | 89 | 69 | 69 |  |
| PROLIF_DISJOINT | 318 | 293 | 292 | PRP4K |

Complex V in METABRIC: 18 of 19 are already scored, under their pre-2018 names, through SCAN-B's map.
ATP5F1E is in the matrix under no name.

| gene | x41 route | matrix row | v07 map on METABRIC's own matrix |
|---|---|---|---|
| ATP5F1A | SCAN-B map | ATP5A1 | ATP5A1 |
| ATP5F1B | SCAN-B map | ATP5B | ATP5B |
| ATP5F1C | SCAN-B map | ATP5C1 | ATP5C1 |
| ATP5F1D | SCAN-B map | ATP5D | ATP5D |
| ATP5IF1 | SCAN-B map | ATPIF1 | ATPIF1 |
| ATP5MC1 | SCAN-B map | ATP5G1 | ATP5G1 |
| ATP5MC2 | SCAN-B map | ATP5G2 | ATP5G2 |
| ATP5MC3 | SCAN-B map | ATP5G3 | ATP5G3 |
| ATP5MD | SCAN-B map | USMG5 | USMG5 |
| ATP5ME | SCAN-B map | ATP5I | ATP5I |
| ATP5MF | SCAN-B map | ATP5J2 | ATP5J2 |
| ATP5MG | SCAN-B map | ATP5L | ATP5L |
| ATP5MPL | SCAN-B map | C14orf2 | C14orf2 |
| ATP5PB | SCAN-B map | ATP5F1 | ATP5F1 |
| ATP5PD | SCAN-B map | ATP5H | ATP5H |
| ATP5PF | SCAN-B map | ATP5J | ATP5J |
| ATP5PO | SCAN-B map | ATP5O | ATP5O |
| DMAC2L | SCAN-B map | ATP5S | ATP5S |
| ATP5F1E | absent |  | absent |

The 20 absent OXPHOS subunits and why (MitoCarta3.0 synonyms, and HGNC aliases from org.Hs.eg.db
3.23.1 in the system library, `common/metabric_hgnc_aliases.R`):

| gene | complex | MitoCarta synonyms | in matrix (MitoCarta) | in matrix (HGNC, org.Hs.eg.db) | why absent |
|---|---|---|---|---|---|
| ATP5F1E | V | ATP5E, ATPE, MC5DN3 |  |  | no symbol, MitoCarta synonym or HGNC alias in the matrix; the only ATP5E-like string is ATP5EP2, a pseudogene (x41 declines it) |
| COX5A | IV | COX, COX-VA, VA |  |  | not in the matrix under its symbol, any MitoCarta synonym or any HGNC alias |
| COX7A2 | IV | COX7AL, COX7AL1, COXVIIAL, COXVIIa-L, VIIAL |  |  | not in the matrix under its symbol, any MitoCarta synonym or any HGNC alias |
| COX7A2L | IV | COX7AR, COX7RP, EB1, SIG81 |  | SCAF1 (approved symbol of Entrez 58506) | its only alias in the matrix is the HGNC alias SCAF1, the approved symbol of another gene (Entrez 58506): x41 rejects it, and it is not a MitoCarta synonym, so v07's map never proposes it |
| COX8A | IV | COX, COX8, COX8-2, COX8L, VIII, VIII-L |  |  | not in the matrix under its symbol, any MitoCarta synonym or any HGNC alias |
| CYCS | cytochrome c | CYC, HCS, THC4 |  |  | not in the matrix under any name; only the pseudogene CYCSP55 is |
| NDUFA13 | I | B16.6, CDA016, CGI-39, GRIM-19, GRIM19, MC1DN28 |  |  | not in the matrix under its symbol, any MitoCarta synonym or any HGNC alias |
| NDUFA2 | I | B8, CD14, CIB8, MC1DN13 | CD14 |  | its MitoCarta synonym CD14 is in the matrix but is the CD14 gene; v07's guard rejects it |
| NDUFA3 | I | B9, CI-B9 |  |  | not in the matrix under any name; only the pseudogene NDUFA3P3 is |
| NDUFA6 | I | B14, CI-B14, LYRM6, MC1DN33, NADHB14 |  |  | not in the matrix under any name; only the antisense RNA NDUFA6-AS1 is |
| NDUFB3 | I | B12, CI-B12, MC1DN25 |  |  | not in the matrix under its symbol, any MitoCarta synonym or any HGNC alias |
| NDUFB7 | I | B18, CI-B18 |  |  | not in the matrix under its symbol, any MitoCarta synonym or any HGNC alias |
| NDUFB9 | I | B22, CI-B22, LYRM3, MC1DN24, UQOR22 |  |  | not in the matrix under its symbol, any MitoCarta synonym or any HGNC alias |
| NDUFC1 | I | KFYI |  |  | not in the matrix under its symbol, any MitoCarta synonym or any HGNC alias |
| NDUFS4 | I | AQDQ, CI-18, CI-18 kDa, CI-AQDQ, MC1DN1 |  |  | not in the matrix under its symbol, any MitoCarta synonym or any HGNC alias |
| NDUFS6 | I | CI-13kA, CI-13kD-A, CI13KDA, MC1DN9 |  |  | not in the matrix under its symbol, any MitoCarta synonym or any HGNC alias |
| NDUFV1 | I | CI-51K, CI51KD, MC1DN4, UQOR1 |  |  | not in the matrix under its symbol, any MitoCarta synonym or any HGNC alias |
| NDUFV2 | I | CI-24k, MC1DN7 |  |  | not in the matrix under its symbol, any MitoCarta synonym or any HGNC alias |
| UQCRC1 | III | D3S3191, QCR1, UQCR1 |  |  | not in the matrix under its symbol, any MitoCarta synonym or any HGNC alias |
| UQCRC2 | III | MC3DN5, QCR2, UQCR2 |  |  | not in the matrix under its symbol, any MitoCarta synonym or any HGNC alias |

**No complex V gene is in the matrix under any name and unscored, so METABRIC was not rescored.**
`R/x41` was not rerun. Fig. 4j's values come from the shipped checkpoint through x43–x45, and they
are identical in both runs. Why the deposited 23,043-gene table lacks these 20 genes is not recorded
anywhere I could read. The probe-level data that would show it is not on this machine.

## 3. What depends on these scores

- **Objects:**
  - `h4_outcome_models.rds` (v13: the frames' `MYC` and `OX`);
  - `e39_prepare_and_gate.rds` (x39: the GSE25066 frame, the proliferation scores, the gate);
  - `e40_ladder.rds` (x40);
  - `e43_proliferation_coefficient.rds` (x43: the three pCR fits and the proliferation
    meta-analysis; its METABRIC fits read e41 and do not change);
  - `e44_contrast_test.rds` (x44: the pCR contrasts and their meta-analysis);
  - `e45_fig4_human_panels.rds` (x45: the pCR rows);
  - `e48_separation_and_fig4g.rds` (x48: `displays$ed_a_e39` only; all other parts identical).
- **Panels:**
  - **Fig. 4i**: all 12 marks, the four contrast labels and the I² line;
  - **ED Fig. 6a**: the three neoadjuvant tiles, "Reference MYC score vs proliferation".
- **source_data:**
  - `fig4i.csv`: 12 marks' `ratio`, `lo`, `hi` and their mm positions, and the 4 contrast labels;
  - `edfig6a.csv`: the `ed_a_e39` layer, 3 `rho` and 1 `label`.
- **Rerun and unchanged:** Fig. 4j, `fig4j.csv`, ED6b and `edfig6b.csv` (same scripts; PDFs and CSVs
  identical). Not downstream at all: 4f, 4g, 4h, ED6c, ED6d.
- **README values:**
  - `README.md` quotes no value from 4i, 4j or ED6a.
  - `data/README.md` quotes the three cohorts' n and pCR counts (not score-dependent; unchanged) and
    METABRIC's "OXPHOS subunits 69 of 89, proliferation set 293 of 318" (unchanged; METABRIC not
    rescored). **No README value changes.** Its SCAN-B row records the symbol harmonisation; its
    three neoadjuvant rows say nothing about symbols, which is accurate for the shipped code.
- **Values quoted elsewhere that would change:**
  - The archived legend draft of 4i (`e57_outcome_forest_panels.rds$legend_draft$pcr`) reads
    "(49%, fixed effect; 0%, fixed effect; 67%, random effects)". Under the map it becomes
    "(53%, random effects; 0%, fixed effect; 67%, random effects)".
  - The validation H4 note and the E39–E41 notes quote coverage and F1 values that move (section 4c).
    The E40 header quotes the gate ρ (0.358 / 0.381 / 0.493 → 0.375 / 0.387 / 0.491).

## 4. Shipped against harmonised

### 4a. The scores themselves

| cohort | score | used by | n | Pearson | Spearman |
|---|---|---|---|---|---|
| I-SPY2 | OXPHOS subunits (OX), GSVA | v13 -> 4i, ED6a | 988 | 0.9953 | 0.9953 |
| I-SPY2 | reference MYC (Felsher M-a), GSVA | v13 -> ED6a | 988 | 0.9976 | 0.9975 |
| I-SPY2 | proliferation (PROLIF_DISJOINT), GSVA | x39 -> 4i, ED6a | 988 | 0.9997 | 0.9996 |
| I-SPY2 | OXPHOS assembly factors (OX_neg), GSVA | script 13 only | 988 | 0.9885 | 0.9883 |
| I-SPY2 | OXPHOS subunits [int3] | script 13 only (A2 sensitivity) | 988 | 0.9942 | 0.9942 |
| I-SPY2 | Felsher M-a [int3] | script 13 only (A2 sensitivity) | 988 | 0.9972 | 0.9970 |
| BrighTNess | OXPHOS subunits (OX), GSVA | v13 -> 4i, ED6a | 482 | 0.9913 | 0.9905 |
| BrighTNess | reference MYC (Felsher M-a), GSVA | v13 -> ED6a | 482 | 0.9993 | 0.9993 |
| BrighTNess | proliferation (PROLIF_DISJOINT), GSVA | x39 -> 4i, ED6a | 482 | 0.9999 | 0.9998 |
| BrighTNess | OXPHOS assembly factors (OX_neg), GSVA | script 13 only | 482 | 0.9959 | 0.9951 |
| BrighTNess | OXPHOS subunits [int3] | script 13 only (A2 sensitivity) | 482 | 0.9896 | 0.9888 |
| BrighTNess | Felsher M-a [int3] | script 13 only (A2 sensitivity) | 482 | 0.9988 | 0.9986 |
| Hatzis | OXPHOS subunits (OX), GSVA | v13 -> 4i, ED6a | 508 | 0.9879 | 0.9872 |
| Hatzis | reference MYC (Felsher M-a), GSVA | v13 -> ED6a | 508 | 0.9964 | 0.9956 |
| Hatzis | proliferation (PROLIF_DISJOINT), GSVA | x39 -> 4i, ED6a | 508 | 0.9997 | 0.9996 |
| Hatzis | OXPHOS assembly factors (OX_neg), GSVA | script 13 only | 508 | 0.9954 | 0.9950 |
| Hatzis | OXPHOS subunits [int3] | script 13 only (A2 sensitivity) | 508 | 0.9879 | 0.9872 |
| Hatzis | Felsher M-a [int3] | script 13 only (A2 sensitivity) | 508 | 0.9964 | 0.9956 |

### 4b. Every plotted estimate

**Fig. 4i, marks** (OR per within-cohort SD, 95% CI). P is the Wald P from the fitted SE; the panel
does not plot P. "Q-test P" is Cochran's Q for the pooled rows.

| row | mark | shipped OR (95% CI) | P shipped | harmonised OR (95% CI) | P harmonised | diff OR | I2 / pooling | Q-test P |
|---|---|---|---|---|---|---|---|---|
| I-SPY2 | OXPHOS, m0 | 0.980 (0.848, 1.133) | 0.783 | 0.985 (0.852, 1.138) | 0.835 | +0.0049 |  |  |
| I-SPY2 | OXPHOS, m1 | 0.841 (0.713, 0.992) | 0.040 | 0.845 (0.716, 0.997) | 0.046 | +0.0042 |  |  |
| I-SPY2 | Proliferation, m1 | 1.444 (1.203, 1.733) | 7.8e-05 | 1.440 (1.200, 1.729) | 8.9e-05 | -0.0038 |  |  |
| BrighTNess | OXPHOS, m0 | 1.055 (0.879, 1.266) | 0.565 | 1.047 (0.872, 1.257) | 0.621 | -0.0079 |  |  |
| BrighTNess | OXPHOS, m1 | 0.814 (0.655, 1.012) | 0.065 | 0.807 (0.650, 1.003) | 0.054 | -0.0070 |  |  |
| BrighTNess | Proliferation, m1 | 1.689 (1.354, 2.107) | 3.3e-06 | 1.696 (1.360, 2.115) | 2.7e-06 | +0.0070 |  |  |
| Hatzis | OXPHOS, m0 | 1.309 (1.022, 1.678) | 0.033 | 1.329 (1.040, 1.699) | 0.023 | +0.0197 |  |  |
| Hatzis | OXPHOS, m1 | 0.951 (0.713, 1.266) | 0.729 | 0.960 (0.721, 1.277) | 0.777 | +0.0091 |  |  |
| Hatzis | Proliferation, m1 | 2.281 (1.658, 3.138) | 4e-07 | 2.280 (1.652, 3.148) | 5.4e-07 | -0.0008 |  |  |
| Pooled | OXPHOS, m0 | 1.055 (0.951, 1.170) | 0.310 | 1.083 (0.926, 1.268) | 0.319 | +0.0284 | 48.8% fixed -> 53.1% random | 0.142 -> 0.119 |
| Pooled | OXPHOS, m1 | 0.851 (0.755, 0.959) | 0.008 | 0.852 (0.756, 0.961) | 0.009 | +0.0016 | 0.0% fixed -> 0.0% fixed | 0.688 -> 0.634 |
| Pooled | Proliferation, m1 | 1.720 (1.359, 2.177) | 6.4e-06 | 1.719 (1.357, 2.178) | 7e-06 | -0.0006 | 66.9% random -> 66.9% random | 0.049 -> 0.049 |

**The pooled marks under both pooling models.** x45 plots random effects when I² ≥ 50%. The
OXPHOS m0 mark changes model:

| mark | version | fixed effect OR | random effects OR | I2 | plotted (x45: RE if I2 >= 50%) |
|---|---|---|---|---|---|
| OXPHOS, m0 | shipped | 1.055 (0.951, 1.170) | 1.077 (0.926, 1.253) | 48.8% | fixed effect |
| OXPHOS, m0 | harmonised | 1.059 (0.955, 1.173) | 1.083 (0.926, 1.268) | 53.1% | random effects |
| OXPHOS, m1 | shipped | 0.851 (0.755, 0.959) | 0.851 (0.755, 0.959) | 0.0% | fixed effect |
| OXPHOS, m1 | harmonised | 0.852 (0.756, 0.961) | 0.852 (0.756, 0.961) | 0.0% | fixed effect |
| Proliferation, m1 | shipped | 1.641 (1.443, 1.866) | 1.720 (1.359, 2.177) | 66.9% | random effects |
| Proliferation, m1 | harmonised | 1.639 (1.441, 1.864) | 1.719 (1.357, 2.178) | 66.9% | random effects |

**Fig. 4i and 4j, the contrast column** (ratio of the proliferation to the OXPHOS OR or HR):

| panel | row | shipped label | P shipped | harmonised label | P harmonised | diff ratio | I2 / pooling |
|---|---|---|---|---|---|---|---|
| pCR | Hatzis | 2.40 (1.44, 4.00) | 0.0008 | 2.38 (1.42, 3.98) | 0.001 | -0.0236 |  |
| pCR | I-SPY2 | 1.72 (1.28, 2.31) | 0.00036 | 1.70 (1.27, 2.29) | 0.00045 | -0.0132 |  |
| pCR | BrighTNess | 2.07 (1.42, 3.04) | 0.00018 | 2.10 (1.44, 3.07) | 0.00013 | +0.0267 |  |
| pCR | Pooled | 1.93 (1.56, 2.39) | 1.5e-09 | 1.93 (1.56, 2.38) | 1.8e-09 | -0.0040 | 0.0% fixed effect -> 0.0% fixed effect |
| METABRIC | METABRIC / pooled | 1.19 (1.01, 1.41) | 0.043 | 1.19 (1.01, 1.41) | 0.043 | +0.0000 |  |
| METABRIC | METABRIC / ER-pos (IHC) | 1.37 (1.13, 1.67) | 0.002 | 1.37 (1.13, 1.67) | 0.002 | +0.0000 |  |
| METABRIC | METABRIC / ER-pos (ER.Expr) | 1.27 (1.04, 1.56) | 0.020 | 1.27 (1.04, 1.56) | 0.020 | +0.0000 |  |
| METABRIC | METABRIC / ER-neg (IHC) | 0.90 (0.65, 1.25) | 0.538 | 0.90 (0.65, 1.25) | 0.538 | +0.0000 |  |

**Fig. 4j** (HR per within-cohort SD): every mark identical.

| row | mark | shipped HR (95% CI) | P | harmonised HR (95% CI) | diff |
|---|---|---|---|---|---|
| METABRIC / ER-pos (IHC) | OXPHOS, m1 | 0.896 (0.803, 1.000) | 0.049 | 0.896 (0.803, 1.000) | +0.0000 |
| METABRIC / ER-pos (IHC) | Proliferation, m1 | 1.229 (1.074, 1.406) | 0.003 | 1.229 (1.074, 1.406) | +0.0000 |
| METABRIC / ER-pos (ER.Expr) | OXPHOS, m1 | 0.929 (0.833, 1.036) | 0.186 | 0.929 (0.833, 1.036) | +0.0000 |
| METABRIC / ER-pos (ER.Expr) | Proliferation, m1 | 1.181 (1.030, 1.355) | 0.018 | 1.181 (1.030, 1.355) | +0.0000 |
| METABRIC / pooled | OXPHOS, m1 | 0.953 (0.872, 1.041) | 0.282 | 0.953 (0.872, 1.041) | +0.0000 |
| METABRIC / pooled | Proliferation, m1 | 1.134 (1.009, 1.274) | 0.035 | 1.134 (1.009, 1.274) | +0.0000 |
| METABRIC / ER-neg (IHC) | OXPHOS, m1 | 1.067 (0.909, 1.252) | 0.428 | 1.067 (0.909, 1.252) | +0.0000 |
| METABRIC / ER-neg (IHC) | Proliferation, m1 | 0.963 (0.765, 1.212) | 0.748 | 0.963 (0.765, 1.212) | +0.0000 |

**ED Fig. 6a, the neoadjuvant tiles** (Spearman ρ, reference MYC score vs proliferation):

| cohort | n | rho shipped | tile label | rho harmonised | tile label  | diff | band |
|---|---|---|---|---|---|---|---|
| Hatzis | 508 | 0.7797 | 0.78 | 0.7786 | 0.78 | -0.0012 | 0.60 to 0.80 (unchanged) |
| I-SPY2 | 988 | 0.7851 | 0.79 | 0.7803 | 0.78 | -0.0049 | 0.60 to 0.80 (unchanged) |
| BrighTNess | 482 | 0.8236 | 0.82 | 0.8218 | 0.82 | -0.0018 | 0.80 or above (unchanged) |

**The E39 identifiability gate** that licenses the 4i ladder (source `E39_prepare_and_gate.R`
367–381, pruned from the shipped x39 except its MYC row; the bands are declared at E39:120–126).
The shipped values equal the archived `E39_identifiability_gate.csv`:

| cohort | pair | shipped | harmonised | diff | band |
|---|---|---|---|---|---|
| GSE25066 | OX vs PROLIF_DISJOINT | 0.3575 | 0.3751 | +0.0176 | < 0.60 ladder as specified |
| GSE25066 | OX vs MYC | 0.3582 | 0.3664 | +0.0082 | < 0.60 ladder as specified |
| GSE25066 | MYC vs PROLIF_DISJOINT | 0.7797 | 0.7786 | -0.0012 | 0.60-0.80 not cleanly separable |
| GSE194040 | OX vs PROLIF_DISJOINT | 0.3812 | 0.3867 | +0.0055 | < 0.60 ladder as specified |
| GSE194040 | OX vs MYC | 0.3576 | 0.3627 | +0.0050 | < 0.60 ladder as specified |
| GSE194040 | MYC vs PROLIF_DISJOINT | 0.7851 | 0.7803 | -0.0049 | 0.60-0.80 not cleanly separable |
| GSE164458 | OX vs PROLIF_DISJOINT | 0.4934 | 0.4915 | -0.0019 | < 0.60 ladder as specified |
| GSE164458 | OX vs MYC | 0.5061 | 0.5037 | -0.0024 | < 0.60 ladder as specified |
| GSE164458 | MYC vs PROLIF_DISJOINT | 0.8236 | 0.8218 | -0.0018 | >= 0.80 NOT IDENTIFIABLE |

### 4c. The intersection sensitivity (int3), in both versions

int3 belongs to H4 (validation block F1). It is A2's pre-specified sensitivity, "the same models on
the 3-cohort intersection sets", and it exists only in script 13. Below are the H4 F1 models under
per-cohort and int3 scoring (log OR of the interaction terms):

| model | cohort | scoring | n | published | p | harmonised | p  | diff |
|---|---|---|---|---|---|---|---|---|
| F1 three-way | I-SPY2 | int3 | 988 | -0.005 (-0.232, 0.221) | 0.963 | -0.017 (-0.245, 0.211) | 0.884 | -0.0116 |
| F1 three-way | I-SPY2 | per-cohort | 988 | -0.008 (-0.239, 0.222) | 0.944 | -0.011 (-0.243, 0.221) | 0.927 | -0.0026 |
| F1 three-way | BrighTNess | int3 | 482 | 0.383 (0.078, 0.687) | 0.014 | 0.341 (0.043, 0.639) | 0.025 | -0.0417 |
| F1 three-way | BrighTNess | per-cohort | 482 | 0.407 (0.104, 0.710) | 0.009 | 0.365 (0.066, 0.664) | 0.017 | -0.0415 |
| F1 three-way | Hatzis | int3 | 470 | 0.240 (-0.128, 0.608) | 0.201 | 0.296 (-0.069, 0.662) | 0.112 | +0.0563 |
| F1 three-way | Hatzis | per-cohort | 470 | 0.240 (-0.128, 0.608) | 0.201 | 0.296 (-0.069, 0.662) | 0.112 | +0.0563 |
| F1 two-way | I-SPY2 | int3 | 988 | -0.059 (-0.216, 0.098) | 0.463 | -0.064 (-0.222, 0.094) | 0.424 | -0.0056 |
| F1 two-way | I-SPY2 | per-cohort | 988 | -0.069 (-0.229, 0.090) | 0.395 | -0.073 (-0.233, 0.088) | 0.375 | -0.0035 |
| F1 two-way | BrighTNess | int3 | 482 | 0.198 (-0.004, 0.400) | 0.055 | 0.158 (-0.043, 0.358) | 0.124 | -0.0401 |
| F1 two-way | BrighTNess | per-cohort | 482 | 0.225 (0.023, 0.428) | 0.029 | 0.191 (-0.011, 0.393) | 0.064 | -0.0344 |
| F1 two-way | Hatzis | int3 | 470 | 0.259 (-0.022, 0.541) | 0.071 | 0.223 (-0.057, 0.504) | 0.119 | -0.0357 |
| F1 two-way | Hatzis | per-cohort | 470 | 0.259 (-0.022, 0.541) | 0.071 | 0.223 (-0.057, 0.504) | 0.119 | -0.0357 |

Meta-analysis (fixed effect and DerSimonian–Laird random effects):

| model | scoring | FE published | p | FE harmonised | p  | RE published | p   | RE harmonised | p    | I2 |
|---|---|---|---|---|---|---|---|---|---|---|
| F1 three-way | int3 | 0.154 (-0.009, 0.317) | 0.064 | 0.151 (-0.011, 0.313) | 0.068 | 0.185 (-0.064, 0.434) | 0.145 | 0.183 (-0.063, 0.429) | 0.145 | 53.2% -> 52.9% |
| F1 two-way | int3 | 0.074 (-0.040, 0.187) | 0.203 | 0.054 (-0.060, 0.167) | 0.354 | 0.112 (-0.093, 0.318) | 0.284 | 0.083 (-0.099, 0.264) | 0.371 | 65.8% -> 56.3% |
| F1 three-way | per-cohort | 0.163 (-0.001, 0.327) | 0.052 | 0.164 (-0.000, 0.327) | 0.050 | 0.195 (-0.069, 0.459) | 0.148 | 0.195 (-0.058, 0.448) | 0.130 | 58.1% -> 54.8% |
| F1 two-way | per-cohort | 0.079 (-0.036, 0.193) | 0.176 | 0.062 (-0.053, 0.177) | 0.291 | 0.121 (-0.103, 0.346) | 0.290 | 0.095 (-0.106, 0.296) | 0.353 | 71.0% -> 63.9% |

The declared readings, evaluated mechanically by script 13. All eight are the same in both versions:

| test | predicted | published | harmonised |
|---|---|---|---|
| F1-a  meta three-way MYC:OXPHOS:BUFFER_c | NEGATIVE, CI excludes 0 | FALSE | FALSE |
| F1-b  same sign in the primary cohort | negative in GSE194040 | TRUE | TRUE |
| F1-c  meta two-way MYC:OXPHOS at mean buffering | POSITIVE, CI excludes 0 | FALSE | FALSE |
| F1-d  specificity: NOT the assembly factors | null / weaker, qualifying cohorts | TRUE | TRUE |
| F1-e  A2 sensitivity agrees (int3 scoring) | same sign as F1-a | TRUE | TRUE |
| F1-f  secondary STATE level4 vs level3 | level 3 higher pCR, i.e. NEGATIVE coefficient | FALSE | FALSE |
| F1-g  INFORMATIVE FAILURE (plan section 2, criterion 4) | OXPHOS slope at MYC=+1SD NEGATIVE, CI excl 0, WHILE three-way null | FALSE | FALSE |
| F1-h  composite coheres with its limbs (6.3, reporting) | not: composite fires while BOTH limbs are null | TRUE | TRUE |

The other H4 models script 13 fits: the per-gene buffer companion, the assembly-factor specificity
arm, the frozen STATE contrast and the OXPHOS slope at MYC = +1 SD:

| model | cohort | published | p | harmonised | p  |
|---|---|---|---|---|---|
| F1 three-way MCL1 | GSE194040 | -0.057 (-0.211, 0.096) | 0.464 | -0.059 (-0.213, 0.096) | 0.455 |
| F1 three-way BCL2L1 | GSE194040 | 0.062 (-0.119, 0.243) | 0.503 | 0.060 (-0.124, 0.243) | 0.525 |
| F1 three-way MCL1 | GSE164458 | 0.438 (0.189, 0.688) | 0.00057 | 0.400 (0.159, 0.641) | 0.001 |
| F1 three-way BCL2L1 | GSE164458 | 0.010 (-0.200, 0.220) | 0.926 | -0.018 (-0.231, 0.195) | 0.868 |
| F1 three-way MCL1 | GSE25066 | -0.001 (-0.282, 0.281) | 0.997 | 0.043 (-0.233, 0.320) | 0.758 |
| F1 three-way BCL2L1 | GSE25066 | 0.215 (-0.058, 0.488) | 0.123 | 0.248 (-0.023, 0.519) | 0.073 |
| F1 three-way NEGATIVE arm | GSE194040 | 0.039 (-0.192, 0.269) | 0.743 | 0.033 (-0.200, 0.265) | 0.783 |
| F1 three-way NEGATIVE arm | GSE164458 | 0.255 (-0.058, 0.567) | 0.110 | 0.252 (-0.056, 0.560) | 0.109 |
| F1 secondary level4 vs level3 | GSE194040 | 0.379 (-0.132, 0.891) | 0.146 | 0.314 (-0.195, 0.822) | 0.226 |
| F1 secondary level4 vs level3 | GSE164458 | -0.016 (-0.644, 0.612) | 0.960 | -0.055 (-0.681, 0.570) | 0.862 |
| F1 secondary level4 vs level3 | GSE25066 | 0.259 (-0.464, 0.982) | 0.483 | 0.100 (-0.613, 0.814) | 0.782 |
| d pCR / d OXPHOS at MYC = +1 SD | GSE194040 | -0.132 (-0.362, 0.097) | 0.259 | -0.133 (-0.363, 0.098) | 0.259 |
| d pCR / d OXPHOS at MYC = +1 SD | GSE164458 | 0.174 (-0.139, 0.487) | 0.276 | 0.122 (-0.190, 0.434) | 0.444 |
| d pCR / d OXPHOS at MYC = +1 SD | GSE25066 | 0.297 (-0.076, 0.670) | 0.118 | 0.272 (-0.091, 0.636) | 0.142 |

Script 13's main-effects check, which the H4 note quotes as "MYC predicts pCR in all three
cohorts; OXPHOS does nothing in any of them", reads the same in both versions
(`tables/t4c_h4_main_effects.csv`).

### 4d. source_data cells that change

| file | column | cells |
|---|---|---|
| edfig6a.csv | label | 1 |
| edfig6a.csv | rho | 3 |
| fig4i.csv | hi | 12 |
| fig4i.csv | hi_mm | 12 |
| fig4i.csv | label | 4 |
| fig4i.csv | lo | 12 |
| fig4i.csv | lo_mm | 12 |
| fig4i.csv | ratio | 12 |
| fig4i.csv | x_mm | 12 |

Value cells (the mm columns are the same marks' drawn positions):

| file | row | id | column | shipped | harmonised |
|---|---|---|---|---|---|
| fig4i.csv | 2 | marks / pcr / Pooled / OXPHOS, m0 | ratio | 1.054923 | 1.083356 |
| fig4i.csv | 3 | marks / pcr / Pooled / OXPHOS, m1 | ratio | 0.850820 | 0.852391 |
| fig4i.csv | 4 | marks / pcr / Pooled / Proliferation, m1 | ratio | 1.719823 | 1.719259 |
| fig4i.csv | 5 | marks / pcr / GSE25066 / OXPHOS, m0 | ratio | 1.309401 | 1.329118 |
| fig4i.csv | 6 | marks / pcr / GSE25066 / OXPHOS, m1 | ratio | 0.950535 | 0.959650 |
| fig4i.csv | 7 | marks / pcr / GSE25066 / Proliferation, m1 | ratio | 2.280886 | 2.280100 |
| fig4i.csv | 8 | marks / pcr / GSE164458 / OXPHOS, m0 | ratio | 1.055025 | 1.047096 |
| fig4i.csv | 9 | marks / pcr / GSE164458 / OXPHOS, m1 | ratio | 0.814374 | 0.807371 |
| fig4i.csv | 10 | marks / pcr / GSE164458 / Proliferation, m1 | ratio | 1.689157 | 1.696189 |
| fig4i.csv | 11 | marks / pcr / GSE194040 / OXPHOS, m0 | ratio | 0.979837 | 0.984761 |
| fig4i.csv | 12 | marks / pcr / GSE194040 / OXPHOS, m1 | ratio | 0.841021 | 0.845263 |
| fig4i.csv | 13 | marks / pcr / GSE194040 / Proliferation, m1 | ratio | 1.444138 | 1.440304 |
| fig4i.csv | 2 | marks / pcr / Pooled / OXPHOS, m0 | lo | 0.951409 | 0.925623 |
| fig4i.csv | 3 | marks / pcr / Pooled / OXPHOS, m1 | lo | 0.754827 | 0.756332 |
| fig4i.csv | 4 | marks / pcr / Pooled / Proliferation, m1 | lo | 1.358919 | 1.357426 |
| fig4i.csv | 5 | marks / pcr / GSE25066 / OXPHOS, m0 | lo | 1.021530 | 1.039574 |
| fig4i.csv | 6 | marks / pcr / GSE25066 / OXPHOS, m1 | lo | 0.713485 | 0.721345 |
| fig4i.csv | 7 | marks / pcr / GSE25066 / Proliferation, m1 | lo | 1.658019 | 1.651644 |
| fig4i.csv | 8 | marks / pcr / GSE164458 / OXPHOS, m0 | lo | 0.878974 | 0.872385 |
| fig4i.csv | 9 | marks / pcr / GSE164458 / OXPHOS, m1 | lo | 0.655043 | 0.649605 |
| fig4i.csv | 10 | marks / pcr / GSE164458 / Proliferation, m1 | lo | 1.354304 | 1.360255 |
| fig4i.csv | 11 | marks / pcr / GSE194040 / OXPHOS, m0 | lo | 0.847529 | 0.851920 |
| fig4i.csv | 12 | marks / pcr / GSE194040 / OXPHOS, m1 | lo | 0.712774 | 0.716359 |
| fig4i.csv | 13 | marks / pcr / GSE194040 / Proliferation, m1 | lo | 1.203409 | 1.200093 |
| fig4i.csv | 2 | marks / pcr / Pooled / OXPHOS, m0 | hi | 1.169701 | 1.267969 |
| fig4i.csv | 3 | marks / pcr / Pooled / OXPHOS, m1 | hi | 0.959020 | 0.960649 |
| fig4i.csv | 4 | marks / pcr / Pooled / Proliferation, m1 | hi | 2.176575 | 2.177541 |
| fig4i.csv | 5 | marks / pcr / GSE25066 / OXPHOS, m0 | hi | 1.678394 | 1.699305 |
| fig4i.csv | 6 | marks / pcr / GSE25066 / OXPHOS, m1 | hi | 1.266343 | 1.276681 |
| fig4i.csv | 7 | marks / pcr / GSE25066 / Proliferation, m1 | hi | 3.137745 | 3.147686 |
| fig4i.csv | 8 | marks / pcr / GSE164458 / OXPHOS, m0 | hi | 1.266338 | 1.256795 |
| fig4i.csv | 9 | marks / pcr / GSE164458 / OXPHOS, m1 | hi | 1.012461 | 1.003453 |
| fig4i.csv | 10 | marks / pcr / GSE164458 / Proliferation, m1 | hi | 2.106802 | 2.115085 |
| fig4i.csv | 11 | marks / pcr / GSE194040 / OXPHOS, m0 | hi | 1.132800 | 1.138315 |
| fig4i.csv | 12 | marks / pcr / GSE194040 / OXPHOS, m1 | hi | 0.992342 | 0.997362 |
| fig4i.csv | 13 | marks / pcr / GSE194040 / Proliferation, m1 | hi | 1.733022 | 1.728596 |
| fig4i.csv | 14 | contrast / pcr / NA / NA | label | 2.40 (1.44, 4.00) | 2.38 (1.42, 3.98) |
| fig4i.csv | 15 | contrast / pcr / NA / NA | label | 1.72 (1.28, 2.31) | 1.70 (1.27, 2.29) |
| fig4i.csv | 16 | contrast / pcr / NA / NA | label | 2.07 (1.42, 3.04) | 2.10 (1.44, 3.07) |
| fig4i.csv | 17 | contrast / pcr / NA / NA | label | 1.93 (1.56, 2.39) | 1.93 (1.56, 2.38) |
| edfig6a.csv | 44 | ed_a_e39 / GSE25066 | rho | 0.779717 | 0.778558 |
| edfig6a.csv | 45 | ed_a_e39 / GSE194040 | rho | 0.785147 | 0.780257 |
| edfig6a.csv | 46 | ed_a_e39 / GSE164458 | rho | 0.823553 | 0.821771 |
| edfig6a.csv | 45 | ed_a_e39 / GSE194040 | label | 0.79 | 0.78 |

## 5. Coverage, in A2's form

Genes scored per set and cohort, shipped → harmonised (TCGA for reference, from its shipped
matrix):

| set | full | TCGA | I-SPY2 | BrighTNess | Hatzis | int3 |
|---|---|---|---|---|---|---|
| OXPHOS subunits | 89 | 88 | 69 -> 88 | 70 -> 89 | 57 -> 74 | 57 -> 74 |
| OXPHOS assembly factors | 68 | 68 | 57 -> 68 | 65 -> 68 | 34 -> 35 | 33 -> 33 |
| Felsher M-a | 61 | 61 | 57 -> 61 | 58 -> 61 | 44 -> 47 | 44 -> 47 |
| PROLIF_DISJOINT | 318 | 316 | 305 -> 317 | 311 -> 316 | 293 -> 302 | not scored |

Beside each per-cohort estimate of Fig. 4i, as A2 requires:

| cohort | mark | shipped | coverage, shipped | harmonised | coverage, harmonised |
|---|---|---|---|---|---|
| I-SPY2 | OXPHOS, m0 | 0.98 (0.85, 1.13) | OX 69/89 | 0.98 (0.85, 1.14) | OX 88/89 |
| I-SPY2 | OXPHOS, m1 | 0.84 (0.71, 0.99) | OX 69/89 / PROLIF 305/318 | 0.85 (0.72, 1.00) | OX 88/89 / PROLIF 317/318 |
| I-SPY2 | Proliferation, m1 | 1.44 (1.20, 1.73) | OX 69/89 / PROLIF 305/318 | 1.44 (1.20, 1.73) | OX 88/89 / PROLIF 317/318 |
| BrighTNess | OXPHOS, m0 | 1.06 (0.88, 1.27) | OX 70/89 | 1.05 (0.87, 1.26) | OX 89/89 |
| BrighTNess | OXPHOS, m1 | 0.81 (0.66, 1.01) | OX 70/89 / PROLIF 311/318 | 0.81 (0.65, 1.00) | OX 89/89 / PROLIF 316/318 |
| BrighTNess | Proliferation, m1 | 1.69 (1.35, 2.11) | OX 70/89 / PROLIF 311/318 | 1.70 (1.36, 2.12) | OX 89/89 / PROLIF 316/318 |
| Hatzis | OXPHOS, m0 | 1.31 (1.02, 1.68) | OX 57/89 | 1.33 (1.04, 1.70) | OX 74/89 |
| Hatzis | OXPHOS, m1 | 0.95 (0.71, 1.27) | OX 57/89 / PROLIF 293/318 | 0.96 (0.72, 1.28) | OX 74/89 / PROLIF 302/318 |
| Hatzis | Proliferation, m1 | 2.28 (1.66, 3.14) | OX 57/89 / PROLIF 293/318 | 2.28 (1.65, 3.15) | OX 74/89 / PROLIF 302/318 |

## Reading

- **Conclusions:**
  - Every Fig. 4i mark stays on the same side of 1, and none crosses P = 0.05.
  - Pooled OXPHOS adjusted for proliferation: 0.851 (0.755, 0.959) → 0.852 (0.756, 0.961).
  - Pooled OXPHOS alone: null in both versions.
  - Proliferation: 1.720 → 1.719.
  - Pooled contrast: 1.93 (1.56, 2.39) → 1.93 (1.56, 2.38).
  - I-SPY2's adjusted OXPHOS stays below 1 (upper end 0.992 → 0.997, P 0.040 → 0.046).
  - BrighTNess's adjusted OXPHOS still spans 1 (upper end 1.012 → 1.003).
  - Hatzis's unadjusted OXPHOS stays above 1 (lower end 1.022 → 1.040).
  - ED6a keeps every band; only I-SPY2's tile label moves, 0.79 → 0.78.
  - The gate keeps every band, so the ladder is licensed as before.
  - H4: F1-a to F1-h read the same, and the int3 sensitivity agrees with the per-cohort scoring in
    both versions.
- **Largest moves per cohort:**
  - BrighTNess's contrast, 2.07 → 2.10;
  - Hatzis's contrast, 2.40 → 2.38;
  - Hatzis's unadjusted OXPHOS, 1.309 → 1.329.
- **One H4 per-cohort estimate changes side of zero:** BrighTNess's two-way MYC:OXPHOS,
  +0.225 (+0.023, +0.428) → +0.191 (−0.011, +0.393). It is not a declared reading; the declared F1-c
  is the pooled two-way, null in both.
- **Not checked:**
  - Why METABRIC's deposited table lacks its 20 OXPHOS genes (no probe-level data here).
  - The manuscript's own legends and text (not on disk; only the archived legend draft and the repo
    and frozen-repo notes were read).
  - The exploratory outputs that are neither in the shipped code nor in a panel: E40's DRFS ladder in
    GSE25066, its ER-stratified and VIF tables, E42, and the other figures in the E39–E41, E43 and
    E44 notes. These were not rerun.

## Files

- `tables/`: one CSV per table above (`t1_*` item 1, `metabric_*` item 2, `t4a_*`–`t4d_*` item 4,
  `t5_*` item 5), and the Markdown fragments (`md_*.md`) this note is assembled from.
- `common/`: the runner, the map, `metabric_check.R`, `metabric_hgnc_aliases.R`, `compare.R`,
  `gate_check.R`, `h4_main_effects.R`, `constant_genes.R`, `check_h4_repro.R`, `note_tables.R`,
  the guard checksums and `compare.log`.
- `render/fig4i_shipped.png`, `render/fig4i_harmonised.png`: the two panels side by side.
- Each sandbox keeps its `run.log` and its outputs (`output/derived/`, `output/panels/`,
  `source_data/`; `outputs/tables/` and `results/` in the H4 sandboxes).
