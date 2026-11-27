# Inventory: myc_human_validation

Step 2 of the consolidation (`docs/consolidation/STEP2_RUN.md`), third of the three
repository passes. The record follows `docs/panels.md` v3.1, "Record, one row per panel".

| | |
|---|---|
| Date | 2026-11-13 |
| Repository | `myc_human_validation`, tag `paper-final`, commit `d3ac60ec06c8e07df0626cbc063a52186ee167c5` (`manifests/source_commits.txt`) |
| Code read from | `~/work/myc_consolidation/src/myc_human_validation/` (and, for the panel script of 4h, `src/myc_human_exploratory/`) |
| Saved objects read from | `~/work/myc_consolidation/archive/myc_human_validation/`, `archive/myc_human_exploratory/` |
| Published panel compared against | `~/work/myc_consolidation/figures/NM_Fig4.pdf` (panel h) |
| Manuscript read | `~/work/myc_consolidation/manuscript/2026-11-13_nat_metab_tab.md`, **Doc revision modified 2026-11-13T10:59:51Z** |
| Code panels assigned to this repository | 1 (4h) |

Nothing was run.

This note has two parts.
- The 4h row, the one panel the manifest assigns here.
- The producer chains of the validation objects that `myc_human_exploratory` reads, which
  that note recorded on the consumer side as "input: `<file>` from myc_human_validation".
  They are traced here so that the summary can join them. They are steps, not panel rows.

Conventions as in the `myc_mouse` note (steps, slot-level tracing, termini, step count).
Every analysis script here sources `scripts/00_setup_packages.R` (paths and constants), a
helper not counted as a step.

---

## Panel row

### 4h: *BCL2L1* gain and *MCL1* amplification with MYC amplification

| field | content |
|---|---|
| panel | 4h |
| panel script | `myc_human_exploratory/scripts/E54_myc_coamplification_panel.R` (in the exploratory repository; display only, fits nothing) |
| drawn | R |
| output file | `myc_human_exploratory/outputs/figures/E54_myc_coamplification_odds_ratios.pdf` |
| Prism sheet | — |
| upstream | V05 |
| inputs | V05: `data/raw/gistic_tcga_brca/ISAR_GISTIC.all_thresholded.by_genes.txt.gz` (GDC download, UUID `a9dae2ab-…`); `data/tcga_clinical/gdc_brca_cases_2026-08-28.tsv` (GDC API, committed); `data/tcga_clinical/tcga_brca_clinical_snapshot_2026-08-28.tsv` (cBioPortal, committed: PAM50, aneuploidy score, fraction genome altered); the Firehose GISTIC tarball (sensitivity run, not drawn). Panel: input `data/from_validation_g2/g2_cnv_cooccurrence.rds` from myc_human_validation. That copy has the same md5 (`33da579ae1777c6bd246f5e8518d967d`) as `results/g2_cnv_cooccurrence.rds` here. |
| entry point | `ISAR_GISTIC.all_thresholded.by_genes.txt.gz` (download); the two committed TCGA clinical TSVs |
| method | V05: Logistic regression of BCL2L1 gain (GISTIC ≥ +1) and of MCL1 amplification (+2) on MYC amplification (+2) across TCGA-BRCA primary tumours from ISAR-corrected GISTIC2 thresholded calls, adjusted for aneuploidy score or for fraction genome altered, overall and, with aneuploidy score, within PAM50 subtypes. |
| visual match | yes (rows, keys and intervals as the export) |
| status | resolved |
| notes | The manifest's note "G2 objects, frozen at d3ac60e" agrees with the chain. The drawing is done in the exploratory repository; the analysis is script 05 here. The Normal stratum is left out of the panel (E54 header). Longest chain: 1 step. |

---

## Producer chains for objects read by myc_human_exploratory

Each object is listed with the exploratory steps that read it (from that note), then its
chain here.

| object (here `results/`; copied as `data/from_validation/` unless stated) | read by (exploratory) | chain here | steps here |
|---|---|---|---|
| `tcga_brca_vst.rds`, `tcga_brca_linear.rds` | X02, X34, X47, X49, E56 | V01 | 1 |
| `tcga_brca_covariates.rds` | X01 | V01 → V02 → V03 | 3 |
| `tcga_brca_mito_scores.rds` | X01, X02, X34, X47, X49 | V01, V04 → V07 | 2 |
| `tcga_brca_myc_scores.rds` | X01 | V01, V04, V03 → V06 | 4 (V06 → V03 → V02 → V01) |
| `scanb_vst.rds`, `scanb_linear.rds`, `scanb_pheno.rds` | X01, X02, X34, X41, X47, X49, E56 | V04, V07 → V16 | 3 (V16 → V07 → V01) |
| `g1_overlap_audit.rds` (copy, and `results/` read by E41) | X02, X41 | V04 | 1 |
| `state_definition.rds` (`results/`, read by E34 from the working copy) | X34 | V03, V06, V07, V08, V09 → V11 | 6 (V11 → V09 → V06 → V03 → V02 → V01) |
| `neoadjuvant_cohorts.rds` (`results/`, read by E39 from the working copy) | X39 | V04, V07 → V12 | 3 (V12 → V07 → V01) |
| `h4_outcome_models.rds` (`results/`, read by E39, E40, E43 from the working copy) | X39, X40, X43 | V04, V07, V11 (frozen functions only), V12 → V13 | 4 (V13 → V12 → V07 → V01) |

The copies in `myc_human_exploratory/data/from_validation/` have the same sizes and
timestamps as the objects in `archive/myc_human_validation/results/`.

### Steps

| step | script | slot read downstream | inputs on that slot's path | method (one sentence) |
|---|---|---|---|---|
| V01 | `scripts/01_fetch_tcga_expression.R` | `results/tcga_brca_vst.rds`, `results/tcga_brca_linear.rds` | `data/raw/tcga_expression_xena/TCGA-BRCA.star_counts.tsv.gz` (UCSC Xena GDC hub download, SHA-256 pinned in the data README); one GDC per-file STAR count under `data/raw/tcga_brca_expression/GDCdata/` for the GENCODE v36 gene annotation; cache `data/raw/tcga_brca_expression/tcga_brca_star_counts.rds` | Raw counts recovered as round(2^x − 1) from the Xena log2(count + 1) STAR counts of TCGA-BRCA, with averaged replicate-aliquot columns dropped and primary tumours kept, then DESeq2 size-factor-normalised linear counts and a blind variance-stabilising transformation. |
| V02 | `scripts/02_fetch_tcga_genomics.R` | `results/tcga_brca_genomics.rds` (purity, leukocyte fraction, aneuploidy) | `data/raw/tcga_pancanatlas/TCGA_mastercalls.abs_tables_JSedit.fixed.txt`, `TCGA_all_leuk_estimate.masked.20170107.tsv`, `PANCAN_ArmCallsAndAneuploidyScore_092817.txt` (GDC PanCanAtlas downloads); `results/tcga_brca_vst.rds` (V01, patient list) | ABSOLUTE tumour purity, leukocyte fraction and arm-level aneuploidy read from the PanCanAtlas files and matched to the TCGA-BRCA primary tumours. |
| V03 | `scripts/03_build_covariate_table.R` | `results/tcga_brca_covariates.rds` `$covariates` | `results/tcga_brca_genomics.rds` (V02); `results/tcga_brca_vst.rds` (V01); `data/tcga_clinical/tcga_brca_clinical_snapshot_2026-08-28.tsv`, `gdc_brca_rnaseq_aliquots_2026-08-28.tsv` (committed); `ISAR_GISTIC.all_thresholded.by_genes.txt.gz` (download) | Per-patient covariate table of PAM50 subtype from the cBioPortal snapshot, ABSOLUTE purity, leukocyte fraction, ISAR GISTIC calls for the G2 genes with the derived buffer variable, and sequencing plate. |
| V04 | `scripts/04_snapshot_human_genesets.R` | `results/g1_overlap_audit.rds` | `data/mitocarta_human/Human.MitoCarta3.0.xls` (Broad download, MD5 pinned); `data/genesets_from_library_human/felsher_integrative_signature.csv` (library `v1.0`); `data/collectri_human/collectri_human_omnipath.tsv.gz` (OmniPath download) | Snapshot of the MitoCarta3.0 sets, the Felsher integrative MYC signature and the CollecTRI MYC regulon, each also with MitoCarta genes removed. |
| V06 | `scripts/06_score_myc_activity.R` | `results/tcga_brca_myc_scores.rds` `$estimators` | `results/tcga_brca_vst.rds` (V01); `results/g1_overlap_audit.rds` (V04); `results/tcga_brca_covariates.rds` (V03, GISTIC MYC call); CollecTRI download | MYC activity per tumour as the GSVA score (Gaussian kernel, VST) of the Felsher signature with MitoCarta genes removed, the univariate-linear-model activity of the CollecTRI MYC regulon, and the GISTIC MYC call. |
| V07 | `scripts/07_score_mitochondrial.R` | `results/tcga_brca_mito_scores.rds` `$gsva_arms`, `$mitopps_arms`, `$gsva_cov`, `$arm_sets`, `$covariate_sets` | `results/tcga_brca_vst.rds`, `results/tcga_brca_linear.rds` (V01); `results/g1_overlap_audit.rds` (V04); `Human.MitoCarta3.0.xls` sheets 2–4 (download); MSigDB Hallmark through `msigdbr` at run time | GSVA (Gaussian kernel, VST) and mitoPPS (linear normalised counts) scores of MitoCarta3.0 arms with mtDNA-encoded genes removed, and GSVA scores of the proliferation sets built from the MSigDB Hallmark E2F and G2M sets (the disjoint version without the Felsher genes). |
| V08 | `scripts/08_score_priming.R` | `results/tcga_brca_priming.rds` `$priming` (log2 *MCL1*, log2 *BCL2L1*) | `results/tcga_brca_linear.rds` (V01) | Per-tumour log2 linear expression of BCL-2 family genes and their priming ratios. |
| V09 | `scripts/09_interaction_models.R` | `results/block_c_models.rds` `$zscale` | `results/tcga_brca_mito_scores.rds` (V07); `results/tcga_brca_myc_scores.rds` (V06); `results/tcga_brca_priming.rds` (V08); `results/tcga_brca_covariates.rds` (V03) | Means and standard deviations of the MYC and OXPHOS scores (the Block C z-scale), saved with the Block C interaction models. |
| V11 | `scripts/11_build_state_variable.R` | `results/state_definition.rds` `$build_state`, `$spec`, `$tcga$state` | `results/tcga_brca_mito_scores.rds` (V07); `results/tcga_brca_myc_scores.rds` (V06); `results/tcga_brca_covariates.rds` (V03); `results/tcga_brca_priming.rds` (V08); `results/block_c_models.rds` (V09) | A frozen state constructor (median splits of the reference MYC score and of the OXPHOS-subunit score, buffer by GISTIC call or expression tertile), with the TCGA-BRCA states it assigns. |
| V12 | `scripts/12_fetch_neoadjuvant_cohorts.R` | `results/neoadjuvant_cohorts.rds` | `data/raw/neoadjuvant/` GEO downloads (GSE194040 expression and two series matrices, GSE164458 expression and series matrix, GSE25066 series matrix, `GPL96.annot.gz`); `results/tcga_brca_mito_scores.rds` `$arm_sets` (V07); `results/g1_overlap_audit.rds` (V04) | Expression matrices and phenotypes of GSE194040, GSE164458 and GSE25066 harmonised to gene symbols, with GSE25066 probes collapsed by a fixed rule. |
| V13 | `scripts/13_outcome_models.R` | `results/h4_outcome_models.rds` `$frames` | `results/neoadjuvant_cohorts.rds` (V12); `results/tcga_brca_mito_scores.rds` `$arm_sets` (V07); `results/g1_overlap_audit.rds` (V04); `results/state_definition.rds` `$build_state`, `$buffer_from_expression`, `$spec` (V11, frozen functions only) | GSVA scores (Gaussian kernel) of the OXPHOS-subunit set and the reference MYC set in each neoadjuvant cohort, standardised and joined to pCR, subtype and treatment, with states from the frozen constructor. |
| V16 | `scripts/16_fetch_scanb.R` | `results/scanb_vst.rds`, `results/scanb_linear.rds`, `results/scanb_pheno.rds` | `data/raw/scanb/GSE202203_RawCounts_gene_3207.tsv.gz` and the two series matrices (GEO downloads); `results/tcga_brca_mito_scores.rds` (V07, sets for symbol coverage); `results/g1_overlap_audit.rds` (V04); `Human.MitoCarta3.0.xls` sheet 3 (synonyms) | SCAN-B StringTie counts rounded to integers, then DESeq2 size-factor-normalised linear counts and a blind variance-stabilising transformation, with phenotypes and a symbol map harmonised through MitoCarta3.0 synonyms. |
| V05 | `scripts/05_gate_cnv_cooccurrence.R` | `results/g2_cnv_cooccurrence.rds` `$cooccurrence`, `$stratified` | as in the 4h row | as in the 4h row |

Notes on the producer chains:
- For V13, only V11's frozen functions are on the path. The TCGA calibration data V11 holds
  are not, so `h4_outcome_models.rds` is counted at 4 steps here. Counted at script level,
  through V11 → V09 → V06 → V03 → V02 → V01, it would be 7.
- V09's z-scale does not change a median split; V11 applies it and asserts this. It is kept
  as a step because V11 reads it.
- The SCAN-B deposit fields for survival, treatment and ESR1/ESR2 are dropped on load (V16;
  human sources note, section 2.4).

---

## Cross-repository inputs

- **Consumed here from another repository:** none.
- **Produced here and consumed elsewhere:** the objects in the table above (read by
  `myc_human_exploratory`) and `results/g2_cnv_cooccurrence.rds`, drawn by
  `myc_human_exploratory` E54 for 4h.
- `data/from_myc_mouse/` holds mouse result tables, which no step above reads.

## Counts

| status | n |
|---|---|
| resolved | 1 |
| ambiguous | 0 |
| not found | 0 |

Drawn in Prism: 0. Drawn in R: 1.

Distinct analysis scripts reached in this repository: 13. Script 05 is on the 4h path; 01,
02, 03, 04, 06, 07, 08, 09, 11, 12, 13 and 16 are on the producer chains of the
exploratory inputs.

---

## Self-checks (docs/panels.md), run on this note

| check | result |
|---|---|
| every `code` panel assigned to `myc_human_validation` has a row, with `drawn` filled | pass: 1 of 1 (4h), `drawn` filled |
| every named script exists in its repo | pass: scripts 01–09, 11–13 and 16 under `src/myc_human_validation/scripts/`; E54 under `src/myc_human_exploratory/scripts/` |
| every upstream chain terminates at a declared entry point | 4h: pass (ISAR GISTIC download; committed GDC and cBioPortal tables). Producer chains: **fail**, see failures 1 and 2 |
| every method field holds one sentence per step, and no field is empty | pass (`Prism sheet` reads "—" for the R-drawn 4h, where it does not apply) |
| no method sentence carries a result, a significance claim or an interpretation | pass: the GISTIC thresholds (≥ +1, +2) define the calls and report no outcome |
| every output file named is present on disk | pass: `archive/myc_human_exploratory/outputs/figures/E54_myc_coamplification_odds_ratios.pdf` |
| no script appears under two different names | pass |

### Failures (listed, not fixed)

1. **MSigDB Hallmark is read at run time through `msigdbr`** in V07 (the proliferation sets
   and, through V07, every exploratory panel that adjusts for proliferation), with no file
   and no version pinned in the code. The human sources note records release 2026.1.Hs. It
   is not a declared entry point.
2. **`data/collectri_human/collectri_human_omnipath.tsv.gz`** (OmniPath download, SHA-256
   pinned) terminates V04, V06 and V08. It is not among the entry points `docs/panels.md`
   declares.

### Notes carried to the summary (not failures of the checks)

- 4h is drawn in `myc_human_exploratory` (E54) from this repository's saved G2 result.
- The working-copy reads of `state_definition.rds`, `neoadjuvant_cohorts.rds`,
  `h4_outcome_models.rds` and `g1_overlap_audit.rds` by the exploratory scripts are recorded
  in that note. The archived copies are the ones traced here.
