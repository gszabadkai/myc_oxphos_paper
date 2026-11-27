# Methods hand-off

Written 2026-11-14, to be used once the consolidation repository is done; updated
2026-11-17 (step 6a) with the outputs of steps 4 to 6 and the reproducibility numbers, and
2026-11-26 with the symbol map in the neoadjuvant scores, and 2026-11-27 with the final pass,
part 1 (names and data handling). Fig. 4 is lettered as in the manuscript, 4e to 4i; the
records this file points to letter it one later, 4f to 4j (`docs/panels.md`, v5).
Everything below is in this repository; nothing needs to be reconstructed.

## Sources

- `docs/2026-11-13_pipeline_summary.md`, section 1: one factual sentence per analysis
  step, 48 steps, with the test or model named; sections 3 and 4: entry points and
  checkpoints, the basis of the data availability statement. (Since step 5 the shipped code
  has 44 analysis scripts; `docs/build/prune_notes.md` says what was cut and why.)
- `docs/inventory/*.md`: the per-slot sentences and the chains behind each panel.
- `docs/consolidation/2026-11-13_seed_audit_report.md`: seeds, resampling and
  parallelism per panel as the original analysis had them.
- `docs/2026-11-11_human_datasets_sources.md`: cohort sources, releases, retrieval
  dates, pinned checksums, sample numbers. Its one error (the reference MYC score of Fig. 4e
  and 4f) is corrected in `data/README.md`, section 7.
- `docs/consolidation/entry_points_sha256.txt`, `checkpoints_sha256.txt`: the hashes
  of every input as used; `data/checksums.txt` for the files shipped or downloaded now.
- `~/work/myc_consolidation/manuscript/2026-11-13_nat_metab_tab.md`: the current
  Methods, Data availability and Code availability text (outside the repository).

Added by steps 4 to 6:

- **Step 4, the gate** (2026-11-16): `docs/gate.md`, the regenerated outputs against the
  archived outputs of the original analysis and the published panels; the tolerance of the
  resampled panels (`docs/gate/tolerance.csv`) and the environment differences.
- **Step 5, the cut** (2026-11-16): `docs/build/prune_notes.md` (45,588 → 10,502 lines; phase
  B's reseeding, with its tolerance table) and `docs/gate_step5.md`.
- **Step 6a, the tidy session** (2026-11-17): `docs/build/tidy_notes.md` (seven alterations,
  none moving a number; then three unread entry points removed), `docs/build/decisions.md`,
  and `docs/gate_step6.md`, **the current verdicts and deviations, which the Methods must
  state** (for 4h and ED6a, superseded on 2026-11-26: next item).
- **2026-11-26, the symbol map in the neoadjuvant scores**, the one change to the analysis
  after the gate (`docs/build/tidy_notes.md`, last section; the sensitivity check behind it,
  `docs/sensitivity/2026-11-26_symbol_matching/`). V13 and X39 resolve gene symbols through
  v07's MitoCarta3.0 synonym map, built against each cohort's matrix, as the TCGA-BRCA and
  SCAN-B scores always did; Fig. 4h and ED Fig. 6a move by design and are to be re-exported
  (`docs/panels.md`). Supplementary Table 4, `source_data/supp_table4_coverage.csv`: the
  genes scored per cohort and set. `source_data/fig4h.csv` carries both pooling models, I²
  and τ² for each pooled row.
- **2026-11-27, the final pass, part 1** (`docs/build/tidy_notes.md`, last section): Fig. 4
  takes the manuscript's letters; the MitoCarta workbooks are fetched from the Broad and
  re-pinned (the same in every cell); the CollecTRI MYC edges and the orthotopic count matrix
  cut to the 49 tumours analysed are committed; the run from empty is identical to the state
  before, names aside (`output/reference_final_b/`, not committed).
- `docs/consolidation/2026-11-17_methods_query.md`: 22 Methods questions answered from the
  shipped code and the frozen sources, each with its file and line, or "not recorded".
- `README.md`: the reproducibility statement (its present form, and the alternative for 6b
  as a marked comment), the environment and its differences from the original, the citations
  of the library, MSigDB and the ortholog table, code availability.
- `data/README.md`: sources, accessions, retrieval dates, checksums and a licence line for
  every file; the licence pages of OmniPath, CollecTRI and MitoCarta, quoted; the decisions
  on what ships, all taken by 2026-11-27.
- `renv.lock` and `DESCRIPTION`: the software versions. `Dockerfile` and
  `.github/workflows/reproduce.yml`: the environment rebuilt from scratch (written at 6a.2).
  The container has run to the end (`docs/gate_container.md`, 2026-11-18; Ubuntu 24.04, 167
  packages built from source by `renv::restore()`, `renv::status()` consistent): against the
  author's run, 4 of the 33 `source_data/` files identical and 29 equal within 1e-8 (at most
  1.8e-9 apart), the 29 panel PDFs pixel-identical at 300 dpi.

## Reproducibility numbers (`docs/gate_step6.md`)

The shipped code against what the published figures were made from:

| | |
|---|---|
| Panels | 33: pass 29; pass with a recorded deviation 4 (1f, 1i, 3i left, ED1c); fail 0 |
| Plotted data | 33 `source_data/` files: 21 identical, 9 within 1e-8 (max 1.0e-9), 3 differ (1f, ED1c, 3i left); Prism sheets 4 of 5 equal to the digit (3i left differs) |
| Images | 28 of 29 R exports pixel-identical at 300 dpi; ED1c 3.92% of pixels |
| Quoted values | 64 of 65 legend numbers equal to the printed precision; 1i's P = 0.085 is 0.081 |

Since 2026-11-26 two more panels differ from the published ones, by design: Fig. 4h (every
mark and contrast label) and ED Fig. 6a (the three neoadjuvant tiles), from the symbol map in
the neoadjuvant scores. So 27 of the 33 panels pass; the four deviations and every other
verdict are as above, since the run from empty of that day equals the state the step 6 gate
read everywhere else (`docs/build/tidy_notes.md`).

The four deviations, as the shipped code's value minus the published value in SDs of five
reruns with different seeds (`docs/gate_step5/tolerance.csv`):

| panel | what moves | SD units |
|---|---|---|
| 1f | four matched-null percentiles; fatty acid oxidation, MYC+, 75.65 → 72.25 (the published value itself 3.2 SD from the reruns' mean) | max −4.25 (−3.5 on the binomial Monte Carlo SD); one of 17 quantities beyond 3 SD |
| 1i | the legend's permutation P (epithelial + immune adjustment), 0.0846 → 0.0814 | −0.97; max −1.53 over its 4 quantities |
| 3i left | bootstrap upper ends: Bcl-xL vs EV 0.0869 → 0.0609, NTPgc1a vs NTEV 0.1162 → 0.1155 | −1.94 |
| ED1c | NES of 1,732 sets x ages | median 1.23, max 15.97; 227 beyond 3 SD (78 against all ten reruns, seeded and unseeded) |

- Seeds: the recorded seeds are carried with their values. Scripts 43, 52, 54 and 56 set their
  seeds before each draw with their own values (54: 54, 56: 56, 43: 1, 52: 1), where the
  original drew in a stream that depended on what had run before; ED1c's fgsea calls are
  seeded (`set.seed(42)` before each call). No script resamples in parallel. 4f, ED6b and
  ED5d, seeded in the original, reproduce exactly (0 SD).
- ED1c spread over ten reruns of script 20 (five with different seeds, five unseeded as the
  original ran): per-set NES SD median 0.0197; the runs differ from one another by up to 0.24
  NES (median 0.017); near-tied programme rows change places from run to run (`docs/gate.md`,
  ED1c). The record gives no spread for the unseeded runs alone.
- Determinism: since ED1c was seeded, every run from empty on the author's machine has given
  byte-identical `source_data/`; across machines the container workflow reports it.
- If 6b re-exports 1f, 1i, 3i left and ED1c from the shipped code, with 4h and ED6a, which
  are re-exported in any case since 2026-11-26, every panel reproduces exactly and the 1i
  legend reads P = 0.081 (`STEP6_RUN.md`, 6b.3; the README's alternative).

## Environment

- The reproduction: R 4.6.1, Bioconductor 3.23, renv 1.3.1; `renv.lock` 174 packages (333 at
  step 4, 187 at step 5, 180 at 6a.1), the closure of the 27 named in `DESCRIPTION`. DESeq2
  1.52.0, IHW 1.40.0, fgsea 1.38.0, GSVA 2.6.15, decoupleR 2.17.0, survival 3.8-9,
  org.Mm.eg.db 3.23.0. GSVA was 2.6.2 until 6a.2 re-recorded the lockfile's r-universe
  records from Bioconductor 3.23; the run from empty is identical with either
  (`docs/build/tidy_notes.md`). The meta-analysis is written out in base R
  (DerSimonian–Laird); no package.
- MSigDB Hallmark: release 2026.1.Hs, shipped as two GMTs written with msigdbr 26.1.0 (mouse
  sets mapped by msigdbr, babelgene 22.9); `msigdbr` is not used at run time.
- The original analysis: DESeq2 1.48.2 (the archived objects); the mouse Hallmark sets from
  an earlier MSigDB release (two sets differ, `docs/gate.md`). Neither difference reaches a
  drawn value.
- The ortholog table: Ensembl BioMart, cached 2026-02-07, release not recorded.

## Actions arising

From panels.md v4 and the inventory, with their state on 2026-11-17:

- Describe the orthotopic tumour RNA-seq as one dataset underpinning Fig. 3g, 3h, 3i
  and ED5d, and state how the seven tumours per group were chosen for sequencing. *Open.*
- Extend the data availability statement to that dataset. *Open.* GEO is to hold the 49
  tumours analysed, the same 49 the committed count matrix holds since 2026-11-27.
- Legends: Fig. 1i adjusts for epithelial and immune composites, not immune alone;
  ED3b's slope is fitted over eight ratios, not all; ED5b needs the stain, ED5e the n.
  *Open.*
- Correct the human datasets audit: Fig. 4e uses the Felsher reference score (M_a),
  not MYC_UP.V1_UP. *Done: `data/README.md`, section 7.*
- Reproducibility statement per plan decision 6: recorded seeds carried forward;
  ED1c seeded in the shipped code, so its NES and P differ from the published values in
  the last digits; resampled quantities reproduce within the stated tolerance. *Written:
  `README.md`, "Reproducibility", with the numbers above; the Methods sentence follows it.*
- Software and data citations: mammary_geneset_library v1.0.1, DOI 10.5281/zenodo.24608994 (the files
  taken at v1.0, cbd8f16; the same gene sets); the reference MYC signature, Sullivan et al.,
  Oncogene 41:4960-4970 (2022); the comparator MYC_UP.V1_UP, Bild et al., Nature 439:353-357
  (2006), the one signature of the MYC compendium kept since 2026-11-27 (the RCDdb cell-death
  lists, whose scores no script read, removed the same day); MSigDB release
  and msigdbr version as recorded with the shipped Hallmark GMT; the ortholog table's
  query date (Ensembl release unrecorded); package versions from renv.lock. *Recorded:
  `README.md`, "Data and software to cite"; `data/README.md`, sections 5 and 9.*
- Code availability: the public repository at v1.0 with its Zenodo DOI. *Placeholder in
  `README.md` and `CITATION.cff` until 6b.* A draft for the Code availability section:
  "The code that regenerates the computational panels from the deposited and public data is
  available at https://github.com/gszabadkai/myc_oxphos_paper (release v1.0) and archived at
  Zenodo (doi:10.5281/zenodo.24609229)."

From steps 4 to 6:

- The four deviations above: state them in Methods, or re-export the four panels at 6b; the
  Prism row of 3i left (Bcl-xL entered as interval ends) is re-entered either way. If the
  panels keep their published exports, the 1i legend's P stays 0.085 and Methods says the
  shipped code gives 0.081.
- ED1c: Methods states the spread of fgsea's multilevel normalisation; the legend may say
  that near-tied rows are ordered by one run. Whether to raise `nPermSimple` is open.
- Not recorded anywhere, and needed for Methods (`2026-11-17_methods_query.md`): the
  pipeline, versions, genome build and annotation release behind `FULL.DAT.csv` and behind
  the orthotopic salmon counts; which MitoCarta pathways the "143 nuclear MitoPathways"
  leave out. The 143 include the two added apoptosis subgroups (Apoptosis-PRO,
  Apoptosis-ANTI) and mix hierarchy levels.
- Data availability and licences: decided by 2026-11-27 (`data/README.md`). The CollecTRI
  MYC edges and the METABRIC per-patient checkpoint ship, the inclusion of each confirmed by
  the resource's principal investigators on 24 November 2026; the MitoCarta workbooks stay
  downloads, fetched from the Broad; the authors' two count matrices are released under
  CC BY 4.0. The paper of the Felsher integrative signature, unrecorded until then, is
  Sullivan et al. 2022 (above).

From 2026-11-26:

- Re-export Fig. 4h and ED Fig. 6a from the shipped code; the 4h legend's I² sentence becomes
  "(53%, random effects; 0%, fixed effect; 67%, random effects)" (`docs/panels.md`).
- Methods: the neoadjuvant scores resolve gene symbols through MitoCarta3.0's synonyms,
  against each cohort's own matrix, as the TCGA-BRCA and SCAN-B scores do; the genes scored
  per cohort and set are Supplementary Table 4. The pooling, as one sentence: "Per-cohort
  estimates were pooled by inverse-variance fixed-effect and DerSimonian–Laird random-effects
  meta-analysis; by a rule fixed before any model was fitted, the random-effects estimate was
  taken as the summary when I² was 50% or more and the fixed-effect estimate otherwise, and the
  proliferation–OXPHOS contrast was formed within each cohort as the difference of the two
  coefficients of its adjusted model, with its variance from that model's covariance matrix,
  before being pooled in the same way."
