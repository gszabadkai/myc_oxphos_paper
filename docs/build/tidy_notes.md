# Tidy notes (step 6a)

Every alteration made in the tidy session of step 6a (`docs/consolidation/STEP6_RUN.md`,
section 6a.1), in the order of its table: what changed and on which lines, the rerun, and what
the comparison found. Step 5 cut and never altered; these are alterations, each allowed because
the gate can show that it changes no number. An alteration that moves anything beyond the
table's "check" column is reverted, and its entry says why. The section of 2026-11-26 records
a change of another kind: the author's decision that the neoadjuvant scores use the symbol map,
which moves Fig. 4i (4h since 2026-11-27) and ED Fig. 6a by design. The two sections of
2026-11-27 record the final pass: its first part, names and data handling, with no computed
value moved; and its second, the check against the manuscript as submitted, whose one change
cuts the third-party gene sets to what a script reads.

**Status: done, 2026-11-17.** The seven changes made, none reverted (`4877ea3`, `1a39d5b`,
`7b6123e`, `9afc762`, `bf46f4e`, `1947689`, `a5f4b29`). The whole pipeline from empty is
identical to step 5 but for the two objects change 1 trimmed, which are identical in every
element they keep. `renv.lock` 187 → 180 packages, the project library 333 → 180. Lines of
code 10,502 → 10,461 (mouse 2,122 → 2,120, validation 1,484 → 1,446, `run_all.R` and
`data/fetch_external.R` 212 → 211; exploratory 3,039 and panels 3,645 unchanged; helpers
counted with their side). The archive comparison passes 29 panels and records 4 deviations,
none failing, as at step 5 (`docs/gate_step6.md`).

After the session, at the start of 6a.2, one more alteration: the three further entry points no
script reads go, and `gate/item3_compare.R` names 4h's input as it now is (section on 6a.2,
task 1). The run from empty is unchanged. After the first container build, the environment:
the seven records `renv.lock` took from r-universe are re-recorded from Bioconductor 3.23, four
at a later patch, and the six packages GSVA 2.6.15 no longer needs leave the lockfile (180 →
174) and the project library (last section). The run from empty is again unchanged.

## How the comparisons were made

- **Reference.** `output/reference_step5/` (gitignored): a copy of `output/derived/`,
  `output/panels/` and `source_data/` as step 5 left them (the phase D run from empty; no code
  has changed since `e04585b`), taken before the first change: 82, 29 and 33 files, every MD5
  equal to the original's. Its 53 data files are byte-identical to `output/reference_phaseC/`
  and its 29 panels identical to it bytes aside from their dates.
- **Comparisons**, the step 5 scripts (`docs/build/prune_notes.md`, "How the comparisons were
  made"), run against the reference by `output/step6/compare.sh <tag>` (scratch):
  - `gate/compare_objects.R`, unchanged, with `MYC_ARCHIVE=output/step6/ref_as_archive`: the
    reference laid out as the archive is laid out, by `gate/step5/make_ref_shim.R` pointed at
    `output/reference_step5/` (`output/step6/make_ref_shim.R`; 53 links). It reads a trimmed
    object as "differs";
  - `gate/item3_compare.R` with `GATE_REF_SOURCE_DATA=output/reference_step5/source_data`;
  - `gate/step5/compare_panels.R`: each panel PDF byte for byte once its dates are removed,
    else rasterised at 300 dpi and the differing pixels counted;
  - `gate/step5/compare_subset.R`: every data file element by element, "identical" or
    "identical, trimmed" (identical in every element it keeps, the elements removed named);
  - `gate/step5/compare_strict.R`: whole files, attributes counted;
  - the list of files under `output/derived/`.

  A self-test, the step 5 state against its copy, gave 52 of 52 object pairs identical, 33 of
  33 source-data files, 29 of 29 panels (bytes), 53 of 53 data files (bytes).
- **Runs.** For a change to `R/` or `scripts/`, `gate/step5/runner.R` on the changed scripts
  and every script downstream of them, in map order (one log per script under
  `output/step5/logs/step6_cN/`, a status line in `output/logs/status.tsv`). For the changes
  to `data/` and `run_all.R`, and at the end, `Rscript run_all.R` itself from an empty
  `output/derived/`, `output/panels/` and `source_data/*.csv`, as a fresh clone runs it.
- Before each commit, the working tree was checked against the one the rerun ran on (the MD5
  of `git diff` at the start of the run).

Line numbers are those of each file before its change.

---

## Change 1 — the MC3 MAF read goes, and `TP53_status` with it

V02's TP53 calls from the MC3 MAF became V03's `TP53_mut` and `TP53_status`, and
`TP53_status` was one of the five Block C variables whose complete cases V09 takes as its
z-scale reference set (`Z_REF`). Phase C left the read in, as a question: removing it alters
V03 and V09 rather than cutting them (`prune_notes.md`, V02).

- `R/v02_fetch_tcga_genomics.R`: 1 (replaced: the opening line no longer names the TP53
  calls); 7 (`PATH_MC3`); 21–53 (the FILTER and variant-class constants, `STRATUM_GENES`, the
  MAF read, the per-patient TP53 calls and the NA for patients the MAF does not cover); 81
  (`mutations` in the saved list).
- `R/v03_build_covariate_table.R`: 26 (the join of `gen$mutations`), 63–64 (`TP53_status`).
- `R/v09_interaction_models.R`: 6 and 20 (replaced: `TP53_status` out of `BLOCK_C_VARS`
  and out of the columns selected from the covariate table).
- `data/fetch_external.R`: 31 (the MAF's row). `data/checksums.txt`: 78. `data/README.md`:
  20–24 (replaced: the counts, 77 lines, 20 downloads, and step 6a's removal), 90 (the MAF's
  row), 152–153 (replaced: the MC3 citation).
- Rerun (`runner.R step6_c1`): V02, V03, V09, V11, X01, X34, X46, X47, X48, X49, then fig4f,
  fig4g, fig4h, edfig6ab, edfig6c, edfig6d; every script exited 0 (V02 2 s, 21 s with the MAF).
  The set: the readers of V02's object (V03) and of V03's (V09, V11, X01), then everything
  downstream of theirs (V09 to V11; V11 and X01 to X34; X34 to X46, X47 and ED6d; X47 to X48
  and X49; these to 4f, 4g, ED6a–c), and fig4h, which the check names although it reads
  nothing on this chain.
- Comparison (`output/step6/c1/`):
  - `tcga_brca_covariates.rds`: identical in every element kept (`TP53_mut` and
    `TP53_status` removed); `tcga_brca_genomics.rds`: identical in every element kept
    (`mutations` removed). `compare_objects.R` reads both as "differs", for the elements
    removed; `compare_subset.R` finds nothing else.
  - `block_c_models.rds` and `state_definition.rds` byte-identical: every tumour complete on
    purity, leukocyte fraction, PAM50 and plate also had a TP53 call, so `Z_REF` and the
    z-scale are unchanged, as phase C found.
  - Every other data file byte-identical (51 of 53); the same files written, none more, none
    fewer.
  - `source_data/`: 33 of 33 identical. Panels: 29 of 29 identical (the seven redrawn, 4f, 4g,
    4h, ED6a–d, bytes aside from their dates).
  - Within the check; nothing reverted.
- Left as they are: the downloaded MAF in a local `data/external/tcga_pancanatlas/` (no longer
  listed, fetched or read; a fresh clone does not get it), and the literal `"TP53_status"` in
  X48's `.design()`, an `intersect()` with the rung covariates, which never name it (X48 is
  not in the table's row).

## Change 2 — Fig. 4h reads the regenerated G2 object

At the build, E54 (`scripts/fig4h.R`) read a committed frozen copy of V05's object,
`data/from_validation_g2/g2_cnv_cooccurrence.rds`, and asserted its md5; V05 wrote its own
copy to `output/derived/` only for the gate (decisions, item 3). Phase C trimmed V05's object
to what fig4h draws (4 of 29 `cooccurrence` rows, 10 of 21 `stratified` rows, fig4h's twelve
among them), identical in what it keeps to the frozen copy.

- `scripts/fig4h.R`: 4 (replaced: `PATH_G2` is `file.path(DIR_RESULTS,
  "g2_cnv_cooccurrence.rds")`, as the other human panel scripts name their inputs).
- `data/from_validation_g2/g2_cnv_cooccurrence.rds` removed, and the folder with it.
  `data/checksums.txt`: 6. `data/README.md`: 20–25 (replaced: the counts, 76 lines, 45 entry
  points, and step 6a's removal), 64 (the frozen copy's row, with its md5).
- The md5 check: phase C had already cut fig4h's assertion of the frozen copy's md5
  (`prune_notes.md`, the human panel scripts); nothing of it was left in the code, and its
  last trace, the md5 and "fig4h asserts this md5" in `data/README.md`, went with the row.
- `R/v05_gate_cnv_cooccurrence.R`: no line changed; its object, written for the gate until
  now, is the panel's input. V05 runs before the panel scripts in `run_all.R`.
- Rerun (`runner.R step6_c2`): V05, then fig4h, which read the object V05 had just written;
  both exited 0.
- Comparison (`output/step6/c2/`): `g2_cnv_cooccurrence.rds` byte-identical to the reference;
  `source_data/fig4h.csv` byte-identical; `fig4h.pdf` identical, bytes aside from its dates.
  Every other file as after change 1 (the two objects it trimmed; nothing else differs). Within
  the check; nothing reverted.
- Left as they are: `docs/build/decisions.md`, item 3 (the record of what the build ran on;
  its closing paragraph names this change), and the description of 4h's inputs in
  `gate/item3_compare.R` ("frozen copy", the step 4 text; tooling, not in the table).

## Change 3 — M02a takes its row names from the unshrunken result

M02a kept one ashr shrinkage (`myc_6W_log2FC`) only because its row names became the `gene`
column of `combined_df_annotated.rds`; `lfcShrink(res = )` returns the rows of the result it
is given, so the unshrunken result's row names are the same (`prune_notes.md`, phase C,
"Questions left open").

- `R/m02a_deseq_interaction_model.R`: 12–13 (the `lfcShrink(type = "ashr")` call and the blank
  line after it); 15 (replaced: `gene = rownames(myc_6W_log2FC_raw)`).
- `library(ashr)`: no call was left to remove. Phase D took `ashr` out of
  `R/helpers/m00_setup_packages.R`, since `lfcShrink()` loads it itself; with the shrinkage
  gone nothing loads it, and the package leaves the environment at change 7.
- Rerun (`runner.R step6_c3`): M02a, then the scripts downstream of its two objects, found
  from the code (`output/step6/downstream.R`: the readers of `dds_int_run.rds` and
  `combined_df_annotated.rds` are M08, M15, M32, M42, M44, M48, M55 and fig1b_ii; theirs add
  M37, M40, M54 and M56), and the 16 panel scripts on those chains: fig1b_ii, fig1d–i,
  edfig1b, edfig2c–g, edfig3a–c. Every script exited 0.
- Comparison (`output/step6/c3/`): `combined_df_annotated.rds` and `dds_int_run.rds`
  byte-identical, and every object downstream (51 of 53 data files byte-identical; the two
  others are change 1's trimmed objects). `source_data/`: 33 of 33 identical. Panels: 29 of
  29 identical (the 16 redrawn bytes aside from their dates). Within the check; nothing
  reverted.

## Change 4 — the three entry points no script reads go

Each lost its reader in phase C and was kept there under the hard stop on `data/`
(`prune_notes.md`, phase C, "Questions left open").

- Removed: `data/mitocarta_pathways.csv` (M01's gene-set list), `data/genesets_metabolic_human/
  gs_metabolic_human.csv` (V07's curated second opinion), `data/collectri_mouse/
  uniprot_accessions_2026-11-07.tsv` (M58's names for the CollecTRI mouse network); the last
  two folders go with them. Before the removal: no file under `R/` (X41 included),
  `scripts/`, `gate/`, `run_all.R` or `data/fetch_external.R` names any of the three.
- `data/checksums.txt`: 4, 35, 37. `data/README.md`: 20–27 (replaced: the counts, 73 lines,
  42 entry points, and step 6a's removals), 49 (replaced: the mouse gene-set row without
  `mitocarta_pathways.csv`), 52 (the UniProt names' row), 63 (the curated metabolic list's
  row). `README.md` names none of them.
- Rerun: the whole pipeline from empty, `Rscript run_all.R` (`output/step6/logs/
  c4_run_all.log`), with `R_PROFILE_USER` set to `output/step5/ns_profile.R`, which activates
  renv as the project `.Rprofile` does and writes the namespaces each script had loaded at its
  exit (for change 7; it touches nothing a script computes). Downloads verified, `e41` seeded,
  the 43 `R/` scripts with X41 skipped, the 30 panel scripts: every script exited 0;
  `run_all.R` reported 33 of 33 source-data files and 29 of 29 panel PDFs and exited 0.
- Comparison (`output/step6/c4/`): the same 82 files under `output/derived/`, all written by
  this run, none more, none fewer; 51 of 53 data files byte-identical, and the other two, V02's
  and V03's objects, identical in every element they keep (change 1's trims). `source_data/`:
  33 of 33 identical. Panels: 29 of 29 identical, bytes aside from their dates. Unchanged;
  nothing reverted.
- The run's namespaces (`output/step6/ns_c4/`): 120 packages other than base, against 125 in
  phase D's run; the five fewer are `ashr` and four of its dependencies (`invgamma`,
  `mixsqp`, `SQUAREM`, `truncnorm`), which no script loads since change 3.
- Found while checking, not in the table and left: three more entry points with no reader,
  `data/myc_signature_genesets.gmx` and `data/felsher_integrative_signature.csv` (the mouse
  copies, which M01's cut gene-set list read) and `data/annotations/bh3_binding_code.csv`
  (questions, below).

## Change 5 — the reader-check checkpoints go

Ten objects of the human side shipped in `data/checkpoints/` so that a reader could check
intermediate values; `run_all.R` never seeded them, and since phase C they held elements the code
no longer writes (`tcga_brca_priming.rds` is the output of V08, which is gone).

- Removed from `data/checkpoints/`: `tcga_brca_covariates.rds`, `tcga_brca_genomics.rds`,
  `tcga_brca_mito_scores.rds`, `tcga_brca_myc_scores.rds`, `tcga_brca_priming.rds`,
  `block_c_models.rds`, `state_definition.rds`, `g1_overlap_audit.rds`,
  `h4_outcome_models.rds`, `scanb_pheno.rds` (6.4 MB). `e41_metabric_ladder.rds` stays.
  Before the removal: nothing reads `data/checkpoints/` but `run_all.R`'s `seed()`, called for
  `e41` alone on the checkpoint route (and `gate/step5/runner.R`, which seeds only what is
  still shipped).
- `data/checksums.txt`: 43, 45–53. `data/README.md`: 20–27 (replaced: the counts, 63 lines,
  1 checkpoint, and step 6a's removals), 74 (the ten checkpoints' row).
- `run_all.R`: no line changed. Its seeding has copied `e41` alone since phase C, and it
  verifies only what `data/checksums.txt` lists.
- Rerun: the checkpoint route from empty, plain `Rscript run_all.R` with the project
  `.Rprofile` (`output/step6/logs/c5_run_all.log`): 61 of 61 present files verified, the two
  METABRIC files absent; `e41` seeded and X41 skipped; every script exited 0; 33 of 33
  source-data files and 29 of 29 panel PDFs; exit 0.
- Comparison (`output/step6/c5/`): as after change 4. The same 82 files, all written by this
  run; 51 of 53 data files byte-identical and the other two identical in every element they
  keep (change 1's trims); `source_data/` 33 of 33 identical; panels 29 of 29 identical, bytes
  aside from their dates. Unchanged; nothing reverted.

## Change 6 — X41 stays as it is; the README says why

- `README.md`: four lines after 46, under the two routes: X41 stays as it was transplanted;
  its input is controlled access, so it cannot run here, and no change to it could be rerun
  and compared with what it wrote.
- `R/x41_metabric_ladder.R`: unchanged since phase D (`e04585b`), which removed its comments
  and left its parse tree as it was; every statement is as transplanted, the `library(dplyr)`
  and `library(survival)` calls included (`prune_notes.md`, phase D, "Questions left open").
  The prompt's rule, that a change the gate cannot check is not made, is the reason for this
  row: X41 is the one script none of steps 5 and 6 could alter.
- No rerun and no comparison: no script, data file or line of `run_all.R` changed, so nothing
  the gate compares can move; the table's check column is empty for this row.

## Change 7 — `renv`: explicit snapshots from a `DESCRIPTION`

Phase D recorded 187 packages with `renv::snapshot(packages = )` and left the snapshot type
"all", under which `renv::status()` reported the project out of sync and a plain
`renv::snapshot()` would have recorded the whole project library again (333).

- `library()` calls freed by changes 1–3: none. The files those changes touched keep their
  attachments in use: V02 and V03 still read with `data.table` (`fread()`, `setnames()`, its
  `[` syntax); V09 and fig4h attach nothing of their own; M02a attaches nothing itself, and
  `m00`'s attachments serve every mouse script (in M02a, `DESeq()` and `results()` from
  DESeq2, `ihw` from IHW). The package change 3 freed, `ashr`, had no `library()` call after
  phase D: `lfcShrink()` loaded it.
- `DESCRIPTION` (new, `Type: project`): `Imports` names the 27 packages the code calls
  directly, from renv's static scan of `R/`, `R/helpers/`, `scripts/`, `run_all.R`,
  `data/fetch_external.R` and `gate/` (`output/step6/direct_deps.R`), with the helpers'
  attachment vectors: AnnotationDbi, car (X41), data.table, decoupleR, DESeq2, digest (the
  fetch script), dplyr, fgsea, ggbeeswarm, ggplot2, ggpubr, GSVA, here, IHW, magick
  (`gate/`), matrixStats, org.Mm.eg.db, patchwork, purrr, readr, readxl, scales,
  splitstackshape, SummarizedExperiment, survival, tibble, tidyr. `Suggests`: survRM2, which
  X41 uses only when it is installed and renv ignores (`renv/settings.json`), as before.
- `renv/settings.json`: 18 (replaced: `"snapshot.type": "explicit"`).
- The order. renv 1.3.1's `clean()` takes "used" from the snapshot type, and under "all"
  every installed package is used, so the type and the `DESCRIPTION` came first. In a
  non-interactive session `clean()` runs only `package.locks` and `library.tempdirs` unless
  asked, so it was called with `actions = c("package.locks", "library.tempdirs",
  "unused.packages")`; never `system.library`, which writes to R's own library, outside this
  repository.
- Before `clean()`: what it would remove, computed as renv computes it
  (`output/step6/renv_c7_removable.R`): 153 packages, 972 MB, the same set as the closure
  computed beforehand (`output/step6/closure.R`). Of these only `otel` was loaded by a script
  of change 4's run: DBI loads it when it is installed (it is among DBI's Suggests) and works
  without it. The 153 were copied to `output/step6/renv_removed/` first, each identical to
  its original: with downloads ruled out, the only way back.
- `clean()`: 153 removed; the project library 333 → 180 packages.
- `snapshot()`: `renv.lock` 187 → 180. Dropped: `ashr`, `etrunct`, `invgamma`, `mixsqp`,
  `SQUAREM`, `truncnorm` (`ashr` and its dependencies, freed by change 3) and `otel`. Nothing
  added. Every record kept is identical to its record before (the whole record: version,
  source, hash); R 4.6.1, the repositories and Bioconductor 3.23 unchanged. The set is the
  recursive closure (Depends, Imports, LinkingTo) of the `DESCRIPTION`'s Imports with renv,
  and equals the project library.
- `status()`: "No issues found -- the project is in a consistent state." R's start-up no
  longer reports the project out of sync.
- Checks: every namespace a script of change 4's run had loaded at its exit
  (`output/step6/ns_c4/`, 75 scripts), `otel` aside, loads from the cleaned library in a fresh
  session (`output/step6/renv_c7_load_check.R`): 75 of 75. The whole run from empty below runs
  on this library.
- Package count: `renv.lock` 333 (step 4) → 187 (step 5) → 180; project library 333 → 180.

---

## The whole pipeline from empty

As a fresh clone runs it, on the committed code (`a5f4b29`: the tree clean, no file under
`R/`, `scripts/`, `data/` or `run_all.R` newer than the run's start): `output/derived/`,
`output/panels/` and `source_data/*.csv` deleted, then plain `Rscript run_all.R` on the project
library as change 7 left it (`output/step6/logs/final_run_all.log`). 61 of 61 present files
verified, the two METABRIC files absent; the checkpoint route, `e41` seeded, X41 skipped; the
43 `R/` scripts and the 30 panel scripts exited 0; 33 of 33 source-data files and 29 of 29
panel PDFs; exit 0. Against `output/reference_step5/` (`output/step6/final/`):
- the same 82 files, all written by this run, none more, none fewer;
- data files: 51 of 53 byte-identical; `tcga_brca_covariates.rds` and
  `tcga_brca_genomics.rds` identical in every element they keep (change 1 removed
  `TP53_mut`, `TP53_status` and `mutations`; `compare_objects.R` reads both as "differs" for
  those elements, and nothing else in them differs);
- `source_data/`: 33 of 33 identical;
- panels: 29 of 29 identical, bytes aside from their dates.

Step 6a moved no number. The archive comparison of the same outputs is `docs/gate_step6.md`.

### Questions left open (step 6a)

- **Three more entry points no script reads**, found while checking change 4 and left under
  the hard stop (not in the table): `data/myc_signature_genesets.gmx` and
  `data/felsher_integrative_signature.csv`, the mouse copies M01's gene-set list read until
  phase C (`data/README.md` still describes them so), and `data/annotations/bh3_binding_code.csv`,
  which X49 read (`PATH_BIND`) for the binding codes phase C cut. *Removed after the session
  (section on 6a.2, task 1).*
- **`"TP53_status"` in X48's `.design()`**: a literal in an `intersect()` with the rung
  covariates, which never name it; X48 is not in change 1's row.
- **`README.md`** is still the step 3 skeleton, rewritten whole in 6a.3; besides change 6's
  paragraph, statements that steps 5 and 6a made untrue are left to that rewrite: the frozen
  G2 result and the small TCGA and SCAN-B intermediate objects among what is committed
  (changes 2 and 5), the seven objects made outside this repository (step 5), `msigdbr`
  fetching its release on first use (the GMTs since step 5), 333 packages (180 now).
- **`gate/item3_compare.R`** describes 4h's input as the frozen copy (its step 4 text);
  tooling, not in the table. *Corrected after the session (section on 6a.2, task 1).*
- **This machine's `data/external/`** still holds downloads nothing lists any more (the MC3
  MAF; from phase C the RPPA table, the arm calls, the Firehose tarball, the CollecTRI mouse
  network): never committed, never fetched again.
- **`output/step6/renv_removed/`** (gitignored, 972 MB) holds the 153 packages `clean()`
  removed, until the author deletes it.

---

## After the session: the three further unread entry points go (6a.2, task 1)

The first two questions above, settled at the start of 6a.2 (`STEP6_RUN.md`), before the
container work.

- Removed: `data/myc_signature_genesets.gmx` and `data/felsher_integrative_signature.csv`, the
  mouse copies, byte-identical to the human copies that stay and are read
  (`data/genesets_myc_human/myc_signature_genesets.gmx` through `R/helpers/x00`,
  `data/genesets_from_library_human/felsher_integrative_signature.csv` through `v00`); and
  `data/annotations/bh3_binding_code.csv`, with its folder. Before the removal: no file under
  `R/` (X41 included), `scripts/`, `gate/`, `run_all.R` or `data/fetch_external.R` names any of
  the three at the paths removed, and no script lists `data/` or `data/annotations/`.
- `data/checksums.txt`: 2, 4, 37 (63 → 60 lines: 39 entry points, 1 checkpoint, 20 downloads).
  `data/README.md`: 20–28 (replaced: the counts and the three removals), 50 (the mouse copies'
  row), 64 (the binding code's row), 161–162 (the BH3 citations).
- `gate/item3_compare.R`: 52 (replaced: 4h's input is `results/g2_cnv_cooccurrence.rds`, V05's
  object, which fig4h reads from `output/derived/` since change 2). The text fills the
  `archived_inputs` column of the item 3 table; no comparison reads it.
- Rerun: the checkpoint route from empty, plain `Rscript run_all.R`
  (`output/step6/logs/t1_run_all.log`, 2026-11-17 21:59–22:15), after deleting
  `output/derived/`, `output/panels/` and `source_data/*.csv`; on the tree committed here (the
  MD5 of `git diff HEAD -- data gate R scripts run_all.R` the same at the start of the run and
  before the commit, no file under those paths newer than the start). 58 of 58 present files
  verified, the two METABRIC files absent; `e41` seeded and X41 skipped; the 43 `R/` scripts
  and the 30 panel scripts exited 0; 33 of 33 source-data files and 29 of 29 panel PDFs; exit 0.
- Comparison (`output/step6/compare.sh t1`, `output/step6/t1/`), against
  `output/reference_step5/`: the same 82 files under `output/derived/`, none more, none fewer;
  51 of 53 data files byte-identical and the other two identical in every element they keep
  (change 1's trims); `source_data/` 33 of 33 identical, and byte-identical to the committed
  files (`git status source_data/` clean after the run); panels 29 of 29 identical, bytes aside
  from their dates. Every table of the comparison is identical to that of the run from empty
  above. Unchanged.
- Found while checking and left (not in the task): `data/genesets_from_library/
  gray_chea_mito_tf_shortlist.csv` has no reader either. M15 and M20 list only the nine
  category GMTs under `by_category/`; the master GMT and `provenance_table.csv` are read by
  name; nothing names the shortlist.

## After the session: the r-universe records re-recorded from Bioconductor 3.23 (6a.2)

The first container build (`docs/consolidation/step6_container_build.log`, `rocker/r-ver:4.6.1`
on arm64) stopped in `renv::restore()`. Five tarballs were cut off at R's 60-second download
timeout (BH, lpsymphony, XML, graph, httr2; the `Dockerfile` fix is a commit of its own), and
four of the seven packages `renv.lock` recorded from r-universe could not be found (assorthead
1.6.3, Biostrings 2.80.1, GSVA 2.6.2, S4Vectors 0.50.1): r-universe serves only the current
version of a package, and the seven records named it as their repository.

They named r-universe because Bioconductor's macOS binaries are r-universe's builds, and the
older builds carry r-universe's URL in `Repository`: the 3.23 binaries of the three packages
still at the recorded version are byte-identical to the installed copies (`diff -rq`). The
later builds name "Bioconductor 3.23", as KEGGREST's record already did, and the first build
fetched KEGGREST from Bioconductor. What Bioconductor 3.23 serves (its `src/contrib` and macOS
binary indexes, read 2026-11-17), and what was done:

| package | recorded (r-universe) | 3.23 serves | done |
|---|---|---|---|
| BiocGenerics | 0.58.1 | 0.58.1 | `Repository` set to "Bioconductor 3.23"; library untouched |
| DelayedArray | 0.38.2 | 0.38.2 | the same |
| BiocVersion | 3.23.1 | 3.23.1 | the same |
| assorthead | 1.6.3 | 1.6.4 | installed from 3.23; then out of the closure (below) |
| Biostrings | 2.80.1 | 2.80.2 | installed from 3.23 and re-recorded |
| GSVA | 2.6.2 | 2.6.15 | installed from 3.23 and re-recorded |
| S4Vectors | 0.50.1 | 0.50.3 | installed from 3.23 and re-recorded |

- The four were installed from the 3.23 macOS binaries without dependencies (every requirement
  they declare is met by the installed versions), then `renv::snapshot()`.
- GSVA 2.6.15 no longer imports BiocSingular, so six packages leave the closure of
  `DESCRIPTION`: BiocSingular 1.28.0, beachmat 2.28.0, ScaledMatrix 1.20.0, irlba 2.3.7, rsvd
  1.0.5 and assorthead, there only for beachmat and BiocSingular. The snapshot drops them
  (`renv.lock` 180 → 174) and `renv::clean()` removes them from the project library (180 →
  174, equal to the lockfile again); `renv::status()` consistent. No other record changes,
  nor the lockfile's R, Bioconductor and repository entries. The copies replaced or removed
  are kept under `output/step6/bioc323/`.
- Namespaces: every namespace each script loaded in the change 4 run loads from the new
  library, the six aside, which only the six scripts calling GSVA on this route loaded (M15,
  V06, V07, V13, X02, X39).
- Lines changed elsewhere, statements the change makes untrue: `README.md` 180–186 (174
  packages, GSVA 2.6.15, no r-universe packages); `Dockerfile` 18–23 (174; 16 packages declare
  a system requirement, three only a C or C++ standard; the libraries derived are unchanged);
  `.github/workflows/reproduce.yml` 13; `docs/consolidation/METHODS_HANDOFF.md`, Environment;
  `docs/consolidation/2026-11-17_methods_query.md`, question 21 (GSVA's version, the
  lockfile's line numbers); and here the pointers to the section on 6a.2, task 1.
- Rerun: the checkpoint route from empty, plain `Rscript run_all.R`
  (`output/step6/logs/u1_run_all.log`, 2026-11-17 23:51 to 2026-11-18 00:08), after deleting
  `output/derived/`, `output/panels/` and `source_data/*.csv`; on the new library (174
  packages, `output/step6/bioc323/library_at_u1.txt`) and the committed code (no difference
  from `HEAD` under `R/`, `scripts/`, `run_all.R`, `data/` and `gate/` at the start or at the
  end, no file there newer than the start). 58 of 58 present files verified; `e41` seeded and
  X41 skipped; the 43 `R/` scripts and the 30 panel scripts exited 0; 33 of 33 source-data
  files and 29 of 29 panel PDFs; exit 0.
- Comparison (`output/step6/compare.sh u1`, `output/step6/u1/`), against
  `output/reference_step5/`: `gate/compare_objects.R` 50 objects identical and the 2 change 1
  trimmed; `gate/item3_compare.R` 33 of 33 identical; panels 29 of 29 identical, dates aside;
  the same 82 files under `output/derived/`; the subset and strict comparisons as before. All
  five tables byte-identical to those of the task 1 run (`output/step6/t1/`), and
  `source_data/` byte-identical to the committed files. Nothing moved.
- Found, and left: Bioconductor keeps a release's earlier patches under
  `src/contrib/Archive/` (GSVA 2.6.2 and S4Vectors 0.50.1 among them). Five other records are
  one patch behind 3.23's current versions (h5mread 1.4.0, rhdf5 2.56.0, rhdf5filters 1.24.0,
  S4Arrays 1.12.0, SparseArray 1.12.2); the first build fetched all five from that archive.
- After the second container build (`docs/consolidation/step6_container_build2.log`): every
  package restored, then `renv::status()` found the seven records that still carried
  r-universe's `RemoteUrl`, `RemoteRef` and `RemoteSha` (the six above and KEGGREST) out of
  sync, their versions unchanged. `renv::restore()` writes a record's Remote fields into the
  package it installs, with `RemoteType` set to the record's source, "bioconductor"; that type
  is not CRAN-like, so the library's record keeps the fields in the comparison, while the
  lockfile's record, without a `RemoteType`, drops them. Removed from the seven records:
  `RemoteUrl`, `RemoteRef` and `RemoteSha`, and from four r-universe's `Config/pak/sysreqs`
  (25 lines; no record carries a `Hash`). Nothing else in `renv.lock` changes, nothing in the
  library. Simulated offline with renv's own functions on copies of the DESCRIPTIONs
  (`output/step6/bioc323/augment_sim.R`): the seven out of sync before, in sync after, as
  DESeq2 is. `renv::status()` here: consistent. A `renv::snapshot()` on this machine records
  the fields again from the installed r-universe builds (a dry run shows all seven), so they
  are to be removed again before such a snapshot is committed.

---

## 2026-11-26: the symbol map in the neoadjuvant scores

A change of another kind than the seven above: a decision of the author's, which moves
numbers by design. **The harmonised scoring replaces the published scoring of the three
neoadjuvant cohorts** (I-SPY2, BrighTNess, Hatzis): V13 and X39 resolve gene symbols through
v07's MitoCarta3.0 synonym map, built against each cohort's own matrix, as the TCGA-BRCA and
SCAN-B scores always did. Nothing else that moves a number changes. The sensitivity check
that led to it is `docs/sensitivity/2026-11-26_symbol_matching/`. Six items, committed as
1a, 1b–c, 2, 3, 4 and 6, with a fix to item 2 found after item 5's run (`fda84a5`); item 5,
the run from empty, commits nothing and was repeated after the fix. X02 and X41 are left as
they are.

- **References.** The state before (the outputs of the last run, `u1`, copied to
  `output/scratch_harmonise/before/`; identical to `output/reference_step5/` but for change 1's
  two trimmed objects and the PDFs' dates), the harmonised sandbox of the sensitivity check
  (`output/scratch_symbol_check/pipe_harmonised/`), and, for the run from empty,
  `output/reference_step5/`, the last frozen state.
- **Runs** as above: `gate/step5/runner.R` on the changed scripts and those downstream, then
  `Rscript run_all.R` from empty. Before each commit the code under `R/`, `scripts/`,
  `run_all.R`, `data/` and `gate/` was the tree the rerun ran on (the MD5 of
  `git diff HEAD -- data gate R scripts run_all.R` at the start of the run). Scratch:
  `output/scratch_harmonise/` (gitignored).

### 1a. v07's map moves to `R/helpers/symbol_map.R` (`1c41b20`)

- `R/v07_score_mitochondrial.R`: 15 (the sheet 3 read), 28 (`MC_SYMBOLS`) and 30–55
  (`.syn_map`, `.build_symbol_map`) moved unchanged to the new `R/helpers/symbol_map.R`, which
  line 3 sources; the moved lines are v07's own, byte for byte (the sorted lines of the two
  files equal v07's before, but for the `source()`). `MATRIX_SYMBOLS`, TCGA's rows, stays in
  v07 (line 27), and the function reads it when called, as before.
- Rerun (`final_a_1a`): v07 alone, exit 0. `tcga_brca_mito_scores.rds` byte-identical.

### 1b–c. V13 and X39 apply the map (`e63eaaf`)

- `R/helpers/symbol_map.R` gains `.symbol_remap_for(matrix_symbols, genes_vocab)`: it runs the
  unchanged `.build_symbol_map()` with `MATRIX_SYMBOLS` bound to the given matrix's rows (a
  copy of the function enclosed in its own frame) and returns v07's `.remap`.
- `R/v13_outcome_models.R`: 3 (sources the helper); 37 replaced by 38–39 (the map over the
  two sets V13 scores, OXPHOS subunits and Felsher M-a, against the matrix after the 5%-NA
  drop). `R/x39_prepare_and_gate.R`: 3; 64 replaced by 65–66 (over PROLIF_DISJOINT). Both
  files equal the harmonised sandbox's, comments and the helper's name aside.
- The helper's map against the sandbox's copy of v07's map, for the three cohorts and both
  vocabularies: identical maps (renamed: 23 / 22 / 20 genes in V13's sets, 12 / 5 / 9 in
  X39's; `output/scratch_harmonise/check_remap_equiv.csv`).
- Rerun (`final_a_1b`): V13, X39, X40, X43, X44, X45, X48, fig4ij, edfig6ab; every exit 0.
- Comparison (`output/scratch_harmonise/1c/`):
  - against the harmonised sandbox: `h4_outcome_models`, `e39`, `e40`, `e43`, `e44`, `e45`,
    `e48`, and `fig4i.csv`, `fig4j.csv`, `edfig6a.csv`, `edfig6b.csv` byte-identical; the four
    panels and the four E53/E57 figures identical, dates aside;
  - against the state before: in `source_data/`, `fig4i.csv` and `edfig6a.csv`, and in the
    latter only the `ed_a_e39` layer (rows 43–45: three ρ, one label, I-SPY2 0.79 → 0.78); in
    the panels `fig4i.pdf` (3,214 pixels at 300 dpi) and `edfig6a.pdf` (99); `e48` only in
    `displays$ed_a_e39`. Everything else identical.
- OXPHOS subunits scored, of 89 (as GSVA receives them): I-SPY2 69 → 88, BrighTNess 69 → 88,
  Hatzis 57 → 74.

### 2. Supplementary Table 4 (`1232dbd`)

- New `scripts/supp_table4_coverage.R`, run by `run_all.R` after the panel scripts
  (`PANEL_ORDER`; `CSV` 33 → 34, `PDF` 29): writes `source_data/supp_table4_coverage.csv`, for
  the six cohorts and the three scored sets (OXPHOS subunits 89, Felsher M-a 61,
  PROLIF_DISJOINT 318), the genes scored and those resolved through the map, with the genes
  not scored. TCGA-BRCA, SCAN-B and the three neoadjuvant cohorts: their matrices from
  `output/derived/`, the map applied as V13 and X39 apply it; a gene counts only if its row is
  not constant, since GSVA drops constant rows. METABRIC: X41's recovery table in `e41`
  (counts; the gene lists need the controlled-access matrix).
- Rerun (`final_a_2`): the script alone, exit 0, 4 s; it wrote that file and nothing else
  (`output/derived/`, `output/panels/` and the other 33 source-data files: same MD5s).
- Check (`output/scratch_harmonise/coverage_facts.R`, `check_2.R`): every count and list
  equals a reconstruction of what each scorer receives (V07 and X02 in TCGA, X02's own map
  in SCAN-B, V13 and X39 in the neoadjuvant cohorts).
- Found: **COX8C is 0 in all 482 BrighTNess samples**, so GSVA drops it. The BrighTNess OXPHOS
  score used 69 genes before item 1 and 88 after, not the 70 and 89 matrix rows the
  sensitivity note counted (corrected in the README of its folder).
- Fixed after item 5's first run (`fda84a5`): `resolved_by_map` was built with `paste0()`,
  which writes its separator "->" when no gene is resolved (the three TCGA-BRCA rows); the
  check above had built its lists the same way and agreed. Now `sprintf()`. Rerun
  (`final_a_2fix`): those three cells became empty and nothing else changed (`output/derived/`,
  `output/panels/` and the other source-data files: same MD5s).

### 3. The pooling rule; `fig4i.csv` carries both models (`f249a60`)

- No pooling code changed. X45 (`.summary_for`, lines 28–29) plots, for each pooled mark and
  for the pooled contrast, the random-effects estimate when I² ≥ 50% and the fixed-effect
  estimate otherwise; X40, X43 and X44 pool by inverse variance and DerSimonian–Laird
  (`.meta`), and the contrast is pooled from each cohort's own m1 difference
  PROLIF − OX with its covariance (X44). Declared in the E39 declaration, section 9, in its
  first commit (`536c29f`, 2026-10-02 14:26, before E40 was written at 14:53): "At **I2 >=
  50%** the random-effects estimate is the summary and the fixed-effect estimate is reported
  beside it, never instead of it." The contrast: section 15.4 (committed before E44 was
  written) and 15.6, "At I2 >= 50 the random-effects summary is the one read, with the fixed
  effect beside it (section 9)." The Fig. 4 proposal (2026-10-22) applies it to the panel.
- `fig4i.csv` held only the estimate plotted. `scripts/fig4ij.R` now appends nine columns on
  the three pooled marks and the pooled contrast row: `plotted` (the model X45 chose, read
  from `e45`), `fe_ratio`, `fe_lo`, `fe_hi`, `re_ratio`, `re_lo`, `re_hi` (from
  `e40$meta`, `e43$meta`, `e44$meta`), `I2` (%) and `tau2` (DerSimonian–Laird, log scale,
  from the per-cohort estimates those tables pooled; the pooling scripts compute it without
  saving it).
- Rerun (`final_a_3`): fig4ij, exit 0. Every earlier line of `fig4i.csv` unchanged and
  extended; `fig4j.csv`, the two panels and the two E57 figures unchanged (dates aside).
  Recomputed from the per-cohort inputs, FE, RE and I² equal the saved tables exactly; each
  plotted mark equals the model named.

### 4. The record (`4f95202`)

- `docs/sensitivity/2026-11-26_symbol_matching/`: the note and its 22 tables, byte for byte,
  the two count tables of `output/scratch_myc_count/`, and a README (what was copied; the
  COX8C correction).
- `docs/panels.md`: the manuscript action, 4i and ED6a re-exported from `e63eaaf` on.
- `README.md`, "Known limits": the five MitoCarta3.0 genes left in two MYC sets under names the
  removal list does not carry, and the CollecTRI targets lost on renaming; neither fixed.
- `R/helpers/x00_setup_packages.R`: 33 (`PATH_FELSHER`, a file that does not exist; no script
  that sources x00 reads it) removed. Verified by the run from empty below.

### 5. The whole pipeline from empty

Twice, as a fresh clone runs it: on `4f95202`, the code of items 1 to 4
(`output/scratch_harmonise/logs/final_run_all.log`, 2026-11-26 16:16 to 16:31), and, after the
fix to item 2, on `fda84a5` (`final2_run_all.log`, 16:36 to 16:52). Each on the committed code
(the tree clean, no file under `R/`, `scripts/`, `run_all.R`, `data/` or `gate/` differing
from the commit or newer than the start): `output/derived/`, `output/panels/` and
`source_data/*.csv` deleted, then plain `Rscript run_all.R`. The downloads verified, the two
METABRIC files absent; the checkpoint route, `e41` seeded and X41 skipped; the 43 `R/` scripts
and the 31 in `scripts/` exited 0; 34 of 34 source-data files and 29 of 29 panel PDFs; exit 0.
`source_data/` byte-identical to the committed files (`git status` clean after each run).
The second run against the first: the same 82 files under `output/derived/`, the 53 data
files byte-identical; `source_data/` identical but for `supp_table4_coverage.csv` (the fix);
the 29 panels identical, dates aside.

Against `output/reference_step5/`, by step 6a's comparisons and a table that names the item
behind every difference (`output/scratch_harmonise/compare.sh`, `summary_5.R`;
`output/scratch_harmonise/final/` and `final2/`, whose tables are byte-identical):

| check | compared | identical | differ | the differences |
|---|---|---|---|---|
| files under `output/derived/` | 82 | the same 82 | 0 | |
| `gate/compare_objects.R` | 52 object pairs | 43 | 9 | `h4_outcome_models`, `e39`, `e40`, `e43`, `e44`, `e45`, `e48` (item 1; `e48` only in `displays$ed_a_e39`); `tcga_brca_covariates`, `tcga_brca_genomics` (change 1 above, trimmed; read exactly as in the run of 6a.2, `u1`) |
| `gate/item3_compare.R` | 33 source-data files | 31 | 2 | `fig4i.csv` (items 1 and 3), `edfig6a.csv` (item 1: 4 of 450 values, the `ed_a_e39` layer) |
| new in `source_data/` | | | 1 | `supp_table4_coverage.csv` (item 2) |
| `gate/step5/compare_panels.R` | 29 panels | 27 (bytes, dates aside) | 2 | `fig4i.pdf` (3,214 pixels at 300 dpi), `edfig6a.pdf` (99) (item 1) |
| `gate/step5/compare_subset.R` | 53 data files | 44, and 2 identical in every element kept | 7 | item 1's seven |
| `gate/step5/compare_strict.R` | 53 data files | 44 (bytes) | 9 | as `compare_objects.R` |

Every difference is item 1's, 2's or 3's, or change 1's two trims; nothing else moved. The
second run is frozen as `output/reference_final_a/` (gitignored): `derived/` 82 files,
`panels/` 29, `source_data/` 34, every MD5 equal to the run's, with the commit
(`FROZEN_FROM_COMMIT.txt`, `fda84a5`) and the run's log. The first run's copy is kept in
`output/scratch_harmonise/reference_final_a_run1/`.

### 6. Statements made untrue, updated (`2629aec`)

No file this commit changes is read by the run.

- `README.md`: the opening paragraph (the table script, Supplementary Table 4); Provenance
  (the change of 2026-11-26 and where it is recorded); How to run (34 source-data files); the
  container paragraph (it ran the code before this change); the committed table
  (Supplementary Table 4); Reproducibility (27 of the 33 panels reproduce; 4i and ED6a differ
  by design; the 6b alternative names them). Item 4 added "Known limits".
- `data/README.md`: the readers of the human MitoCarta workbook (V13, X39 and the table
  script, through the helper); the three neoadjuvant cohorts' rows (symbols harmonised; the
  OXPHOS subunits scored).
- `docs/consolidation/METHODS_HANDOFF.md`: the change among the sources; a note under the
  reproducibility numbers (27 of 33 pass; 4i and ED6a by design); the 6b sentence; the
  actions from 2026-11-26, with the pooling rule as a Methods sentence.
- `docs/consolidation/2026-11-17_methods_query.md`: the line references items 1a and 4 moved
  (`v07:135` → 107, `144-151` → 116–123, `155-165` → 127–137, `64-67` → 36–39;
  `x00_setup_packages.R:42` → 41), and where the synonym map now is and who uses it.
- `docs/build/script_map.csv`: the table script (ST4, run order 79).
- Here: the opening paragraph names this section.
- Not changed: the dated reports (`docs/gate*.md`, the inventory, the pipeline summary, the
  rulings, the prune and transplant notes), which describe the code as it was when written.

### Found and left

- V16 keeps its own copy of v07's map (the same lines as the helper's `.syn_map` and
  `.build_symbol_map`), and X02 its own variant (a rule on alias owners, a larger
  vocabulary); neither sources the helper. On the three sets of Supplementary Table 4 both
  resolve the same genes in SCAN-B as the helper (X02: item 2's check; V16's saved map:
  `output/scratch_harmonise/check_v16_map.R`). X02 is left by the decision; V16 was outside
  the task.
- GSVA drops constant rows without a word (the scripts call it with `verbose = FALSE`). Of the
  genes of the three sets, only COX8C in BrighTNess is constant in any matrix the run holds.
- The E39 declaration's rule has the fixed-effect estimate "reported beside" the
  random-effects summary, "never instead of it"; the panel draws the summary and prints I²,
  and `fig4i.csv` now carries both.
- The CollecTRI regulon loses three targets on renaming in TCGA-BRCA and six in SCAN-B
  (`README.md`, "Known limits"); not fixed.
- The archived legend draft of 4i still reads "(49%, fixed effect; 0%, fixed effect; 67%,
  random effects)": a manuscript action (`docs/panels.md`).

## 2026-11-27: the final pass, part 1 — names and data handling

Nine items, each committed on its own and named for it, under one rule: no computed value may
move. Items 1 to 7 change names, data and records; item 8, the run from empty, commits nothing;
item 9 is this record and the statements the changes made untrue. Everything outside this
repository was read only; scratch went under `output/scratch_final_b/` (gitignored).

- **Reference.** `output/reference_final_a/`, the run from empty of `fda84a5` frozen on
  2026-11-26 (`derived/` 82 files, `panels/` 29, `source_data/` 34), which predates the
  renaming: its Fig. 4 files carry the old letters, and every comparison below reads them
  through the name map of item 1.
- **Runs.** Items 1, 2, 3 and 5 were rerun before their commits, with `gate/step5/runner.R` on
  the scripts they touch (item 5 first in two sandboxes); before each of those commits the code
  under `R/`, `scripts/`, `run_all.R`, `data/` and `gate/` was the tree the rerun ran on (the
  MD5 of `git diff HEAD` over those paths at the start of the run, and no file newer than the
  start). Items 4, 6 and 7 change no file a script reads (item 6 removes one that none reads).
  Item 8, `Rscript run_all.R` from empty on the commit of item 7, covers all seven.

### 1. Fig. 4 takes the manuscript's letters (`e8a35c4`)

- 4f → 4e (the heatmap), 4g → 4f (the slope), 4h → 4g (copy number), 4i → 4h (pCR), 4j → 4i
  (METABRIC), renamed in that order so that no file overwrote another: `scripts/fig4f.R` →
  `fig4e.R`, `fig4g.R` → `fig4f.R`, `fig4h.R` → `fig4g.R`, `fig4ij.R` → `fig4hi.R`;
  `source_data/fig4f.csv` … `fig4j.csv` → `fig4e.csv` … `fig4i.csv`; the panel PDFs the scripts
  write likewise. Each renamed file equals its original byte for byte before its edit.
- In the four scripts only the opening line and the panel PDF and `source_data` names change
  (three lines each, five in `fig4hi.R`). Also: `run_all.R` (`PANEL_ORDER`, `CSV`), the opening lines of
  `R/v05` and `R/x45` and one message of `data/fetch_external.R`, which named the panels;
  `README.md`, `data/README.md`, `docs/build/script_map.csv` (29 rows; mapped back token by
  token it equals the map before), the workflow, and `docs/panels.md` v5, which records the
  mapping. The bench panels become 4a–4d, as the new letters imply; not checked against the
  manuscript (part 2).
- Kept: the names of source scripts and objects that carry the source repositories' letters
  (`R/x48_separation_and_fig4g.R`, `R/x49_signature_and_fig4g.R`, `e49_signature_and_fig4g.rds`,
  E50's `fig4g` variant in `scripts/fig4e.R`), and the records of earlier steps.
- `gate/panel_names.R` maps each new name to the old; a folder that holds `fig4j` and no
  `fig4e` predates the renaming. `gate/item3_compare.R`, `item4_images.R`, `item5_quoted.R`
  and `step5/compare_panels.R` read such folders under the old names (the step 4 item-1
  sandboxes, which hold three panels only, always); the gate tables use the new letters
  (`item3_compare.R`, `item4_images.R`, `item5_quoted.R`, `item6_tolerance.R`,
  `item4_finalize.R`, `panel_objects.R`, the writers in `compare_objects.R`).
- Rerun (`final_b_1`): V05, X45 (their opening lines), fig4e, fig4f, fig4g, fig4hi; every exit 0.
  Against `output/reference_final_a/` under the map, by a mapping written out separately from
  the gate's: the five CSVs byte-identical; the five panel PDFs and the five figures the
  scripts write identical but for their dates; every other file under `output/derived/`,
  `output/panels/` and `source_data/` byte-identical. The gate scripts, run on the same
  folders, pair all 33 CSVs and 29 panels the same way and find them identical.

### 2. MitoCarta: fetched from the Broad, re-pinned (`6db3cd8`)

- Downloaded 2026-11-27 01:18 UTC from
  `https://sites.broadinstitute.org/files/mitocarta/files/documents/{mouse,human}.mitocarta3.0.xls`
  into two empty scratch folders. Both differ in bytes and size from the copies the analysis was
  built with (mouse 11,000,832 against 10,983,424 bytes, human 10,196,992 against 10,179,584).
- Every cell of every sheet as text (`output/scratch_final_b/item2/scripts/compare_cells.R`:
  readxl, `col_types = "text"`, whitespace kept): the same four sheets in the same order;
  mouse 1,045,674 cells (567,539 not empty), human 979,220 (534,410); **none differs**. The
  same in type and value (`col_types = "list"`), and every sheet as the scripts read it
  (`read_xls(path, sheet = k)`) `identical()`. A negative control (the mouse workbook against
  the human) reports differences.
- `data/checksums.txt` re-pinned: mouse `8415a7d0…` → `07a366b9…be03`, **the value
  `mammary_geneset_library` v1.0.1 pins in `data/raw/SHA256SUMS`**; human `da0c80f7…` →
  `ac297e10…dcd`. `data/fetch_external.R` fetches both by URL; its `manual` branch, now unused,
  goes. Tested from an empty slot: both fetched, byte-identical to the files compared; 58 of
  58 present files verified. The workflow no longer takes them from the `reproduce-inputs`
  release. The copies the analysis was built with stay in the archive (read-only).
- Rerun (`final_b_2`): V04, V07, M08, M52 on the downloaded workbooks; every exit 0, their four
  outputs byte-identical to the reference.

### 3. CollecTRI: the MYC rows committed (`a6e4756`)

- `data/collectri_human/collectri_human_omnipath_myc.tsv`: the header and the 891 rows whose
  `source_genesymbol` is MYC, cut with awk from the table in `data/external/` (64,723 rows; no
  quotes, no CR, 13 fields on every line; its last line, ZEB2, has no newline, so every MYC
  line keeps its own), 279,980 bytes, SHA-256 `c188497e…d475`.
- Checked by another route (`output/scratch_final_b/item3/check_subset.R`): the file equals,
  byte for byte, the header and the MYC lines of the table read as raw bytes in R, in their
  order; V04's read (`read.delim(gzfile())`, then the filter) gives an `identical()` data frame
  and the same 886 targets; X02's (`readr::read_tsv()`, then its network) an `identical()`
  network of 886 edges (810 stimulating); all 13 columns equal, with the same types.
- `PATH_COLLECTRI` in `R/helpers/v00` and `x00` points at it; V04 is unchanged (`gzfile()`
  reads a plain file as it is). The table leaves `data/fetch_external.R` (its row, and the
  OmniPath branch, pin and `.gz` acceptance that served only it), `data/checksums.txt` and the
  workflow, whose `reproduce-inputs` step goes: every open download is now fetched.
  `data/README.md`, section 2: source, the twelve components and their licences, the
  subset's licence (composite), "Inclusion confirmed by the CollecTRI principal investigators
  on 24 November 2026."
- Rerun (`final_b_3`) with the table unreadable (`chmod 000`): V04 and X02, exit 0; their four
  outputs byte-identical to the reference.

### 4. The records' PENDING markers (`5e755d0`)

- `data/README.md`: the METABRIC checkpoint ships ("Confirmed by the METABRIC principal
  investigators on 24 November 2026."); the two count matrices under CC BY 4.0, and
  `coldata.csv`, the sample table of `FULL.DAT.csv`, with it; the reference MYC signature,
  Sullivan et al., *Oncogene* 41:4960–4970 (2022), its 67-gene signature; the library cited as
  `mammary_geneset_library` v1.0.1, DOI to be added; the cell-death lists credited to "Tang
  2024" are RCDdb, Wang et al., *Comput Struct Biotechnol J* 23:3211–3221 (2024). The MitoCarta
  and CollecTRI markers closed with items 2 and 3. No PENDING marker is left.
- The ten GMTs here (`data/genesets_from_library/`, the master GMT and the nine of
  `by_category/`) have the SHA-256 of those in the library's public `outputs/gmt/`, as does
  `provenance_table.csv` of `outputs/qc/`. The 17 human-side files (15 RCDdb lists, the
  Felsher signature, the MYC compendium) have the SHA-256 the library pins for its inputs in
  `data/raw/SHA256SUMS`.

### 5. The orthotopic count matrix: the 49 tumours analysed (`f19a03e`)

- The 49 are those M52 keeps (seven groups of seven: EV, BclxL, Pgc1a_BclxL, NTEV, NTPgc1a,
  KOEV, KOPgc1a); the 18 others (MYAZ, BoMY, FaMY, six each) are read by no script. No sample
  table ships with the matrix: M52 builds one from the column names.
- Cut as text with awk (51 of 69 columns, every value as written); checked field by field
  against the 67-tumour file in R. SHA-256 `c88ead43…` → `a27a849c…7aeb`; 16,395,950 →
  12,571,735 bytes.
- In scratch, two sandboxes (`output/scratch_final_b/item5/`), one on the cut and one, the
  control, on the 67-tumour file, each with the committed M52, M57, M58, fig3g_right,
  fig3h_right, fig3i and edfig5d, run one fresh `Rscript` per script with the repository's
  renv (`here()` checked to be the sandbox). In both, of the 11 files written, 9 byte-identical
  to the reference and the 2 PDFs identical but for their dates. Then the file replaced here
  and the seven rerun (`final_b_5`): the same.

### 6. The unread shortlist goes (`2a551e3`)

- `data/genesets_from_library/gray_chea_mito_tf_shortlist.csv`: nothing in `R/`, `scripts/`,
  `run_all.R`, `gate/`, the fetch script, the Dockerfile or the workflow names it, and the two
  scripts that list the library folder (M15, M20) list only `by_category/*_mouse.gmt` (found in
  6a.2 and left then, above). Removed with its line in `checksums.txt` (59 lines: 39 entry
  points, 1 checkpoint, 19 downloads). The run from empty below ran without it.

### 7. The lockfile, checked (`ef4cecb`)

- No snapshot, nothing installed. `renv::status()`: "No issues found -- the project is in a
  consistent state." (174 packages locked, 174 in the project library). No r-universe field:
  no `Remote*` or `Config/pak/*` field, every `Repository` CRAN or Bioconductor 3.23; the word
  occurs only in six packages' own `URL` fields.
- `gate/check_lockfile.R` fails on a `Remote*` or `Config/pak/*` field or any other field naming
  r-universe (`URL` and `BugReports` aside). On `renv.lock` it passes; on the lockfiles before
  `6865249` and `b300e98` it fails (25 fields in 7 packages; 35 in 8). `README.md`,
  "Environment", says why.

### 8. The whole pipeline from empty

On `ef4cecb`, the code of items 1 to 7, as a fresh clone runs it
(`output/scratch_final_b/item8/run_all.log`, 2026-11-27 01:38:22 to 01:54:04, 15 min 42 s): the
tree clean, no file under `R/`, `scripts/`, `run_all.R`, `data/` or `gate/` differing from the
commit or newer than the start; `output/derived/`, `output/panels/` and `source_data/*.csv`
deleted, then plain `Rscript run_all.R`, with the full CollecTRI table unreadable (`chmod 000`),
so that a script still reading it would have failed. The downloads verified (57 of 57 present;
the two METABRIC files absent); the checkpoint route, `e41` seeded and X41 skipped; the 43 `R/`
scripts and the 31 in `scripts/` exited 0; 34 of 34 source-data files and 29 of 29 panel PDFs;
exit 0. `source_data/` byte-identical to the committed files (`git status` clean).

Against `output/reference_final_a/`, by the gate scripts with the name map of item 1
(`output/scratch_final_b/item8/compare.sh`, `summary.R`, `final_b/`). `MYC_ARCHIVE` is a shim
laying the reference out as the archive is laid out (53 links, as in step 6a); run on the
reference itself, it gives 52 of 52 object pairs identical.

| check | compared | identical | differ | note |
|---|---|---|---|---|
| files under `output/derived/` | 82 | 82 | 0 | the same files, none more, none fewer |
| `gate/compare_objects.R` | 52 object pairs | 52 | 0 | |
| `gate/item3_compare.R` | 33 source-data files | 33, bytes | 0 | 5 read under the old names: fig4e ← fig4f, fig4f ← fig4g, fig4g ← fig4h, fig4h ← fig4i, fig4i ← fig4j |
| `source_data/supp_table4_coverage.csv` | 1 | 1, bytes | 0 | not in `item3_compare.R`'s table |
| `source_data/` against the committed files | 34 | 34 | 0 | `git status` clean |
| `gate/step5/compare_panels.R` | 29 panel PDFs | 29, bytes but for their dates | 0 | 5 under the old names |
| `gate/item4_images.R`, reference mode | 29 panel PDFs | 29, 0 pixels at 300 dpi, same size | 0 | 5 under the old names |
| `gate/step5/compare_subset.R` | 53 data files | 53 | 0 | |
| `gate/step5/compare_strict.R` | 53 data files | 53, bytes | 0 | |

By another route (`output/scratch_final_b/item8/independent.sh`: MD5 in the shell, the map
written there by hand): `output/derived/` 82 files, 53 byte-identical and its 29 PDFs identical
but for their dates; `output/panels/` 29, identical but for their dates; `source_data/` 34,
byte-identical; nothing unpaired. Nothing moved but names.

The run is frozen as `output/reference_final_b/` (gitignored): `derived/` 82 files, `panels/`
29, `source_data/` 34, every MD5 equal to the run's, with the commit (`FROZEN_FROM_COMMIT.txt`,
`ef4cecb`) and the run's log. Its Fig. 4 files carry the new names, so the gate scripts read it
without the map.

### 9. Statements made untrue, updated

No file this commit changes is read by the run.

- `README.md`: Provenance (the pass, and where the change of 2026-11-26 is recorded now that
  its section is not the last); the committed table (the orthotopic matrix holds the 49
  tumours analysed); the container paragraph (it ran the code before this pass). Items 1 to 7
  had already changed what they made untrue: the letters, the fetched and committed files,
  the counts, the citations, the lockfile line.
- `data/README.md`: the sources it was compiled from (the Broad's files and the library's
  public release, read on 2026-11-27); section 8, the MitoCarta check confirmed by the run from
  empty.
- `docs/panels.md` v5.1: the entry points (the orthotopic matrix, the CollecTRI edges) and how
  the library is cited.
- `docs/consolidation/METHODS_HANDOFF.md`, a living hand-off: the Fig. 4 letters of the
  manuscript (ten, and `fig4h.csv`), with a note that the records it points to use the old
  ones; the pass among its sources; the citations (library v1.0.1, Sullivan et al. 2022,
  RCDdb); the Felsher paper no longer "not recorded"; the data decisions closed; GEO's 49.
- `docs/consolidation/2026-11-17_methods_query.md`, a dated record: its answers and letters
  stand; a note at the top and three bracketed notes where an answer has changed (the matrix
  now 49 tumours; the "Tang 2024" sets are RCDdb; the Felsher paper recorded).
- Here: the opening paragraph names this section.
- Not changed: the dated reports and notes (`docs/gate*.md` and their tables and images, the
  inventory, the pipeline summary, the rulings, the sensitivity check, the prune and
  transplant notes, the step specifications and logs, the sections above), which keep the
  letters and the data of their dates.

### Found and left

- **Three committed inputs the library's public release does not redistribute.** The 15
  RCDdb lists, the Felsher integrative signature and the MYC compendium are committed here
  (`data/genesets_celldeath_human/tang_modalities/`, `genesets_from_library_human/`,
  `genesets_myc_human/`); `mammary_geneset_library` v1.0.1 keeps the same files out of its
  repository ("Not redistributed here"), its `data/raw/README.md` recording that RCDdb states no
  licence and that Sullivan et al. 2022 is not open access ("under exclusive licence to
  Springer Nature Limited"). `data/README.md` now gives their terms as the library records
  them. Whether they stay committed is the author's decision; not changed.
- `coldata.csv` is given the terms of `FULL.DAT.csv` (CC BY 4.0), as its sample table; the
  instruction named the two count matrices.
- `CLAUDE.md`, the project's instructions, still names `fig4ij.R` in its layout; outside the
  documents of item 9, left to the author.
- The workflow no longer reads the release `reproduce-inputs`; if it exists, it holds copies
  not for redistribution (the full CollecTRI table, the MitoCarta copies) and can go.
- The full CollecTRI table stays on the author's disk in `data/external/collectri_human/`, no
  longer listed or read (its permissions restored after the run); the archive keeps it, and
  the MitoCarta copies the analysis was built with (`8415a7d0…`, `da0c80f7…`).
- `gate/item4_images.R` sources `output/gate/raster_lib.R`, an untracked copy of
  `gate/raster_lib.R` (identical), which a fresh clone lacks; it was so before this pass.

## 2026-11-27: the final pass, part 2 — against the manuscript as submitted

Six items, each committed on its own: item 1 the one change to data and code; items 2 and 3
read-only checks against the manuscript snapshot (`2026-11-27_nat_metab_tab.md`) and the final
figures (`figures/final_2026-11-27/`), written up in `docs/2026-11-27_methods_check.md` and
`docs/gate_final.md`; item 4 the container (`docs/gate_container.md`); item 5 the records;
item 6 the close. Everything outside this repository was read only; scratch went under
`output/scratch_final/` (gitignored). Reference: `output/reference_final_b/`.

### 1. Ship only what is read (`3828aaf`)

The three committed inputs that the library's public release leaves out (part 1, "Found and
left"), traced to what reads them:

| input | read by | what is read | what a later script reads of it |
|---|---|---|---|
| RCDdb lists, `genesets_celldeath_human/tang_modalities/` (15 files) | `R/x02`, every file (`list.files`) | the `gene` column; the 12 lists of 15 genes or more scored by GSVA in TCGA-BRCA and SCAN-B (`TANG_*`); NETotic cell death, oxeiptosis and parthanatos (8, 10, 10 genes) read and not scored | nothing |
| Felsher integrative signature, `genesets_from_library_human/felsher_integrative_signature.csv` (67 rows) | `R/v04` | the `Symbol` column of all 67 rows; the other five columns are not read | everything: the reference MYC score `M_a` (61 genes once MitoCarta-stripped), through `g1_overlap_audit.rds` into v06, v07, v13, v16, x02, x41 and the Fig. 4 and ED Fig. 6 chains |
| MYC compendium, `genesets_myc_human/myc_signature_genesets.gmx` (16 signatures) | `R/x02`, every column | all 16, each in four variants (full; MitoCarta-, proliferation- and both-stripped), scored by GSVA in both cohorts | `MYC_UP.V1_UP__MITOSTRIP` only: `R/x47`'s comparator `clean`, then x48 and x49 (ED6a, ED6c) |

Of x02's three outputs (`scanb_scores.rds`, `new_set_scores.rds`, `set_definitions.rds`), x34
reads the `FELSHER__MITOSTRIP` row, x39 the covariate sets, x41 the `FELSHER__MITOSTRIP` set and
the arm and covariate sets, x47 the rows `MYC_UP.V1_UP__MITOSTRIP`, `FELSHER__MITOSTRIP` and
`HALLMARK_MYC_TARGETS_V1__MITOSTRIP`, x49 the column names; no script under `R/` or
`scripts/` reads any other row.

- `myc_signature_genesets.gmx` cut to its 14th column, `MYC_UP.V1_UP`: the header, the
  description cell (`NA`) and the 198 genes, its first 200 rows as written (awk), the 40 empty
  cells below them dropped; 200 lines, 1,323 bytes, SHA-256 `4148ebd4…848c` (was 16 columns,
  240 lines, `2eee59bd…bcf5`). x02 reads it as before (`read.delim`, the description row
  dropped, one list per column).
- `tang_modalities/` removed (15 files). `cell_death_genes_consolidated.csv` stays: the
  authors' own list, outside the item (below).
- `R/x02_score_cohorts.R`: the block that read the lists (`tang_files`, `tang_sets`, `tang_n`,
  `tang_tab`; 11 lines) goes, and `death_sets` is the scored consolidated sets alone (one line).
  `R/helpers/x00_setup_packages.R`: `DIR_TANG` and `MIN_GSVA_N`, which only that block used, go.
- `data/checksums.txt`: the 15 lines go and the compendium is re-pinned; 44 lines (24 entry
  points, 1 checkpoint, 19 downloads), every tracked entry point listed and none more.
  `data/README.md`: the counts; section 2's two rows (the compendium now its one signature,
  with its source and the cut; the cell-death row the consolidated list, the removal recorded),
  the Felsher row's column read; section 7's catalogue; section 9's citations (RCDdb out,
  Bild et al. 2006 for `MYC_UP.V1_UP`). `README.md`: the committed entry points, the library
  paragraph and the citations likewise.
- The Felsher signature is unchanged, as the instruction asked.

Checked before the commit, in two sandboxes holding x02 and its inputs, those of
`output/reference_final_b/derived/` linked read-only (`output/scratch_final/item1/`): with
the committed code and data, x02's three outputs are byte-identical to the reference's; with
the change, every element they keep is `identical()` to the reference's (18 of the 90 score
rows in each cohort, 12 of the 72 set definitions, every other element whole), and the
elements gone are exactly those of the cut sets (in each cohort the 60 rows of the 15
signatures in their four variants and the 12 RCDdb rows; the 60 definitions). The risk was
x02's symbol map, which resolves a gene's candidates against the union of every set it
scores, so that dropping sets could have resolved a kept gene differently; it did not. GSVA is
run with two pin sets covering every row of the matrix, so a set's score does not depend on the
others scored with it.

### The whole pipeline from empty

On `3828aaf` (`output/scratch_final/item1/run_all.log`, 2026-11-27 02:26:11 to 02:41:43, 15 min
32 s): the tree clean, no file under `R/`, `scripts/`, `run_all.R` or `data/` newer than the
start; `output/derived/`, `output/panels/` and `source_data/*.csv` deleted, then plain
`Rscript run_all.R`. The downloads verified (42 of 44 listed files present: the two METABRIC
files absent); the checkpoint route; every script exited 0; 34 of 34 source-data files and 29
of 29 panel PDFs; exit 0. `source_data/` byte-identical to the committed files (`git status`
clean).

Against `output/reference_final_b/` (`output/scratch_final/item1/compare.sh`, `summary.R`,
`cmp/`):

| check | compared | identical | differ | note |
|---|---|---|---|---|
| every file under `output/derived/`, MD5 (PDFs with their dates removed) | 82 | 79 | 3 | x02's three outputs, below |
| x02's three outputs, element by element (`compare_x02.R`) | 3 | 3 in every element kept | 0 | the elements gone are exactly the cut sets' (72 score rows in each cohort, 60 definitions) |
| every panel PDF | 29 | 29, but for their dates | 0 | |
| every source-data file | 34 | 34, bytes | 0 | |
| `source_data/` against the committed files | 34 | 34 | 0 | `git status` clean |
| `gate/item3_compare.R`, reference mode | 33 source-data files | 33 | 0 | |
| `gate/step5/compare_panels.R` | 29 panel PDFs | 29, bytes but for their dates | 0 | |
| `gate/item4_images.R`, reference mode | 29 panel PDFs | 29, 0 pixels at 300 dpi | 0 | |
| `gate/step5/compare_subset.R` | 53 data files | 50 | 3 | x02's three: its walk does not trim the rows of a matrix |
| `gate/step5/compare_strict.R` | 53 data files | 50, bytes | 3 | x02's three |

Nothing moved but the scores and definitions of the sets cut, which no script reads. The run is
frozen as `output/reference_final/` (gitignored): `derived/` 82 files, `panels/` 29,
`source_data/` 34, every MD5 equal to the run's, with the commit (`FROZEN_FROM_COMMIT.txt`,
`3828aaf`) and the run's log. It is the reference for the rest of this pass.

### Found and left (item 1)

- `R/x02` still scores six sets from `cell_death_genes_consolidated.csv` (the authors' list) and
  the full, proliferation-stripped and both-stripped variants of the four MYC sets it keeps; no
  later script reads those scores. Outside the item, which named the three third-party inputs.
- `R/v04` reads the Felsher file's `Symbol` column only; the file keeps its other five columns
  (P values, median Pearson, the number of mouse experiments) as the library holds it.

### 2. The Methods, checked (`10ea7d4`)

Read only; no code or data changed. `docs/2026-11-27_methods_check.md`: the 102 sentences of the
computational Methods, the computational sentences of Statistics and reproducibility and of
Data and code availability, and the 11 rows and notes of Supplementary Table 4, each against
the code with file and line: 88 sentences and all 11 rows match, 6 sentences differ, 8 are not
checkable from the repository (the processing upstream of the counts, the selection rule of the
six-gene signature, two readings). With two legend points, eight differences are worded for the
manuscript there. The items the author asked for (b to j) follow; the new findings: the BioMart
table holds only genes with a one-to-one or one-to-many human orthologue, so 4,400 of the 18,523
MEC genes tested have no symbol and drop out of the MEC mitoPPS, set scores and fgsea, among them
three OXPHOS subunits; Fig. 1e's labels give the expression measure's gene counts, not the
mitoPPS's (five of eleven rows); ED6d's medians are taken over every tumour scored; the archive
records GSVA 2.6.2 and Apple's Accelerate BLAS for the validation runs. Scratch:
`output/scratch_final/item2/`.

### 3. The final gate (`20ce1d0`)

`docs/gate_final.md`, its tables in `docs/gate_final/`, its scripts in `gate/final/` (run from
`output/scratch_final/item3/`): the 33 panels of `output/reference_final/` against the
manuscript as submitted, at four levels. 31 exact. ED1c and 4h are not the shipped version in
the final figure files (`NM_Extended_Data_Fig1.pdf` is byte-identical to the file of 16 October;
`NM_Fig4.pdf` of 23 November predates the harmonisation of 26 November); the text quotes 4h's
pooled interval as 1.56–2.39 (the code: 2.38). The other four replaced panels (1f, 1i, 3i left,
ED6a) are the shipped versions. The crops of the figures stay in scratch.

### 4. The container

`docs/gate_container.md`, the run of 2026-11-27; logs `docs/consolidation/step6b_container_build.log`
and `step6b_container_run.log`. Built with `docker build --no-cache` from a `git archive` export of
`87122b3` (the code and data of `3828aaf`) on the base image of 2026-11-18 (the tag resolves to
the same digest), image `sha256:093cd62c…e22c1`; `renv::restore()` built 167 packages from source,
`renv::status()` consistent. Run from empty, `output/` and `source_data/` mounted empty: exit 0 in
21 minutes, 34 of 34 source-data files and 29 of 29 panels. Against the committed `source_data/`
5 files byte-identical and 29 within 1e-8 (largest difference 1.8e-9); the panels pixel-identical
to the author's, and their bytes but for the dates. Scratch: `output/scratch_final/item4/`.

### 5. Records

- `README.md`: Reproducibility rewritten to `docs/gate_final.md` and the container run of this
  pass. The statements that 1f, 1i and 3i left deviate are gone; the one for ED1c stays, with
  4h's, because the final figure files carry their earlier versions (item 3); they go when the two
  are re-exported. The container paragraph, the provenance (part 2), the archived environment
  (`docs/2026-11-27_methods_check.md`, h), the ortholog table's coverage, and "Code
  availability" at version 1.0.0.
- `CITATION.cff`: version 1.0.0; the Zenodo DOI the only placeholder (no release date: nothing
  is tagged). In the README the placeholders are the two DOIs, this repository's and the
  library's.
- `CLAUDE.md`: `fig4ij.R` → `fig4hi.R`, at the author's request.
- `docs/panels.md` v5.2: the letters checked against the manuscript; where its manuscript
  actions stand.
- `docs/consolidation/step6b.log`.
- The length-offset sensitivity note of 26 November is not under `output/`: no file there
  has "offset" or "length" in its name or (outside package sources and the derived outputs) in
  its text; the one sensitivity note of that date there is the symbol-matching one, identical to
  `docs/sensitivity/2026-11-26_symbol_matching/2026-11-26_symbol_matching_sensitivity.md`.
  Nothing filed.

