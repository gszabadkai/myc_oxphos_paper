# Step 3 — build (v1, 2026-11-14)

Companion to `CONSOLIDATION_myc_v4.md` (v4.9) and `docs/panels.md` (v4). Step 2
must be closed: the pipeline summary and the three inventory notes committed, the
manifest at v4, `step2.log` written.

One session builds the whole repository, from the pipeline summary and not from
the source repos browsed afresh. It transplants the 48 analysis scripts and the
panel scripts unchanged except for paths, puts the entry points and checkpoints in
`data/`, writes `run_all.R`, initialises `renv`, and smoke-tests each stage. You
then verify from a fresh clone. The gate (step 4) and the cut to the standard
(step 5) come after; nothing in this step changes a line of analysis.

---

## The discipline: transplant, not rewrite

Every script is copied byte for byte from `$WS/src/<repo>` at its tag, then
edited only in these ways:

1. **Paths.** Every path becomes `here::here(...)` or a value from `config.R`.
   No absolute path survives; `/Users/gs`, `~/code` and `myc_consolidation` must
   not appear anywhere in `R/`, `scripts/` or `run_all.R`.
2. **Cross-repository reads.** A read of `data/from_validation/<x>.rds`, of
   `data/from_validation_g2/`, or of an absolute path into the validation
   working copy becomes a read of `output/derived/<x>.rds`, the file the
   transplanted producer writes. One source per object; `run_all.R` seeds
   `output/derived/` from `data/checkpoints/` when a producing stage is skipped.
3. **Helpers.** `source()` calls point at `R/helpers/`.
4. **Outputs.** Written under `output/derived/`, file names unchanged. Panel
   scripts write `output/panels/<panel>.pdf` and, after the plotting data is
   final, `source_data/<panel>.csv`; those two lines are the only additions.
5. **Nothing else.** No logic, no reseeding, no reordering, no renaming of
   objects, no comment edits, no deletion of exploratory branches. The seeds stay
   exactly where they are: the gate needs the original random sequence.
   Reseeding before each draw and the cut to the standard are step 5.

Every edit is recorded in `docs/build/transplant_notes.md`: script, source path and
commit, new path, and each changed line as old → new. A script with no edit says
so.

---

## Target layout

```
myc_oxphos_paper/
├── R/                   analysis scripts, run order in the prefix:
│   ├── helpers/           reconcile_gene_symbols.R, gene_matrix.R, mitopps.R, _style.R
│   ├── v01_fetch_tcga_expression.R … v16_fetch_scanb.R      (validation, 13)
│   ├── x01_load_and_assert.R … x49_signature_and_fig4g.R    (exploratory, 13)
│   └── m01_load_data.R … m58_orthotopic_tf_activity.R       (mouse, 22; A02–A04 as m02a_, m03a_, m04a_)
├── scripts/             one panel script per panel, named for the panel
│   └── fig1b_ii.R, fig1d.R, …, edfig6d.R   (a source script that drew two panels keeps one file, fig4ij.R, edfig6ab.R, fig3i.R)
├── data/
│   ├── README.md          from docs/2026-11-11_human_datasets_sources.md plus the mouse sources
│   ├── checksums.txt      cut from docs/consolidation/entry_points_sha256.txt: the shipped entry points
│   ├── external/          downloads, gitignored; fetched by data/fetch_external.R, verified against checksums.txt
│   ├── checkpoints/       the shipped saved objects, with their hashes from checkpoints_sha256.txt
│   └── <entry points>     count matrices, coldata, GMTs (v1.0), ortholog table, Hallmark GMT, clinical TSVs, G2 result, CollecTRI if licensed
├── output/              gitignored
│   ├── derived/           what R/ writes, file names as in the source repos
│   └── panels/            what scripts/ writes
├── source_data/         committed; one CSV per code panel
├── config.R             data, external, checkpoint and output directories via here::here()
├── run_all.R            fetch or verify → seed from checkpoints → R/ in order → scripts/
├── renv.lock
├── README.md            skeleton: provenance statement, how to run, both routes
├── CLAUDE.md
└── docs/build/          transplant_notes.md, script_map.csv
```

What ships and what does not, from plan v4.8 decisions:

- **Entry points, committed:** `FULL.DAT.csv` and `coldata.csv`;
  `salmon.merged.gene_counts.tsv`; the `genesets_from_library/` GMTs and
  `provenance_table.csv` at `v1.0`; `myc_signature_genesets.gmx` and
  `felsher_integrative_signature.csv`; the ortholog table cached 2026-02-07
  (release unrecorded, say so); a Hallmark GMT written once from the installed
  `msigdbr` with its version and MSigDB release in `data/README.md`; the three
  TCGA clinical TSVs; `g2_cnv_cooccurrence.rds`; the CollecTRI file if its
  licence allows, otherwise a download with its hash.
- **Checkpoints, committed (`data/checkpoints/`):** `e41_metabric_ladder.rds`
  (required: its source is controlled access); `tcga_brca_covariates.rds`,
  `tcga_brca_mito_scores.rds`, `tcga_brca_myc_scores.rds`,
  `tcga_brca_genomics.rds`, `tcga_brca_priming.rds`, `block_c_models.rds`,
  `state_definition.rds`, `g1_overlap_audit.rds`, `h4_outcome_models.rds`,
  `scanb_pheno.rds` (small; let a reader verify intermediate values and run 4h
  and the outcome panels without the downloads).
- **Downloads, not committed (`data/external/`):** the Xena STAR counts, the
  PanCanAtlas files, ISAR GISTIC, the GSE202203 and neoadjuvant series, the
  MitoCarta workbooks (mouse and human), and `METABRIC_DATA.RData`, which only
  a reader with access will have. `data/fetch_external.R` downloads the open
  ones and verifies every file against `checksums.txt`.
- **Regenerated, never committed:** the VST and linear matrices and the
  neoadjuvant cohort object (76 to 228 MB each); V01, V12 and V16 rebuild them.
- Nothing over 50 MB is committed. The session lists anything that would be,
  and stops.

`run_all.R` has two routes, chosen by what is present: the full route runs every
stage from the downloads; where `METABRIC_DATA.RData` is absent it skips X41 and
seeds `output/derived/e41_metabric_ladder.rds` from the checkpoint. Both routes
end at the same 33 `source_data/` files and 28 panels.

---

## Before running

1. Step 2 closed and pushed. `panels.md` at v4.
2. The build session will copy the external downloads from the archive into
   `data/external/` (same bytes, same hashes) so that nothing is downloaded
   during the build. That read of the archive is allowed; the fetch script is
   exercised once in step 6 from a clean machine.
3. Disk: the repo will hold about 3 GB under `data/external/` and `output/`
   while building; both are gitignored.
4. R and the packages the source repos use are installed system-wide, as they
   were for the original analysis. `renv::init()` will link them into a project
   library and record them.

- [ ] Step 2 closed
- [ ] Disk space checked

---

## Launch

```zsh
cd ~/code/myc_oxphos_paper && claude --model opus --add-dir ~/work/myc_consolidation
```

Never `--resume` into this workspace. Plan mode for the first part of the prompt
(the script map), then execution.

---

## The prompt

```
Run and report:
  pwd
  git status --short --branch
  git log --oneline -3
  ls ~/work/myc_consolidation
  touch ~/work/myc_consolidation/src/.probe 2>&1 | head -1

Expected: cwd is ~/code/myc_oxphos_paper, on main, clean tree; the workspace
holds src, archive, figures, manuscript, manifests and step1.log; the touch is
refused. STOP and report if the tree is not clean, if cwd is anything else, or
if the touch succeeds.

## Read before starting

docs/consolidation/STEP3_RUN.md, in full: it is the specification of this
session, and its "discipline" section is binding.
docs/2026-11-13_pipeline_summary.md: section 1 lists the 48 analysis scripts to
transplant with their run order, section 2 the panel scripts, sections 3 and 4
what ships.
docs/panels.md v4: the 33 code panels and their scripts.
docs/consolidation/CONSOLIDATION_myc_v4.md, decisions 6 to 11 and step 3.
docs/consolidation/entry_points_sha256.txt and checkpoints_sha256.txt.

Sources, read-only:
  ~/work/myc_consolidation/src/        the four repos at their tags: copy code from here
  ~/work/myc_consolidation/archive/    data, outputs, results: copy entry points,
                                       checkpoints and external downloads from here
The working copies under ~/code/ other than this repository are out of scope.
manifests/archive_symlinks.txt lists symlinks in the archive; do not follow them.

## Part 1 — the script map (plan mode; report, then wait)

From the summary's section 1 and 2, write docs/build/script_map.csv with one row
per script: step id (M, A, X, V, or the panel), source repo, source path at the
tag, new path, run order, the panels resting on it. Run order: validation V01 to
V16 in numeric order, then exploratory X01 to X49, then mouse M01, M03, A02,
A03, A04, M08, M15, M20, M21, M32, M37, M40, M42, M43, M44, M48, M52, M54, M55,
M56, M57, M58, then the panel scripts. Where a chain in the inventory notes
contradicts numeric order, the chain wins; say where.

List every input file each script reads that is not produced by another script
in the map, and classify it: entry point (commits), checkpoint (commits under
data/checkpoints/), external download (data/external/), or helper. Compare the
list with the summary's section 3. Report the map and the input list, and STOP
for my confirmation before writing anything else.

## Part 2 — build, in this order, committing after each numbered item

1. Scaffold: the target layout from STEP3_RUN.md; config.R; .gitignore for
   output/, data/external/, renv/library and the R session files; CLAUDE.md
   updated with the layout.
2. Data: copy the entry points and checkpoints from the archive to their
   places; write data/checksums.txt (the shipped entry points' lines from
   entry_points_sha256.txt, paths rewritten to the new layout) and verify
   with shasum -a 256 -c; copy the external downloads from the archive into
   data/external/ and verify them the same way; write the Hallmark GMT from the
   installed msigdbr, recording its version and the MSigDB release in
   data/README.md; write data/README.md from
   docs/2026-11-11_human_datasets_sources.md plus the mouse sources, with the
   4f score corrected to the Felsher reference score; write
   data/fetch_external.R (downloads the open files by the URLs in the sources
   note, verifies against checksums.txt, never run in this session). Before
   committing, list every file over 50 MB that would be committed; if any,
   STOP.
3. Helpers into R/helpers/, unchanged.
4. Validation scripts V01 to V16, transplanted under the discipline, then run
   each once in order with Rscript and confirm it writes its outputs under
   output/derived/. X41 is transplanted but not run (METABRIC); seed its output
   from the checkpoint and say so.
5. Exploratory scripts X01 to X49, the same way.
6. Mouse scripts, the same way.
7. Panel scripts: one per panel named for the panel (one file where the source
   drew two panels), transplanted with the two additions: the panel PDF to
   output/panels/ and the plotting data to source_data/<panel>.csv. For the five
   Prism-drawn panels the script writes the values table as source_data and no
   PDF unless the source script drew one. Run each; confirm 33 CSVs and 28
   PDFs.
8. run_all.R: fetch_external.R or verify; seed output/derived/ from
   data/checkpoints/ for skipped stages; R/ in map order; scripts/; a final
   check that every expected output exists. Do not run the whole of it here;
   the author runs it from a fresh clone.
9. renv::init() then renv::snapshot(); confirm renv.lock lists DESeq2, fgsea,
   IHW, GSVA, msigdbr, org.Mm.eg.db with versions.
10. README.md skeleton: title; the provenance statement (the four lines of
    manifests/source_commits.txt as "code derived from ... at commit ..."); how
    to run, both routes; what is committed, downloaded, regenerated; the
    asymmetry between the mouse and human sides stated plainly; placeholders for
    the gate's deviations and the reproducibility statement.
11. docs/build/transplant_notes.md complete; final commit.

## Hard stops

Do NOT change any line of a transplanted script except as the discipline allows.
Do NOT reseed, reorder, rename objects, or delete anything from a script.
Do NOT write outside ~/code/myc_oxphos_paper.
Do NOT read ~/code/myc_mouse, ~/code/myc_human_exploratory,
  ~/code/myc_human_validation or ~/code/mammary_geneset_library.
Do NOT download anything; external files come from the archive.
Do NOT commit output/, data/external/, or any file over 50 MB.
Do NOT run data/fetch_external.R, X41, or run_all.R end to end.
Where a script will not run after the allowed edits, record the error in the
transplant notes, leave the script as transplanted, and continue; do not fix
it by changing logic.

## Final report

The number of scripts transplanted per repo and the number that ran; the
scripts that did not run, with the error; the files committed under data/ with
sizes; the count of source_data CSVs and panel PDFs; renv.lock's versions of
DESeq2, fgsea, IHW, GSVA, msigdbr, org.Mm.eg.db; the number of edits in the
transplant notes. Nothing else.
```

---

## Verify, from a fresh clone (the done-when)

```zsh
git clone https://github.com/gszabadkai/myc_oxphos_paper.git /tmp/myc_clone
cd /tmp/myc_clone
grep -rn '/Users/gs\|~/code\|myc_consolidation' R scripts run_all.R config.R   # must print nothing
mkdir -p data/external
cp -p ~/code/myc_oxphos_paper/data/external/* data/external/                  # the downloads, same hashes
cp -p ~/work/myc_consolidation/archive/myc_human_exploratory/data/menegollo_biclusters/METABRIC_DATA.RData data/external/
Rscript -e 'renv::restore()'
Rscript run_all.R 2>&1 | tee run_all.log
ls source_data | wc -l     # 33
ls output/panels | wc -l   # 28
```

- [ ] No absolute path in the code
- [ ] `renv::restore()` completes
- [ ] `run_all.R` completes; 33 CSVs, 28 PDFs
- [ ] `run_all.log` copied to `docs/consolidation/step3_run_all.log`, committed

If a stage fails here but ran in the session, the difference is the environment
or the order; the log says which script. Fix only paths or order, and record it.

---

## Record

```
Step 3 — build, <dates>
Scripts transplanted:   48 analysis (13 V, 13 X, 22 M), N panel scripts; N ran, N did not: <list>
Data committed:         <files, sizes>; external N files verified; checkpoints N
Outputs:                33 source_data CSVs, 28 panel PDFs from a fresh clone
renv.lock:              DESeq2 x, fgsea x, IHW x, GSVA x, msigdbr x, org.Mm.eg.db x
Transplant notes:       N edits in N scripts
Commits:                <list>
```

Save as `docs/consolidation/step3.log`, commit, push. Step 4, the gate, is planned
against `docs/consolidation/checkpoints_sha256.txt`, the archived exports and the
Prism sheets.
