# Consolidation runbook — MYC–OXPHOS paper (v4.12, 2026-11-17)

v4.12: step 5 closed and its outcome recorded; step 6 split into 6a, done now
with the repository private, and 6b, the closing routine at the final
manuscript; STEP6_RUN.md added.

v4.11: step 4 closed and its outcome recorded; the E49 decision; STEP5_RUN.md
added, four phases against a frozen step-4 reference.

v4.9: step 2 closed; STEP3_RUN.md added, one build session; the transplant
discipline and the two run routes written into step 3; seeds stay as they are
until step 5. v4.10: step 3 closed; its outcome recorded (the E49 guard, the
determinism check, the toolchain, CollecTRI); STEP4_RUN.md added.

v4.8: step 2 done. 33 resolved, 0 ambiguous, 0 not found; 48 analysis
scripts; five Prism-drawn panels. The entry-point and checkpoint decisions
the summary raised are recorded under step 3; the open items are closed.

v4.6: the manuscript is read from a dated snapshot of the Nat Metab tab in
the workspace, not through a connector; the reconciliation of the manifest
against the legends is done (no differences). v4.7: a section on changes to
the manuscript after the freeze.

v4.4: seed findings from the step 1 fenced session written into decision 6;
the resampled-panel list corrected. v4.5: METABRIC terms confirmed and the
Synapse source `syn1757063` confirmed against the Menegollo Methods, so the
METABRIC checkpoints may ship; private remote now, publication route decided
at step 6.

v4.1: Extended Data Fig. 5 is final (panels.md v3); 33 code panels; values
quoted in legends join the gate. v4.2: STEP2_RUN.md added, two prompts; the
inventory fills the manifest's `script` column for resolved rows. v4.3: the
human datasets audit of 2026-11-11 is the human-sources record; archive
symlinks are listed; step 2 verifies the local raw files against the hashes
the repo READMEs pinned.

Supersedes v3. Rebuilt around the recovered panel manifest, `docs/panels.md`
(seed file of 2026-11-08), which fixes the scope, the code standard, the
`data/` policy, the run order and the design of the inventory session. This
plan takes those as given and adds what the manifest does not cover: the
workspace, the fence, the gate, and the route from the source repos to the
standard.

**Purpose.** Build `myc_oxphos_paper` as the public repository holding only what
reproduces the paper's computational panels, provably.

**Principle.** Do not decide what is used by reading the code. Work backwards
from the panels, and let a clean re-run be the proof.

---

## The documents

| file | role |
|---|---|
| `docs/panels.md` | the panel manifest: scope, code standard, `data/` policy, run order, inventory design; 33 code panels |
| `docs/consolidation/CONSOLIDATION_myc_v4.md` | this plan |
| `docs/consolidation/step1_freeze.zsh` | executes step 1, three phases, idempotent |
| `docs/consolidation/STEP1_RUN.md` | operator procedure for step 1 |
| `docs/consolidation/step1.log` | record of the step 1 run, copied in afterwards |
| `docs/consolidation/2026-11-13_seed_audit_report.md` | the fenced session's seed reading: per-panel resampling, seeds, parallelism; the evidence behind decision 6 |
| `docs/consolidation/STEP2_RUN.md` | operator procedure for step 2: a reconciliation prompt, then the inventory prompt |
| `docs/consolidation/STEP3_RUN.md` | operator procedure for step 3: one build session, the transplant discipline, the target layout, verification from a fresh clone |
| `docs/consolidation/step2.log`, `entry_points_sha256.txt`, `checkpoints_sha256.txt`, `readme_hash_check.txt`, `METHODS_HANDOFF.md` | step 2 record: run log, input hashes, recorded-hash check, the Methods hand-off |
| `docs/build/script_map.csv`, `docs/build/transplant_notes.md`, `docs/build/decisions.md` | step 3: which script went where, every edit made in transplanting it, the decisions taken after the map |
| `docs/consolidation/step3.log`, `step3_run_all.log` | step 3 record: the build, the fresh-clone run, the determinism check |
| `docs/consolidation/STEP4_RUN.md` | operator procedure for step 4: the gate at four levels, the E49 question first |
| `docs/gate.md`, `docs/gate/*.csv`, `docs/gate/images/`, `gate/*.R` | step 4: the comparison results per panel and the scripts that made them, reused by step 5 |
| `docs/consolidation/step4.log` | step 4 record and decisions |
| `docs/consolidation/STEP5_RUN.md`, `docs/build/prune_notes.md`, `docs/gate_step5.md`, `docs/consolidation/step5.log` | step 5: the procedure, every cut with its comparison, the gate after the cuts, the record |
| `docs/consolidation/STEP6_RUN.md`, `docs/build/tidy_notes.md`, `docs/gate_step6.md`, `docs/gate_final.md` | step 6: the procedure in two parts, the seven alterations with their checks, the gate after them, the final gate |
| `docs/2026-11-11_human_datasets_sources.md` | the human datasets audit: sources, releases, retrieval dates, pinned checksums, sample numbers, the scripts and panels that read each; the human-sources record and the basis of `data/README.md` |
| `docs/inventory/<date>_<repo>_inventory.md` | step 2: the per-panel records, one file per source repo |
| `docs/<date>_pipeline_summary.md` | step 2: the build plan, as the manifest specifies |
| `docs/gate.md` | step 4: comparison results per panel |

Each later step gets a `STEPn_RUN.md` beside `STEP1_RUN.md` when it is
planned. Nothing in `docs/consolidation/` is run by Claude Code; the author
runs the scripts from a terminal.

---

## Decisions

Where the manifest already decides a point, this list refers to it rather than
restating it.

1. **The manifest is the scope.** Only `code` rows of `docs/panels.md` enter
   the repository; a panel not listed does not enter, whatever exists for it
   in the source repos. No grep defines scope. The manifest was built from the
   legends of 2026-11-08; the legends were revised on 2026-11-09, so step 2
   opens by reconciling the manifest against the current legends and
   recording the revision date.

2. **Three layers of code** (manifest, "Scope"): raw reads to counts stays out
   and is cited in Methods; counts to derived quantities and derived
   quantities to panel come in.

3. **Three panel classes.** The manifest's `bench` rows are outside the code.
   Its `code` rows split by how the panel was drawn, which the inventory
   records in a `drawn` field: *R-drawn* panels have a figure export in the
   archive; *Prism-drawn* panels (Fig. 3i left is one; the per-tumour
   RNA-seq dot plots of Fig. 3g to 3i are candidates) have a values table
   handed to Prism and no image to compare. The gate differs by class
   (step 4).

4. **Three read-only trees, copied once.** Clones at the tags hold the code;
   the gitignored `data/`, `outputs/` and `results/` of the three analysis
   repos hold the inputs, the saved objects and the intermediates, and are
   archived from the working copies once, with timestamps. After step 1 no
   session reads or writes the working copies. This supersedes the manifest's
   instruction to `chmod` the working copies during the inventory.

5. **The comparison target** is the archived saved object or export, or the
   Prism values, never the published composite, which was restyled in
   Illustrator after export. The published PDFs serve human checking and
   provenance matching; `NM_all_figs.prism` is kept beside them for the
   published values of every Prism-drawn panel.

6. **Equivalence, not identity, for resampled quantities.** A recorded seed is
   carried forward; exact agreement is then likely but not promised
   (`sample.kind`, R ≥ 3.6 on both sides, no parallel resampling). Without a
   recorded seed, one is set so that a reader re-running twice gets the same
   answer, and the README and Methods say the last digits differ. Tolerance:
   run the panel script three to five times with different seeds, 3 SD of the
   spread.

   What the seed reading of 2026-11-13 found. Resampled panels: Fig. 1f, 1i
   and 3i left (seeds set once at the top of scripts 54, 56, 43 and 52, so
   the panel's draws fall partway through one random sequence); 4g and ED6b
   (E47 and E48 reseed before every cell, `PROJECT_SEED + k`); ED5d
   (`set.seed(42)` before each fgsea call); ED1c (fgsea multilevel in
   script 20, no seed anywhere on its path, so its NES and P cannot be
   reproduced exactly; the legend's numbers come from the seeded script 21).
   Fig. 1h does not resample; its empirical P is a deterministic rank. No
   script calls mclapply, BiocParallel, future or foreach; fgsea's implicit
   BiocParallel use is worker-count-independent under a fixed seed in the
   installed 1.38.0; IHW seeds itself. The remaining code panels do not
   resample.

   Consequences. The top-of-script seeds make 1f, 1i and 3i left exact only
   when the whole script runs from the top in the original order, which the
   unpruned transplant can do once, at the gate, to show the transplant is
   faithful. The shipped scripts reseed immediately before each resampling
   call, as E47 and E48 already do, so that pruning and partial runs cannot
   shift the draws; those three panels and ED1c then agree within the
   tolerance, not to the last digit, and the README says so. The lockfile
   pins fgsea and IHW at the versions the reproduction uses.

7. **Checksums and sources.** Mouse FASTQs are hashed for the GEO deposit. The
   entry points and checkpoints the manifest names are hashed in step 2 from
   the archive; those are what a reader's `shasum -c` tests. Third-party
   cohorts: accession or portal, release, download date, access route, and a
   sha256 of the local copy. The audit of 2026-11-11 is that record for the
   human side; its checksums are the ones each repo README pinned, not
   recomputed, so step 2 verifies the local files against them. The METABRIC
   access terms were read on 2026-11-13: derived data may be public, so the
   METABRIC checkpoints can ship; the matrix itself stays referenced by its
   Synapse ID.

8. **`data/` policy** as the manifest has it: entry points commit, checkpoints
   ship only where the entry point cannot be obtained freely, large files go
   to Zenodo and never to Git LFS, the derived MitoCarta mapping ships in
   place of the workbook, the GMTs ship as files from the library at `v1.0`.

9. **Code standard and the route to it.** The end state is the manifest's
   "How the code is written": the minimum that produces the published
   quantity and then the panel, one opening line, no exploratory branches. The
   route is transplant, gate, prune: the required scripts move unchanged
   first (step 3) so that the gate (step 4) compares like with like; only then
   are they cut to the standard (step 5), with the gate vetting each cut.
   Rewriting before the gate would make a failure uninterpretable: drift or
   dead code.

10. **Layout and run order** as the manifest has it: `R/` holds the analysis
    scripts, run from `data/` and writing derived quantities to `output/`;
    `scripts/` holds one panel script per panel, reading `output/` where the
    analysis ran and `data/` where only a checkpoint exists. Additions: each
    panel script also writes `source_data/<panel>.csv`, the plotted data,
    which is the gate's numeric input and the journal's Source Data; a
    `run_all.R` runs both stages; `output/` is gitignored, `source_data/` is
    committed.

11. **Environment.** `renv` is initialised in the new repo only and never
    touches the system library. The lockfile records the reproduction
    environment, not the one the original analysis ran in; the README says
    so.

12. **Fence and sessions.** `chmod -R a-w` on the three trees blocks writes
    through the shell; `Edit` deny rules in `.claude/settings.local.json`,
    which Claude Code applies to every file-writing tool, block its own tools
    before a command runs. Every session starts fresh with `--add-dir $WS`,
    never `--resume`.

13. **The manuscript** is read from a dated snapshot of the Nat Metab tab,
    `$WS/manuscript/<date>_nat_metab_tab.md`, exported from the Doc and cut
    at the tab boundary, so the bound is enforced by the file and no session
    can reach the Doc. Every inventory note records the snapshot's revision
    date. The legends sit inline in the Main section, after each figure's
    link.

---

## The repos

| repo | tagged at | tag | code panels | note |
|---|---|---|---|---|
| myc_mouse | HEAD | `paper-final` | 24 | Fig. 1, ED1 to ED3, Fig. 3g to 3i, ED5d |
| myc_human_exploratory | HEAD | `paper-final` | 8 | Fig. 4f, 4g, 4i, 4j; ED6 |
| myc_human_validation | `d3ac60e` | `paper-final` | 1 | Fig. 4h, G2 objects; pinned explicitly, equals HEAD (checked 2026-11-09) |
| mammary_geneset_library | `v1.0` (`cbd8f16`) | `v1.0` | 0 | supplies the GMTs for ED1c, ED2b, ED2c; cited, no inventory session |

The new repo stays at `~/code/myc_oxphos_paper`; it has its own remote and
history, and the deny rules use home-relative paths.

---

## Workspace

Nothing may sit under Google Drive; `~/code` is not on the sync tree.

```
~/work/myc_consolidation/
├── src/        fresh clones at the tags                                   (read-only)
├── archive/    data/, outputs/, results/ of the three analysis repos      (read-only)
├── figures/    published figure PDFs and NM_all_figs.prism                (read-only)
├── manuscript/ dated snapshot of the Nat Metab tab                        (read-only)
├── manifests/  commit hashes, seed audit, archive listing, checksums,
│               human cohort sources                                       (read-only)
└── step1.log   record of the step 1 run

~/code/myc_oxphos_paper/   the only writable place; Claude Code's cwd
```

---

## Step 1 — Freeze and protect

Executed by `step1_freeze.zsh` in three phases (`tag`, `archive`, `fence`);
procedure in `STEP1_RUN.md`. Every checkbox is an assertion in the script.

Done when:

- the three analysis repos are clean, tagged and pushed, and
  `manifests/source_commits.txt` holds name, tag, commit and url for all four;
- the four clones in `src/` are verified against those hashes and locked;
- `manifests/seed_audit.txt` lists every `set.seed()` in the clones;
- `archive/` holds `data/`, `outputs/`, `results/` of the three analysis repos
  (about 7.4 GB) with timestamps, locked, listed in
  `manifests/archive_files.txt`; symlinks inside it, which point outside
  it, are listed in `manifests/archive_symlinks.txt` and never followed;
- `figures/` holds every published PDF and `NM_all_figs.prism`, locked and
  indexed in `manifests/published_figures.csv`;
- `manifests/human_data_sources.md` is the audit of 2026-11-11, `manifests/`
  is locked, FASTQ hashes present or deliberately deferred;
- `.claude/settings.local.json`, `.gitignore` and `CLAUDE.md` are committed,
  and the fence test refused all three probes;
- the seed-reading report for Fig. 1f, 1h, 1i, 3i left and ED6b is in hand;
- the log entry is complete and `step1.log` is committed under
  `docs/consolidation/`.

Log entry:

```
Date:
Source commits:          (four lines of manifests/source_commits.txt)
Seeds:                   N set.seed() calls; coverage of 1f / 1h / 1i / 3i left / ED6b; decision per decision 6
Archive:                 data + outputs + results, N GB, N files
Published figures:       N PDFs + Prism file, indexed
Human cohort sources:    complete, manifests locked
Fence tested:            src denied / working copies denied / touch denied
```

---

## Step 2 — Inventory

The session the manifest designs ("The inventory session"), run inside the
fence. Its product is the build plan.

**Before the session**

1. Reconcile `docs/panels.md` against the current legends. Done on
   2026-11-13 against the Doc revision of 10:59 UTC: no differences in
   panels, lettering, content or class; the date is in the manifest header.
   Repeat only if the Doc changes before the inventory runs.
2. Confirm every `code` panel has a published PDF in `$WS/figures`.

**Inputs.** `docs/panels.md`; `$WS/src` (code); `$WS/archive` (saved objects
and exports, with `manifests/archive_files.txt` as the index); `$WS/figures`;
the legends from `$WS/manuscript/2026-11-13_nat_metab_tab.md`; the
registries in the source repos
(`myc_mouse/figures/panels/PANELS.md`, the section 3 spec, the E51 to E57
rulings, the validation specificity proposal) and, for the human repos,
`docs/2026-11-11_human_datasets_sources.md`, which names the scripts that
read each dataset and the objects the exploratory repo reads from the
validation repo at run time, all as leads, not as authority.

**The session.** One session, the three repos in order: `myc_mouse`,
`myc_human_exploratory`, `myc_human_validation`. For every `code` row it walks
back from the panel: the script that draws it, its output file, the upstream
scripts in order, the files read at each step, the entry point, one factual
sentence per step, the visual match against the published panel, the status.
Added to the manifest's record: `drawn` (R or Prism) and, for Prism-drawn
panels, the values table and the Prism sheet. `output file` and `visual
match` settle provenance where several scripts could have drawn a panel; a
row stays ambiguous where candidates differ in a parameter rather than in
appearance. The session runs the manifest's checks on its own output and lists
failures without fixing them.

**Outputs.** `docs/inventory/<date>_<repo>_inventory.md`, one per repo; then
`docs/<date>_pipeline_summary.md` with the manifest's seven parts: analysis
scripts to transplant, panel scripts, entry points, checkpoints, ambiguous
rows, not found, shared objects. The session also fills the manifest's
`script` column for the rows it resolves and leaves `?` and ambiguous rows
untouched. All in one commit. Nothing in the summary is a recommendation.

**After the session.** The entry points and checkpoints the summary names are
hashed into `manifests/` (unlock, add, relock), and the raw human downloads
are verified against the hashes the repo READMEs pinned (`shasum -a 256 -c`).
The author resolves the ambiguous rows and the items under "To resolve before
copying".

**Done when.** All 33 code panels have a record; every
chain terminates at a declared entry point or checkpoint; the summary exists;
ambiguous rows are resolved or carried as open items into step 3; inputs
hashed.

---

## Step 3 — Build

From the pipeline summary, not from the source repos browsed afresh.

What the summary established (2026-11-13): 48 distinct analysis scripts (22
mouse, 13 exploratory, 13 validation) behind 33 panels; the human chains run
7 to 10 steps joined across the two repos and hand over at saved validation
objects; five panels are Prism-drawn (1b (ii), 3g right, 3h right *Cdkn2a*,
3i left, 3i right), one of them, 1b (ii), with no values table on disk, so
its panel script writes the first.

Decisions taken on the summary's entry points and checkpoints:

- Entry points that commit: the two mouse count matrices; the library GMTs
  at `v1.0`; the derived MitoCarta mapping; the cached ortholog table (release
  unrecorded, date recorded); a Hallmark GMT written once from `msigdbr`
  (version and release recorded) in place of run-time package data; the
  CollecTRI file if its licence allows, otherwise referenced by hash; the
  committed TCGA clinical TSVs; the small G2 result.
- Checkpoints that commit: the per-sample score and covariate tables and the
  frozen state constructor (validation `results/` objects of a few MB) and
  the METABRIC per-sample frame, so that the panel layer runs without the
  cohort downloads.
- Regenerated, not shipped: the VST and linear matrices of TCGA-BRCA and
  SCAN-B (76 to 228 MB each) and the neoadjuvant cohort object (180 MB); the
  fetch scripts V01, V12 and V16 rebuild them from the open downloads, and
  the README gives both routes.
- The absolute paths by which E34, E39, E40, E41 and E43 read the validation
  working copy become repo-relative reads of the shipped checkpoints.

- One session builds the whole repository (`STEP3_RUN.md`). The 48 analysis
  scripts are transplanted into `R/` under a discipline that allows four
  kinds of edit only: paths through `here::here()` and `config.R`,
  cross-repository reads redirected to `output/derived/`, helper sourcing,
  output locations; every edit recorded in `docs/build/transplant_notes.md`.
  Seeds stay where they are, because the gate needs the original random
  sequence; reseeding before each draw is step 5.
- One new panel script per code panel in `scripts/`, named for the panel,
  writing `output/panels/<panel>.pdf` for R-drawn panels and
  `source_data/<panel>.csv` for all.
- `data/`: entry points committed (mouse count matrix, GMTs, the derived
  MitoCarta mapping); checkpoints where the summary says so (human per-sample
  table, GISTIC calls), with the METABRIC terms checked first; `data/README.md`
  from `human_data_sources.md`; `data/checksums.txt` for `shasum -c`.
- `run_all.R` with two routes: the full route from the downloads
  (`data/fetch_external.R`, verified against `data/checksums.txt`), and the
  checkpoint route that seeds `output/derived/` from `data/checkpoints/` where
  a producing stage is skipped, which is how 4j runs without METABRIC access.
  `renv::init()` and `renv::snapshot()`; `CLAUDE.md`; a README skeleton
  carrying the provenance statement from `source_commits.txt`.

**Done when.** Fresh clone, `renv::restore()`, `Rscript run_all.R` completes
without reading the archive or the working copies and writes every expected
`output/` and `source_data/` file.

**Outcome (closed 2026-11-16).** All 48 analysis scripts and 30 panel files
transplanted with 420 recorded path edits and no logic change; 30 of 33
`source_data` files and 26 of 29 panel PDFs from a fresh clone. The four
failures are information: A04 fails on an object the tagged script never
defines and nothing reads its output (a step 5 cut); fig4f, fig4g and edfig6c
stop at a guard whose digests, committed at `a63ef6c`, predate `adda767`,
which filled in the BH3 binding codes of BID, BIK and BMF, so the published
panels were drawn from an E49 object the tagged code does not reproduce
(step 4, item 1). Regenerating `source_data/` from scratch reproduced the
committed files byte for byte except `edfig1c.csv`, the one unseeded panel:
the transplant is deterministic wherever the code is. `renv::restore()` from
scratch fails on this Mac for lack of a compiler toolchain; the clone was
hydrated from the system library instead, and the restore is proven in a
container at step 6. `fetch_external.R` fetched and verified the twenty open
downloads; a fresh OmniPath query does not reproduce the pinned CollecTRI
table, so that file ships or the dependency goes.

---

## Step 4 — Gate

- Prism-drawn panels: `source_data/<panel>.csv` against the Prism sheet.
- R-drawn panels: numbers first, `source_data/<panel>.csv` against the
  archived saved object where the original script wrote one, otherwise
  checked once by eye against the published numbers; then the rasterised
  image against the archived export, never against the composite. A panel
  restyled after export shows a pixel difference, which is recorded, not
  failed.
- Resampled quantities within the tolerance of decision 6.
- Values a legend or the text quotes for a code panel (ED5d's NES and P,
  Fig. 1i's permutation P) are compared like plotted numbers.
- Underneath the panels, every regenerated object under `output/derived/`
  that has an archived counterpart is compared element by element
  (`gate/compare_objects.R`); this is the strongest evidence the design
  gives, and the place a difference is first located.
- Item 1 of the gate is the E49 question: what differs between the
  regenerated and the archived object, and whether the published 4f shows the
  three binding codes; the author then decides which state the shipped code
  reproduces. Procedure: `STEP4_RUN.md`.

**Output.** `docs/gate.md`: per panel, comparison type, result, accepted
deviation and its reason.

**Done when.** Every code panel passes or carries an accepted deviation with a
reason, and the README states the deviations.

**Outcome (closed 2026-11-16).** 28 panels pass, 4 pass with a recorded
deviation, 1 fails. All 65 legend-quoted values match; 190 of 225 regenerated
objects are identical or differ only in a stripped time stamp, and no object
difference reaches a drawn value except ED1c's; every seeded resampling
reproduces exactly. E49: the only difference is the BID, BIK and BMF binding
codes, which no panel draws and the published 4f does not show; the shipped
code reproduces the tagged state and the guard is removed in step 5. 3i left:
the code is right and the published Bcl-xL error bar is misdrawn in Prism, a
manuscript action. ED1c: unseeded fgsea; runs differ by a median of 0.02 NES
and near-tied rows reorder; seeded in step 5, the spread stated in Methods.
The remaining object differences are the environment (DESeq2 1.48.2 then,
1.52.0 now; a newer MSigDB release) in objects no panel draws.

---

## Step 5 — Prune to the standard

The transplanted scripts are cut to the manifest's "How the code is written":
no rationale, no diagnostics, no gates, no superseded code, one opening line
per script. Delete, rerun, compare, in four phases (`STEP5_RUN.md`): enabling
cuts (the guards, the asserts, A04), seeds (decision 6), dead code script by
script with the inventory chain as the definition of needed, then the text.
Each phase is compared to a frozen copy of the step 4 state, exact and fast,
and the archive comparison of step 4 is repeated at the end. A cut that moves
anything the phase does not expect is reverted and recorded.

**Done when.** No line remains whose deletion leaves the output unchanged, and
the gate still passes.

**Outcome (closed 2026-11-16).** 45,588 lines to 10,502; 333 packages to 187;
the gate after the cuts: 29 pass, 4 with a recorded deviation (1f, 1i, 3i left,
ED1c: the reseeded draws), 0 fail; 28 of 29 images pixel-identical; 64 of 65
quoted values equal, 1i's P now 0.081. Five cuts reverted under the comparison
rule, each a statement something downstream reads. Seven questions left open
for step 6, all alterations rather than cuts: the MC3 read behind a TP53 call
that changes no number, E54's frozen G2 copy, M02a's last ashr call, three
unread entry points, the reader-check checkpoints, X41, and the `renv`
snapshot type.

---

## Step 6 — Finish and publish

In two parts (`STEP6_RUN.md`), because the collaborators are still commenting
and the repository stays private until the manuscript is final.

**6a, now.** The seven alterations step 5 left open, each checked by the gate
against a frozen step 5 state; the environment proven on a machine that is not
this one, a `rocker/r-ver` container run locally or through a GitHub Actions
workflow, which also stands in for the toolchain this Mac lacks; the README,
`data/README.md`, a licence and a citation file; the CollecTRI, OmniPath and
MitoCarta licence questions answered in `data/README.md`; the archive copied
to a second disk. At its end the repository is ready to publish.

**6b, at the final manuscript.** Refresh the manuscript snapshot and the
figures tree; repeat the reconciliation and apply the differences under the
four post-freeze cases; decide whether the four moved panels are re-exported
from the shipped code, which makes every panel exact, or kept with their
deviations stated; a final run and gate; review the history; then either this
repository made public or a clean export at `v1.0` as a new public one; the
tag, the GitHub release, the Zenodo DOI in the README and the code
availability statement.

**Done when.** A reader with the repository, the deposited mouse data and the
documented cohort access can regenerate every code panel within the stated
tolerances.

---

## Changes to the manuscript after the freeze

Collaborators are still commenting, so the figures may change before
submission. Steps 2 to 5 run on the current state regardless; every artefact
is per panel, so a change costs in proportion to what changed. When the
manuscript is declared final, re-export the snapshot, date it, and repeat the
reconciliation against the manifest; the differences name the panels and the
case:

1. **Legend wording only.** Nothing in the repository moves; the new snapshot
   date goes into the inventory notes that read it.
2. **Re-lettering, a panel moved between figures, a panel dropped.** Rename
   the manifest row, the panel script and its `source_data` file; no
   re-tracing. A dropped panel may take an analysis script with it if nothing
   else rests on that script.
3. **A new panel from an output already in the archive.** One manifest row,
   one chain traced, one panel script, one gate entry.
4. **A changed or new analysis.** The work happens in the source repo. Then a
   second tag on that repo (`paper-final-2`), re-clone and re-archive it (the
   archive phase is incremental; the stale clone is removed first), re-trace
   and re-gate the affected panels. The two tags record what changed after the
   freeze.

Only step 6 waits for the final manuscript.

---

## Open items

- The gate for 3i left compares like with like: the Prism sheet's Bcl-xL row
  holds the interval ends, the CSV holds the distances from the point
  estimate.
- 1b (ii)'s Prism values were matched on ranges, not to the digit; the gate
  checks the digits once the panel script writes the table.
- The raw human downloads and the validation `results/` objects exist only
  on this machine until step 1 archives them; the archive is on the same
  disk, so copy `$WS/archive` to a second one afterwards (audit, open
  point 2).
- `renv::restore()` from scratch needs a compiler toolchain this Mac lacks
  (gfortran at `/opt/gfortran`, cmake, gettext, mpfr, fontconfig, openssl
  headers); proven in a `rocker/r-ver` container at step 6, or on this Mac
  once the toolchain is installed.
- CollecTRI: a fresh OmniPath query does not reproduce the pinned table, so
  the file must ship for anyone to run the pipeline; the licence decides
  whether as the full table or as the MYC-regulon subset the scripts use.
- ED1c is seeded (step 5). Whether to also raise fgsea's `nPermSimple`,
  which would change the published numbers slightly, is the author's call
  after checking what Methods states; re-exporting ED1c from the shipped code
  at 6b makes the question moot for reproduction.
- `docs/build/decisions.md` is still to be created from the record, before
  the 6a tidy session.
- 3i left: the Bcl-xL row in Prism was fixed in the live file on 2026-11-16;
  the panel and the composite are re-exported, and the figures tree is
  refreshed at step 6.
