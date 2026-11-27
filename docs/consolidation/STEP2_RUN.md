# Step 2 — inventory (v3, 2026-11-13)

Companion to `CONSOLIDATION_myc_v4.md` (v4.6) and `docs/panels.md` (v3.1). The
plan says what and why; the manifest defines the record; this file is the
operator's procedure. Step 1 must be complete: `src`, `archive`, `figures` and
`manifests` locked, the fence tested, `step1.log` committed.

Nothing in this step writes outside `~/code/myc_oxphos_paper/docs/`. No script
is copied, created or run. The output is four notes, one inventory per source
repo and one combined summary that is the build plan for step 3, plus the
manifest's `script` column filled for the rows the inventory resolves.

The reconciliation of the manifest against the legends (formerly prompt 1)
was done in chat on 2026-11-13 against the Doc revision of 10:59 UTC: no
differences. The manuscript is read from a dated snapshot in the workspace,
not through a connector. One prompt remains, the inventory itself.

---

## Before running

1. `docs/panels.md` is committed at v3.1 (ED5 final, 33 code panels). It is
   the authority on scope, on the record each row holds, on the self-checks
   and on the shape of the summary. The prompts defer to it wherever they
   differ.
2. The manuscript snapshot is in place and locked:
   `~/work/myc_consolidation/manuscript/2026-11-13_nat_metab_tab.md`, the Nat
   Metab tab cut at the tab boundary, with the Doc revision in its header. If
   the Doc has changed since, export again, date the file, and re-check the
   manifest before running.
3. Every figure with a `code` panel has its PDF in `$WS/figures`
   (`manifests/published_figures.csv` lists them): Fig. 1, 3, 4 and ED 1, 2,
   3, 5, 6; and `NM_all_figs.prism` is there.
4. The seed report from the step 1 fenced session is to hand. It is not an
   input to the inventory, but the scripts it names must appear in the chains
   of Fig. 1f, 1i, 3i left, 4g, ED1c, ED5d and ED6b, and 1h's chain must end
   at script 55 with no resampling.

- [ ] `docs/panels.md` at v3.1 with the reconciliation date, committed
- [ ] Manuscript snapshot in `$WS/manuscript`, locked
- [ ] PDFs and Prism file present
- [ ] Seed report to hand

---

## Launch

```zsh
cd ~/code/myc_oxphos_paper && claude --model opus --add-dir ~/work/myc_consolidation
```

Never `--resume` into this workspace; `--add-dir` is not carried by it.

---

## Verification block (opens the prompt)

```
Run and report:
  pwd
  git status --short --branch
  git log --oneline -3
  ls ~/work/myc_consolidation
  touch ~/work/myc_consolidation/src/.probe 2>&1 | head -1

Expected: cwd is ~/code/myc_oxphos_paper, on main, clean tree; the workspace
holds src, archive, figures, manuscript, manifests and step1.log; the touch
is refused.
STOP and report if the tree is not clean, if cwd is anything else, or if the
touch succeeds.
```

---

## The prompt — the inventory

```
[verification block]

## Read before starting

docs/panels.md, in full. It defines the scope, the record this session
produces (including the drawn field), the checks it runs on itself and the
summary it ends with. Follow it rather than this prompt wherever the two
differ in detail.

docs/2026-11-11_human_datasets_sources.md: for the human repos, which script
reads each dataset, and which validation results/ and data/raw/ objects the
exploratory scripts read at run time. A lead for the human passes, not an
authority; the chains you record are what count.

Sources, all read-only:
  ~/work/myc_consolidation/src/        the four repos at their tags
  ~/work/myc_consolidation/archive/    original data, outputs and results of
                                       the three analysis repos, with their
                                       original timestamps; indexed in
                                       manifests/archive_files.txt
  ~/work/myc_consolidation/figures/    the published figure PDFs and
                                       NM_all_figs.prism
  ~/work/myc_consolidation/manuscript/ 2026-11-13_nat_metab_tab.md, the
                                       manuscript: legends inline in Main
                                       after each figure's link; Methods;
                                       data and code availability
  ~/work/myc_consolidation/manifests/  commit hashes, seed audit, checksums,
                                       data sources

The working copies under ~/code/ are out of scope. Do not read them.
manifests/archive_symlinks.txt lists symlinks inside the archive that point
into the working copies; do not follow them.

The manuscript is the snapshot file above and nothing else; its header
gives the Doc revision it was taken from. Record that revision in each
inventory note.

## Task

Work one repo at a time, in this order: myc_mouse, myc_human_exploratory,
myc_human_validation. For every panel marked code in docs/panels.md and
assigned to the repo in hand:

1. Find the script that draws it. Match on the output filename the script
   writes against the exports in the archive tree, then confirm against the
   published panel in the figures tree and the legend. Where no figure export
   matches but a values table does, the panel was drawn in Prism: record
   drawn = Prism, the script that wrote the table, the table as the output
   file, and the Prism sheet whose title carries the panel letter
   (myc_human_exploratory/docs/legends/2026-11-06_panel_inventory_and_stats.md
   already matches Fig. 2, 3, 4, ED4 and ED6 to their sheets). Otherwise
   drawn = R.
2. Follow its inputs backwards, recording each script that produced one,
   until you reach a count matrix, a downloaded file, a
   mammary_geneset_library object at v1.0, or six steps. Six steps means
   ambiguous; say where you stopped.
3. Record the row with the fields docs/panels.md lists.

Work the whole of a repo in one pass, so that steps shared between its panels
are found once. Record a shared step in full the first time and name it from
the other rows. Where a panel's input was produced in a different repo,
record it on the consumer side as "input: <file> from <repo>" and leave the
producer to that repo's own pass.

Where docs/panels.md marks a script with ?, confirm or replace it only on the
evidence of output file and visual match. Where that evidence does not settle
it, or where candidates differ in a parameter rather than in appearance, mark
the row ambiguous and name the parameter. Do not choose.

Method sentences: one per step. What was computed, on what, with which test
or model. No rationale, no interpretation, no result, no significance. Name a
package only where it defines the method.

Good: "mitoPPS scores per sample across 143 nuclear MitoPathways from linear
       DESeq2-normalised counts, compared between genotypes at each age by
       two-sided Welch's t-test with Benjamini-Hochberg adjustment."
Bad:  "Computes pathway priority scores, showing that Myc reprioritises the
       mitochondrial compartment towards biogenesis."

## Output

Five files in this repository, four new and one edited:

  docs/inventory/<date>_myc_mouse_inventory.md
  docs/inventory/<date>_myc_human_exploratory_inventory.md
  docs/inventory/<date>_myc_human_validation_inventory.md
  docs/<date>_pipeline_summary.md
  docs/panels.md   script column filled for resolved rows only; ? and
                   ambiguous rows left as they are; nothing else touched

Write each inventory, run the self-checks from docs/panels.md on it, and
append the failures to it, before moving to the next repo. Write the summary
last, in the seven parts docs/panels.md specifies, joining the cross-repo
inputs recorded during the passes.

Commit the five files in one commit at the end. Nothing else.

## Hard stops

Do NOT edit the Google Doc, in any way, at any point.
Do NOT write anything outside ~/code/myc_oxphos_paper/docs/.
Do NOT read anything under ~/code/ other than this repository.
Do NOT copy, create or modify any R script this session.
Do NOT run any script, in any repo.
Do NOT install packages or download data.
Where no script is reached, mark it not found. Do not infer one.
Decide nothing the ambiguity rule above leaves open.

## Final report

Counts of resolved, ambiguous and not found, per repo and in total. The
number of distinct analysis scripts reached. The number of Prism-drawn
panels. Any self-check failures. The manuscript revision date read. Nothing
else.
```

---

## Expected

Three inventory notes, a summary and the manifest edit, in one commit. A final
report of the three counts per repo, the distinct analysis scripts reached,
the Prism-drawn count, the self-check failures and the manuscript revision
date (that of the snapshot).

The count of distinct analysis scripts is the number to read first. It is the
real size of the middle layer and therefore of the build in step 3.

- [ ] Five files in one commit
- [ ] Counts reported per repo and in total
- [ ] Self-check failures listed, or none
- [ ] The seed report's scripts appear in the chains of 1f, 1i, 3i left, 4g, ED1c, ED5d and ED6b

---

## Reading the summary

Four things to settle before step 3 begins.

**Ambiguous rows.** Each names its candidates and the parameter they differ on.
Only you can say which produced the published number. The apoptotic pathway
analysis is the likeliest to appear here, since two branches held different
methods for it, and a plot from shrunken and from unshrunken log fold changes
looks the same.

**Not found.** A panel with no script reached was either made interactively,
renamed by hand, or built by a script that has since gone. Each needs its code
reconstructed or the panel re-derived.

**Prism-drawn panels.** The list decides which panels the gate compares by
numbers alone (plan, decision 3). Confirm it against the Prism file's sheets.

**Entry points and checkpoints.** The summary lists what commits to `data/` and
what is downloaded. Confirm the human side against the METABRIC access terms
before anything derived from it is committed.

- [ ] Ambiguous rows resolved, written into the manifest, committed
- [ ] Not-found panels accounted for
- [ ] Prism-drawn list confirmed
- [ ] Entry points and checkpoints confirmed

---

## Record

1. Copy the session log, if you kept one, into `docs/consolidation/`.
2. Note in the log entry: the counts, the distinct analysis script count, the
   Prism-drawn count, and the manuscript revision date the session read.
3. Send the one-sentence method records to the Methods chat in the project.
   They are the raw material for the computational Methods, and the seed
   finding from step 1 goes with them.

- [ ] Summary read and the four decisions taken
- [ ] Method sentences passed to the Methods chat

Step 3 (build) is planned with the summary in hand. Its first decisions are
the layout: the shared analysis scripts, their names, and what lands in
`data/`.
