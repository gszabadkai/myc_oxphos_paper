# Step 4 — gate (v1, 2026-11-16)

Companion to `CONSOLIDATION_myc_v4.md` (v4.10) and `docs/panels.md` (v4). Step 3
must be closed: the transplant committed, `step3.log` and `step3_run_all.log` in
`docs/consolidation/`, `output/` and `source_data/` present from the build.

One session. It compares what the transplant produces with what the published
panels were made from, at four levels, and writes `docs/gate.md`. It changes no
analysis code: anything it has to alter to run an experiment lives in
`output/gate/`, which is gitignored, and is described in the report. The cut to
the standard is step 5 and waits for this report.

---

## What is compared with what

| level | regenerated | reference | rule |
|---|---|---|---|
| objects | `output/derived/<file>` | `$WS/archive/<repo>/results\|outputs/<file>`, the saved object the chain names | identical, or equal within tolerance for resampled objects; timestamps ignored |
| plotting data | `source_data/<panel>.csv` | the archived frame the original panel script read (inventory row, `inputs`); for the five Prism-drawn panels, the Prism sheet exported as CSV | numerically equal; resampled quantities within the tolerance of decision 6 |
| images | `output/panels/<panel>.pdf` | the archived export (inventory row, `output file`), never the published composite | rasterised at the same resolution; a pixel difference is recorded, and expected where the inventory's visual match says "partial" |
| quoted values | numbers the legends quote for a code panel (P, NES, slopes, n, rates) | the same numbers in `source_data/` or `output/derived/` | equal to the printed precision, or within tolerance if resampled |

Verdict per panel: pass, pass with a recorded deviation and its reason, or fail.

---

## Before running

1. Export the five Prism sheets as CSV, by hand, from `NM_all_figs.prism`: the
   sheets whose titles carry the letters 1b, 3g, 3h, 3i; Prism → the data
   table → File → Export → CSV. Put them in the figures tree and relock:

   ```zsh
   chmod -R u+w ~/work/myc_consolidation/figures && mkdir -p ~/work/myc_consolidation/figures/prism_csv
   # copy the exported CSVs into ~/work/myc_consolidation/figures/prism_csv/, then:
   chmod -R a-w ~/work/myc_consolidation/figures
   ```

2. Rasterising PDFs in R through `magick` needs Ghostscript on the machine:
   `gs --version`, and `brew install ghostscript` if it is missing.
3. `output/derived/` and `output/panels/` hold the build's outputs in the main
   repo. If they are not there, `Rscript run_all.R` first (slow; the external
   files are in `data/external/`).

- [ ] Five Prism CSVs in `$WS/figures/prism_csv/`
- [ ] Ghostscript present
- [ ] `output/` populated

---

## Launch

```zsh
cd ~/code/myc_oxphos_paper && claude --model opus --add-dir ~/work/myc_consolidation
```

Never `--resume` into this workspace.

---

## The prompt

```
Run and report:
  pwd
  git status --short --branch
  git log --oneline -3
  ls ~/work/myc_consolidation ~/work/myc_consolidation/figures/prism_csv
  ls output/derived | wc -l; ls source_data | wc -l; ls output/panels | wc -l
  touch ~/work/myc_consolidation/src/.probe 2>&1 | head -1

Expected: cwd is ~/code/myc_oxphos_paper, on main, clean tree; five Prism CSVs;
30 source_data CSVs and 26 panel PDFs; the touch is refused. STOP and report if
the tree is not clean, if the counts are off, or if the touch succeeds.

## Read before starting

docs/consolidation/STEP4_RUN.md in full; docs/consolidation/CONSOLIDATION_myc_v4.md,
decisions 3, 5 and 6 and step 4; docs/panels.md; the three notes under
docs/inventory/ (each panel row names the archived output file and the frames
the panel script read); docs/build/transplant_notes.md (every edit the
transplant made; the first place to look when something differs);
docs/consolidation/2026-11-13_seed_audit_report.md; docs/consolidation/step3.log.

Sources, read-only:
  ~/work/myc_consolidation/archive/    the saved objects and exports the published panels were made from
  ~/work/myc_consolidation/figures/    the published PDFs (human check only) and prism_csv/
  ~/work/myc_consolidation/manuscript/ the legends, for the quoted values
The working copies under ~/code/ other than this repository are out of scope.
Do not follow the symlinks listed in manifests/archive_symlinks.txt.

Scratch space is output/gate/ (gitignored): patched copies of scripts, temporary
objects, rasterised images. Nothing under R/, scripts/, data/ or source_data/ is
edited or committed by this session.

## Item 1 — the E49 question

a. Compare output/derived/<the E49 object> with its archived counterpart element
   by element: which elements differ (step 3 found displays and assertions), and
   within them which rows and columns. Expect the BH3 binding codes of BID, BIK
   and BMF; report whatever it is.
b. Produce fig4f, fig4g and edfig6c twice, in output/gate/:
   - "archived": with the archived E49 object placed where the panel scripts
     read it, so the guard passes; this is the published state;
   - "tagged": with the regenerated object and the guard assertion skipped in a
     patched copy of each script; this is what the tagged code would draw.
   Diff the two numerically (the source_data each produces) and visually.
c. Look at the published 4f in ~/work/myc_consolidation/figures: are the binding
   codes of BID, BIK and BMF shown, and are they blank or filled?
Report a, b and c. The author decides which state the shipped code must
reproduce; do not decide it. The three panels' rows in gate.md record both
states.

## Item 2 — objects

From the inventory rows and the script map, list every (regenerated, archived)
pair: each output file a transplanted script writes under output/derived/ that
also exists in the archive. Write gate/compare_objects.R, which reads each pair
and reports: identical; equal within tolerance (all.equal, tolerance 1e-8,
attributes ignored, known timestamp fields stripped, say which); differs, with
the element names and the largest absolute difference; or missing. Resampled
objects (from scripts 54, 56, 43, 52, E47, E48, 20, 21, 58) are expected
identical where the seed was carried and the whole script ran, and within
tolerance only for script 20's output. Write docs/gate/objects.csv.

## Item 3 — plotting data

For each of the 33 panels: source_data/<panel>.csv against the archived frame
the original panel script read (inventory row, inputs), by value. For the five
Prism-drawn panels, against the Prism CSV; for 3i left convert between
interval ends and distances from the point estimate before comparing; for
1b (ii) compare to the digit. Write docs/gate/source_data.csv.

## Item 4 — images

For each R-drawn panel: rasterise output/panels/<panel>.pdf and the archived
export at the same size and resolution with magick; record the fraction of
differing pixels and save a side-by-side PNG in docs/gate/images/. A difference
on a panel whose inventory row says the visual match was partial is expected;
say what differs in one line. Write docs/gate/images.csv.

## Item 5 — quoted values

From the legends in the manuscript snapshot, list every number quoted for a
code panel (P values, NES, slopes, correlation coefficients, n, the 0.49 and
0.43 rates, the +0.78 slope difference, ED5d's two NES and P). Find each in
source_data/ or output/derived/ and compare to the printed precision. Write
docs/gate/quoted_values.csv.

## Item 6 — tolerance for resampled quantities

For 1f, 1i, 3i left, 4g, ED6b, ED5d and ED1c: in output/gate/, run the
resampling three to five times with different seeds (patched copies; where a
full rerun of 54 or 52 is too slow, run only the resampling part, or give the
Monte Carlo standard error analytically and say so); report the SD of each
quantity, the tolerance 3 SD, and the regenerated-minus-archived difference in
SD units. Write docs/gate/tolerance.csv.

## Item 7 — the report

docs/gate.md: a table with one row per code panel (class, object comparison,
plotting data, image, quoted values, tolerance, verdict, deviation and reason);
a section on the E49 question with a, b and c; a section on ED1c; the list of
panels with recorded deviations and the one-line reason for each. Commit
docs/gate.md, docs/gate/*.csv, docs/gate/images/ and gate/compare_objects.R in
one commit. Nothing else.

## Hard stops

Do NOT edit or commit anything under R/, scripts/, data/ or source_data/.
Do NOT write outside this repository; patched copies and temporary objects go
  under output/gate/.
Do NOT read the working copies under ~/code/ other than this repository.
Do NOT download anything.
Do NOT alter the archive, the figures tree or the manuscript snapshot.
Where a comparison cannot be made (a missing archived counterpart, an object
  that will not load), record it as such; do not reconstruct a reference.

## Final report

Panels passing, passing with deviations, failing; the E49 answer (a, b, c); the
ED1c difference in SD units; the number of objects compared and how many are
identical; any comparison that could not be made. Nothing else.
```

---

## Reading the report

Three decisions are yours.

**The E49 state.** If the published 4f shows the binding codes blank, the
figure predates the correction in `adda767`, and either the figure is re-exported
from the corrected object (a manuscript change) or the shipped code reproduces
the published state by carrying the older binding-code file. If the codes are
shown filled, the export was redone after the correction and the archive is
stale for that one object; the regenerated object is then the reference.

**Deviations.** Each recorded deviation is either accepted with its reason into
the README (a panel restyled after export; a resampled quantity within
tolerance) or sent back to step 5 as a cut that must not happen.

**ED1c.** The regenerated-minus-archived difference in SD units is the number
the reproducibility statement will quote once the panel is seeded in step 5.

- [ ] E49 state decided and written into `docs/gate.md`
- [ ] Deviations accepted or returned
- [ ] `docs/gate.md` committed and pushed

---

## Record

```
Step 4 — gate, <dates>
Panels:                 33; pass N, pass with deviation N, fail N
Objects compared:       N; identical N, within tolerance N, differ N, missing N
E49:                    <a, b, c in one line each>; decision: <state>
ED1c:                   <difference in SD units>; seeded in step 5
Deviations accepted:    <panels and reasons>
Commits:                <gate commit>
```

Save as `docs/consolidation/step4.log`, commit, push. Step 5 is planned from
`docs/gate.md` and `docs/build/transplant_notes.md`.
