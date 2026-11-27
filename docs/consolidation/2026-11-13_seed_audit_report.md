# Seed audit report — step 1 fenced session, 2026-11-13

Output of prompt 2 of `STEP1_RUN.md`, run in the fenced session on the clones
at their tags. Inputs: `manifests/seed_audit.txt` (112 `set.seed()` calls),
`docs/panels.md` v3.1, the registries in the source repos, and a grep for
`sample(`, `replicate(`, `boot` and `permut`. The session read files only; to
check the fgsea and IHW internals it ran `Rscript` against the installed
packages from the scratchpad. Nothing was changed.

Paths are relative to `~/work/myc_consolidation/src/`. "54:100" means line 100
of script 54.

Consequences for the plan are in `CONSOLIDATION_myc_v4.md`, decision 6 (v4.4).

## Summary

Four of the five panels named in the prompt resample, and each draw runs under
a fixed `set.seed()`. Fig. 1h does not resample: its empirical P is a
deterministic rank. Two more panels in the manifest resample: 4g is seeded;
ED1c's fgsea call has no seed. ED5d's fgsea call is seeded. No script in the
three repos calls `mclapply`, `BiocParallel`, `future` or `foreach`.

Corrections to the list the prompt carried: 1h out; 4g, ED1c and ED5d in.

## The five panels

| panel | panel script | where the resampling happens (script : function) | `set.seed()` on the path | parallel |
|---|---|---|---|---|
| 1f | `fig1f_window_reallocation.R` (draws nothing random itself) | Three sources, all `draw_matched()`, 2,000 matched sets from 20 expression bins: `myc_mouse/scripts/54_two_timeline_verification.R:426`, called in `arm_null` (the filled and open points); `56_window_and_chain_statistics.R:119`, through `null_row()` (carnitine shuttle and fatty acid oxidation); `43_substrate_specificity_and_tradeoff.R:193`, called in `paired_null` (:227) (the bracket P) | seed 54 at 54:100; seed 56 at 56:68; seed 1 at 43:47 — all at top level, before the draws | no |
| 1h | `fig1h_bcl2_fade.R`, reading `55_departure_from_myc_fade.R` | None. `p_emp_resp` (55:196) is the fraction of the 8,774 responsive genes whose \|z\| is at least the gene's. The 0.487 rate is an OLS fit through the origin (44:471) | none, and none needed | no |
| 1i | `fig1i_coupling.R` | 54 part D: `perm_int()` (54:702), 5,000 within-timepoint shuffles of the OXPHOS priority axis. The panel uses the "epi + imm" run | seed 54 at 54:100 only | no |
| 3i left | Prism; `fig3i_prism_tables.R` writes the values | `52_orthotopic_escape_series.R`: `boot_diff()` (52:345), called by `two_group()` for each ruler and contrast (52:410). Script 57 copies these values (57:331) | seed 1 at 52:98 | no |
| ED6b | `E53_half_width_ed_panels.R` redraws E48's saved frames | Paired bootstraps of tumours, 2,000 resamples per cell, inline `sample.int` loops: the difference without proliferation from `E47_mutual_adjustment.R:707`; the difference with proliferation from E48's C3 block (`E48_separation_and_fig4g.R:744`) | `PROJECT_SEED + k`, reset just before each cell (E47:706, E48:742); `PROJECT_SEED = 20260831` (`E00_setup_packages.R:96`), so the seeds are 20260832 to 20260835 | no |

On ED6b, the error bars on the two coefficients are model-based confidence
intervals. Only the difference panel carries bootstrap intervals.

## Other code panels whose method resamples

- **4g** (`E52`, reading `E49`): its slope interval is E48's C3 bootstrap for
  the mitoPPS cells, negated (E49:728 and E49:763). The seeds are 20260833 for
  TCGA and 20260835 for SCAN-B. This settles the manifest's "E48/E49 ?" on the
  resampling side: the draws are E48's.
- **ED1c** (`edfig1c_nes_by_programme.R`): the NES values come from
  `20_fgsea_percategory.R:122`, `fgsea::fgsea(eps = 0)` inside `run_one()`,
  which runs fgsea's multilevel method, whose NES and P come from random
  sampling. Script 20 has no `set.seed()`, nor does `00_setup_packages.R`, so
  ED1c's NES cannot be reproduced exactly. The legend's numbers come from
  `21_ap6_permutation_null.R`: `run_null()` makes 5,000 matched draws, seeded
  with `set.seed(1)` at 21:135.
- **ED5d** (reads `58_orthotopic_tf_activity.R`): `fgsea::fgseaMultilevel` at
  58:485, with `set.seed(42)` immediately before it (58:484) for each contrast.
  The IHW marks come from `results(..., filterFun = IHW::ihw)` at 58:235.

None of the remaining 19 code panels resamples. Script 40 has a slope
bootstrap and two nulls, and script 37 runs a seeded fgsea, but neither
reaches a drawn panel. ED2d's slope is plain OLS.

## Parallelisation and seeding

- Implicit parallelism, ED1c and ED5d only. fgsea is called without `nproc` or
  `BPPARAM`, so it uses BiocParallel's default backend. In fgsea 1.38.0, the
  version installed here, the seeds are drawn in the main R process and every
  worker gets the same seed, so a fixed seed gives the same result whatever
  the worker count. The installed version was checked, not necessarily the one
  the results were built with.
- IHW (1b(ii) through script 03, and ED5d): IHW 1.40.0 sets its own seed for
  the fold split (`seed = 1L`) and restores the caller's random state
  afterwards. Script 03 having no seed does not affect it.

## Points that affect reproduction

1. The seeds in 54, 56, 43 and 52 are set once, at the top of the script. The
   panel's draws fall partway through one random-number sequence:
   - 1i's permutations come after part C's 2,000 matched draws for each of 11
     arms, then the unadjusted 5,000;
   - 3i left's mitoPPS intervals come after 24 bootstrap blocks for four other
     measures;
   - 56's new rows come after its control rows; 43's paired null comes after
     `wt_null`.

   A partial or reordered run gives different draws. The repo says these
   scripts are run by hand in Positron (`rebuild_manuscript_figures.R:153`).
   E47 and E48 reset the seed for each cell, so they do not have this problem.
2. The comment at `rebuild_manuscript_figures.R:132` is wrong. It says script
   21 calls `sample()` before its `set.seed(1)`. Line 125 is inside
   `run_null()`'s definition, and the first call is at line 140, after the
   seed. No action: the file does not ship; `run_all.R` replaces it.
3. Script 55 is not in `seed_audit.txt`. That is consistent with the code: it
   draws nothing random.
