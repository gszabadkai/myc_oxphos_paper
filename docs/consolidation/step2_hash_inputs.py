#!/usr/bin/env python3
"""Step 2, closing record: hash the inputs the inventory named, and check the raw
downloads against the hashes the source repos' READMEs pin.

Reads only. Writes three files into $WS/manifests (unlock it first):

  entry_points_sha256.txt   every file under archive/<repo>/data/, one line each,
                            in `shasum -a 256 -c` format with paths relative to archive/
  checkpoints_sha256.txt    the saved objects listed in CHECKPOINTS below, same format
  readme_hash_check.txt     for every file under data/: whether its SHA-256 or MD5 is
                            recorded anywhere in the repository (a README under data/,
                            or any text file of the committed clone under src/, including
                            scripts that assert a hash), and where

Run:  python3 step2_hash_inputs.py
Verify later, from inside archive/:  shasum -a 256 -c ../manifests/entry_points_sha256.txt
"""
import hashlib
import os
import pathlib
import re
import sys
import time

WS = pathlib.Path(os.path.expanduser("~/work/myc_consolidation"))
ARCHIVE = WS / "archive"
SRC = WS / "src"
OUT = WS / "manifests"
TEXT_EXT = {".md", ".markdown", ".txt", ".R", ".r", ".Rmd", ".qmd", ".yml", ".yaml", ".json", ".toml", ".cfg"}
REPOS = ["myc_mouse", "myc_human_exploratory", "myc_human_validation"]

# Saved objects the pipeline summary (section 4) lists as checkpoints or as the
# regenerated matrices, plus the cached ortholog table. Paths relative to archive/.
CHECKPOINTS = [
    "myc_mouse/results/ortholog_table.rds",
    "myc_human_validation/results/tcga_brca_vst.rds",
    "myc_human_validation/results/tcga_brca_linear.rds",
    "myc_human_validation/results/tcga_brca_genomics.rds",
    "myc_human_validation/results/tcga_brca_covariates.rds",
    "myc_human_validation/results/tcga_brca_mito_scores.rds",
    "myc_human_validation/results/tcga_brca_myc_scores.rds",
    "myc_human_validation/results/tcga_brca_priming.rds",
    "myc_human_validation/results/block_c_models.rds",
    "myc_human_validation/results/state_definition.rds",
    "myc_human_validation/results/g1_overlap_audit.rds",
    "myc_human_validation/results/g2_cnv_cooccurrence.rds",
    "myc_human_validation/results/scanb_vst.rds",
    "myc_human_validation/results/scanb_linear.rds",
    "myc_human_validation/results/scanb_pheno.rds",
    "myc_human_validation/results/neoadjuvant_cohorts.rds",
    "myc_human_validation/results/h4_outcome_models.rds",
    "myc_human_exploratory/results/e41_metabric_ladder.rds",
]

SKIP = {".DS_Store", "Icon\r", ".gitkeep"}
HEX64 = re.compile(r"\b[0-9a-f]{64}\b", re.I)
HEX32 = re.compile(r"\b[0-9a-f]{32}\b", re.I)


def digests(path, chunk=1 << 20):
    """SHA-256 and MD5 of a file, read once."""
    s, m = hashlib.sha256(), hashlib.md5()
    with open(path, "rb") as fh:
        while True:
            b = fh.read(chunk)
            if not b:
                break
            s.update(b)
            m.update(b)
    return s.hexdigest(), m.hexdigest()


def token_index(repo):
    """hex token -> list of files (relative to WS) that contain it, for one repo.
    Sources: README-like files under archive/<repo>/data, and every text file of the
    committed clone under src/<repo> (scripts included, so an asserted hash counts)."""
    index = {}
    sources = []
    data = ARCHIVE / repo / "data"
    if data.is_dir():
        sources += [p for p in data.rglob("*") if p.is_file() and "readme" in p.name.lower()]
    clone = SRC / repo
    if clone.is_dir():
        sources += [p for p in clone.rglob("*") if p.is_file() and ".git" not in p.parts
                    and (p.suffix in TEXT_EXT or "readme" in p.name.lower())]
    for src in sources:
        try:
            text = src.read_text(errors="replace").lower()
        except OSError:
            continue
        rel = src.relative_to(WS).as_posix()
        for tok in set(HEX64.findall(text)) | set(HEX32.findall(text)):
            index.setdefault(tok, []).append(rel)
    return index


def main():
    if not ARCHIVE.is_dir():
        sys.exit(f"archive not found: {ARCHIVE}")
    if not os.access(OUT, os.W_OK):
        sys.exit(f"{OUT} is locked: chmod -R u+w {OUT}, run, then chmod -R a-w {OUT}")

    t0 = time.time()
    entry_lines, check_lines = [], []
    n_pinned = n_unpinned = 0
    for repo in REPOS:
        data = ARCHIVE / repo / "data"
        if not data.is_dir():
            print(f"  ..  {repo}: no data/ tree")
            continue
        index = token_index(repo)
        files = sorted(p for p in data.rglob("*") if p.is_file() and p.name not in SKIP
                       and not p.name.startswith("Icon"))
        print(f"  ..  {repo}: {len(files)} files under data/; {len(index)} hashes recorded in the repo")
        for p in files:
            sha, md5 = digests(p)
            rel = p.relative_to(ARCHIVE).as_posix()
            entry_lines.append(f"{sha}  {rel}")
            if "readme" in p.name.lower():
                continue
            if sha in index:
                status, where = "pinned sha256", index[sha][0]
                n_pinned += 1
            elif md5 in index:
                status, where = "pinned md5", index[md5][0]
                n_pinned += 1
            else:
                status, where = "not pinned", ""
                n_unpinned += 1
            check_lines.append(f"{status:14s}  {rel}" + (f"    [{where}]" if where else ""))

    missing, cp_lines = [], []
    for rel in CHECKPOINTS:
        p = ARCHIVE / rel
        if p.is_file():
            sha, _ = digests(p)
            cp_lines.append(f"{sha}  {rel}")
        else:
            missing.append(rel)
    (OUT / "checkpoints_sha256.txt").write_text("\n".join(cp_lines) + "\n")

    (OUT / "entry_points_sha256.txt").write_text("\n".join(entry_lines) + "\n")
    header = [
        f"# Recorded-hash check, {time.strftime('%Y-%m-%d %H:%M')}",
        f"# pinned: {n_pinned}   not pinned: {n_unpinned}",
        "# pinned: the file's SHA-256 or MD5 is recorded in the repository (where, in brackets).",
        "# not pinned: no text file of the repository records a hash for the file as it is now:",
        "# either none was ever recorded, or the file changed since. The entry_points list is",
        "# then the first record of it.",
        "",
    ]
    (OUT / "readme_hash_check.txt").write_text("\n".join(header + check_lines) + "\n")

    print(f"  ok  entry_points_sha256.txt: {len(entry_lines)} files")
    print(f"  ok  checkpoints_sha256.txt: {len(CHECKPOINTS) - len(missing)} files"
          + (f"; missing: {', '.join(missing)}" if missing else ""))
    print(f"  ok  readme_hash_check.txt: pinned {n_pinned}, not pinned {n_unpinned}")
    print(f"      {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
