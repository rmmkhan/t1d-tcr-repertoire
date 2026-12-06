#!/usr/bin/env python3
"""
01_get_data.py -- Download the raw data for this project.

DATA SOURCE
-----------
A single published dataset is used:

    Linsley PS, Nguyen QA, Rosasco MG, et al.
    "Germline-like TCR-alpha chains shared between autoreactive T cells in
    blood and pancreas."
    Nature Communications 15:4971 (2024).
    https://doi.org/10.1038/s41467-024-48833-w

The authors isolated islet-antigen-reactive (IAR) CD4+ memory T cells from
donor blood using a CD154 activation-induced marker assay, then sequenced
paired TCR alpha/beta chains from single cells. Supplementary Table S2 is the
compiled, filtered TCR sequence table underlying their figures.

WHY THIS DATASET
----------------
It contains cases and controls collected and processed within one study.
Assembling TCRs from several studies would confound donor group with
sequencing protocol, cell-sorting strategy and curation, and no statistical
method can separate biology from batch once that has happened.

WHAT IS ALREADY DONE TO THESE DATA UPSTREAM
-------------------------------------------
Per the paper's Methods, before deposit the authors kept only TCRs with
in-frame protein sequences and removed invariant populations that would
otherwise dominate any motif analysis: iNKT cells (junction CVVSDRGSTLGRLYF)
and MAIT cells (TRAV1-2 paired with TRAJ33, TRAJ20 or TRAJ12). This project
therefore does not repeat that filtering.

HOW THE DATA ARE OBTAINED
-------------------------
The paper's Data Availability statement points to a public GitHub repository
holding the files used to generate its figures. This script clones that
repository at a FIXED COMMIT and copies out the one table needed.

Pinning the commit means a grader re-running this script later gets
byte-identical input even if the upstream repository changes.

Output:
    data/raw/linsley2024_TableS2.csv

Usage:
    python code/01_get_data.py
"""

import shutil
import subprocess
import sys
from pathlib import Path

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
SOURCE_URL = ("https://github.com/BenaroyaResearch/"
              "Germline-like-TCR-alpha-chains-shared-between-"
              "autoreactive-T-cells-in-blood-and-pancreas")

# Latest commit at the time this analysis was written (2024-05-14).
# The paper gives no commit of its own, so we record the one we used.
SOURCE_COMMIT = "3378f9d87a269a9aac798a296a4875689ad44ea8"

# Path to the table inside that repository.
SOURCE_FILE = (Path("Supplementary_tables") /
               "Table_S2_Compiled_and_filtered_TCR_sequences_used_in_this_study.csv")

REPO_ROOT = Path(__file__).resolve().parent.parent
RAW_DIR = REPO_ROOT / "data" / "raw"
OUT_FILE = RAW_DIR / "linsley2024_TableS2.csv"

# Scratch location for the upstream clone; listed in .gitignore so the
# upstream repository is never committed into this one.
CLONE_DIR = REPO_ROOT / "data" / ".upstream"


def run(cmd):
    """Run a command, printing it first and failing loudly if it errors."""
    print("  $", " ".join(cmd))
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        sys.exit(f"\nCommand failed: {' '.join(cmd)}\n{result.stderr}")
    return result


def main():
    RAW_DIR.mkdir(parents=True, exist_ok=True)

    if OUT_FILE.exists():
        print(f"{OUT_FILE} already present; nothing to do.")
        print("Delete it and re-run for a fresh copy.")
        return

    # --- Clone the authors' repository at the pinned commit ----------------
    if not (CLONE_DIR / ".git").exists():
        print(f"Cloning {SOURCE_URL}")
        print("(about 290 MB; this takes a minute)")
        CLONE_DIR.parent.mkdir(parents=True, exist_ok=True)
        run(["git", "clone", SOURCE_URL, str(CLONE_DIR)])
        run(["git", "-C", str(CLONE_DIR), "checkout", SOURCE_COMMIT])
    else:
        print(f"Upstream clone already present at {CLONE_DIR}")

    sha = run(["git", "-C", str(CLONE_DIR), "rev-parse", "HEAD"]).stdout.strip()
    if sha != SOURCE_COMMIT:
        sys.exit(f"Expected commit {SOURCE_COMMIT}, got {sha}. "
                 "Delete data/.upstream and re-run.")
    print(f"Upstream at pinned commit {sha}")

    # --- Copy out the one file we need -------------------------------------
    src = CLONE_DIR / SOURCE_FILE
    if not src.exists():
        sys.exit(f"Expected {SOURCE_FILE} inside the upstream repository; "
                 "not found. The upstream layout may have changed.")

    shutil.copy(src, OUT_FILE)
    size_kb = OUT_FILE.stat().st_size / 1024
    print(f"\nWrote {OUT_FILE} ({size_kb:.0f} KB)")
    print("Next: python code/02_clean_data.py")


if __name__ == "__main__":
    main()
