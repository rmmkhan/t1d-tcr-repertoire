#!/usr/bin/env python3
"""
02_clean_data.py -- Filter the raw TCR table down to the analysis set.

WHAT THIS STEP DECIDES, AND WHY
-------------------------------
1. COHORT 1 ONLY.
   The dataset contains two cohorts that were stimulated differently.
   Cohort 1 used a pool of 35 immunodominant peptides restricted to
   high-risk HLA class II alleles; Cohort 2 used HLA-agnostic overlapping
   peptide libraries covering the whole islet proteins. Which T cells an
   assay recovers depends on which peptides were shown to them, so the two
   protocols do not sample the same slice of the repertoire.

   Critically, donor group is almost perfectly confounded with cohort:
   every HC and established-T1D donor is in Cohort 1, and every at-risk
   donor (1AAb, 2AAb, AAbNeg) is in Cohort 2. A comparison of HC against
   at-risk donors would therefore compare two protocols as much as two
   disease stages, and no statistical adjustment can separate them.

   This analysis keeps Cohort 1 and compares HC, newT1D and T1D, all of
   which were processed identically. The at-risk groups are excluded by
   design, not by oversight.

2. ALPHA AND BETA CHAINS ONLY.
   A small number of TRD and TRG rows (gamma-delta T cells) are present.
   They are a different receptor type and are dropped.

3. CDR3 JUNCTION SANITY CHECKS.
   Junctions must contain only standard amino acids, start with the
   conserved cysteine, end in phenylalanine or tryptophan, and be 5-30
   residues long. These are the IMGT junction conventions; sequences that
   break them are usually assembly artefacts. Anything dropped is counted
   in the QC report rather than removed silently.

4. ALLELE SUFFIXES STRIPPED.
   TRBV9*01 becomes TRBV9, so that genes called at different allele
   resolution are counted as the same gene.

Note on upstream filtering: iNKT and MAIT cells were already removed by the
authors before deposit (see 01_get_data.py), so this script does not repeat
that step.

Input : data/raw/linsley2024_TableS2.csv
Output: data/processed/tcr_chains.csv    one row per receptor chain
        data/processed/qc_report.txt     what was dropped and why

Usage:
    python code/02_clean_data.py
"""

import sys
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
IN_FILE = REPO_ROOT / "data" / "raw" / "linsley2024_TableS2.csv"
OUT_DIR = REPO_ROOT / "data" / "processed"

COHORT = "Cohort1"
GROUPS = ["HC", "newT1D", "T1D"]        # ordered by disease progression
CHAINS = ["TRA", "TRB"]

AMINO_ACIDS = set("ACDEFGHIKLMNPQRSTVWY")
CDR3_MIN, CDR3_MAX = 5, 30


def strip_allele(gene):
    """TRBV9*01 -> TRBV9."""
    if not isinstance(gene, str):
        return None
    return gene.split("*")[0].strip()


def valid_cdr3(seq):
    """Apply the IMGT-style junction checks described in the docstring."""
    if not isinstance(seq, str):
        return False
    seq = seq.strip().upper()
    return (CDR3_MIN <= len(seq) <= CDR3_MAX
            and set(seq) <= AMINO_ACIDS
            and seq.startswith("C")
            and seq.endswith(("F", "W")))


def main():
    if not IN_FILE.exists():
        sys.exit(f"{IN_FILE} not found. Run code/01_get_data.py first.")
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(IN_FILE)
    log = [f"Raw rows: {len(df)}",
           f"Raw donors: {df['donor_id'].nunique()}",
           ""]

    # --- 1. Keep Cohort 1 ---------------------------------------------------
    n_before = len(df)
    df = df[df["set"] == COHORT].copy()
    log.append(f"Dropped, not {COHORT}: {n_before - len(df)}")

    # --- 2. Keep the three stage groups ------------------------------------
    n_before = len(df)
    df = df[df["study_group"].isin(GROUPS)].copy()
    log.append(f"Dropped, group not in {GROUPS}: {n_before - len(df)}")

    # --- 3. Keep alpha and beta chains -------------------------------------
    df["v_gene"] = df["v_gene"].map(strip_allele)
    df["j_gene"] = df["j_gene"].map(strip_allele)
    df["chain"] = df["v_gene"].str[:3]
    n_before = len(df)
    df = df[df["chain"].isin(CHAINS)].copy()
    log.append(f"Dropped, chain not TRA/TRB (gamma-delta): {n_before - len(df)}")

    # --- 4. Junction sanity checks -----------------------------------------
    df["junction"] = df["junction"].astype(str).str.strip().str.upper()
    ok = df["junction"].map(valid_cdr3)
    dropped = df[~ok]
    if len(dropped):
        # Record WHY each one failed, so the report is auditable.
        reasons = []
        for s in dropped["junction"]:
            why = []
            if not (CDR3_MIN <= len(s) <= CDR3_MAX):
                why.append("length")
            if not set(s) <= AMINO_ACIDS:
                why.append("non-standard residue")
            if not s.startswith("C"):
                why.append("no leading C")
            if not s.endswith(("F", "W")):
                why.append("no trailing F/W")
            reasons.append(", ".join(why))
        reason_counts = pd.Series(reasons).value_counts()
    else:
        reason_counts = pd.Series(dtype=int)
    df = df[ok].copy()
    log.append(f"Dropped, junction failed IMGT-style checks: {len(dropped)}")
    for reason, n in reason_counts.items():
        log.append(f"    {reason}: {n}")

    # --- 5. Tidy up ---------------------------------------------------------
    df["cdr3"] = df["junction"]
    df["cdr3_len"] = df["cdr3"].str.len()
    df["study_group"] = pd.Categorical(df["study_group"],
                                       categories=GROUPS, ordered=True)
    keep = ["libid", "donor_id", "study_group", "hla", "chain",
            "v_gene", "j_gene", "cdr3", "cdr3_len"]
    df = df[keep].rename(columns={"libid": "cell_id", "donor_id": "donor"})

    # --- Report -------------------------------------------------------------
    log += [
        "",
        f"Chains retained: {len(df)}",
        f"Cells: {df['cell_id'].nunique()}",
        f"Donors: {df['donor'].nunique()}",
        f"Unique CDR3 sequences: {df['cdr3'].nunique()}",
        "",
        "Chains by group and chain type:",
        pd.crosstab(df["study_group"], df["chain"]).to_string(),
        "",
        "Donors per group:",
        df.groupby("study_group", observed=True)["donor"]
          .nunique().to_string(),
    ]

    out = OUT_DIR / "tcr_chains.csv"
    df.to_csv(out, index=False)
    report = "\n".join(log)
    (OUT_DIR / "qc_report.txt").write_text(report + "\n")

    print(report)
    print(f"\nWrote {out}")
    print("Next: python code/03_descriptive.py")


if __name__ == "__main__":
    main()
