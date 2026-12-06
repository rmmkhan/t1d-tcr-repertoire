#!/usr/bin/env python3
"""
03_descriptive.py -- Compare V/J gene usage and CDR3 length across T1D stages.

QUESTION
--------
Before looking for sequence motifs, ask the coarser question: do islet-reactive
repertoires from healthy controls, new-onset T1D and established T1D donors
differ in which V and J genes they use, or in how long their CDR3s are?

THE PSEUDOREPLICATION PROBLEM, AND HOW THIS SCRIPT HANDLES IT
--------------------------------------------------------------
Receptor chains are not independent observations. One donor contributes many
chains, and a clonally expanded T cell contributes many copies of the same
receptor. If you count every chain as an independent data point, a single
donor with an expanded clone can single-handedly make a gene look enriched,
and the test will report a tiny p-value for what is really an n of 1.

Every test here is therefore run at two levels:

    chain level -- every chain counts once. Maximum sensitivity, but
                   vulnerable to the problem above.
    donor level -- a gene counts once per donor that used it at all, and
                   CDR3 length is averaged within donor first. The unit of
                   observation becomes the donor, which is what was actually
                   sampled.

Both are reported. A result present at chain level but absent at donor level
is a result driven by a few donors, and is described that way rather than as a
difference between groups.

STATISTICAL CHOICES
-------------------
Gene usage: chi-square test on the 3 x 2 table (three groups by this gene
    versus all other genes), with Benjamini-Hochberg correction across genes.
    There are roughly 45 TRAV and 50 TRBV genes, so without correction several
    "significant" results would be expected by chance alone. Fisher's exact
    test replaces chi-square where expected counts fall below 5.

CDR3 length: Kruskal-Wallis rather than ANOVA, because CDR3 lengths are
    discrete and not normally distributed.

Genes observed fewer than MIN_COUNT times are not tested; with a handful of
observations no test has meaningful power, and including them only inflates
the multiple-testing correction.

Input : data/processed/tcr_chains.csv
Output: results/tables/gene_usage_tests.csv    per-gene test results
        results/tables/gene_usage_matrix.csv   usage frequencies for plotting
        results/tables/cdr3_length_tests.csv   length comparisons

Usage:
    python code/03_descriptive.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

REPO_ROOT = Path(__file__).resolve().parent.parent
IN_FILE = REPO_ROOT / "data" / "processed" / "tcr_chains.csv"
TABLES = REPO_ROOT / "results" / "tables"

GROUPS = ["HC", "newT1D", "T1D"]
MIN_COUNT = 10


def test_gene_usage(df, gene_col, level):
    """Test every gene for differential usage across the three groups.

    level='chain': one observation per receptor chain.
    level='donor': one observation per (donor, gene) pair, so that a donor
                   who used a gene 50 times counts the same as one who used
                   it once.
    """
    if level == "donor":
        df = df.drop_duplicates(subset=["donor", gene_col])

    counts = pd.crosstab(df[gene_col], df["study_group"])
    for g in GROUPS:
        if g not in counts.columns:
            counts[g] = 0
    counts = counts[GROUPS]
    totals = counts.sum(axis=0)

    rows = []
    for gene, obs in counts.iterrows():
        if obs.sum() < MIN_COUNT:
            continue
        # Row 1: this gene's counts. Row 2: every other gene's counts.
        table = np.vstack([obs.values, (totals - obs).values])
        if (table.sum(axis=0) == 0).any():
            continue
        expected = stats.contingency.expected_freq(table)
        if (expected < 5).any():
            # Chi-square is unreliable with small expected counts.
            _, p = stats.fisher_exact(table) if table.shape[1] == 2 else \
                (None, stats.chi2_contingency(table, correction=False)[1])
            test = "fisher" if table.shape[1] == 2 else "chi2_smallcount"
        else:
            _, p, _, _ = stats.chi2_contingency(table)
            test = "chi2"
        freqs = obs / totals
        rows.append({
            "gene": gene, "level": level, "test": test, "p": p,
            **{f"n_{g}": int(obs[g]) for g in GROUPS},
            **{f"freq_{g}": round(float(freqs[g]), 5) for g in GROUPS},
        })

    out = pd.DataFrame(rows)
    if len(out):
        out["p_adj"] = multipletests(out["p"], method="fdr_bh")[1]
        out = out.sort_values("p_adj")
    return out


def main():
    if not IN_FILE.exists():
        sys.exit(f"{IN_FILE} not found. Run code/02_clean_data.py first.")
    TABLES.mkdir(parents=True, exist_ok=True)

    chains = pd.read_csv(IN_FILE)
    chains["study_group"] = pd.Categorical(chains["study_group"],
                                           categories=GROUPS, ordered=True)

    print("Chains entering analysis:")
    print(pd.crosstab(chains["study_group"], chains["chain"]).to_string())
    print("\nDonors per group:")
    print(chains.groupby("study_group", observed=True)["donor"]
                .nunique().to_string())

    # --- Gene usage ---------------------------------------------------------
    results = []
    for chain in ["TRA", "TRB"]:
        sub = chains[chains["chain"] == chain]
        for gene_col in ["v_gene", "j_gene"]:
            for level in ["chain", "donor"]:
                r = test_gene_usage(sub, gene_col, level)
                if len(r):
                    r.insert(0, "chain_type", chain)
                    r.insert(1, "gene_type", gene_col)
                    results.append(r)
    gene_tests = pd.concat(results, ignore_index=True)
    gene_tests.to_csv(TABLES / "gene_usage_tests.csv", index=False)

    print(f"\n--- Gene usage: {len(gene_tests)} tests ---")
    for level in ["chain", "donor"]:
        sub = gene_tests[gene_tests["level"] == level]
        sig = sub[sub["p_adj"] < 0.05]
        print(f"{level:6s} level: {len(sig)} of {len(sub)} genes at FDR < 0.05")
    sig = gene_tests[gene_tests["p_adj"] < 0.05]
    if len(sig):
        cols = ["chain_type", "gene_type", "gene", "level", "p_adj",
                "freq_HC", "freq_newT1D", "freq_T1D"]
        print(sig[cols].to_string(index=False))

    # Usage frequencies, for the figure.
    usage = (chains.groupby(["chain", "v_gene", "study_group"], observed=True)
                   .size().rename("n").reset_index())
    usage["freq"] = usage.groupby(["chain", "study_group"], observed=True)["n"] \
                         .transform(lambda s: s / s.sum())
    usage.to_csv(TABLES / "gene_usage_matrix.csv", index=False)

    # --- CDR3 length --------------------------------------------------------
    rows = []
    for chain in ["TRA", "TRB"]:
        sub = chains[chains["chain"] == chain]

        samples = [sub.loc[sub["study_group"] == g, "cdr3_len"].values
                   for g in GROUPS]
        h, p = stats.kruskal(*samples)
        rows.append({"chain": chain, "level": "chain", "H": round(h, 3), "p": p,
                     **{f"median_{g}": float(np.median(s))
                        for g, s in zip(GROUPS, samples)},
                     **{f"n_{g}": len(s) for g, s in zip(GROUPS, samples)}})

        # Donor level: mean CDR3 length per donor, then compare those means.
        per_donor = (sub.groupby(["donor", "study_group"], observed=True)
                        ["cdr3_len"].mean().reset_index())
        samples_d = [per_donor.loc[per_donor["study_group"] == g, "cdr3_len"].values
                     for g in GROUPS]
        h, p = stats.kruskal(*samples_d)
        rows.append({"chain": chain, "level": "donor", "H": round(h, 3), "p": p,
                     **{f"median_{g}": round(float(np.median(s)), 2)
                        for g, s in zip(GROUPS, samples_d)},
                     **{f"n_{g}": len(s) for g, s in zip(GROUPS, samples_d)}})

    len_tests = pd.DataFrame(rows)
    len_tests.to_csv(TABLES / "cdr3_length_tests.csv", index=False)

    print("\n--- CDR3 length ---")
    print(len_tests.to_string(index=False))
    print(f"\nWrote tables to {TABLES}")
    print("Next: python code/04_motifs.py")


if __name__ == "__main__":
    main()
