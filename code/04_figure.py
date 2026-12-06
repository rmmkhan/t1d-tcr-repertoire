#!/usr/bin/env python3
"""
04_figure.py -- Build the display item of merit.

WHAT THE FIGURE ARGUES
----------------------
Islet-reactive TCR repertoires appear to differ between T1D disease stages when
every receptor chain is treated as an independent observation, and those
differences disappear when the donor is used as the unit of observation. The
four panels walk a reader through that claim:

  A  V gene usage differs visibly between groups        ("looks real")
  B  35 genes significant by chain, 0 by donor          ("isn't")
  C  the same collapse for CDR3 length                  ("not a one-off")
  D  two donors supply most of the top hit's chains     ("here's why")

DESIGN NOTES
------------
Colour: three ordered groups in a categorical palette checked for
colour-vision deficiency separation (Okabe-Ito derived: #0072B2 blue,
#D55E00 vermillion, #009E73 green). Group identity is also carried by
position and by direct labels, so colour is never the only cue.

Panel B is the centre of the figure. Each point is one gene tested twice;
the x axis is its chain-level significance and the y axis its donor-level
significance. Dashed lines mark FDR = 0.05. Points in the lower right are
genes that look significant only because chains were counted as independent.

Input : data/processed/tcr_chains.csv
        results/tables/gene_usage_tests.csv
        results/tables/cdr3_length_tests.csv
Output: results/figures/figure1.png  (300 dpi)
        results/figures/figure1.pdf  (vector, for the write-up)

Usage:
    python code/04_figure.py
"""

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")          # no display needed; write straight to file
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
CHAINS = REPO_ROOT / "data" / "processed" / "tcr_chains.csv"
TESTS = REPO_ROOT / "results" / "tables" / "gene_usage_tests.csv"
FIGDIR = REPO_ROOT / "results" / "figures"

GROUPS = ["HC", "newT1D", "T1D"]
LABELS = {"HC": "Healthy", "newT1D": "New-onset", "T1D": "Established"}
COLORS = {"HC": "#0072B2", "newT1D": "#D55E00", "T1D": "#009E73"}

FDR = 0.05
TOP_GENE = "TRBV7-2"      # most significant chain-level hit; used in panel D

plt.rcParams.update({
    "font.size": 8,
    "axes.titlesize": 9,
    "axes.labelsize": 8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 150,
})


def panel_a(ax, chains):
    """Grouped bars: TRBV gene usage frequency by group, top genes."""
    trb = chains[chains["chain"] == "TRB"]
    usage = pd.crosstab(trb["v_gene"], trb["study_group"], normalize="columns")
    usage = usage.reindex(columns=GROUPS)
    top = usage.sum(axis=1).sort_values(ascending=False).head(10).index
    usage = usage.loc[top]

    y = np.arange(len(top))
    height = 0.26
    for i, g in enumerate(GROUPS):
        ax.barh(y + (i - 1) * height, usage[g] * 100, height=height * 0.9,
                color=COLORS[g], label=LABELS[g])
    ax.set_yticks(y)
    ax.set_yticklabels(top)
    ax.invert_yaxis()
    ax.set_xlabel("Usage (% of chains)")
    ax.set_title("A   TRBV gene usage by stage", loc="left", fontweight="bold")
    ax.legend(frameon=False, fontsize=7, loc="lower right")


def panel_b(ax, tests):
    """Chain-level vs donor-level significance, one point per gene.

    Every gene segment tested is here: TRAV, TRAJ, TRBV and TRBJ, shown with
    different marker shapes so the reader can see the collapse is not confined
    to one chain or to V genes.
    """
    wide = tests.pivot_table(
        index=["chain_type", "gene_type", "gene"],
        columns="level", values="p_adj").dropna().reset_index()
    wide["segment"] = (wide["chain_type"]
                       + wide["gene_type"].str[0].str.upper())   # TRAV, TRAJ...
    wide["x"] = -np.log10(wide["chain"])
    wide["y"] = -np.log10(wide["donor"])
    thresh = -np.log10(FDR)
    wide["artefact"] = (wide["x"] > thresh) & (wide["y"] <= thresh)

    markers = {"TRAV": "o", "TRAJ": "^", "TRBV": "s", "TRBJ": "D"}
    for seg, marker in markers.items():
        sub = wide[wide["segment"] == seg]
        if not len(sub):
            continue
        ax.scatter(sub.loc[~sub["artefact"], "x"],
                   sub.loc[~sub["artefact"], "y"],
                   s=16, marker=marker, color="#9a9a9a", alpha=0.6,
                   linewidths=0)
        ax.scatter(sub.loc[sub["artefact"], "x"],
                   sub.loc[sub["artefact"], "y"],
                   s=24, marker=marker, color="#D55E00", alpha=0.9,
                   linewidths=0,
                   label=f"{seg} ({int(sub['artefact'].sum())})")

    # Headroom above the donor-level threshold, so the line is visible and
    # the empty region above it reads as "nothing reached significance here".
    ax.set_ylim(-0.08, thresh * 1.45)
    ax.axvline(thresh, ls="--", lw=0.8, color="#555555")
    ax.axhline(thresh, ls="--", lw=0.8, color="#555555")
    ax.text(ax.get_xlim()[1], thresh, "FDR 0.05 ", fontsize=6.5,
            color="#555555", va="bottom", ha="right")
    ax.text(0.5, 0.62,
            "no gene reaches significance\nwith the donor as unit",
            transform=ax.transAxes, fontsize=7, color="#555555",
            ha="center", va="center", style="italic")

    ax.set_xlabel("$-\\log_{10}$ FDR, chain as unit")
    ax.set_ylabel("$-\\log_{10}$ FDR, donor as unit")
    ax.set_title("B   All 284 tests, two units of observation",
                 loc="left", fontweight="bold")
    leg = ax.legend(frameon=False, fontsize=6.5, loc="upper left",
                    bbox_to_anchor=(0.0, 0.99), ncol=2,
                    title="Significant by chain only", title_fontsize=6.5,
                    handletextpad=0.2, columnspacing=0.8)
    leg._legend_box.align = "left"


def panel_c(ax, chains):
    """CDR3 length: chain-level spread behind, donor means in front."""
    trb = chains[chains["chain"] == "TRB"]
    positions = np.arange(len(GROUPS))

    parts = ax.violinplot(
        [trb.loc[trb["study_group"] == g, "cdr3_len"].values for g in GROUPS],
        positions=positions, widths=0.7, showextrema=False)
    for body, g in zip(parts["bodies"], GROUPS):
        body.set_facecolor(COLORS[g])
        body.set_alpha(0.25)
        body.set_linewidth(0)

    # One point per donor: the unit that the donor-level test actually uses.
    per_donor = (trb.groupby(["donor", "study_group"], observed=True)
                    ["cdr3_len"].mean().reset_index())
    rng = np.random.default_rng(0)      # fixed seed: jitter is reproducible
    for i, g in enumerate(GROUPS):
        vals = per_donor.loc[per_donor["study_group"] == g, "cdr3_len"].values
        ax.scatter(i + rng.uniform(-0.12, 0.12, len(vals)), vals,
                   s=18, color=COLORS[g], edgecolor="white", linewidth=0.5,
                   zorder=3)

    ax.set_xticks(positions)
    ax.set_xticklabels([LABELS[g] for g in GROUPS])
    ax.set_ylabel("CDR3$\\beta$ length (aa)")
    ax.set_title("C   CDR3 length: all chains vs donor means",
                 loc="left", fontweight="bold")
    ax.text(0.98, 0.03,
            "shaded: all chains\npoints: donor means",
            transform=ax.transAxes, fontsize=6.5, ha="right", va="bottom",
            color="#555555")


def panel_d(ax, chains):
    """Why panel B happens: one gene's chains, counted per donor."""
    sub = chains[chains["v_gene"] == TOP_GENE]
    counts = (sub.groupby(["donor", "study_group"], observed=True)
                 .size().rename("n").reset_index()
                 .sort_values("n", ascending=False))

    x = np.arange(len(counts))
    ax.bar(x, counts["n"],
           color=[COLORS[g] for g in counts["study_group"]], width=0.8)

    # Name only the donors that dominate; labelling all 37 would be unreadable.
    for i, row in enumerate(counts.itertuples()):
        if row.n >= 10:
            ax.text(i, row.n + 0.6, row.donor, fontsize=6.5,
                    ha="center", color="#333333")

    ax.set_xlabel(f"Donors contributing {TOP_GENE} chains "
                  f"(n={len(counts)}), ranked")
    ax.set_ylabel("Chains")
    ax.set_xticks([])
    ax.set_title(f"D   {TOP_GENE} chains concentrate in a few donors",
                 loc="left", fontweight="bold")

    # The chain-level test called this gene enriched in established T1D, so
    # quote the concentration within that group: that is what drove the result.
    top2 = counts["n"].head(2).sum()
    est = counts[counts["study_group"] == "T1D"]
    est_top2 = est["n"].head(2).sum()
    ax.text(0.97, 0.95,
            f"Top 2 donors: {top2}/{counts['n'].sum()} of all chains "
            f"({top2 / counts['n'].sum():.0%})\n"
            f"and {est_top2}/{est['n'].sum()} of established-T1D chains "
            f"({est_top2 / est['n'].sum():.0%})",
            transform=ax.transAxes, fontsize=6.5, ha="right", va="top")


def main():
    for f in (CHAINS, TESTS):
        if not f.exists():
            sys.exit(f"{f} not found. Run the earlier scripts first.")
    FIGDIR.mkdir(parents=True, exist_ok=True)

    chains = pd.read_csv(CHAINS)
    chains["study_group"] = pd.Categorical(chains["study_group"],
                                           categories=GROUPS, ordered=True)
    tests = pd.read_csv(TESTS)

    fig, axes = plt.subplots(2, 2, figsize=(7.2, 6.2))
    panel_a(axes[0, 0], chains)
    panel_b(axes[0, 1], tests)
    panel_c(axes[1, 0], chains)
    panel_d(axes[1, 1], chains)
    fig.tight_layout(pad=1.4)

    for ext in ("png", "pdf"):
        out = FIGDIR / f"figure1.{ext}"
        fig.savefig(out, dpi=300, bbox_inches="tight")
        print(f"Wrote {out}")


if __name__ == "__main__":
    main()
