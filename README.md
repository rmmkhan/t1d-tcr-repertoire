# Islet-antigen-reactive TCR repertoires across type 1 diabetes stages

A re-analysis of published T cell receptor (TCR) sequences from people with
type 1 diabetes (T1D), asking whether receptor gene usage and CDR3 sequence
features differ between healthy donors, people newly diagnosed with T1D, and
people with established disease.

**Main result.** Thirty-five of 144 receptor gene segments appear to be used
differently between disease stages when each receptor chain is treated as an
independent observation. None of them remains significant when the donor is
used as the unit of observation. The apparent differences are an artefact of
pseudoreplication: receptor chains cluster within donors, and clonally
expanded T cells contribute many near-identical receptors from one person.

BIOM/CIS/MTR 5350 final project.

---

## The question

Self-reactive T cells destroy insulin-producing beta cells in T1D, and the
receptors they carry have been sequenced in many studies. If T1D involves
recurrent, shared receptor features, those features should differ between
people at different stages of disease.

This project asks:

> Do islet-antigen-reactive TCR repertoires differ in V/J gene usage or CDR3
> length between healthy controls, new-onset T1D and established T1D?

and, because the first analysis produced a cautionary answer:

> Are apparent stage differences robust to the fact that receptor chains are
> not independent observations?

---

## Data

All data come from a single published study:

> Linsley PS, Nguyen QA, Rosasco MG, et al. *Germline-like TCR-alpha chains
> shared between autoreactive T cells in blood and pancreas.*
> Nature Communications 15:4971 (2024).
> https://doi.org/10.1038/s41467-024-48833-w

The authors isolated islet-antigen-reactive (IAR) CD4+ memory T cells from
donor blood using a CD154 activation-induced marker assay, then sequenced
paired TCR alpha and beta chains from single cells.

**Why one study rather than several.** Assembling TCRs from multiple
databases would confound donor group with sequencing protocol, sorting
strategy and curation. Once cases come from one source and controls from
another, no statistical method separates biology from batch. This study
contains cases and controls collected and processed together.

### Where the file comes from

The paper's Data Availability statement points to a public GitHub repository
holding the files behind its figures:

```
https://github.com/BenaroyaResearch/Germline-like-TCR-alpha-chains-shared-between-autoreactive-T-cells-in-blood-and-pancreas
```

`code/01_get_data.py` clones that repository **at a pinned commit**
(`3378f9d8`) and copies out one file,
`Supplementary_tables/Table_S2_Compiled_and_filtered_TCR_sequences_used_in_this_study.csv`.
The script verifies the commit before proceeding and exits if it does not
match, so a stale or altered copy cannot silently enter the analysis.

Raw sequencing profiles are also deposited in GEO (GSE182870, GSE256481), but
this project deliberately works from the authors' processed table rather than
reprocessing reads.

### Which donors are analysed, and which are excluded

The dataset contains two cohorts stimulated differently: Cohort 1 with a pool
of 35 immunodominant peptides restricted to high-risk HLA class II alleles,
Cohort 2 with HLA-agnostic overlapping peptide libraries covering whole islet
proteins. Which T cells an assay recovers depends on which peptides were
shown to them, so the two protocols do not sample the same repertoire.

Donor group is almost perfectly confounded with cohort:

| Group | Cohort 1 | Cohort 2 |
|---|---|---|
| HC, T1D | yes | — |
| 1AAb, 2AAb, AAbNeg | — | yes |
| newT1D | 26 donors | 11 donors |

**This analysis uses Cohort 1 only.** The at-risk groups (1AAb, 2AAb,
AAbNeg) are excluded because their autoantibody status cannot be separated
from their stimulation protocol. This is a design decision, not an omission.

### Analysis set

After filtering (see `code/02_clean_data.py`):

| Group | Donors | TRA chains | TRB chains |
|---|---|---|---|
| HC (healthy control) | 11 | 388 | 361 |
| newT1D (within 3 months of diagnosis) | 26 | 1480 | 1429 |
| T1D (established, mean 3.8 years) | 16 | 862 | 824 |

5,344 chains from 2,797 cells and 53 donors.

iNKT and MAIT cells were removed by the authors before deposit, so this
pipeline does not repeat that step.

---

## Running the analysis

```bash
git clone https://github.com/rmmkhan/t1d-tcr-repertoire.git
cd t1d-tcr-repertoire
pip install -r requirements.txt

python code/01_get_data.py      # downloads the source table (~290 MB clone)
python code/02_clean_data.py    # filters to the analysis set
python code/03_descriptive.py   # statistical tests
python code/04_figure.py        # builds the display figure
```

Run the scripts in order; each depends on the previous one's output and will
exit with a message if it is missing. Total runtime is about two minutes, most
of it the initial clone.

---

## Repository layout

```
t1d-tcr-repertoire/
├── README.md
├── requirements.txt
├── code/
│   ├── 01_get_data.py        clone source repo at pinned commit, extract table
│   ├── 02_clean_data.py      filter to Cohort 1, validate CDR3s, write tidy table
│   ├── 03_descriptive.py     gene usage and CDR3 length tests, chain and donor level
│   └── 04_figure.py          four-panel display figure
├── data/                     not tracked by git; regenerated by 01_get_data.py
│   ├── raw/                  linsley2024_TableS2.csv
│   ├── processed/            tcr_chains.csv, qc_report.txt
│   └── .upstream/            scratch clone of the source repository
└── results/
    ├── tables/
    │   ├── gene_usage_tests.csv      every gene tested, both levels, FDR-adjusted
    │   ├── gene_usage_matrix.csv     usage frequencies for plotting
    │   └── cdr3_length_tests.csv     length comparisons
    └── figures/
        ├── figure1.png
        └── figure1.pdf
```

**Data is not committed.** It is regenerated by `01_get_data.py`, it is not
mine to redistribute, and the upstream clone exceeds GitHub's file size
limits. `data/` is listed in `.gitignore`.

---

## Methods

### Cleaning (`02_clean_data.py`)

Four filters, each counted in `data/processed/qc_report.txt`:

1. Cohort 1 only — 2,310 rows removed
2. Groups HC, newT1D, T1D — 0 rows (Cohort 1 contains only these)
3. Alpha and beta chains only — 23 gamma-delta rows removed
4. CDR3 junction validity — 50 rows removed

Junctions must use only the 20 standard amino acids, begin with the conserved
cysteine, end in phenylalanine or tryptophan, and be 5–30 residues long, per
IMGT junction conventions. Of the 50 removed, 43 lacked a trailing F/W and 7
lacked a leading C; these are typically assembly artefacts.

Allele suffixes are stripped (`TRBV9*01` → `TRBV9`) so that genes called at
different resolutions are counted together. In this dataset the gene calls
are already allele-free, so the step changes nothing; it is retained as a
guard against format changes upstream.

### Statistics (`03_descriptive.py`)

**Gene usage.** Each gene is tested with a chi-square test on a 3 × 2
contingency table (three groups × this gene vs all other genes), with
Benjamini-Hochberg correction across genes. With roughly 45 TRAV and 50 TRBV
genes, uncorrected testing would be expected to yield several false positives.
Fisher's exact test replaces chi-square where expected counts fall below 5.
Genes observed fewer than 10 times are not tested.

**CDR3 length.** Kruskal-Wallis, not ANOVA: CDR3 lengths are discrete and
non-normal.

**Two units of observation.** Every test is run twice.

- *Chain level* — each receptor chain counts once. Maximum sensitivity, but
  treats chains from one donor as independent when they are not.
- *Donor level* — a gene counts once per donor that used it; CDR3 lengths are
  averaged within donor first. The unit of observation becomes the donor,
  which is what was actually sampled.

Reporting both is the central methodological point of the project. A result
present at chain level and absent at donor level is driven by a small number
of donors and is described that way.

---

## Results

```
Gene usage, 284 tests:
  chain level:  35 of 144 genes significant at FDR < 0.05
  donor level:   0 of 140 genes significant at FDR < 0.05

CDR3 length (TRA):
  chain level:  p = 2.2e-05
  donor level:  p = 0.52
```

Significant-by-chain hits break down as 8 TRAV, 11 TRAJ, 11 TRBV and 5 TRBJ —
the collapse is not confined to one chain or to V genes.

### Display item: `results/figures/figure1.pdf`

- **A** TRBV gene usage by stage. The groups look different.
- **B** All 284 tests, chain-level significance against donor-level
  significance. Thirty-five genes cross the threshold on one axis and none on
  the other.
- **C** CDR3β length: the chain-level distribution against per-donor means.
- **D** Why. Of 131 TRBV7-2 chains, two donors supply 51 — 65% of all
  established-T1D chains for that gene. That concentration produced the
  chain-level p-value of 5 × 10⁻¹⁰.

### Interpretation

In this cohort, islet-reactive repertoires from healthy, new-onset and
established donors do not differ detectably in V/J gene usage or CDR3 length
once the donor is the unit of observation. Whatever distinguishes autoimmune
from non-autoimmune islet-reactive T cells here is not visible at the level of
coarse gene usage.

The methodological result is the more transferable one: the standard
chain-level analysis would have reported 35 stage-associated gene segments,
several at p < 10⁻⁵, and all of them are artefacts of counting non-independent
observations.

### Limitations

- 11 healthy donors is a small comparison group; a real but modest difference
  could go undetected at donor level.
- Cohort 1 donors were selected for high-risk HLA class II alleles, so these
  repertoires are not representative of the general population.
- Only gene usage and CDR3 length were tested. Sequence-level motifs and
  receptor clustering were not, and could carry stage information that these
  summary features do not.
- The at-risk stages, the biologically most interesting window, are excluded
  for the confounding reason described above.

---

## Versions

Results were produced with Python 3.13.18, pandas 3.0.5, numpy 2.5.3,
scipy 1.18.1, statsmodels 0.15.0, matplotlib 3.11.2 and openpyxl 3.1.5.
`requirements.txt` gives minimum versions rather than exact pins.

## References

1. Linsley PS, Nguyen QA, Rosasco MG, et al. Germline-like TCR-alpha chains
   shared between autoreactive T cells in blood and pancreas.
   *Nature Communications* 15:4971 (2024).
   https://doi.org/10.1038/s41467-024-48833-w
2. Linsley PS, Barahmand-pour-Whitman F, Balmas E, et al. Autoreactive T cell
   receptors with shared germline-like alpha chains in type 1 diabetes.
   *JCI Insight* 6:e151349 (2021). https://doi.org/10.1172/jci.insight.151349
3. Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical
   and powerful approach to multiple testing. *J R Stat Soc B* 57:289 (1995).
4. Lefranc MP, et al. IMGT, the international ImMunoGeneTics information
   system. *Nucleic Acids Res* 37:D1006 (2009).
