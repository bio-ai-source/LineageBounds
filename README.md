# LineageBounds

**Model-free partial-identification bounds, clonal concentration tests, and labeling budgets for expression gains across incomplete cell lineages.**

[![Python 3.11+](https://img.shields.io/badge/python-3.11%2B-blue.svg)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)
[![Core Dependencies: Standard Library Only](https://img.shields.io/badge/core%20deps-stdlib%20only-brightgreen.svg)](pyproject.toml)

> Official installable software toolkit and full offline reproducibility suite for:
> **LineageBounds identifies expression gains across incomplete cell lineages**
> Haihui Huang\*, Meng Zhang, Dingkui Kang, Yanan Zhou, and Yong Liang\* (*Genome Research*, Methods, submitted).

---

## Why Use LineageBounds?

In developmental biology, single-cell transcriptomics, live reporter imaging, and clonal barcoding experiments, the population-wide fraction of cells expressing a gene (or occupying a cell state) can **decline** over time even as many new lineages actively turn that gene on—because expressing and non-expressing lineages proliferate at different rates. Meanwhile, destructive assays (e.g., scRNA-seq with heritable barcodes such as LARRY, DARLIN, or somatic mitochondrial variants) often group late descendants into clonal families **without observing the earlier state of each family's founder**.

**LineageBounds** is a lightweight Python tool that turns anonymous clonal/family composition into **model-free, finite-sample exact guarantees** holding across *every* ancestor–descendant history compatible with your data:

1. **Certify unavoidable expression gains or losses (`minimum_gains`, `branch_minimum`, `joint_curve`):** Computes sharp lower and upper bounds on newly positive descendants (and distinct gaining families) without parametric proliferation or smoothness assumptions—and provides a feasibility floor to check trajectory/transport point estimators (such as proportional extrapolation, two-state models, or LineageOT).
2. **Multiply identifiability across multigene panels (`shared_gains`):** Enforces that all genes measured in one family descend from a single founder profile and that distinct families descend from distinct founders (raising certified gains from 39.2% to 91.1% across 7,220 *C. elegans* genes, and 96.2% with branch labels).
3. **Link early markers to later state changes across assays (`marker_gains`):** Certifies how many late protein or fate gains must arise from founder positions carrying an earlier transcript or chromatin marker, even from unpaired marginal counts.
4. **Test clonal/family concentration when founder states are hidden (`concentration`):** Computes exact finite-sample e-values (controlling family-wise error under arbitrary dependence across profiles) to detect whether gains cluster within families rather than arising uniformly among negative-founder descendants.
5. **Design partially labeled lineage-tracing experiments (`PartialRecord`):** Computes exact finite-sample hypothesis tests, power curves, and error-free labeling budgets telling you **how many additional cells need clonal labels** to rule out a proposed biological ceiling on gains.

---

## Table of Contents

- [Installation](#installation)
- [Mapping Your Experiment to LineageBounds](#mapping-your-experiment-to-lineagebounds)
- [Quick Start 1: Command-Line Tool (No Coding Required)](#quick-start-1-command-line-tool-no-coding-required)
- [Quick Start 2: Python Workflows for Your Own Data](#quick-start-2-python-workflows-for-your-own-data)
  - [1. Convert a cell-level CSV / DataFrame into LineageBounds inputs](#1-convert-a-cell-level-csv--dataframe-into-lineagebounds-inputs)
  - [2. Single-marker gains, expression losses, and error allowances](#2-single-marker-gains-expression-losses-and-error-allowances)
  - [3. Multigene shared-founder bounds](#3-multigene-shared-founder-bounds)
  - [4. Cross-modality early-marker to late-gain bounds](#4-cross-modality-early-marker-to-late-gain-bounds)
  - [5. Clonal concentration test (hidden founder states)](#5-clonal-concentration-test-hidden-founder-states)
  - [6. Experimental design: exact tests & labeling budgets](#6-experimental-design-exact-tests--labeling-budgets)
- [Python API Reference](#python-api-reference)
- [Practical Guidelines & FAQ](#practical-guidelines--faq)
- [Reproducing the Manuscript Results & Source Data](#reproducing-the-manuscript-results--source-data)
- [Repository Structure](#repository-structure)
- [Citation, License & Contact](#citation-license--contact)

---

## Installation

LineageBounds requires **Python 3.11 or later**.
- All single-marker bounds, joint frontiers, cross-modality bounds, concentration tests, and partial-tracing experimental designs use the **Python standard library only** (zero third-party dependencies).
- Multigene shared-founder assignment (`shared_gains`) additionally requires `numpy` and `scipy`.
- Full manuscript reproduction additionally uses `pandas`, `matplotlib`, and `openpyxl`.

### Option A: Install directly from GitHub (recommended for users)

```bash
# Core tool (single-marker bounds, concentration test, experimental design; zero external deps)
pip install "git+https://github.com/bio-ai-source/LineageBounds.git"

# With multigene shared_gains support (NumPy + SciPy)
pip install "lineagebounds[multigene] @ git+https://github.com/bio-ai-source/LineageBounds.git"
```

### Option B: Clone locally (for both tool use and paper reproduction)

```bash
git clone https://github.com/bio-ai-source/LineageBounds.git
cd LineageBounds

# Install package + `lineagebounds` CLI
pip install ".[multigene]"

# Or install the full manuscript reproduction environment
pip install -r requirements.txt
pip install -e .
```

### Verify installation

```bash
lineagebounds --version
lineagebounds examples/PAL-1.json
lineagebounds examples/ALR-1.json
python examples/quickstart_workflow.py
```

*(You can also run `python lineagebounds.py examples/PAL-1.json` directly from the repository root without running `pip install`.)*

---

## Mapping Your Experiment to LineageBounds

LineageBounds compares an earlier time point (**founders**) with a later time point (**retained descendants grouped into anonymous families**):

- **$N$ (founders):** Total founders present at the earlier time point, including founders that leave no retained descendants at the later time point.
- **$R$ (potentially positive founders):** Founders that are **positive or unresolved** at the earlier time point ($0 \le R \le N$). Counting unresolved founders inside $R$ guarantees that every lower bound holds across all possible completions of missing calls.
- **`families`:** List of `[size, positive, negative]` counts for each retained family. Any unresolved endpoints (`size - positive - negative`) contribute to family size but are never counted as positive gains.
- **Gain:** A definitely positive descendant whose founder was definitely negative.

| Experimental Modality | Founders ($N, R$) | Families (`[size, pos, neg]`) | Primary Functions |
|---|---|---|---|
| **Live imaging / reporter embryos** | Cells at early landmark ($N$ total, $R$ positive/unresolved) | Descendants per founder at late landmark (founder links masked or unknown) | `minimum_gains`, `branch_minimum`, `joint_curve`, `concentration` |
| **Clonal barcoding + scRNA-seq** (LARRY, DARLIN, CellTag, mtDNA) | Clones returned to culture ($N$ late clones; sweep $R$ over plausible early positive fractions, e.g. $3\times$ sampled early rate) | Sequenced late cells sharing a barcode (`pos` = target cell type or gene+) | `minimum_gains`, `concentration`, `PartialRecord` |
| **Multigene / transcriptome panels** | $G \times N$ binary founder matrix `X` | $G \times N$ matrix `T` of positive descendant counts per family (zero-padded for empty families) | `shared_gains` |
| **Cross-modality (early RNA $\to$ late protein)** | $N$ founder positions, $D$ early-marker+ founders, $R$ early-reporter+/unresolved founders | Positive reporter descendant counts per family (length $N$, including zeros) | `marker_gains` |
| **Expression losses ($1 \to 0$)** | Set $R$ = founders **negative or unresolved** at early time | Swap positive and negative counts: `[size, neg, pos]` | Any single-marker function |
| **Quantitative fold-change criteria** (e.g., $>2\times$ induction) | Founder intensities + family endpoint intensities | Build founder $\times$ family change-cost matrix and solve linear assignment | `scipy.optimize.linear_sum_assignment` (see `systems/systems.py`) |

---

## Quick Start 1: Command-Line Tool (No Coding Required)

Prepare a JSON input file describing your record:

```json
{
  "N": 100,
  "R": 10,
  "families": [[4, 0, 4], [5, 4, 1], [4, 3, 1]],
  "branch": ["ABal", "ABpl", "C"],
  "founders": {"ABal": [16, 0], "ABpl": [16, 0], "C": [8, 8]}
}
```

- Required fields: `N`, `R`, and `families` (each entry is `[size, positive, negative]`; empty families may be omitted because `N` records the full founder count).
- Optional fields: `branch` (one stratum/branch label per family) and `founders` (`{label: [N_branch, R_branch]}`).

### 1. Certify gains with and without branch labels (`PAL-1.json`)

```bash
lineagebounds examples/PAL-1.json
```

```text
Founders 100, positive or unresolved 10. Endpoints 456, positive 47.
Certified gains: 0 from sizes, 9 with occupied families, 15 from families with cell states, 23 with branch labels.
At least 9 families contain a gain. At least 7 mixed families have negative founders.
Concentration within families: smallest e-value 0.3485, smallest shortfall -1.3 mixed families.
```

### 2. Detect clonal concentration of gains with hidden founder states (`ALR-1.json`)

```bash
lineagebounds examples/ALR-1.json
```

```text
Founders 100, positive or unresolved 2. Endpoints 453, positive 48.
Certified gains: 33 from sizes, 33 with occupied families, 37 from families with cell states, 37 with branch labels.
At least 11 families contain a gain. At least 7 mixed families have negative founders.
Concentration within families: smallest e-value 2.396e+04, smallest shortfall 15.5 mixed families.
```

Here, the minimum e-value ($23{,}959$) decisively exceeds the 160-profile family-wise threshold ($160 / 0.05 = 3{,}200$), certifying strong clonal concentration without knowing which two founders were initially positive.

### 3. Evaluate joint limits, exact tests, and labeling budgets (`HLH-2.json`)

When mixed families are grouped and the remaining positive cells are ungrouped, pass `--gains`, `--mixed`, and optional `--labels` / `--alpha`:

```bash
lineagebounds examples/HLH-2.json --gains 45 --mixed 15 --labels 45 --alpha 0.05
```

```text
Limits: 45 gains, 15 mixed families from negative founders
Record: 48 grouped mixed families, 90 ungrouped positive cells.
The limits require at least 244 related pairs among the ungrouped cells. The record contains 183.
Labels for a decision without error: 71.
With 45 labels, the exact test at level 0.05 rejects the limits at 35 or more required gains (size 0.0452, power 0.9169).
```

Add `--json` to emit machine-readable JSON for automated pipelines.

---

## Quick Start 2: Python Workflows for Your Own Data

A runnable script covering all workflows below is included at [`examples/quickstart_workflow.py`](examples/quickstart_workflow.py).

### 1. Convert a cell-level CSV / DataFrame into LineageBounds inputs

If your late-time data is a cell-level table (`clone_id`, `state` where `1` = positive, `0` = negative, `-1`/`NaN` = unresolved):

```python
import pandas as pd
from lineagebounds import minimum_gains

df = pd.read_csv("late_cells.csv")  # columns: cell_id, clone_id, state
fam_df = df.groupby("clone_id")["state"].agg(
    size="size",
    positive=lambda s: int((s == 1).sum()),
    negative=lambda s: int((s == 0).sum()),
)
families = fam_df[["size", "positive", "negative"]].to_numpy().tolist()

# N = total clones at early time (>= len(families)); R = upper allowance on early-positive clones
res = minimum_gains(N=len(families), R=25, families=families)
print(f"Certified gains: >= {res['families']} cells in >= {res['contributing']} clones (max <= {res['maximum']})")
```

### 2. Single-marker gains, expression losses, and error allowances

```python
from lineagebounds import minimum_gains, branch_minimum, joint_curve

# N=5 founders (one left no retained descendants), R=1 positive or unresolved founder
families = [[4, 2, 2], [3, 3, 0], [3, 1, 1], [3, 0, 3]]  # [size, pos, neg]
bounds = minimum_gains(N=5, R=1, families=families)
print(bounds)
# {'positive': 6, 'sizes': 2, 'occupied': 2, 'families': 3,
#  'contributing': 2, 'layers': [2, 1], 'mixed': 1, 'maximum': 6}

# Joint frontier: fewest gains at each attainable count of mixed families from negative founders
print(joint_curve(N=5, R=1, families=families))

# Robustness allowances:
# - u omitted positive founders or false-negative founders -> (N + u, R + u)
# - f false-positive endpoints -> subtract f from bounds['families'] (floored at 0)
robust_gains = max(0, minimum_gains(N=5 + 1, R=1 + 1, families=families)["families"] - 1)

# Expression LOSSES (1 -> 0): swap positive & negative counts; set R = initially negative/unresolved founders
loss_families = [[s, neg, pos] for s, pos, neg in families]
loss_bounds = minimum_gains(N=5, R=1, families=loss_families)
```

### 3. Multigene shared-founder bounds

When $G$ genes share the same $N$ founders and $N$ anonymous families (pad empty families with zero columns), `shared_gains` solves the exact linear assignment minimizing total gene–endpoint gains while keeping every founder's multigene expression vector intact:

```python
from lineagebounds import shared_gains

# Rows = genes, columns = founders (X, binary 0/1) or anonymous families (T, nonnegative integer counts)
X = [
    [1, 0],  # Gene A: founder 0 positive, founder 1 negative
    [0, 1],  # Gene B: founder 0 negative, founder 1 positive
]
T = [
    [1, 0],  # Family 0 has 1 positive cell for Gene A; Family 1 has 0
    [1, 0],  # Family 0 has 1 positive cell for Gene B; Family 1 has 0
]

# Each gene alone allows 0 gains, but no single founder can explain both genes in Family 0:
assert shared_gains(X, T) == 1

# Optional branch/subpopulation labels matching founders to families within strata:
total = shared_gains(
    X, T,
    founder_branches=["anterior", "posterior"],
    family_branches=["anterior", "posterior"],
)
```

### 4. Cross-modality early-marker to late-gain bounds

Given positive descendant counts across all $N$ families (including `0` for empty families), `marker_gains` certifies how many late gains must arise from founders positive for an earlier marker (e.g., cognate RNA) yet negative for the later assay (e.g., protein):

```python
from lineagebounds import marker_gains

# 16 founders: D=16 have cognate RNA at early time, R=1 has positive/unresolved protein reporter
positive_counts = [0] * 6 + [1] * 2 + [2] * 6 + [3, 4]
assert marker_gains(positive_counts, D=16, R=1) == 17

# If paired founder calls are known (e.g., exactly 15 RNA+, protein- founders), pass paired=15:
assert marker_gains(positive_counts, D=16, R=1, paired=15) == 17
```

### 5. Clonal concentration test (hidden founder states)

Test whether gains concentrate inside specific families/clones rather than occurring uniformly across descendants of negative founders—valid even when founder identities are hidden:

```python
from lineagebounds import concentration

# branch=None blocks by (size, resolved_count) only; passing branch labels blocks within branches
min_evalue, min_shortfall = concentration(N=100, R=2, families=families, branch=branches, weight=2)

# Multiple testing across M profiles at family-wise error rate alpha (no independence required):
# Reject if min_evalue >= M / alpha  (e.g., 160 / 0.05 = 3200)
```

### 6. Experimental design: exact tests & labeling budgets

Before investing in clonal barcoding or manual tracking, determine how many ungrouped positive cells must be labeled to evaluate a proposed upper limit on gains (`gains`) and mixed families (`mixed`):

```python
from lineagebounds import PartialRecord

# N=100 founders, R=40 positive/unresolved; 48 mixed families grouped, 90 positive cells ungrouped
design = PartialRecord(
    N=100, R=40,
    grouped=mixed_positive_counts,   # [] if no families are grouped yet
    ungrouped=90,                    # number of ungrouped positive cells
    gains=45,                        # proposed H0 upper limit on total gains
    mixed=15,                        # optional H0 upper limit on mixed families from negative founders
)

# 1. Minimum related pairs required under H0 (Theorem 1)
min_pairs = design.minimum_pairs()

# 2. Error-free labeling budget (Theorem 3)
k_exact_ref = design.budget(composition=expected_family_counts, errors=0)  # against a reference composition
k_exact_cap = design.budget(cap=8, errors=0)                             # against any composition with <= 8 cells/family

# 3. Exact finite-sample test and power at sample size k (Theorem 2)
critical_value, exact_size = design.test(k=45, alpha=0.05)
power = design.power(composition=expected_family_counts, k=45, alpha=0.05)

# 4. Score an actual labeled sample of k cells (given its observed family counts)
observed_required_gains = design.required(observed_sample_family_counts)
reject = observed_required_gains >= critical_value
```

---

## Python API Reference

| Category | Function / Class | Description |
|---|---|---|
| **Certify (single marker)** | `minimum_gains(N, R, families)` | Returns dict with `positive`, `sizes` ($H$), `occupied` ($\max\{H, L_1\}$), `families` ($G$), `contributing` ($L_1$), `layers` ($L_\ell$), `mixed`, and `maximum`. |
| **Certify (stratified)** | `branch_minimum(branches)` | Sums sharp family minima across branches/strata; `branches` is a list of `(N_b, R_b, families_b)`. |
| **Certify (joint trade-off)** | `joint_curve(N, R, families)` | Returns `{j: min_gains}` mapping each attainable number $j$ of mixed families from negative founders to its minimum gains. |
| **Certify (cross-modality)** | `marker_gains(positive_counts, D, R, paired=None)` | Sharp lower bound on gains originating from marker-positive, reporter-negative founders (unpaired margins or paired counts). |
| **Certify (multigene)** | `shared_gains(founder_calls, family_counts, founder_branches=None, family_branches=None)` | Sharp minimum total gene–endpoint gains across a gene panel under one shared one-to-one founder–family assignment (requires `numpy`, `scipy`). |
| **Test (concentration)** | `concentration(N, R, families, branch=None, weight=2)` | Returns `(min_evalue, min_shortfall)` over all valid placements of the $N-R$ negative founders. |
| **Design (partial labels)** | `PartialRecord(N, R, grouped, ungrouped, gains, mixed=None)` | Methods: `.spectra()`, `.minimum_pairs()`, `.required(sizes)`, `.budget(composition=None, cap=None, errors=0)`, `.tails(composition, k)`, `.test(k, alpha=0.05)`, `.power(composition, k, alpha=0.05)`. |
| **Design (primitives)** | `gain_excess(B, n, r, K)`, `least_concentrated(excess)`, `related_pairs(sizes)` | Computes capacity excesses $H_r(K)$, least-concentrated family sizes $g^*(K)$ (Theorem 1), and related pair counts $\sum \binom{g_j}{2}$. |
| **CLI / Reporting** | `report(record_dict, ...)`, `describe(result_dict)` | Computes and formats the full report printed by the `lineagebounds` CLI. |

---

## Practical Guidelines & FAQ

1. **What if the exact number of positive founders $R$ is unknown (e.g., destructive scRNA-seq barcoding)?**
   Treat $R$ as a sensitivity parameter and sweep across plausible upper bounds anchored by an early sister sample (as demonstrated in Figure 2G,H and `barcoding/barcoding.py`, where $R$ is swept from 0% to 30% of clones and highlighted at $3\times$ the sampled day-2 positive fraction). Every bound remains exact whenever $R \ge R_{\text{true}}$.
2. **Do barcode collisions (merged clones) invalidate the lower bounds?**
   No. Merging two distinct families into one barcode can only enlarge $\sum_{j \le R} t_{[j]}$ and therefore can only **lower or preserve** the certified minimum $G$. Merged clones also keep the concentration and sampling tests conservative.
3. **How do I account for omitted founders, split labels, or false-positive endpoint calls?**
   Every error mode has an exact closed-form adjustment (Supplemental Note S1): add $+1$ to $R$ for each omitted positive founder, false-negative founder, or split family label; subtract $f$ from $G$ for up to $f$ false-positive endpoints; pass `errors=e` to `PartialRecord.budget(...)` to tolerate up to $e$ label substitutions.
4. **How should I interpret single-gene bounds versus `shared_gains`?**
   `shared_gains` certifies the **total** gene–endpoint gains across the entire gene panel. For any individual gene in isolation, `minimum_gains` provides the guaranteed gene-specific lower bound (because distinct jointly optimal assignments can trade gains among genes).
5. **Can LineageBounds handle incomplete cell capture at the later time point?**
   Yes. Every bound applies directly to the **retained** endpoints observed in your dataset without requiring complete recovery of all descendants (Supplemental Fig. S2C).
6. **How can I use LineageBounds to audit trajectory or optimal-transport point estimators?**
   Compute `minimum_gains(...)['families']` per gene/marker and verify that your estimator's predicted gains never fall below this combinatorially unavoidable floor (see `estimators/compare.py` and Supplemental Table S5).

---

## Reproducing the Manuscript Results & Source Data

All compact processed inputs, precomputed numerical tables, figure/table scripts, and the consolidated figure source data workbook ([`Source_Data.xlsx`](Source_Data.xlsx)) are included in this repository so every reported number, table, and figure can be verified offline without network access.

> **Note for reviewers downloading the lightweight *Genome Research* Supplemental Code archive:** The journal `Supplemental_Code.zip` archives the frozen source code, example JSON records, and analysis/figure scripts (`*.py`), while the compact processed inputs, precomputed numerical tables, and `Source_Data.xlsx` are hosted here in the GitHub repository so `verify_all.py` runs completely offline.

### Level 1: Fast offline verification (~10–15 min on a single thread)

Rebuilds all derived tables in a temporary copy (skipping the 4,999-draw matched redistributions, figure PDF rendering, and Excel export) and checks numerical agreement against every released CSV table and exact character-for-character equality of all 13 LaTeX table bodies:

```bash
pip install -r requirements.txt
python -B verify_all.py --quick
```

### Level 2: Full offline verification (all tables, 13 vector PDF figures, and `Source_Data.xlsx`)

```bash
python -B verify_all.py
```

- Derived CSV tables are checked at relative tolerance `2e-9` (and `1e-5` / absolute `1e-6` for the pattern-search two-state estimator).
- All 13 LaTeX table bodies (`Table_1` and `Supplemental_Table_S1`–`S12`) are checked for exact equality.
- All 13 vector PDF figures (`Figure1`–`Figure6`, `Supplemental_Fig_S1`–`S7`) and `Source_Data.xlsx` are rebuilt offline.
- Pass `--simulate` to also regenerate the 32,000-dataset null-calibration archive (`calibration/results/concentration_null.csv`).
- Verify file digests independently against [`CHECKSUMS.sha256`](CHECKSUMS.sha256).

### Level 3: Rebuild compact inputs from raw public deposits (requires network access)

See [`DATA_SOURCES.md`](DATA_SOURCES.md) for all original public deposits (Zenodo 4737593, EPIC, GEO GSE126954 and GSE140802, Gene Ontology, ETH Research Collection, Chakrabarti et al. 2018), raw file SHA-256 digests, and exact rebuild commands (including refitting the LineageOT coupling in a separate environment via `estimators/requirements-lineageot.txt`).

### Manuscript Figure & Table Map

| Manuscript Item | Generation Script | Primary Result Files / Sheets |
|---|---|---|
| **Figure 1** | `figures/figure1.py` | `lineage_trees/hlh1_embryo.csv`, `lineage_trees/hlh1_branches.csv.gz`, `epic/HLH1_cells.csv`, `molecular1/cascade_cells.csv` |
| **Figure 2** | `figures/figure2.py` | `lineage_trees/traces.csv.gz`, `atlas/results/family_map.csv`, `transcriptome/results/ladder.csv`, `barcoding/results/` (incl. `populations.csv`) |
| **Figure 3** | `figures/figure3.py` | `transcriptome/results/` (incl. `ephrin.csv`), `shared/` (incl. `genes.csv`, `panels.csv`) |
| **Figure 4** | `figures/figure4.py` | `comparison/results/frontiers.csv`, `organization/` (incl. `alr1_rna.csv`), `lineage_trees/traces.csv.gz` |
| **Figure 5** | `figures/figure5.py` | `molecular/` (incl. `timing*.csv`), `lineage_trees/branch_traces.csv.gz`, `atlas/results/`, `transcriptome/results/` |
| **Figure 6** | `figures/figure6.py` | `partial/`, `atlas/results/design_budgets.csv`, `atlas/results/design_case_curves.csv` |
| **Supplemental Figs. S1–S7** | `figures/supplemental.py` | See script and [`DATA_DICTIONARY.md`](DATA_DICTIONARY.md) |
| **Table 1 & Tables S1–S12** | `tables/tables.py` | `tables/output/` (full-precision `.csv` and LaTeX `.tex` bodies) |
| **Note S3 (*pal-1* / *hlh-1*)** | `shared/pal_hlh.py` | `shared/pal_hlh.csv`, `shared/pal_hlh_families.csv`; `Source_Data.xlsx` sheets `S3_pair`, `S3_families` |
| **Consolidated Source Data** | `figures/source_data.py` | `Source_Data.xlsx` (indexed `Contents` tab + all panel and table sheets) |

To rerun the molecular and multigene analyses individually from the processed inputs:

```bash
python -B molecular1/analysis.py
python -B molecular1/cascade.py
python -B shared/analysis.py
python -B shared/relaxation.py
python -B shared/pal_hlh.py
python -B shared/genes.py
python -B molecular/analysis.py
python -B molecular/common.py
python -B molecular/timing.py
python -B organization/alr1_rna.py
python -B transcriptome/ephrin.py
python -B barcoding/barcoding.py --write
python -B figures/source_data.py
```

---

## Repository Structure

| Path | Description |
|---|---|
| `lineagebounds.py`, `pyproject.toml` | Core installable `lineagebounds` Python library and CLI (`lineagebounds`) |
| `examples/` | Ready-to-run JSON records (`PAL-1.json`, `ALR-1.json`, `HLH-2.json`), generator (`make_examples.py`), and end-to-end Python walkthrough (`quickstart_workflow.py`) |
| `verify_all.py`, `CHECKSUMS.sha256` | Automated offline verification suite and SHA-256 file manifest |
| `Source_Data.xlsx`, `DATA_DICTIONARY.md`, `DATA_SOURCES.md` | Consolidated figure/table source data workbook, column dictionary, and public dataset provenance |
| `atlas/`, `epic/` | *C. elegans* 4D protein (290 series) and EPIC promoter (187 series) reporter analyses |
| `transcriptome/`, `shared/` | Whole-transcriptome bounds (7,220 genes), GO enrichment, ephrin signaling, *pal-1*/*hlh-1* joint minimum, and shared assignments |
| `molecular1/`, `molecular/` | C-lineage muscle/epidermal modules, RNA-associated protein gains, sister-founder concordance, and onset timing |
| `comparison/`, `organization/`, `calibration/` | Related pairs, gains vs. mixed-family frontiers, matched redistributions, concentration e-values, ALR-1 recurrence, and null calibration |
| `partial/` | Exact tests, power calculations, and error-free labeling budgets for partially grouped records |
| `barcoding/`, `systems/` | Barcoded mouse hematopoietic progenitors (GSE140802), mouse ESC NANOG imaging, and HCT116 p53 imaging |
| `estimators/`, `tissue_checks/`, `lineage_trees/` | Comparator benchmarks (extrapolation, two-state models, parsimony, LineageOT), somatic RNA strata, and plotted tree traces |
| `theory/` | Exhaustive enumeration checks of all closed forms, Theorems 1–3, and cross-checks of `lineagebounds.py` |
| `tables/`, `figures/` | Table generators, vector figure scripts, and `Source_Data.xlsx` builder |

---

## Citation, License & Contact

If you use **LineageBounds** in your research, please cite:

```bibtex
@article{huang2027lineagebounds,
  title   = {LineageBounds identifies expression gains across incomplete cell lineages},
  author  = {Huang, Haihui and Zhang, Meng and Kang, Dingkui and Zhou, Yanan and Liang, Yong},
  journal = {Genome Research},
  year    = {2027},
  note    = {Submitted; software and reproducibility archive available at https://github.com/bio-ai-source/LineageBounds}
}
```

- **License:** MIT License (see [`LICENSE`](LICENSE)). Public biological datasets remain subject to their respective source licenses (see [`DATA_SOURCES.md`](DATA_SOURCES.md)).
- **Corresponding Authors:**
  - Haihui Huang ([tomyhwang@sgu.edu.cn](mailto:tomyhwang@sgu.edu.cn)), Shaoguan University & Chinese Medicine Guangdong Laboratory
  - Yong Liang ([yliang@szu.edu.cn](mailto:yliang@szu.edu.cn)), Chinese Medicine Guangdong Laboratory & Shenzhen University
- **Issues & Support:** Please open an issue at <https://github.com/bio-ai-source/LineageBounds/issues>.
