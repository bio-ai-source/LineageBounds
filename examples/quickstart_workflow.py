"""End-to-end practitioner walkthrough for LineageBounds.

Run from the repository root:
    python examples/quickstart_workflow.py

Demonstrates five common research tasks:
  1. Single-marker / single-clone gain bounds (plus branch stratification & error allowances)
  2. Analyzing expression losses by exchanging positive and negative states
  3. Multigene shared-founder bounds (why joint assignment beats separate minima)
  4. Cross-modality marker bounds (protein gains arising from RNA-positive founders)
  5. Hidden-founder concentration test & labeling budget planning for partial lineage tracing
"""
from collections import Counter
from pathlib import Path
import json
import sys

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from lineagebounds import (
    PartialRecord,
    branch_minimum,
    concentration,
    joint_curve,
    marker_gains,
    minimum_gains,
    related_pairs,
    shared_gains,
)


def summarize_cell_table(cell_rows):
    """Convert cell-level records [(family_id, state), ...] into LineageBounds families.

    state: 1 = positive, 0 = negative, -1 (or None) = unresolved.
    Returns (family_ids, families) where each family entry is [size, positive, negative].
    """
    counts = {}
    for fam_id, state in cell_rows:
        entry = counts.setdefault(fam_id, [0, 0, 0])
        entry[0] += 1
        if state == 1:
            entry[1] += 1
        elif state == 0:
            entry[2] += 1
    ids = sorted(counts)
    return ids, [counts[k] for k in ids]


def demo_single_marker_and_allowances():
    print("=== 1. Single-Marker Bounds, Branch Labels & Error Allowances ===")
    pal1 = json.loads((ROOT / "examples" / "PAL-1.json").read_text(encoding="utf-8"))
    res = minimum_gains(pal1["N"], pal1["R"], pal1["families"])
    print(f"PAL-1 (N={pal1['N']} founders, R={pal1['R']} positive/unresolved):")
    print(f"  Positive endpoints:        {res['positive']}")
    print(f"  Bound from sizes alone:    {res['sizes']}")
    print(f"  Bound with occupancy:      {res['occupied']}")
    print(f"  Bound from family states:  {res['families']} (in >= {res['contributing']} families)")
    print(f"  Mixed families (neg fdr):  >= {res['mixed']}")
    print(f"  Upper bound on gains:      <= {res['maximum']}")

    # Branch-stratified bound
    branches = [
        (n, r, [f for f, b in zip(pal1["families"], pal1["branch"]) if b == label])
        for label, (n, r) in pal1["founders"].items()
    ]
    print(f"  Bound with branch labels:  {branch_minimum(branches)}")

    # Sensitivity allowance: e.g., +1 omitted positive founder and up to 2 false-positive endpoints
    robust = minimum_gains(pal1["N"] + 1, pal1["R"] + 1, pal1["families"])
    print(f"  With +1 omitted founder and 2 false positives: >= {max(0, robust['families'] - 2)} gains\n")


def demo_cell_table_and_losses():
    print("=== 2. From Cell-Level Table to Gains & Losses ===")
    # Toy barcoding/imaging table: (clone_id, state) where 1=high, 0=low, -1=unresolved
    cells = [
        ("clone_A", 1), ("clone_A", 1), ("clone_A", 0), ("clone_A", 0),
        ("clone_B", 1), ("clone_B", 1), ("clone_B", 1),
        ("clone_C", 1), ("clone_C", 0), ("clone_C", -1),
        ("clone_D", 0), ("clone_D", 0), ("clone_D", 0),
    ]
    _, families = summarize_cell_table(cells)
    # Suppose N=5 founders (one left no descendants), R=1 initially high founder
    gain_bounds = minimum_gains(N=5, R=1, families=families)
    print(f"  Gains (0 -> 1) with R=1 initially high founder: >= {gain_bounds['families']} gains in >= {gain_bounds['contributing']} clones")

    # To bound losses (1 -> 0), swap positive and negative counts and set R_loss = founders that were low or unresolved
    swapped_families = [[size, neg, pos] for size, pos, neg in families]
    loss_bounds = minimum_gains(N=5, R=1, families=swapped_families)
    print(f"  Losses (1 -> 0) if R_low=1 initially low/unresolved founder: >= {loss_bounds['families']} losses in >= {loss_bounds['contributing']} clones\n")


def demo_multigene_shared():
    print("=== 3. Multigene Shared-Founder Assignment ===")
    try:
        # Founder 0 expresses gene A only; founder 1 expresses gene B only.
        # Family 0 has 1 cell expressing both A and B; Family 1 is negative for both.
        X = [
            [1, 0],  # gene A across 2 founders
            [0, 1],  # gene B across 2 founders
        ]
        T = [
            [1, 0],  # gene A positive counts across 2 anonymous families
            [1, 0],  # gene B positive counts across 2 anonymous families
        ]
        sep = sum(minimum_gains(2, sum(x), [[max(t), v, 0] for v in t])["families"] for x, t in zip(X, T))
        joint = shared_gains(X, T)
        print(f"  2-gene toy example: sum of separate minima = {sep}, shared-founder minimum = {joint}")

        # Larger 3-gene, 4-founder example with branch restrictions
        X3 = [
            [1, 1, 0, 0],
            [1, 0, 1, 0],
            [0, 0, 1, 1],
        ]
        T3 = [
            [0, 3, 2, 0],
            [2, 0, 2, 1],
            [3, 1, 0, 0],
        ]
        g_unrestricted = shared_gains(X3, T3)
        g_branched = shared_gains(
            X3,
            T3,
            founder_branches=["anterior", "anterior", "posterior", "posterior"],
            family_branches=["anterior", "posterior", "anterior", "posterior"],
        )
        print(f"  3-gene example: shared minimum = {g_unrestricted} (unrestricted), {g_branched} (with branch labels)\n")
    except ImportError:
        print("  Skipped: install numpy and scipy (`pip install lineagebounds[multigene]`) for shared_gains.\n")


def demo_cross_modality():
    print("=== 4. Cross-Modality Marker Bounds (Early RNA -> Later Protein Gains) ===")
    # MS lineage in HLH-2: 16 founders, all 16 have hlh-2 RNA (D=16), 1 has HLH-2 protein (R=1)
    positive_counts = [0] * 6 + [1] * 2 + [2] * 6 + [3, 4]
    min_rna_pos_gains = marker_gains(positive_counts, D=16, R=1)
    print(f"  Total positive descendants: {sum(positive_counts)}")
    print(f"  Certified protein gains from RNA-positive, protein-negative founders: >= {min_rna_pos_gains}\n")


def demo_concentration_and_experimental_design():
    print("=== 5. Concentration Test & Labeling Budget Design (ALR-1 & HLH-2) ===")
    alr1 = json.loads((ROOT / "examples" / "ALR-1.json").read_text(encoding="utf-8"))
    alr_e, alr_s = concentration(alr1["N"], alr1["R"], alr1["families"], branch=alr1["branch"], weight=2)
    print(f"  ALR-1 (RW10757) hidden-founder concentration: min e-value = {alr_e:,.1f} (>> 3,200 FWER cutoff), min shortfall = {alr_s:.1f} mixed families")

    hlh2 = json.loads((ROOT / "examples" / "HLH-2.json").read_text(encoding="utf-8"))
    N, R, families, branch = hlh2["N"], hlh2["R"], hlh2["families"], hlh2["branch"]

    # Joint frontier of gains vs mixed families from negative founders
    frontier = joint_curve(N, R, families)
    print(f"  HLH-2 joint frontier sample: J=8 mixed -> >= {frontier[8]} gains; J=26 mixed -> >= {frontier[26]} gains")

    # Hidden-founder concentration test
    e_val, shortfall = concentration(N, R, families, branch=branch, weight=2)
    print(f"  HLH-2 concentration within families: min e-value = {e_val:.4g}, min shortfall = {shortfall:.1f} mixed families")

    # Experimental design: 48 mixed families already grouped, 90 positive cells ungrouped
    grouped = [p for _, p, q in families if p and q]
    ungrouped_counts = [p for _, p, q in families if p and not q]
    design = PartialRecord(N, R, grouped, sum(ungrouped_counts), gains=45, mixed=15)
    print(f"  Testing H0: <=45 gains & <=15 mixed families from negative founders:")
    print(f"    Minimum related pairs required under H0: {design.minimum_pairs()} (observed: {related_pairs(ungrouped_counts)})")
    print(f"    Error-free labeling budget (recorded):   {design.budget(ungrouped_counts)} cells")
    print(f"    Error-free labeling budget (cap=8):      {design.budget(cap=8)} cells")
    for k in (20, 30, 40, 45):
        crit, size = design.test(k, alpha=0.05)
        pwr = design.power(ungrouped_counts, k, alpha=0.05)
        print(f"    k={k:2d} labels -> reject at >= {crit:2d} required gains (exact size={size:.4f}, power={pwr:.1%})")


if __name__ == "__main__":
    demo_single_marker_and_allowances()
    demo_cell_table_and_losses()
    demo_multigene_shared()
    demo_cross_modality()
    demo_concentration_and_experimental_design()
