#!/usr/bin/env python3
"""Redraw supplementary figures S1 and S3 from the real-data results.

The committed figS1/figS2/figS3 were drawn from the discarded synthetic
tables. This script redraws the two that still have a question to answer, from
``data/derived/supplementary_results.json``:

S1  the retained Monte Carlo sampler against the exact closed form, per
    (population, locus) cell, beside each cell's predeclared five-SE bound.
S3  per-locus tolerance against tolerance pooled across loci.

figS2 (Monte Carlo convergence in the pair count N) is not redrawn. The
reported numbers are exact convolutions, so there is no N to converge.

Run ``scripts/run_supplementary_analyses.py`` first.

Usage::

    PYTHONPATH=src python scripts/make_supplementary_figures.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT / "src"))

RESULTS = PROJECT_ROOT / "data" / "derived" / "supplementary_results.json"
FIG_DIR = PROJECT_ROOT / "docs" / "manuscript" / "figures"
LOCI = ("A", "B", "DRB1")

#: Manuscript wording for each AFND population name. AFND's own ethnicity
#: field uses dated terms; the data keeps its labels, the figures do not.
LABELS = {
    "USA NMDP European Caucasian": "European Caucasian",
    "USA NMDP Chinese": "Chinese",
    "USA NMDP Korean": "Korean",
    "USA NMDP South Asian Indian": "South Asian Indian",
    "USA NMDP Middle Eastern or North Coast of Africa": "Middle Eastern /\nN. Africa",
    "USA NMDP African American pop 2": "African American",
    "USA NMDP Mexican or Chicano": "Mexican or Chicano",
    "USA NMDP Hispanic South or Central American": "Hispanic S./C.\nAmerican",
    "USA NMDP Caribean Hispanic": "Caribbean Hispanic",
}


def _setup() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.dpi": 140,
    })
    FIG_DIR.mkdir(parents=True, exist_ok=True)


def figure_validation(validation: dict) -> Path:
    """S1: sampler against the closed form, and the discrepancy per cell."""
    cells = validation["cells"]
    exact = np.array([c["exact_full_match"] for c in cells])
    observed = np.array([c["monte_carlo_full_match"] for c in cells])

    fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(10.4, 4.3))

    lo = min(exact.min(), observed.min()) * 0.8
    hi = max(exact.max(), observed.max()) * 1.25
    ax_a.plot([lo, hi], [lo, hi], color="#888888", lw=1, zorder=1,
              label="exact = sampled")
    for i, locus in enumerate(LOCI):
        sel = [j for j, c in enumerate(cells) if c["locus"] == locus]
        ax_a.scatter(exact[sel], observed[sel], s=34, zorder=2,
                     label=f"HLA-{locus}")
    ax_a.set_xscale("log")
    ax_a.set_yscale("log")
    ax_a.set_xlim(lo, hi)
    ax_a.set_ylim(lo, hi)
    ax_a.set_xlabel("Exact $P(m_\\ell = 2)$, closed form")
    ax_a.set_ylabel(f"Sampled, $N=${validation['n_pairs']:,} pairs")
    ax_a.set_title("(a) Sampler against the closed form", fontsize=10,
                   loc="left")
    ax_a.legend(frameon=False, fontsize=8)

    order = sorted(range(len(cells)),
                   key=lambda j: -cells[j]["max_abs_discrepancy"])
    disc = np.array([cells[j]["max_abs_discrepancy"] * 100 for j in order])
    labels = [f"{LABELS.get(cells[j]['population'], cells[j]['population'])}"
              f"  HLA-{cells[j]['locus']}".replace("\n", " ") for j in order]
    y = np.arange(len(order))
    ax_b.barh(y, disc, color="#4878a8", height=0.74)
    ax_b.set_yticks(y)
    ax_b.set_yticklabels(labels, fontsize=5.6)
    ax_b.invert_yaxis()
    ax_b.set_xlabel("Largest discrepancy (percentage points)")
    ax_b.set_title("(b) Per cell; all within the five-SE bound",
                   fontsize=10, loc="left")
    ax_b.spines["left"].set_visible(False)
    ax_b.tick_params(axis="y", length=0)

    fig.tight_layout()
    out = FIG_DIR / "figS1_validation"
    for ext in ("pdf", "png"):
        fig.savefig(f"{out}.{ext}", dpi=200)
    plt.close(fig)
    return out


def figure_alt_tau(alt_tau: dict) -> Path:
    """S3: per-locus tolerance beside tolerance pooled across loci."""
    per_pop = alt_tau["per_population"]
    order = sorted(per_pop, key=lambda p: -per_pop[p]["tau0"]["pooled"])
    x = np.arange(len(order))

    fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(10.8, 4.4),
                                     gridspec_kw={"width_ratios": [1.65, 1]})

    width = 0.2
    series = [(1, "pooled", "#4878a8", "$\\tau=1$, pooled"),
              (1, "per_locus", "#a8c4de", "$\\tau=1$, per locus"),
              (2, "pooled", "#b5503c", "$\\tau=2$, pooled"),
              (2, "per_locus", "#e0a89c", "$\\tau=2$, per locus")]
    for i, (tau, definition, color, label) in enumerate(series):
        values = [per_pop[p][f"tau{tau}"][definition] for p in order]
        ax_a.bar(x + (i - 1.5) * width, values, width, color=color, label=label)
    ax_a.set_yscale("log")
    ax_a.set_xticks(x)
    ax_a.set_xticklabels([LABELS.get(p, p) for p in order], rotation=35,
                         ha="right", fontsize=7.5)
    ax_a.set_ylabel("Compatibility probability")
    ax_a.set_title("(a) Per-locus tolerance is far more permissive than pooled",
                   fontsize=10, loc="left")
    ax_a.legend(frameon=False, fontsize=8, ncol=2)

    taus = [0, 1, 2]
    for definition, color, marker, label, dy in (
            ("pooled", "#4878a8", "o", "pooled across loci", 9),
            ("per_locus", "#b5503c", "s", "per locus", -14)):
        ratios = [alt_tau["gap"][f"tau{tau}"][definition]["ratio"] for tau in taus]
        ax_b.plot(taus, ratios, marker=marker, color=color, label=label)
        for tau, ratio in zip(taus, ratios):
            ax_b.annotate(f"{ratio:.2f}", (tau, ratio), textcoords="offset points",
                          xytext=(0, dy), ha="center", fontsize=7.5, color=color)
    ax_b.axhline(1.0, color="#888888", lw=0.9, ls=":")
    ax_b.set_xticks(taus)
    ax_b.set_xlabel("Tolerance $\\tau$ (allele mismatches)")
    ax_b.set_ylabel("Disparity ratio, best : worst")
    ax_b.set_ylim(0, 34)
    ax_b.set_title("(b) The ratio falls under both definitions", fontsize=10,
                   loc="left")
    ax_b.legend(frameon=False, fontsize=8)

    fig.tight_layout()
    out = FIG_DIR / "figS3_alt_tau"
    for ext in ("pdf", "png"):
        fig.savefig(f"{out}.{ext}", dpi=200)
    plt.close(fig)
    return out


def main() -> None:
    if not RESULTS.exists():
        raise SystemExit(f"{RESULTS} not found; "
                         "run scripts/run_supplementary_analyses.py first")
    results = json.loads(RESULTS.read_text())
    _setup()
    for out in (figure_validation(results["validation"]),
                figure_alt_tau(results["alt_tau"])):
        print(f"wrote {out.relative_to(PROJECT_ROOT)}.pdf and .png")


if __name__ == "__main__":
    main()
