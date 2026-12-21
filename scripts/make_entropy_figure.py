#!/usr/bin/env python3
"""Regenerate Figure 2 (allele diversity) from the imported real data.

The committed figure predates the real data and reports entropies from the
discarded synthetic tables, which contradict the current Results text.

Usage::

    PYTHONPATH=src python scripts/make_entropy_figure.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT / "src"))

from hla_sim.database import connect, load_dataset  # noqa: E402

LOCI = ("A", "B", "DRB1")
OUT = PROJECT_ROOT / "docs" / "manuscript" / "figures" / "fig2_allele_entropy"

#: Manuscript wording for each AFND population name. AFND's own ethnicity
#: field uses dated terms; the data keeps its labels, the figure does not.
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


def shannon_bits(freqs: np.ndarray) -> float:
    f = np.asarray(freqs, dtype=float)
    f = f[f > 0]
    f = f / f.sum()
    return float(-(f * np.log2(f)).sum())


def main() -> None:
    conn = connect(PROJECT_ROOT / "data" / "immu.sqlite3")
    rows = conn.execute(
        "SELECT dataset_id, population, locus FROM datasets "
        "WHERE population LIKE 'USA NMDP%'"
    ).fetchall()
    found: dict[str, dict[str, str]] = {}
    for dataset_id, population, locus in rows:
        found.setdefault(population, {})[locus] = dataset_id

    entropies = {
        population: {
            locus: shannon_bits(load_dataset(conn, ids[locus]).freqs) for locus in LOCI
        }
        for population, ids in found.items()
        if all(locus in ids for locus in LOCI)
    }
    order = sorted(entropies, key=lambda p: -np.mean(list(entropies[p].values())))

    x = np.arange(len(order))
    width = 0.26
    fig, ax = plt.subplots(figsize=(9.2, 4.4))
    for i, locus in enumerate(LOCI):
        ax.bar(x + (i - 1) * width, [entropies[p][locus] for p in order],
               width, label=f"HLA-{locus}")

    ax.set_xticks(x)
    ax.set_xticklabels([LABELS.get(p, p) for p in order], rotation=35,
                       ha="right", fontsize=8)
    ax.set_ylabel("Shannon entropy (bits)")
    ax.set_title("Allele-frequency diversity by registry group "
                 "(USA NMDP, two-field)", fontsize=10)
    ax.legend(frameon=False, ncol=3, fontsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_ylim(0, max(max(v.values()) for v in entropies.values()) * 1.18)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(f"{OUT}.{ext}", dpi=200)
    print(f"wrote {OUT}.pdf and {OUT}.png")
    for p in order:
        e = entropies[p]
        print(f"  {p:<48}" + "".join(f"{e[locus]:>7.2f}" for locus in LOCI))


if __name__ == "__main__":
    main()
