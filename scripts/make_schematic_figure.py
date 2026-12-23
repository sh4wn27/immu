#!/usr/bin/env python3
"""Redraw Figure 1, the concept schematic.

The committed schematic predates two decisions and contradicts both. Panel (a)
collapsed graft-versus-host disease and rejection into a single outcome box,
which is the conflation the Discussion now resolves: masking HLA on the donor
cell surface hides it from *recipient* recognition, so it acts in the
host-versus-graft direction only, while graft-versus-host disease runs the
other way and is untouched. Panel (c) described a Monte-Carlo pair simulation,
which the analysis no longer uses; compatibility is computed exactly.

Usage::

    PYTHONPATH=src python scripts/make_schematic_figure.py
"""
from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch  # noqa: E402

PROJECT_ROOT = Path(__file__).resolve().parent.parent
OUT = PROJECT_ROOT / "docs" / "manuscript" / "figures" / "fig1_schematic"


def main() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "figure.dpi": 140,
    })

    fig, ax = plt.subplots(figsize=(9.0, 7.6))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 10)
    ax.axis("off")

    def cell(cx, cy, color_epis, ring=False, radius=0.42):
        ax.add_patch(Circle((cx, cy), radius, facecolor="white",
                            edgecolor="black", linewidth=1.4, zorder=3))
        for theta in np.linspace(0, 2 * np.pi, 6, endpoint=False):
            ax.add_patch(Circle((cx + 0.32 * np.cos(theta),
                                 cy + 0.32 * np.sin(theta)), 0.068,
                                facecolor=color_epis, edgecolor="black",
                                linewidth=0.4, zorder=4))
        if ring:
            ax.add_patch(Circle((cx, cy), 0.60, facecolor="none",
                                edgecolor="#3a8ac0", linewidth=1.7,
                                linestyle=(0, (4, 2)), zorder=3))

    def box(cx, cy, w, h, text, fill="#f6f6f6", edge="#444444", fontsize=8.5):
        ax.add_patch(FancyBboxPatch((cx - w / 2, cy - h / 2), w, h,
                                    boxstyle="round,pad=0.04,rounding_size=0.15",
                                    facecolor=fill, edgecolor=edge,
                                    linewidth=1.2, zorder=3))
        ax.text(cx, cy, text, ha="center", va="center", fontsize=fontsize,
                zorder=4)

    def arrow(x0, y0, x1, y1, color="#222222", style="-|>", rad=0.0):
        ax.add_patch(FancyArrowPatch(
            (x0, y0), (x1, y1), arrowstyle=style, mutation_scale=10,
            linewidth=1.4, color=color,
            connectionstyle=f"arc3,rad={rad}", zorder=2))

    hvg, gvh = "#a02828", "#8a5a1f"

    # ---- (a) a mismatch provokes two reactions, in opposite directions ----
    ax.text(5, 9.62, "(a) One mismatch, two reactions, opposite directions",
            ha="center", fontsize=11, fontweight="bold")

    cell(1.8, 8.35, "#cc3333")
    ax.text(1.8, 7.62, "donor graft", ha="center", fontsize=8.5)
    cell(4.7, 8.35, "#e07a2a")
    ax.text(4.7, 7.62, "recipient", ha="center", fontsize=8.5)

    arrow(2.3, 8.72, 4.2, 8.72, color=gvh)
    ax.text(3.25, 8.88, "donor T cells see recipient antigen",
            ha="center", fontsize=7.6, color=gvh)
    arrow(4.2, 7.98, 2.3, 7.98, color=hvg)
    ax.text(3.25, 7.76, "recipient T cells see donor HLA",
            ha="center", fontsize=7.6, color=hvg)

    box(8.0, 8.95, 3.3, 0.82,
        "graft-versus-host disease\n(not addressed by masking)",
        fill="#fbf0e0", edge=gvh)
    box(8.0, 7.75, 3.3, 0.82,
        "host-versus-graft:\nrejection, graft failure",
        fill="#fde8e8", edge=hvg)
    arrow(5.25, 8.6, 6.3, 8.9, color=gvh)
    arrow(5.25, 8.1, 6.3, 7.8, color=hvg)

    # ---- (b) what the coating does, and what it does not ----
    ax.text(5, 6.75, "(b) A stealth coating acts in one direction only",
            ha="center", fontsize=11, fontweight="bold")

    cell(1.8, 5.5, "#f0aaaa", ring=True)
    ax.text(1.8, 4.68, "coated donor graft", ha="center", fontsize=8.5)
    cell(4.7, 5.5, "#e07a2a")
    ax.text(4.7, 4.68, "recipient", ha="center", fontsize=8.5)

    arrow(2.55, 5.5, 4.2, 5.5, color=hvg)
    ax.text(3.38, 5.68, "epitopes masked", ha="center", fontsize=7.6)
    ax.text(3.38, 5.17, "recipient sees no mismatch",
            ha="center", fontsize=7.2, color=hvg)

    box(8.0, 5.5, 3.3, 0.95,
        "up to $\\tau$ allele mismatches\nacceptable in the host-versus-\n"
        "graft direction",
        fill="#e3f3df", edge="#3f7a3f")
    arrow(5.25, 5.5, 6.3, 5.5)

    # ---- (c) the population-genetics abstraction ----
    ax.text(5, 3.75, "(c) What this work models", ha="center", fontsize=11,
            fontweight="bold")

    box(1.85, 2.35, 3.0, 1.15,
        "AFND two-field allele\nfrequencies $f^{(p,\\ell)}_k$\n"
        "nine registry groups", fontsize=8.2)
    box(5.0, 2.35, 2.6, 1.15,
        "exact per-locus\nHardy\u2013Weinberg,\nconvolved across loci",
        fontsize=8.2)
    box(8.15, 2.35, 2.6, 1.15,
        "$P(\\tau, p)$; ratio,\nabsolute difference,\ngain vs own baseline",
        fill="#fff7d6", edge="#9a7d1d", fontsize=8.2)
    arrow(3.4, 2.35, 3.68, 2.35)
    arrow(6.32, 2.35, 6.83, 2.35)

    ax.text(5, 1.28,
            "No sampling step, so no simulation error. The arithmetic is "
            "agnostic about which reaction\nmotivates the tolerance; the "
            "reading in (b) is what the modelled technology supports.",
            ha="center", fontsize=8.0, color="#444444")

    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(f"{OUT}.{ext}", dpi=200)
    plt.close(fig)
    print(f"wrote {OUT.relative_to(PROJECT_ROOT)}.pdf and .png")


if __name__ == "__main__":
    main()
