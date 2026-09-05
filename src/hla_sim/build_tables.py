"""Generate SYNTHETIC Zipf scenarios for development, not empirical AFND data.

Population names and exponents are scenario labels and assumptions. No fitting
to source measurements is implemented. These tables cannot establish ancestry
effects or a coating benefit. Larger exponents concentrate allele frequencies.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np

from . import DEFAULT_POPULATIONS, LOCI


# Scenario allele counts, not measured population counts.
LOCUS_N_ALLELES = {"A": 40, "B": 60, "C": 35, "DRB1": 35}

# Assumed Zipf exponents. These choices impose population differences.
POP_KAPPA = {
    "European (CEU)":   2.10,
    "Han Chinese":      2.00,
    "Mexican American": 1.90,
    "Middle Eastern":   1.78,
    "South Asian":      1.65,
    "African American": 1.55,
}

# Backwards-compat: still expose the prior Dirichlet-style alpha names
# in case external scripts reference them. Not used by the new generator.
POP_CONCENTRATION = POP_KAPPA

@dataclass(frozen=True)
class FrequencyTableConfig:
    population: str
    locus: str
    n_alleles: int
    concentration: float


def draw_frequencies(cfg: FrequencyTableConfig, rng: np.random.Generator) -> np.ndarray:
    """Build the Zipfian allele-frequency vector with sampling jitter.

    f_i ∝ i^{−κ}, multiplied by a small lognormal perturbation
    representing finite-sample noise around the underlying population
    frequency. κ is read from cfg.concentration. Result is normalized
    to sum to 1.
    """
    kappa = cfg.concentration
    base = np.arange(1, cfg.n_alleles + 1, dtype=float) ** (-kappa)
    jitter = rng.lognormal(mean=0.0, sigma=0.05, size=cfg.n_alleles)
    f = base * jitter
    return f / f.sum()


def allele_name(locus: str, idx: int) -> str:
    """AFND-style 2-field allele name, e.g. A*01:01."""
    major = 1 + (idx // 99)
    minor = 1 + (idx % 99)
    return f"{locus}*{major:02d}:{minor:02d}"


def write_table(
    path: Path,
    cfg: FrequencyTableConfig,
    freqs: np.ndarray,
) -> None:
    """Write a clearly labeled synthetic scenario without invented study metadata."""
    path.parent.mkdir(parents=True, exist_ok=True)
    header = (
        f"# SYNTHETIC allele frequency table - NOT REAL DATA\n"
        f"# population: {cfg.population}\n"
        f"# locus: HLA-{cfg.locus}\n"
        f"# n_alleles: {cfg.n_alleles}\n"
        f"# resolution: 2-field (4-digit)\n"
        f"# generator: hla_sim.build_tables\n"
        f"# kappa: {cfg.concentration}\n"
        f"allele\tfrequency\n"
    )
    lines = [
        f"{allele_name(cfg.locus, i)}\t{freqs[i]:.6f}"
        for i in range(cfg.n_alleles)
    ]
    path.write_text(header + "\n".join(lines) + "\n")


def generate_all(
    populations=DEFAULT_POPULATIONS,
    loci=LOCI,
    out_dir: Path = Path("data/synthetic/zipf"),
    seed: int = 20260424,
) -> list[Path]:
    """Generate reproducible synthetic scenarios in their own directory."""
    rng = np.random.default_rng(seed)
    paths = []
    for pop in populations:
        alpha = POP_CONCENTRATION.get(pop, 0.30)
        for locus in loci:
            cfg = FrequencyTableConfig(
                population=pop, locus=locus,
                n_alleles=LOCUS_N_ALLELES[locus], concentration=alpha,
            )
            freqs = draw_frequencies(cfg, rng)
            safe = pop.replace(" ", "_").replace("(", "").replace(")", "")
            path = out_dir / f"synthetic_{safe}_{locus}.tsv"
            write_table(path, cfg, freqs)
            paths.append(path)
    return paths


def main() -> None:
    # Build the primary three-locus set plus HLA-C, which is needed
    # for the sensitivity analysis comparing 6/6 vs. 8/8 matching.
    paths = generate_all(loci=("A", "B", "C", "DRB1"))
    print(f"Wrote {len(paths)} SYNTHETIC scenario tables to data/synthetic/zipf/")
    for p in paths:
        print(f"  {p.name}")


if __name__ == "__main__":
    main()
