# HLA Equity Simulation

A computational research project on hypothetical HLA matching rules and the
constraints on temporary HSPC coatings. The current implementation priority is
auditable population-frequency data and exact validation.

**September 2026 review:** existing manuscript tables and figures use synthetic
inputs. They do not establish ancestry-specific matching rates or a coating
benefit. Read [the review and claim ledger](docs/REVIEW_AND_CLAIM_LEDGER.md) and
[database workflow](docs/DATABASE.md) before using the historical analysis.

**Author:** Huanxuan Li (Shawn)
**Target publication:** Journal of Emerging Investigators.  
**Status:** early development.
**Contact:** 2027hli@tjhsst.edu | shawnli1028@gmal.com | sh4wn.org

## Quickstart

```bash
# Python 3.11+ recommended
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt

# Rebuild the local SQLite database from the archived empirical pilot
PYTHONPATH=src python -m hla_sim.database import data/empirical/afnd_3257_A_2026-09-05/manifest.json
PYTHONPATH=src python -m hla_sim.database list

# Exact HWE versus Monte Carlo check, using the imported real frequencies
PYTHONPATH=src python -m hla_sim.exact afnd-3257-A-2026-09-05
python -m pytest -q
```

## Project structure

```
docs/
  DATABASE.md          ← current data workflow
  REVIEW_AND_CLAIM_LEDGER.md
  PROJECT_PLAN.md      ← historical plan
  manuscript/          ← paper draft in Markdown
  _archive/            ← inactive prior plan (wet-lab pivot, retained for context)
src/
  hla_sim/             ← simulation package
tests/
  ...
data/empirical/        ← unchanged downloads, manifests, processed tables
data/immu.sqlite3      ← rebuildable local database (ignored by Git)
data/synthetic/        ← generated development scenarios (ignored by Git)
notebooks/             ← exploratory work
```

## Citation

If you use or adapt this work, cite:

> Li, H. (2026). *Modeling the equity impact of partial HLA mismatch tolerance via biodegradable stealth coatings: a population-genetics simulation.* [manuscript in preparation].

Underlying allele-frequency data: González-Galarza FF et al. (2020) *Nucleic Acids Res* 48: D783–D788 (Allele Frequency Net Database).

Pilot: AFND sample 3257, Netherlands Leiden, HLA-A, n=1305, test date 2008,
Willem Verduijn; AFND lists the underlying study as unpublished. This one-sample
pilot is a validation exercise, not an ancestry comparison. Full provenance is
in its [manifest](data/empirical/afnd_3257_A_2026-09-05/manifest.json).

## License

Code: MIT. Data: per AFND terms (academic use, attribution required).
