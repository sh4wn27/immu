# Legacy Input Status

The `afnd_*.tsv` files left in this directory are legacy synthetic inputs.
Their AFND source headers and study sample counts are incorrect. They are
preserved unchanged as a development record and are blocked by the empirical
loader. Do not use them as observed population data.

The old provenance document is preserved with a correction notice at
`docs/_archive/LEGACY_SOURCES.md`. Checksums alone cannot establish that an
invented input came from an external study.

Current source snapshots and manifests live in `data/empirical/`.
New synthetic generators write exclusively to `data/synthetic/` by default.
See [database workflow](../../docs/DATABASE.md) and
[claim ledger](../../docs/REVIEW_AND_CLAIM_LEDGER.md).
