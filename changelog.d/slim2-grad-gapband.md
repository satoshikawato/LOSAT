- `blastp`: the variable `LOSAT_X_BPGAPBAND` no longer has an effect; the smaller arrays of its restricted gapped
  alignment, on by default since v0.2.0, are the only form. Reports do not change.
- `blastx`: the variable `LOSAT_X_BXCHUNKSLICE` no longer has an effect; a long query's chunks are always prepared
  without a copy of the whole query, the default since v0.2.0. Reports do not change.
