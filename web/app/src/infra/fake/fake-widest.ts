// The FakeEngine's query of the widest values (fake-engine.ts, writeOutputs), apart from the engine
// so that the e2e tests can name it without loading the FakeEngine.
/**
 * The ID of a query whose HSPs carry, in each field of a number of their outfmt 6 rows, a text as
 * wide as NCBI's outfmt 6 writes there (the tests of the HSP table's column widths): Identity
 * "100.000" (`%.3f`), a 7-digit alignment length, 5-digit mismatches and gap opens, 10-digit
 * coordinates, the E value "1.02e-129" (`%.2e` below 0.0009) and the bit score "1.213e+06" (`%5.3le`
 * above 99999). The HSP records hold the same numbers; the sequences' lengths are at least the ends.
 */
export const WIDEST_QUERY = 'widest';
export const WIDEST = { pident: '100.000', mismatch: '12345', gapopen: '12345', evalue: '1.02e-129', bitscore: '1.213e+06', from: 1_000_000_001, to: 1_001_234_567 } as const;
