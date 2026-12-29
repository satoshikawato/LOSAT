// The FakeEngine's query of wide values (fake-engine.ts, writeOutputs), apart from the engine so
// that the e2e tests can name it without loading the FakeEngine.
/**
 * The ID of a query whose HSPs carry, in each field of a number of their outfmt 6 rows, a wide text
 * that NCBI's outfmt 6 can write there (the tests of the HSP table's column widths): Identity
 * "100.000" (`%.3f`, its widest), the alignment length, mismatches, gap opens and coordinates as
 * integers of 10 digits (as many as a 32-bit integer has), the E value "1.02e-129" (`%.2e` below
 * 0.0009) and the bit score "1.213e+06" (`%5.3le` above 99999). An E value of 10 or more is written
 * whole (`%.0f`) and can be wider. The HSP records hold the same numbers; the sequences' lengths are
 * at least the ends.
 */
export const WIDE_QUERY = 'wide-values';
export const WIDE = { pident: '100.000', mismatch: '1000000000', gapopen: '1000000000', evalue: '1.02e-129', bitscore: '1.213e+06', from: 1_000_000_001, to: 2_147_483_647 } as const;
