// The outputs that every run of the engine writes (ABI v2 streams 0, 6 and 7), and the output of the
// argv's own -outfmt (stream 4: any other format that the CLI writes, and 6 or 7 with fields;
// docs/web/abi_v2.md §5, §7).
export type OutputFormat = 0 | 6 | 7;
export const OUTPUT_FORMATS: readonly OutputFormat[] = Object.freeze([0, 6, 7]);

/** The output of the argv's own -outfmt (ABI stream 4). */
export const CUSTOM_OUTPUT = 4;

/** One output of a run: a format that every run writes, or CUSTOM_OUTPUT. */
export type RunOutput = OutputFormat | typeof CUSTOM_OUTPUT;

/**
 * The run's BLAST archive (`-outfmt 11`) that a search writes beside its outputs when its own -outfmt is another
 * format (ABI v2 stream 13, docs/web/abi_v2.md §5): the host stores it as a file of the run, and makes other formats
 * from it, but it is not one of the run's outputs (`RunOutput`).
 */
export const ARCHIVE_STREAM = 13;

/** An output that the host stores as a file of the run: one of its outputs, or its archive (ARCHIVE_STREAM). */
export type StoredOutput = RunOutput | typeof ARCHIVE_STREAM;
