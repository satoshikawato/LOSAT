// What the file of `-import_search_strategy` supplies to the form's search, as the engine reads it (`EngineGateway.strategyInputs`).
import type { StrategyInputs } from 'losat/ports';
import type { DraftSource } from './draft';

/** An input of the file: its FASTA as a source, which a run takes as it takes a file that the user opened. */
export interface SuppliedInput {
  readonly source: DraftSource;
  /** The definition lines of its first records (`MOST_TITLES`), as the reports show them. */
  readonly titles: readonly string[];
}

export interface StrategySupply extends Pick<StrategyInputs, 'program' | 'queryRange' | 'database'> {
  /** The file chosen, and what the answer was asked with (`supplyKey`): it is for these and no others. */
  readonly file: File;
  readonly key: string;
  /** Why the engine does not import the file, which then supplies nothing. */
  readonly refused?: string;
  readonly query?: SuppliedInput;
  readonly subject?: SuppliedInput;
}

const MOST_TITLES = 3;
const TITLES_BYTES = 65_536;

/** The titles of the first records of a FASTA text, of those that start in its first 64 KiB. */
export async function firstTitles(fasta: Blob): Promise<readonly string[]> {
  const lines = (await fasta.slice(0, TITLES_BYTES).text()).split('\n');
  return lines.filter((line) => line.startsWith('>')).slice(0, MOST_TITLES).map((line) => line.slice(1).trim());
}
