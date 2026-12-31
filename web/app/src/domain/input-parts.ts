// The words for what an input that is not the user's file as given is made of (InputSnapshot.from; line WQA's D22,
// 2026-11-23): the run's Run details, its header and its Outputs say which records a file left out.
import { recordKeyAt, sameRecordId, type InputRole, type RecordKey, type RecordKeys } from 'losat/domain';
import { isSupplied, type InputPart, type RunSnapshot } from './run';

/** The most IDs a sentence names, and a part keeps; the rest are counted. */
export const MOST_LEFT_OUT_IDS = 3;

/** "a", "a and b", "a, b and c". */
function listOf(words: readonly string[]): string {
  return words.length < 2 ? words.join('') : `${words.slice(0, -1).join(', ')} and ${words[words.length - 1]}`;
}

/** "r2", "r2 and r5", "r2, r5, r7 and 4 more": the first IDs of `count` records. */
export function leftOutIds(ids: readonly string[], total: number = ids.length): string {
  const named = ids.slice(0, MOST_LEFT_OUT_IDS);
  const more = total - named.length;
  return more > 0 ? `${named.join(', ')} and ${count(more)} more` : listOf(named);
}

/** A count as the source card writes it: 1,000,010. */
const count = (n: number): string => n.toLocaleString('en-US');

const records = (n: number): string => `${count(n)} ${n === 1 ? 'record' : 'records'}`;

/** "q.fa without r2 (2 of 3 records)"; "b.fa (3 records)" where nothing is left out. */
export function partText(part: InputPart): string {
  if (part.leftOutCount === 0) return `${part.name} (${records(part.records)})`;
  return `${part.name} without ${leftOutIds(part.leftOut, part.leftOutCount)} (${count(part.records)} of ${records(part.records + part.leftOutCount)})`;
}

/** What the input is made of, as `partText` says each part: "a.fa (2 records) and b.fa without b2 (1 of 2 records)". */
export function fromText(parts: readonly InputPart[]): string {
  return listOf(parts.map(partText));
}

/** Whether a part leaves records out. */
export function leavesOut(parts: readonly InputPart[] | undefined): boolean {
  return (parts ?? []).some((part) => part.leftOutCount > 0);
}

/**
 * Whether the page tells what an input is made of: for every file that LOSAT makes (InputSnapshot.from: pasted text, several
 * files, a file with records left out), whose name is the run's own and says nothing of it (DECISIONS 44).
 */
export function worthSaying(parts: readonly InputPart[] | undefined): parts is readonly InputPart[] {
  return parts !== undefined;
}

/**
 * What an input is called in a list of runs (the run picker): the user's file by its name; a file that LOSAT made by what it is
 * made of, not by its long name (`losat-run3-blastn-20261123T101530Z.query.fa`): "pasted text", "a.fa + b.fa", "q.fa, some records
 * left out".
 */
export function inputLabel(input: { readonly name: string; readonly from?: readonly InputPart[] | undefined }): string {
  if (input.from === undefined) return input.name;
  const names = input.from.map((part) => part.name).join(' + ');
  return leavesOut(input.from) ? `${names}, some records left out` : names;
}

/** What the list of downloads calls the file of a run's input: by its option, or its role where a search strategy file supplied it. */
export function inputFileLabel(run: Pick<RunSnapshot, InputRole | 'supplied'>, role: InputRole): string {
  return `${run[role].name} (${isSupplied(run, role) ? '' : '-'}${role})`;
}

/**
 * Explains when the engine's reading of an assembled input (`readRecords`) differs from the
 * per-file record tables (`tableRecords`) because NCBI's line reader keeps line-end state across
 * parts (line WQA's D17), or because the program of a search strategy file (`strategyProgram`, as the results name it) read
 * the input, for which the page had it read by the form's program. Undefined when they agree.
 */
export function readDifferenceText(
  tableRecords: RecordKeys,
  readRecords: RecordKeys | undefined,
  partCount: number,
  strategyProgram?: string,
): string | undefined {
  if (readRecords === undefined) return undefined;
  const reading = strategyProgram === undefined ? 'Read as one file, as the command line reads it' : `Read by ${strategyProgram.replace(/^The /, 'the ')}`;
  const multiple = partCount > 1;
  if (readRecords.count !== tableRecords.count) {
    if (multiple) {
      return `${reading}, these give ${records(readRecords.count)} (${count(tableRecords.count)} when each file is read alone).`;
    }
    return `${reading}, this selection gives ${records(readRecords.count)} (${count(tableRecords.count)} in the record table).`;
  }
  let diffCount = 0;
  let first = -1;
  for (let i = 0; i < tableRecords.count; i++) {
    if (tableRecords.lengths[i] !== readRecords.lengths[i] || !sameRecordId(tableRecords, i, readRecords, i)) {
      if (first < 0) first = i;
      diffCount++;
    }
  }
  if (diffCount === 0) return undefined;
  const want = recordKeyAt(tableRecords, first);
  const got = recordKeyAt(readRecords, first);
  const nameOf = (record: RecordKey) => (record.id === '' ? 'untitled' : `"${record.id}"`);
  const detail =
    want.id === got.id
      ? `${want.id === '' ? `record ${first + 1}` : `record ${first + 1} (${want.id})`}: length ${count(got.length)} instead of ${count(want.length)}`
      : `record ${first + 1}: ${nameOf(got)} (length ${count(got.length)}) instead of ${nameOf(want)} (length ${count(want.length)})`;
  const target = multiple ? 'reading each file alone' : 'the record table';
  const subject = diffCount === 1 ? '1 record differs' : `${count(diffCount)} records differ`;
  return `${reading}, ${subject} from ${target} (${diffCount === 1 ? detail : `first: ${detail}`}).`;
}
