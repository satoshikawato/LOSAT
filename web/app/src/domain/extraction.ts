// Extraction (design §11.4, plan §5.7): which intervals of which original records to read for the HSPs that the user
// chose, and the FASTA that the application writes from them. Two outputs, kept apart:
//
// - Sequences: the letters of a record as the engine's reader stores them (upper case, `U` of a nucleotide record as
//   `T`, a `>?` gap line as `N` or `X`), in the record's own direction, or in that of its HSPs (`direction` 'hit'): then a
//   nucleotide region of HSPs on the minus strand is written as its reverse complement. A region is the HSP's interval (`hit`), that
//   interval with left and right flanks on the record's axis (`flanked`, left toward position 1), or the whole record
//   (`whole`). Several HSPs on one record of one result list (a run's, or a PSI-BLAST round's) give one sequence each
//   (`separate`, overlaps kept) or one interval from their smallest to their largest position (`spanning`); nothing else
//   is merged. `whole` gives one sequence per record, listing every chosen HSP on it. Ends cut a region, and the header
//   keeps the requested interval beside the actual one. The header (an application format, not NCBI's):
//
//     >{id}:{from}-{to} run={N}[ round={R}] {role}_record={K}[ found_as=query_record_{F}] length={L} unit={nt|aa} hsps={Q.R,...}[ more_hsps={M}] hit_strand={plus|minus|unknown|mixed}[ requested={a}-{b}][ {title}]
//
//   {from}-{to} is the extracted interval (1-based, both ends included, from <= to, whatever the strand); a reverse
//   complement has `c{to}-{from}` in its place, as in NCBI's files. Two sequences of one interval begin with the same word:
//   the HSPs tell them apart, and no suffix is made up. N is the run's number; `round` only for a run with rounds; role
//   `query` or `subject`; K the record's position in the run's input plus 1, which tells records with the same ID apart.
//   The subject of a run of -db has `subject_oid={OID}` in place of `subject_record`. `found_as` only for a subject that the
//   run found as a query and shows as it (losat/domain `ShownIds.subjectLengths`): its coordinates are on that query, whose
//   letters and title the sequence has. L is the record's length in its unit; Q.R each HSP (query record + 1, HSP rank + 1),
//   the first 10 of them, and M the number of the others, where a sequence has more; hit_strand the strand of all the HSPs
//   on this record (`unknown` for a BLASTN HSP of one letter, whose record does not give it; `mixed` where they differ);
//   `requested` only where the record's ends cut the region (a may be 0 or less, b more than L). The title is the record's
//   definition line without its ID, at the end as in NCBI's files; where a database has several for one sequence, the one
//   of the ID that the results show.
//
// - Gapped alignments: for each HSP, the query and subject rows of its HSP record (`query_aligned`, `subject_aligned`)
//   exactly as the engine wrote them, never derived from the original letters, with the record's coordinates (start >
//   end kept: the direction of the search):
//
//     >{qid}:{q_start}-{q_end} run={N}[ round={R}] query_record={K} hsp={Q.R} aligned[ frame={f}]
//     >{sid}:{s_start}-{s_end} run={N}[ round={R}] subject_record={K}[ found_as=query_record_{F}] hsp={Q.R} aligned[ frame={f}]
//
//   `frame` only for a translated sequence; `found_as` as above, `found_as=unknown` where the run's queries do not tell
//   which one it is. An HSP whose record has no aligned rows has no alignment to write. No record is read for this file,
//   so it has no titles.
//
// Letters are wrapped at 60 per line. `extractionFasta` writes the sequences as it reads the letters: each record is
// read once for all its sequences, and a sequence longer than one read is written in parts, so what is held does not
// grow with it. Nothing here reads a file or computes a BLAST value.
import type { InputRole, ProgramId, RecordKey, ShownIds } from 'losat/domain';
import {
  clipToRecord,
  commonStrand,
  covered,
  flanked,
  intervalLength,
  intervalText,
  isClipped,
  spanning,
  spanOn,
  translates,
  withinRecord,
  type ClippedInterval,
  type Flanks,
  type HspCoordinates,
  type HspSpan,
  type Interval,
  type Strand,
} from './coordinates';
import { programById, residueUnit, sequenceKind, type ResidueUnit } from './programs';

/** Letters per line of the FASTA that extraction writes (an application choice). */
export const FASTA_LINE_WIDTH = 60;
/** The letters that extraction reads together, and writes in one block, at most: a whole number of lines (69,905 of 60). */
export const EXTRACTION_READ_RESIDUES = FASTA_LINE_WIDTH * 69_905;
/**
 * The records that extraction reads together at most. It bounds what is held for each of them beside its letters, and no
 * more: an input that is read whole takes a pass for each such reading (`recordReadings`, losat/domain).
 */
export const EXTRACTION_READ_RECORDS = 100_000;

/** The HSP record fields that extraction uses (docs/web/abi_v2.md §8; `HspRecord` has them all). */
export interface ExtractedHsp extends HspCoordinates {
  readonly q_idx: number;
  /** The subject's position in the run's subject input, or its OID in the database of a run of -db. */
  readonly s_idx: number;
  readonly rank: number;
  /** The PSI-BLAST round (1, 2, ...); absent, null or 0 in a run without rounds. */
  readonly round?: number | null;
}

/** The HSP record fields of a gapped alignment. */
export interface AlignedHsp extends ExtractedHsp {
  readonly query_aligned: string | null;
  readonly subject_aligned: string | null;
}

/** The run of an HSP, as extraction names it. */
export interface RunRef {
  readonly runId: string;
  /** The run's number in the working session (`RunSnapshot.number`). */
  readonly number: number;
  readonly program: ProgramId;
  /** The run searched a database (`-db`; `RunSnapshot.database`): its HSPs' `s_idx` are OIDs. */
  readonly database?: boolean;
}

/** A record of a run as its results show it. */
export interface ShownRecord {
  /** The ID that the results show (`recordName`). */
  readonly id: string;
  /** The length that the results show (`subjectLength`); the HSP's coordinates are within it. */
  readonly length: number;
  /** For a subject that the run found as a query: that query's position in the run's query input (`foundQueries`). */
  readonly foundAs?: number;
}

/** Where the letters of a record are: an input of the run, or its database. */
export type ResidueSource = InputRole | 'database';

/** One HSP on one of its records (query or subject). */
export interface ExtractionTarget {
  readonly runId: string;
  readonly runNumber: number;
  /** The PSI-BLAST round of the HSP, 0 without rounds. */
  readonly round: number;
  readonly role: InputRole;
  /** The record's position in the run's input of `role`, or its OID (`source` 'database'): the HSP's `q_idx` or `s_idx`. */
  readonly position: number;
  /** Where the record's letters are read: the query's for a subject found as a query (`foundAs`). */
  readonly source: ResidueSource;
  /** The query record that a subject was found as. */
  readonly foundAs?: number;
  readonly recordId: string;
  /** The record's length in `unit`. */
  readonly recordLength: number;
  readonly unit: ResidueUnit;
  /** The HSP's interval and strand on the record. */
  readonly span: HspSpan;
  /** The HSP's label `Q.R` (`hspLabel`). */
  readonly hsp: string;
}

export type ExtractionRegion =
  | { readonly kind: 'hit' }
  | { readonly kind: 'flanked'; readonly flanks: Flanks }
  | { readonly kind: 'whole' };

/** How several HSPs on one record of one result list become sequences. */
export type ExtractionJoin = 'separate' | 'spanning';

/** 'record': as the record has the letters; 'hit': the reverse complement for HSPs on the minus strand of a nucleotide record. */
export type ExtractionDirection = 'record' | 'hit';

export interface ExtractionOptions {
  readonly region: ExtractionRegion;
  readonly join: ExtractionJoin;
  /** The direction of the sequences: their records' own (without it), or that of their HSPs. */
  readonly direction?: ExtractionDirection;
}

/** One sequence to extract: an interval of one record of a run. */
export interface ExtractionPiece extends Omit<ExtractionTarget, 'span' | 'hsp'> {
  /** The interval asked for and the one the record has (`actual` is what is read). */
  readonly interval: ClippedInterval;
  /** The labels of the HSPs that the piece is for, in the order given. */
  readonly hsps: readonly string[];
  readonly strand: Strand | 'mixed';
  /** The sequence is the reverse complement of the interval's letters (`ExtractionDirection` 'hit'). */
  readonly reversed?: true;
}

export interface ExtractionPlan {
  /** In the order of the HSPs given: a joined piece takes the place of its first HSP. */
  readonly pieces: readonly ExtractionPiece[];
  /** What extraction did not decide, and why (English, one sentence each). */
  readonly notes: readonly string[];
}

/** The letters of one record that an extraction reads. */
export interface ResidueRequest {
  readonly runId: string;
  readonly source: ResidueSource;
  /** The record's position in the input `source`, or its OID in the run's database. */
  readonly position: number;
  /** The record's length, which its reading must find. */
  readonly length: number;
  /** The positions that the pieces on the record need, each once, ascending (`covered`). */
  readonly intervals: readonly Interval[];
}

/**
 * Reads records: gives the letters of the requests' intervals, one after another, in the order of the requests and of
 * their intervals, in chunks of any size. It rejects where a record does not have the letters that its request says. The
 * requests on one input or database come one after another, by rising position, so that one pass over it gives them.
 */
export type ReadResidues = (requests: readonly ResidueRequest[]) => AsyncIterable<Uint8Array>;

/** A record whose letters and title an extraction reads. */
export interface RecordRequest extends ResidueRequest {
  /** The ID that the results show, which tells the title to take where a database has several for one sequence. */
  readonly id: string;
}

/**
 * Reads the titles of records: the bytes of each one's definition line after its ID, none for a record without a title,
 * in the order of the requests, which is that of `ReadResidues`.
 */
export type ReadTitles = (requests: readonly RecordRequest[]) => Promise<readonly Uint8Array[]>;

/** "3.2": the query record + 1 and the HSP rank + 1 (the HSP's place in the results). */
export const hspLabel = (qIdx: number, rank: number): string => `${qIdx + 1}.${rank + 1}`;

/**
 * The name of a record in extraction headers, on one line: its ID, or for a record without one the name of its place:
 * `Query_K` or `Subject_K` as in NCBI's tabular outputs, `gnl|BL_ORD_ID|OID` in a database.
 */
export function recordLabel(id: string, place: Pick<ExtractionPiece, 'role' | 'position' | 'source'>): string {
  if (id !== '') return id.replace(/\p{Cc}/gu, ' ');
  if (place.source === 'database') return `gnl|BL_ORD_ID|${place.position}`;
  return `${place.role === 'query' ? 'Query' : 'Subject'}_${place.position + 1}`;
}

/**
 * Tells, of each subject record of a run, the query record whose letters the results show for it: undefined where the
 * run did not find the subject as a query, null where it did and its queries do not tell which one (none, or several,
 * of the shown ID and length), so that the subject's letters cannot be extracted. The queries are looked through once.
 */
export function foundQueries(queries: readonly RecordKey[], shown: ShownIds | undefined): (subject: number) => number | null | undefined {
  const lengths = shown?.subjectLengths;
  if (shown === undefined || lengths === undefined) return () => undefined;
  const nameOf = (id: string | undefined, length: number | undefined): string => `${length} ${id}`;
  let found: Map<string, number | null> | undefined;
  return (subject) => {
    const length = lengths[subject];
    if (length === undefined) return undefined;
    if (found === undefined) {
      found = new Map();
      for (const [q, id] of shown.query.entries()) {
        const name = nameOf(id, queries[q]?.length);
        found.set(name, found.has(name) ? null : q);
      }
    }
    return found.get(nameOf(shown.subject[subject], length)) ?? null;
  };
}

/** A record in a sentence, as the headers count it: "query record 3", "subject OID 40312". */
const recordWords = ({ role, position, source }: Pick<ExtractionTarget, 'role' | 'position' | 'source'>): string =>
  source === 'database' ? `subject OID ${position}` : `${role} record ${position + 1}`;

const sourceOf = (run: RunRef, role: InputRole, foundAs?: number): ResidueSource =>
  role === 'query' || foundAs !== undefined ? 'query' : run.database === true ? 'database' : 'subject';

/** The target of an HSP on its query or subject record. */
export function extractionTarget(run: RunRef, hsp: ExtractedHsp, role: InputRole, record: ShownRecord): ExtractionTarget {
  const kind = sequenceKind(programById(run.program), role);
  return {
    runId: run.runId,
    runNumber: run.number,
    round: hsp.round ?? 0,
    role,
    position: role === 'query' ? hsp.q_idx : hsp.s_idx,
    source: sourceOf(run, role, record.foundAs),
    ...(record.foundAs === undefined ? {} : { foundAs: record.foundAs }),
    recordId: record.id,
    recordLength: record.length,
    unit: residueUnit(kind),
    span: spanOn(hsp, role, kind),
    hsp: hspLabel(hsp.q_idx, hsp.rank),
  };
}

/** The pieces to extract for the targets, in their order (see the file comment). */
export function planExtraction(targets: readonly ExtractionTarget[], options: ExtractionOptions): ExtractionPlan {
  const groups = new Map<string, ExtractionTarget[]>();
  for (const target of targets) {
    if (!withinRecord(target.span, target.recordLength)) {
      throw new RangeError(`HSP ${target.hsp} at ${intervalText(target.span)} is not within ${recordWords(target)} (${target.recordLength} ${target.unit})`);
    }
    const key = JSON.stringify([target.runId, target.round, target.role, target.position]);
    const group = groups.get(key);
    if (group === undefined) {
      groups.set(key, [target]);
    } else {
      const first = group[0]!;
      if (first.recordId !== target.recordId || first.recordLength !== target.recordLength || first.source !== target.source || first.foundAs !== target.foundAs) {
        throw new Error(`the HSPs on ${recordWords(target)} of run ${target.runNumber} disagree about the record`);
      }
      group.push(target);
    }
  }
  const { region, join, direction = 'record' } = options;
  const cut = (wanted: Interval, length: number): ClippedInterval =>
    region.kind === 'flanked' ? flanked(wanted, region.flanks, length) : clipToRecord(wanted, length);
  const piece = (members: readonly ExtractionTarget[], interval: ClippedInterval): ExtractionPiece => {
    const { runId, runNumber, round, role, position, source, foundAs, recordId, recordLength, unit } = members[0]!;
    const strand = commonStrand(members.map((member) => member.span));
    return {
      ...{ runId, runNumber, round, role, position, source, recordId, recordLength, unit },
      ...(foundAs === undefined ? {} : { foundAs }),
      interval,
      hsps: [...new Set(members.map((member) => member.hsp))],
      strand,
      ...(direction === 'hit' && unit === 'nt' && strand === 'minus' ? { reversed: true } : {}),
    };
  };
  const pieces: ExtractionPiece[] = [];
  if (region.kind !== 'whole' && join === 'separate') {
    for (const target of targets) pieces.push(piece([target], cut(target.span, target.recordLength)));
  } else {
    for (const members of groups.values()) {
      const { recordLength } = members[0]!;
      const interval =
        region.kind === 'whole'
          ? clipToRecord({ from: 1, to: recordLength }, recordLength)
          : cut(spanning(members.map((member) => member.span)), recordLength);
      pieces.push(piece(members, interval));
    }
  }
  const notes = [...new Set(targets.filter((target) => target.span.strand === 'unknown').map(unknownStrandNote))];
  return { pieces, notes };
}

function unknownStrandNote(target: ExtractionTarget): string {
  return (
    `HSP ${target.hsp} of run ${target.runNumber} covers one letter of ${recordWords(target)}, ` +
    'so its HSP record does not give its strand and the extraction does not decide it (hit_strand=unknown); ' +
    'the Strand= line of its outfmt 0 section shows it.'
  );
}

/** What a plan reads: one request per record, in the order in which the pieces first need them, and the request of each piece. */
export function residueRequests(plan: ExtractionPlan): { readonly requests: readonly RecordRequest[]; readonly requestOf: readonly number[] } {
  const indices = new Map<string, number>();
  const wanted: { runId: string; source: ResidueSource; position: number; id: string; length: number; intervals: Interval[] }[] = [];
  const requestOf = plan.pieces.map((piece) => {
    const position = piece.foundAs ?? piece.position;
    const key = JSON.stringify([piece.runId, piece.source, position]);
    let index = indices.get(key);
    if (index === undefined) {
      index = wanted.length;
      indices.set(key, index);
      wanted.push({ runId: piece.runId, source: piece.source, position, id: piece.recordId, length: piece.recordLength, intervals: [] });
    }
    const request = wanted[index]!;
    if (request.length !== piece.recordLength) {
      const read = recordWords({ role: piece.foundAs === undefined ? piece.role : 'query', position, source: piece.source });
      throw new Error(`the sequences of ${read} of run ${piece.runNumber} disagree about its length`);
    }
    request.intervals.push(piece.interval.actual);
    return index;
  });
  return { requests: wanted.map((request) => ({ ...request, intervals: covered(request.intervals) })), requestOf };
}

/** The letters of a request that later pieces need, where each of its intervals starts in them, and its record's title. */
interface HeldResidues {
  readonly intervals: readonly Interval[];
  readonly starts: Float64Array;
  readonly letters: Uint8Array;
  readonly title?: Uint8Array;
}

const lettersOf = (request: ResidueRequest): number => request.intervals.reduce((sum, each) => sum + intervalLength(each), 0);

/**
 * The FASTA file of a plan's sequences in blocks, in the order of its pieces. `read` is asked for each record once,
 * whatever the number of pieces on it; records are read together up to EXTRACTION_READ_RESIDUES letters and
 * EXTRACTION_READ_RECORDS records. The letters that the pieces on a record need are held from its reading to its last
 * piece; a longer sequence that is its record's only one is written as it is read, and not held, unless it is a reverse
 * complement, which begins with its last letter. `onRecords` is told how many of the records to read have all their
 * letters, 0 of them first. `readTitles` is asked for the titles of the records that are read together, before their
 * letters; without it the headers have none.
 */
export async function* extractionFasta(
  plan: ExtractionPlan,
  read: ReadResidues,
  maxResidues = EXTRACTION_READ_RESIDUES,
  maxRecords = EXTRACTION_READ_RECORDS,
  onRecords?: (read: number, of: number) => void,
  readTitles?: ReadTitles,
): AsyncGenerator<Uint8Array, void, void> {
  if (!Number.isSafeInteger(maxResidues) || maxResidues < FASTA_LINE_WIDTH || maxResidues % FASTA_LINE_WIDTH !== 0) {
    throw new RangeError(`a read of ${maxResidues} letters is not a whole number of lines of ${FASTA_LINE_WIDTH}`);
  }
  const { requests, requestOf } = residueRequests(plan);
  const lastPiece = new Int32Array(requests.length);
  requestOf.forEach((request, piece) => (lastPiece[request] = piece));
  const held = new Map<number, HeldResidues>();
  onRecords?.(0, requests.length);
  /** The first request that has not been read: the next one that a piece needs, as they are in the order of first need. */
  let next = 0;
  for (let i = 0; i < plan.pieces.length; i++) {
    const piece = plan.pieces[i]!;
    const at = requestOf[i]!;
    if (at === next) {
      let letters = lettersOf(requests[next]!);
      let end = next + 1;
      if (letters > maxResidues && lastPiece[at] === i && piece.reversed !== true) {
        next = end;
        const [title] = (await readTitles?.([requests[at]!])) ?? [];
        yield* streamed(piece, title, read([requests[at]!]));
        onRecords?.(end, requests.length);
        continue;
      }
      while (end < requests.length && end - next < maxRecords && (letters += lettersOf(requests[end]!)) <= maxResidues) end++;
      const batch = requests.slice(next, end);
      const before = next;
      const onRead = onRecords === undefined ? undefined : (count: number): void => onRecords(before + count, requests.length);
      for (const [k, residues] of (await readTogether(batch, read, readTitles, onRead)).entries()) held.set(before + k, residues);
      next = end;
    }
    yield* written(piece, held.get(at)!, maxResidues);
    if (lastPiece[at] === i) held.delete(at);
  }
}

/** The FASTA of a piece as its letters arrive. */
async function* streamed(piece: ExtractionPiece, title: Uint8Array | undefined, chunks: AsyncIterable<Uint8Array>): AsyncGenerator<Uint8Array, void, void> {
  const expected = intervalLength(piece.interval.actual);
  yield headerLine(sequenceHeader(piece), title);
  const lines = lineWriter();
  let count = 0;
  for await (const letters of chunks) {
    count += letters.length;
    if (count > expected) break;
    if (letters.length > 0) yield lines.write(letters);
  }
  checkCount(count, expected);
  const end = lines.end();
  if (end.length > 0) yield end;
}

/** The FASTA of a piece from the letters held for its record, in blocks of `maxResidues` letters. */
function* written(piece: ExtractionPiece, held: HeldResidues, maxResidues: number): Generator<Uint8Array, void, void> {
  const { actual } = piece.interval;
  // The last interval that starts at or before the piece's first position has the whole piece.
  let low = 0;
  let high = held.intervals.length - 1;
  while (low < high) {
    const middle = Math.ceil((low + high) / 2);
    if (held.intervals[middle]!.from <= actual.from) low = middle;
    else high = middle - 1;
  }
  const start = held.starts[low]! + actual.from - held.intervals[low]!.from;
  const letters = held.letters.subarray(start, start + intervalLength(actual));
  yield headerLine(sequenceHeader(piece), held.title);
  for (let from = 0; from < letters.length; from += maxResidues) {
    const to = Math.min(from + maxResidues, letters.length);
    yield fastaLines(piece.reversed === true ? reverseComplement(letters.subarray(letters.length - to, letters.length - from)) : letters.subarray(from, to));
  }
}

/** The complement of each letter of a nucleotide record as the reader stores it; `S`, `W`, `N` and every other byte are their own. */
const COMPLEMENT = Uint8Array.from({ length: 256 }, (_, byte) => byte);
for (const [a, b] of ['AT', 'CG', 'MK', 'RY', 'BV', 'DH']) {
  COMPLEMENT[a!.charCodeAt(0)] = b!.charCodeAt(0);
  COMPLEMENT[b!.charCodeAt(0)] = a!.charCodeAt(0);
}

const reverseComplement = (letters: Uint8Array): Uint8Array => letters.map((_, i) => COMPLEMENT[letters[letters.length - 1 - i]!]!);

/** The order in which `ReadResidues` takes requests: by input, and by rising position in it. */
function byPlace(a: ResidueRequest, b: ResidueRequest): number {
  if (a.runId !== b.runId) return a.runId < b.runId ? -1 : 1;
  if (a.source !== b.source) return a.source < b.source ? -1 : 1;
  return a.position - b.position;
}

/** Reads the requests together and gives the letters and the title of each. `onRead` is told how many of them have all their letters, when that changes. */
async function readTogether(
  requests: readonly RecordRequest[],
  read: ReadResidues,
  readTitles?: ReadTitles,
  onRead?: (count: number) => void,
): Promise<readonly HeldResidues[]> {
  const order = requests.map((_, i) => i).sort((a, b) => byPlace(requests[a]!, requests[b]!));
  const inOrder = order.map((i) => requests[i]!);
  const titles = await readTitles?.(inOrder);
  const titleOf = new Map(titles === undefined ? [] : order.map((i, k) => [i, titles[k]!]));
  const held = requests.map((request, index): HeldResidues => {
    const starts = new Float64Array(request.intervals.length);
    let letters = 0;
    request.intervals.forEach((each, i) => {
      starts[i] = letters;
      letters += intervalLength(each);
    });
    const title = titleOf.get(index);
    return { intervals: request.intervals, starts, letters: new Uint8Array(letters), ...(title === undefined ? {} : { title }) };
  });
  const expected = held.reduce((sum, each) => sum + each.letters.length, 0);
  let count = 0;
  /** The requests that have all their letters, and the letters that the next one has. Every request asks for a letter. */
  let k = 0;
  let filled = 0;
  for await (const chunk of read(inOrder)) {
    count += chunk.length;
    if (count > expected) break;
    const before = k;
    for (let from = 0; from < chunk.length; ) {
      const { letters } = held[order[k]!]!;
      const part = chunk.subarray(from, from + letters.length - filled);
      letters.set(part, filled);
      filled += part.length;
      from += part.length;
      if (filled === letters.length) {
        k++;
        filled = 0;
      }
    }
    if (k > before) onRead?.(k);
  }
  checkCount(count, expected);
  return held;
}

function checkCount(count: number, expected: number): void {
  if (count !== expected) throw new Error(`the records gave ${count > expected ? 'more than ' : ''}${Math.min(count, expected)} of the ${expected} letters of the extraction`);
}

const foundAsText = (foundAs: number | null | undefined): string =>
  foundAs === undefined ? '' : ` found_as=${foundAs === null ? 'unknown' : `query_record_${foundAs + 1}`}`;

/** The tokens of a header that say which record of which result list a sequence is of. */
function placeText(piece: Pick<ExtractionPiece, 'runNumber' | 'round' | 'role' | 'position' | 'source'> & { readonly foundAs?: number | null }): string {
  const record = piece.source === 'database' ? `subject_oid=${piece.position}` : `${piece.role}_record=${piece.position + 1}`;
  return `run=${piece.runNumber}${piece.round === 0 ? '' : ` round=${piece.round}`} ${record}${foundAsText(piece.foundAs)}`;
}

/** The HSPs that a header names; it counts the others, since a sequence can have every HSP of a run. */
const HEADER_HSPS = 10;
const hspsText = (hsps: readonly string[]): string =>
  `hsps=${hsps.slice(0, HEADER_HSPS).join(',')}${hsps.length > HEADER_HSPS ? ` more_hsps=${hsps.length - HEADER_HSPS}` : ''}`;

/** The header line of a sequence (without `>`, its record's title and the line end); see the file comment. */
export function sequenceHeader(piece: ExtractionPiece): string {
  const { actual, requested } = piece.interval;
  return (
    `${recordLabel(piece.recordId, piece)}:${piece.reversed === true ? `c${actual.to}-${actual.from}` : intervalText(actual)} ${placeText(piece)} ` +
    `length=${piece.recordLength} unit=${piece.unit} ${hspsText(piece.hsps)} hit_strand=${piece.strand}` +
    (isClipped(piece.interval) ? ` requested=${requested.from}-${requested.to}` : '')
  );
}

/** The IDs that the results show for an HSP's records, and the query that its subject was found as (`foundQueries`). */
export interface AlignedIds {
  readonly query: string;
  readonly subject: string;
  readonly foundAs?: number | null;
}

/** The header lines (without `>`) of an HSP's two aligned rows; see the file comment. */
export function alignmentHeaders(
  run: RunRef,
  hsp: AlignedHsp,
  ids: AlignedIds,
): { readonly query: string; readonly subject: string } {
  const program = programById(run.program);
  const line = (role: InputRole, id: string, position: number, start: number, end: number, frame: number | null, foundAs?: number | null) => {
    const place = { runNumber: run.number, round: hsp.round ?? 0, role, position, source: sourceOf(run, role), ...(foundAs === undefined ? {} : { foundAs }) };
    const shown = translates(run.program, sequenceKind(program, role)) && frame !== null && frame !== 0 ? ` frame=${frame}` : '';
    return `${recordLabel(id, place)}:${start}-${end} ${placeText(place)} hsp=${hspLabel(hsp.q_idx, hsp.rank)} aligned${shown}`;
  };
  return {
    query: line('query', ids.query, hsp.q_idx, hsp.q_start, hsp.q_end, hsp.query_frame),
    subject: line('subject', ids.subject, hsp.s_idx, hsp.s_start, hsp.s_end, hsp.subject_frame, ids.foundAs),
  };
}

/**
 * The two FASTA records of an HSP's gapped alignment, from its record's aligned rows as written;
 * undefined when the record has no aligned rows (nothing is invented).
 */
export function alignmentFasta(run: RunRef, hsp: AlignedHsp, ids: AlignedIds): Uint8Array | undefined {
  if (hsp.query_aligned === null || hsp.subject_aligned === null) return undefined;
  const headers = alignmentHeaders(run, hsp, ids);
  return joined([
    headerLine(headers.query),
    fastaLines(encoder.encode(hsp.query_aligned)),
    headerLine(headers.subject),
    fastaLines(encoder.encode(hsp.subject_aligned)),
  ]);
}

const encoder = new TextEncoder();
const LF = 0x0a;
const SPACE = 0x20;
const DELETE = 0x7f;

/** The bytes of a header line: a title is written as its record has it, in whatever encoding, on this one line. */
function headerLine(header: string, title?: Uint8Array): Uint8Array {
  if (title === undefined || title.length === 0) return encoder.encode(`>${header}\n`);
  return joined([encoder.encode(`>${header} `), title.map((byte) => (byte < SPACE || byte === DELETE ? SPACE : byte)), Uint8Array.of(LF)]);
}

function joined(parts: readonly Uint8Array[]): Uint8Array {
  const out = new Uint8Array(parts.reduce((sum, part) => sum + part.length, 0));
  let at = 0;
  for (const part of parts) {
    out.set(part, at);
    at += part.length;
  }
  return out;
}

/** Breaks letters that arrive in chunks into lines of `width`, every line ended with LF (`end` ends the last one). */
export function lineWriter(width = FASTA_LINE_WIDTH): { write(letters: Uint8Array): Uint8Array; end(): Uint8Array } {
  if (!Number.isSafeInteger(width) || width < 1) throw new RangeError(`a line of ${width} letters`);
  /** Letters on the open line. */
  let column = 0;
  return {
    write(letters) {
      const out = new Uint8Array(letters.length + Math.floor((column + letters.length) / width));
      let at = 0;
      for (let from = 0; from < letters.length; ) {
        const part = letters.subarray(from, from + width - column);
        out.set(part, at);
        at += part.length;
        from += part.length;
        column += part.length;
        if (column === width) {
          out[at++] = LF;
          column = 0;
        }
      }
      return out;
    },
    end() {
      const open = column > 0;
      column = 0;
      return open ? Uint8Array.of(LF) : new Uint8Array();
    },
  };
}

/** The letters in lines of `width`, every line ended with LF. */
function fastaLines(letters: Uint8Array): Uint8Array {
  const lines = lineWriter();
  return joined([lines.write(letters), lines.end()]);
}
