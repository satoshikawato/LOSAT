// Extraction (design §11.4, plan §5.7): which intervals of which original records to read for the HSPs that the user
// chose, and the FASTA that the application writes from them:
//
// - Sequences: the letters of a record as the engine's reader stores them (upper case, `U` of a nucleotide record as
//   `T`, a `>?` gap line as `N` or `X`), in the record's own direction, also for an HSP on the minus strand, as NCBI's
//   "FASTA (aligned sequences)" writes it (BLAST web page, 2026-12-22). A region is the HSP's interval (`hit`), that interval with left and right flanks on the record's axis (`flanked`, left toward position 1), or the whole record
//   (`whole`). Several HSPs on one record of one result list (a run's, or a PSI-BLAST round's) give one sequence each
//   (`separate`, overlaps kept) or one interval from their smallest to their largest position (`spanning`); nothing else
//   is merged. `whole` gives one sequence per record. The record's ends cut a region (the plan keeps the interval asked for: `ClippedInterval.requested`, coordinates.ts). The
//   header is NCBI's, as its files of "FASTA (complete sequence)" and "FASTA (aligned sequences)" have it (BLAST web page,
//   2026-12-22; BLAST+ 2.17.0 blastdbcmd writes the same):
//
//     >{id} {title}                 a whole record
//     >{id}:{from}-{to} {title}     an interval of it
//
//   {id} is the ID that the results show; {from}-{to} the extracted interval (1-based, both ends included, from <= to,
//   whatever the strand); {title} the record's definition line without its ID, empty for a record without one (NCBI's
//   writer keeps the space before it then too). Two sequences of one interval have the same header. The records are
//   those of the run's own FASTA inputs, and the subjects of a run of -db, which are read by OID from its database
//   (domain/database-letters.ts). Of a sequence of a database with IDs, {title} is that of its one definition line of the
//   ID that the results show, as blastdbcmd 2.17.0 writes it with -entry {id} -target_only (and -range), also where the
//   sequence has several lines; but where its first line has no ID of its own and the results show it under the ID of a
//   later line, that of its first line (`>AAA00003.1 front`), unless a list restricted the search (-seqidlist, -taxids,
//   ...). A PIR ID is shown and written without its prefix (`>A12345 pir one`, where blastdbcmd writes
//   `>pir||A12345 pir one`). A database made without -parse_seqids has no IDs of its own: a whole
//   sequence is `>` and its definition line as the database keeps it, whatever ID the results show (blastdbcmd -entry:
//   `> s1 first subject`, `>`); an interval is `>{id}:{from}-{to} {title}`, where {title} is the line after the spaces
//   it begins with, without that ID and the one space after it where it begins with the ID (other spaces stay:
//   `>s4  two spaces` gives `>s4:31-100  two spaces`), and the whole line after those spaces where it does not
//   (`TPA: a third party`, which the results show as `a`), so ` s1 first subject` gives `>s1:43-152 first subject`;
//   no space follows the interval where the title is empty (`>BL_ORD_ID:1:21-105`, `>unnamed:21-105`,
//   `>gnl|BL_ORD_ID|1:21-105`).
//
// Letters are wrapped at 80 per line, as in NCBI's files. `extractionFasta` writes the sequences as it reads the letters: each record is
// read once for all its sequences, and a sequence longer than one read is written in parts, so what is held does not
// grow with it. Nothing here reads a file or computes a BLAST value.
import type { InputRole, ProgramId } from 'losat/domain';
import {
  clipToRecord,
  covered,
  flanked,
  intervalLength,
  intervalText,
  spanning,
  spanOn,
  withinRecord,
  type ClippedInterval,
  type Flanks,
  type HspCoordinates,
  type HspSpan,
  type Interval,
} from './coordinates';
import { hspLabel } from './hsp-table';
import { programById, residueUnit, sequenceKind, type ResidueUnit } from './programs';

/** Letters per line of the FASTA that extraction writes, as NCBI's files have them. */
export const FASTA_LINE_WIDTH = 80;
/** The letters that extraction reads together, and writes in one block, at most: a whole number of lines (52,428 of 80, about 4 MiB). */
export const EXTRACTION_READ_RESIDUES = FASTA_LINE_WIDTH * 52_428;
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
  /** For a subject that the run found as a query: that query's position in the run's query input (`foundQueries`, dataset.ts). */
  readonly foundAs?: number;
}

/** Where the letters of a record are: the run's input of this role (the query's for a subject found as a query), or its database. */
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

export interface ExtractionOptions {
  readonly region: ExtractionRegion;
  readonly join: ExtractionJoin;
}

/** One sequence to extract: an interval of one record of a run. */
export interface ExtractionPiece extends Omit<ExtractionTarget, 'span' | 'hsp'> {
  /** The interval asked for and the one the record has (`actual` is what is read). */
  readonly interval: ClippedInterval;
  /** The labels of the HSPs that the piece is for, in the order given. */
  readonly hsps: readonly string[];
  /** Whether the piece is the whole record, whose header has no interval, or an interval of it. */
  readonly region: ExtractionRegion['kind'];
}

export interface ExtractionPlan {
  /** In the order of the HSPs given: a joined piece takes the place of its first HSP. */
  readonly pieces: readonly ExtractionPiece[];
}

/** The letters of one record that an extraction reads. */
export interface ResidueRequest {
  readonly runId: string;
  readonly source: ResidueSource;
  /** The record's position in the input `source`, or its OID in the run's database. */
  readonly position: number;
  /** The ID that the results show, which tells the title to take where a database has several for one sequence. */
  readonly id: string;
  /** The record's length, which its reading must find. */
  readonly length: number;
  /** The positions that the pieces on the record need, each once, ascending (`covered`). */
  readonly intervals: readonly Interval[];
}

/**
 * Reads records: gives the letters of the requests' intervals, one after another, in the order of the requests and of
 * their intervals, in chunks of any size. It rejects where a record does not have the letters that its request says. The
 * requests on one input or database come one after another, by rising position, so that one pass over it gives them.
 * `onTitle` is given the title of the `k`th request before the first of its letters (`RecordTitle`).
 */
export type ReadResidues = (requests: readonly ResidueRequest[], onTitle?: (k: number, title: RecordTitle) => void) => AsyncIterable<Uint8Array>;

/**
 * The title of a record for its header lines: the bytes of its definition line after the ID, none for a record without a
 * title; of a sequence of a database, what follows the ID on the line of blastdbcmd's FASTA, the space before the title too
 * (`databaseTitle`, domain/database-letters.ts); of one of a database without IDs of its own, its definition line
 * (`TitleAlone`).
 */
export type RecordTitle = Uint8Array | TitleAlone;

/** The definition line of a sequence of a database made without -parse_seqids, as the database keeps it (blastdbcmd's `%t`): the whole line is its title. */
export interface TitleAlone {
  readonly alone: Uint8Array;
}

/**
 * The name of a record in extraction headers, on one line: its ID, or for a record without one the name of its place:
 * `Query_K` or `Subject_K`, the local IDs that BLAST gives them (outfmt 6 has `unnamed` for such a subject), `gnl|BL_ORD_ID|OID` in a database.
 */
export function recordLabel(id: string, place: Pick<ExtractionPiece, 'role' | 'position' | 'source'>): string {
  if (id !== '') return id.replace(/\p{Cc}/gu, ' ');
  if (place.source === 'database') return `gnl|BL_ORD_ID|${place.position}`;
  return `${place.role === 'query' ? 'Query' : 'Subject'}_${place.position + 1}`;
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
  const { region, join } = options;
  const cut = (wanted: Interval, length: number): ClippedInterval =>
    region.kind === 'flanked' ? flanked(wanted, region.flanks, length) : clipToRecord(wanted, length);
  const piece = (members: readonly ExtractionTarget[], interval: ClippedInterval): ExtractionPiece => {
    const { runId, runNumber, round, role, position, source, foundAs, recordId, recordLength, unit } = members[0]!;
    return {
      ...{ runId, runNumber, round, role, position, source, recordId, recordLength, unit },
      ...(foundAs === undefined ? {} : { foundAs }),
      interval,
      hsps: [...new Set(members.map((member) => member.hsp))],
      region: region.kind,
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
  return { pieces };
}

/** What a plan reads: one request per record, in the order in which the pieces first need them, and the request of each piece. */
export function residueRequests(plan: ExtractionPlan): { readonly requests: readonly ResidueRequest[]; readonly requestOf: readonly number[] } {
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
  title?: RecordTitle;
}

const lettersOf = (request: ResidueRequest): number => request.intervals.reduce((sum, each) => sum + intervalLength(each), 0);

/**
 * The FASTA file of a plan's sequences in blocks, in the order of its pieces. `read` is asked for each record once,
 * whatever the number of pieces on it; records are read together up to EXTRACTION_READ_RESIDUES letters and
 * EXTRACTION_READ_RECORDS records. The letters that the pieces on a record need are held from its reading to its last
 * piece; a longer sequence that is its record's only one is written as it is read, and not held, unless it is a reverse
 * complement, which begins with its last letter. `onRecords` is told how many of the records to read have all their
 * letters, 0 of them first. The headers have the titles that `read` gives.
 */
export async function* extractionFasta(
  plan: ExtractionPlan,
  read: ReadResidues,
  maxResidues = EXTRACTION_READ_RESIDUES,
  maxRecords = EXTRACTION_READ_RECORDS,
  onRecords?: (read: number, of: number) => void,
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
      if (letters > maxResidues && lastPiece[at] === i) {
        next = end;
        yield* streamed(piece, requests[at]!, read);
        onRecords?.(end, requests.length);
        continue;
      }
      while (end < requests.length && end - next < maxRecords && (letters += lettersOf(requests[end]!)) <= maxResidues) end++;
      const batch = requests.slice(next, end);
      const before = next;
      const onRead = onRecords === undefined ? undefined : (count: number): void => onRecords(before + count, requests.length);
      for (const [k, residues] of (await readTogether(batch, read, onRead)).entries()) held.set(before + k, residues);
      next = end;
    }
    yield* written(piece, held.get(at)!, maxResidues);
    if (lastPiece[at] === i) held.delete(at);
  }
}

/** The FASTA of a piece as its letters arrive. */
async function* streamed(piece: ExtractionPiece, request: ResidueRequest, read: ReadResidues): AsyncGenerator<Uint8Array, void, void> {
  const expected = intervalLength(piece.interval.actual);
  const lines = lineWriter();
  let title: RecordTitle | undefined;
  let count = 0;
  for await (const letters of read([request], (_, given) => (title = given))) {
    if (count === 0 && letters.length > 0) yield headerLine(piece, title);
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
  yield headerLine(piece, held.title);
  const lines = lineWriter();
  for (let from = 0; from < letters.length; from += maxResidues) yield lines.write(letters.subarray(from, Math.min(from + maxResidues, letters.length)));
  const end = lines.end();
  if (end.length > 0) yield end;
}

/** The order in which `ReadResidues` takes requests: by input, and by rising position in it. */
function byPlace(a: ResidueRequest, b: ResidueRequest): number {
  if (a.runId !== b.runId) return a.runId < b.runId ? -1 : 1;
  if (a.source !== b.source) return a.source < b.source ? -1 : 1;
  return a.position - b.position;
}

/** Reads the requests together and gives the letters and the title of each. `onRead` is told how many of them have all their letters, when that changes. */
async function readTogether(
  requests: readonly ResidueRequest[],
  read: ReadResidues,
  onRead?: (count: number) => void,
): Promise<readonly HeldResidues[]> {
  const order = requests.map((_, i) => i).sort((a, b) => byPlace(requests[a]!, requests[b]!));
  const inOrder = order.map((i) => requests[i]!);
  const held = requests.map((request): HeldResidues => {
    const starts = new Float64Array(request.intervals.length);
    let letters = 0;
    request.intervals.forEach((each, i) => {
      starts[i] = letters;
      letters += intervalLength(each);
    });
    return { intervals: request.intervals, starts, letters: new Uint8Array(letters) };
  });
  const expected = held.reduce((sum, each) => sum + each.letters.length, 0);
  let count = 0;
  /** The requests that have all their letters, and the letters that the next one has. Every request asks for a letter. */
  let k = 0;
  let filled = 0;
  for await (const chunk of read(inOrder, (i, title) => (held[order[i]!]!.title = title))) {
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

/** The header line of a sequence, without `>`, its record's title and the line end; see the file comment. */
export function sequenceHeader(piece: Pick<ExtractionPiece, 'recordId' | 'role' | 'position' | 'source' | 'interval' | 'region'>): string {
  const name = recordLabel(piece.recordId, piece);
  return piece.region === 'whole' ? name : `${name}:${intervalText(piece.interval.actual)}`;
}

const encoder = new TextEncoder();
const LF = 0x0a;
const SPACE = 0x20;
const DELETE = 0x7f;

const decoder = new TextDecoder();

/** `text` (a view) without the spaces around it. */
function withoutSpaces(text: Uint8Array): Uint8Array {
  let [from, to] = [0, text.length];
  while (to > 0 && text[to - 1] === SPACE) to--;
  while (from < to && text[from] === SPACE) from++;
  return text.subarray(from, to);
}

/**
 * The first word of a definition line, its ID, and what follows it, its title (a view), as NCBI's FASTA reader keeps the
 * line of a `-subject` record (BLAST+ 2.17.0 -outfmt 11: `>s1   spaced   title  ` has the title `s1   spaced   title`): the
 * line goes without the spaces around it, and the title is what follows the ID and the one space after it, with the spaces
 * in it as they are, so that `>{id} {title}` gives the line back.
 */
export function firstWord(definition: Uint8Array): { readonly word: string; readonly rest: Uint8Array } {
  const text = withoutSpaces(definition);
  let end = 0;
  while (end < text.length && text[end]! > SPACE) end++;
  return { word: decoder.decode(text.subarray(0, end)), rest: text.subarray(Math.min(end + 1, text.length)) };
}

/**
 * The bytes of a header line (see the file comment): a title is written as its record has it, in whatever encoding, on this
 * one line. The space before it is there also without a title, as NCBI's writer has it (BLAST+ 2.17.0 blastdbcmd: `>rec2 `).
 * Of a sequence of a database, `title` is what follows its ID on blastdbcmd's line (`RecordTitle`), that space too where the
 * line has it. Of one without an ID of its own (`TitleAlone`), the whole sequence is `>` and its line, and an interval its
 * ID, the interval and the title after the ID (`titleAfterId`), with a space before it where there is one.
 */
function headerLine(piece: ExtractionPiece, title?: RecordTitle): Uint8Array {
  if (title !== undefined && !(title instanceof Uint8Array)) {
    if (piece.region === 'whole') return joined([encoder.encode('>'), oneLine(title.alone), Uint8Array.of(LF)]);
    const after = oneLine(titleAfterId(title.alone, piece.recordId));
    return joined([encoder.encode(`>${sequenceHeader(piece)}${after.length > 0 ? ' ' : ''}`), after, Uint8Array.of(LF)]);
  }
  const space = piece.source === 'database' && title !== undefined ? '' : ' ';
  return joined([encoder.encode(`>${sequenceHeader(piece)}${space}`), oneLine(title ?? new Uint8Array()), Uint8Array.of(LF)]);
}

/** A title on one line, without DEL and with a space for each other control byte, as outfmt 0 has it. */
const oneLine = (title: Uint8Array): Uint8Array => title.filter((byte) => byte !== DELETE).map((byte) => (byte < SPACE ? SPACE : byte));

/**
 * The title after the ID of the definition line of a sequence of a database without IDs of its own (`TitleAlone`) that the
 * results show as `id` (a view): the line after the spaces it begins with; where its first word is the ID, without that
 * word and the one space after it, the other spaces kept (`s4  two spaces`: ` two spaces`); where it is not, the line
 * whole: nothing of an empty line (BLASTN shows `BL_ORD_ID:1`, BLASTP `unnamed`) or of one of spaces (`gnl|BL_ORD_ID|1`),
 * all of `TPA: a third party`, which NCBI BLAST+ 2.17.0 shows as `a`.
 */
function titleAfterId(line: Uint8Array, id: string): Uint8Array {
  let from = 0;
  while (from < line.length && line[from]! <= SPACE) from++;
  let end = from;
  while (end < line.length && line[end]! > SPACE) end++;
  return decoder.decode(line.subarray(from, end)) === id ? line.subarray(Math.min(end + 1, line.length)) : line.subarray(from);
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
