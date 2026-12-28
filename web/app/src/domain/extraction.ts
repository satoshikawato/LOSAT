// Extraction (design §11.4, plan §5.7): which intervals of which original records to read for the HSPs that the user
// chose, and the FASTA that the application writes from them. Two outputs, kept apart:
//
// - Sequences: the letters of a record as the engine's reader stores them (upper case, `U` of a nucleotide record as
//   `T`, a `>?` gap line as `N` or `X`), in the record's own direction, also for an HSP on the minus strand, as NCBI's
//   "FASTA (aligned sequences)" writes it (BLAST web page, 2026-12-22). A region is the HSP's interval (`hit`), that interval with left and right flanks on the record's axis (`flanked`, left toward position 1), or the whole record
//   (`whole`). Several HSPs on one record of one result list (a run's, or a PSI-BLAST round's) give one sequence each
//   (`separate`, overlaps kept) or one interval from their smallest to their largest position (`spanning`); nothing else
//   is merged. `whole` gives one sequence per record, listing every chosen HSP on it. The record's ends cut a region (the
//   plan keeps the interval asked for: `ClippedInterval.requested`, coordinates.ts). A file has one of two forms
//   (`SequenceForm`):
//
//   `ncbi`, the "Download" of the Descriptions and of the Alignments: the header of NCBI's files of "FASTA (complete
//   sequence)" and "FASTA (aligned sequences)" (BLAST web page, 2026-12-22; BLAST+ 2.17.0 blastdbcmd writes the same),
//   80 letters a line (DECISIONS 69):
//
//     >{id} {title}                 a whole record
//     >{id}:{from}-{to} {title}     an interval of it
//
//   {title} is empty for a record without one (NCBI's writer keeps the space before it then too). Two sequences of one
//   interval have the same header. A database made without -parse_seqids has no IDs of its own: a whole sequence is `>`
//   and its definition line as the database keeps it, whatever ID the results show (blastdbcmd -entry:
//   `> s1 first subject`, `>`); an interval is `>{id}:{from}-{to} {title}`, where {title} is the line after the spaces
//   it begins with, without that ID and the one space after it where it begins with the ID (other spaces stay:
//   `>s4  two spaces` gives `>s4:31-100  two spaces`), and the whole line after those spaces where it does not
//   (`TPA: a third party`, which the results show as `a`); no space follows the interval where the title is empty
//   (`>s1:43-152 first subject`, `>BL_ORD_ID:1:21-105`, `>unnamed:21-105`, `>gnl|BL_ORD_ID|1:21-105`).
//
//   `candidates`, the files of the Candidates tab: an application header, 60 letters a line:
//
//     >{id}:{from}-{to} run={N}[ round={R}] {role}_record={K}[ found_as=query_record_{F}] length={L} unit={nt|aa} hsps={Q.R,...}[ more_hsps={M}] hit_strand={plus|minus|unknown|mixed}[ requested={a}-{b}][ {title}]
//
//   Two sequences of one interval begin with the same word: the HSPs tell them apart, and no suffix is made up. N is the
//   run's number; `round` only for a run with rounds; role `query` or `subject`; K the record's position in the run's input
//   plus 1, which tells records with the same ID apart. The subject of a run of -db has `subject_oid={OID}` in place of
//   `subject_record`. `found_as` only for a subject that the run found as a query and shows as it (losat/domain
//   `ShownIds.subjectLengths`): its coordinates are on that query, whose letters and title the sequence has. L is the
//   record's length in its unit; Q.R each HSP (query record + 1, HSP rank + 1), the first 10 of them, and M the number of
//   the others, where a sequence has more; hit_strand the strand of all the HSPs on this record (`unknown` for a BLASTN HSP
//   of one letter, whose record does not give it; `mixed` where they differ); `requested` only where the record's ends cut
//   the region (a may be 0 or less, b more than L). The title, without the spaces around it, is at the end.
//
//   In both, {id} is the ID that the results show; {from}-{to} the extracted interval (1-based, both ends included, from
//   <= to, whatever the strand), as in NCBI's files; the title is the record's definition line without its ID. The records
//   are those of the run's own FASTA inputs, and the subjects of a run of -db, which are read by OID from its database
//   (domain/database-letters.ts). Of a sequence of a database with IDs, the title is that of its one definition line of the
//   ID that the results show, as blastdbcmd 2.17.0 writes it with -entry {id} -target_only (and -range), also where the
//   sequence has several lines; but where its first line has no ID of its own and the results show it under the ID of a
//   later line, that of its first line (`>AAA00003.1 front`), unless a list restricted the search (-seqidlist, -taxids,
//   ...). A PIR ID is shown and written without its prefix (`>A12345 pir one`, where blastdbcmd writes
//   `>pir||A12345 pir one`). Of a sequence of a database made without -parse_seqids, the title is the line after the ID
//   as in an interval of NCBI's form, also in the Candidates tab's form, whose header always has the interval.
//
// - Gapped alignments (the Candidates tab): for each HSP, the query and subject rows of its HSP record (`query_aligned`,
//   `subject_aligned`) exactly as the engine wrote them, never derived from the original letters, with the record's
//   coordinates (start > end kept: the direction of the search), 60 letters a line:
//
//     >{qid}:{q_start}-{q_end} run={N}[ round={R}] query_record={K} hsp={Q.R} aligned[ frame={f}]
//     >{sid}:{s_start}-{s_end} run={N}[ round={R}] subject_record={K}[ found_as=query_record_{F}] hsp={Q.R} aligned[ frame={f}]
//
//   `frame` only for a translated sequence; `found_as` as above, `found_as=unknown` where the run's queries do not tell
//   which one it is. An HSP whose record has no aligned rows has no alignment to write. No record is read for this file,
//   so it has no titles.
//
// `extractionFasta` writes the sequences as it reads the letters: each record is read once for all its sequences, and a
// sequence longer than one read is written in parts, so what is held does not grow with it. Nothing here reads a file or
// computes a BLAST value.
import type { InputRole, ProgramId } from 'losat/domain';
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
  withinRecord,
  type ClippedInterval,
  type Flanks,
  type HspCoordinates,
  type HspSpan,
  type Interval,
} from './coordinates';
import { recordLabel } from './dataset';
import { hspLabel, translates, type Strand } from './hsp-table';
import { programById, residueUnit, sequenceKind, type ResidueUnit } from './programs';

/** The form of a file of sequences (see the file comment): NCBI's, or the Candidates tab's. */
export type SequenceForm = 'ncbi' | 'candidates';
/** Letters per line of the FASTA that extraction writes: 80 in NCBI's files, 60 in the Candidates tab's (an application choice). */
export const FASTA_LINE_WIDTH: Readonly<Record<SequenceForm, number>> = { ncbi: 80, candidates: 60 };
/** The letters that extraction reads together, and writes in one block, at most: a whole number of lines of either form (52,428 of 80, 69,904 of 60; about 4 MiB). */
export const EXTRACTION_READ_RESIDUES = 80 * 52_428;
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
  /** The form of the file (`SequenceForm`): each caller names it (NCBI's for the "Download", the Candidates tab its own). */
  readonly form: SequenceForm;
}

/** One sequence to extract: an interval of one record of a run. */
export interface ExtractionPiece extends Omit<ExtractionTarget, 'span' | 'hsp'> {
  /** The interval asked for and the one the record has (`actual` is what is read). */
  readonly interval: ClippedInterval;
  /** The labels of the HSPs that the piece is for, in the order given. */
  readonly hsps: readonly string[];
  readonly strand: Strand | 'mixed';
  /** Whether the piece is the whole record, whose header in NCBI's form has no interval, or an interval of it. */
  readonly region: ExtractionRegion['kind'];
}

export interface ExtractionPlan {
  /** In the order of the HSPs given: a joined piece takes the place of its first HSP. */
  readonly pieces: readonly ExtractionPiece[];
  /** The form of the file that `extractionFasta` writes of it. */
  readonly form: SequenceForm;
  /** What the headers of the Candidates tab's form leave undecided, and why (English, one sentence each); none in NCBI's form. */
  readonly notes: readonly string[];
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
  const { region, join, form } = options;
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
  // NCBI's headers have no strand, so there is nothing to explain in their file.
  const undecided = form === 'candidates' ? targets.filter((target) => target.span.strand === 'unknown') : [];
  const notes = [...new Set(undecided.map(unknownStrandNote))];
  return { pieces, form, notes };
}

function unknownStrandNote(target: ExtractionTarget): string {
  return (
    `HSP ${target.hsp} of run ${target.runNumber} covers one letter of ${recordWords(target)}, ` +
    'so its HSP record does not give its strand and the extraction does not decide it (hit_strand=unknown); ' +
    'the Strand= line of its outfmt 0 section shows it.'
  );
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
 * piece; a longer sequence that is its record's only one is written as it is read, and not held. `onRecords` is told how
 * many of the records to read have all their letters, 0 of them first. The headers have the titles that `read` gives.
 */
export async function* extractionFasta(
  plan: ExtractionPlan,
  read: ReadResidues,
  maxResidues = EXTRACTION_READ_RESIDUES,
  maxRecords = EXTRACTION_READ_RECORDS,
  onRecords?: (read: number, of: number) => void,
): AsyncGenerator<Uint8Array, void, void> {
  const width = FASTA_LINE_WIDTH[plan.form];
  if (!Number.isSafeInteger(maxResidues) || maxResidues < width || maxResidues % width !== 0) {
    throw new RangeError(`a read of ${maxResidues} letters is not a whole number of lines of ${width}`);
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
        yield* streamed(plan.form, piece, requests[at]!, read);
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
    yield* written(plan.form, piece, held.get(at)!, maxResidues);
    if (lastPiece[at] === i) held.delete(at);
  }
}

/** The FASTA of a piece as its letters arrive. */
async function* streamed(form: SequenceForm, piece: ExtractionPiece, request: ResidueRequest, read: ReadResidues): AsyncGenerator<Uint8Array, void, void> {
  const expected = intervalLength(piece.interval.actual);
  const lines = lineWriter(FASTA_LINE_WIDTH[form]);
  let title: RecordTitle | undefined;
  let count = 0;
  for await (const letters of read([request], (_, given) => (title = given))) {
    if (count === 0 && letters.length > 0) yield headerLine(form, piece, title);
    count += letters.length;
    if (count > expected) break;
    if (letters.length > 0) yield lines.write(letters);
  }
  checkCount(count, expected);
  const end = lines.end();
  if (end.length > 0) yield end;
}

/** The FASTA of a piece from the letters held for its record, in blocks of `maxResidues` letters. */
function* written(form: SequenceForm, piece: ExtractionPiece, held: HeldResidues, maxResidues: number): Generator<Uint8Array, void, void> {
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
  yield headerLine(form, piece, held.title);
  const lines = lineWriter(FASTA_LINE_WIDTH[form]);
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

/** The header line of a sequence in `form` (without `>`, its record's title and the line end); see the file comment. */
export function sequenceHeader(piece: ExtractionPiece, form: SequenceForm): string {
  const { actual, requested } = piece.interval;
  if (form === 'ncbi') return piece.region === 'whole' ? recordLabel(piece.recordId, piece) : `${recordLabel(piece.recordId, piece)}:${intervalText(actual)}`;
  return (
    `${recordLabel(piece.recordId, piece)}:${intervalText(actual)} ${placeText(piece)} ` +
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
    titledLine(headers.query),
    fastaLines(encoder.encode(hsp.query_aligned)),
    titledLine(headers.subject),
    fastaLines(encoder.encode(hsp.subject_aligned)),
  ]);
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
 * The header line of a piece in `form` (see the file comment), with the title that `ReadResidues` gives (none: the record
 * has none). In NCBI's form a title is written as its record has it, in whatever encoding, on this one line, and the space
 * before it is there also without a title, as NCBI's writer has it (BLAST+ 2.17.0 blastdbcmd: `>rec2 `); of a sequence of
 * a database, `title` is what follows its ID on blastdbcmd's line (`RecordTitle`), that space too where the line has it. Of
 * one without an ID of its own (`TitleAlone`), the whole sequence is `>` and its line, and an interval its ID, the interval
 * and the title after the ID (`titleAfterId`), with a space before it where there is one. In the Candidates tab's form the
 * title (of a `TitleAlone`, the title after the ID) goes without the spaces around it, after one space, and none without one.
 */
function headerLine(form: SequenceForm, piece: ExtractionPiece, title?: RecordTitle): Uint8Array {
  const header = sequenceHeader(piece, form);
  if (title !== undefined && !(title instanceof Uint8Array)) {
    if (form === 'candidates') return titledLine(header, withoutSpaces(titleAfterId(title.alone, piece.recordId)));
    if (piece.region === 'whole') return joined([encoder.encode('>'), lineText(title.alone), Uint8Array.of(LF)]);
    const after = lineText(titleAfterId(title.alone, piece.recordId));
    return joined([encoder.encode(`>${header}${after.length > 0 ? ' ' : ''}`), after, Uint8Array.of(LF)]);
  }
  if (form === 'candidates') return titledLine(header, title === undefined ? undefined : withoutSpaces(title));
  const space = piece.source === 'database' && title !== undefined ? '' : ' ';
  return joined([encoder.encode(`>${header}${space}`), lineText(title ?? new Uint8Array()), Uint8Array.of(LF)]);
}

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

/** The bytes of a header line, and of a title after one space where there is one: a title as its record has it, in whatever encoding, on this one line. */
function titledLine(header: string, title?: Uint8Array): Uint8Array {
  if (title === undefined || title.length === 0) return encoder.encode(`>${header}\n`);
  return joined([encoder.encode(`>${header} `), lineText(title), Uint8Array.of(LF)]);
}

/** A title's bytes on one line: no control character, no DELETE. */
const lineText = (title: Uint8Array): Uint8Array => title.filter((byte) => byte !== DELETE).map((byte) => (byte < SPACE ? SPACE : byte));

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
export function lineWriter(width: number): { write(letters: Uint8Array): Uint8Array; end(): Uint8Array } {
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

/** The letters in lines of the Candidates tab's width, every line ended with LF. */
function fastaLines(letters: Uint8Array): Uint8Array {
  const lines = lineWriter(FASTA_LINE_WIDTH.candidates);
  return joined([lines.write(letters), lines.end()]);
}
