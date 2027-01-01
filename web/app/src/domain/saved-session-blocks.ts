// What the blocks of a session file must be, beyond the lengths that the manifest gives: the texts have the SHA-256 of the
// manifest, the record tables as many records, and the HSP records and the subjects' values name what their run has. The one
// owner of these rules: `sessionToSave` asks them of a run's outputs before a file is written, `openSession` of every block
// of a file, both from the bytes as they pass, so that no block is held for it.
import { failureText } from 'losat/domain';
import { MOST_HSP_RECORDS, MOST_TEXT, searchedRecords, searchedTable, SessionFileError, type PlacedBlock, type SessionManifest, type SessionRun } from './saved-session';
import { shown } from './settings-file';
import { Sha256 } from './sha256';

const LF = 0x0a;

/** One block as its bytes come: `take` in order, then `end`; each says why the block is not one that the file can have. */
interface BlockCheck {
  take(bytes: Uint8Array): string | undefined;
  end(): string | undefined;
}

/** The blocks of a file one after another: `take` each piece of a block, then `end` the block, also one without bytes. */
export class BlockChecks {
  private name: string | undefined;
  private check: BlockCheck | undefined;

  constructor(private readonly manifest: SessionManifest) {}

  take(placed: PlacedBlock, bytes: Uint8Array): void {
    this.refuse(placed, this.of(placed)?.take(bytes));
  }

  end(placed: PlacedBlock): void {
    this.refuse(placed, this.of(placed)?.end());
    this.name = undefined;
  }

  private of(placed: PlacedBlock): BlockCheck | undefined {
    if (this.name !== placed.name) [this.name, this.check] = [placed.name, blockCheck(this.manifest, placed)];
    return this.check;
  }

  private refuse({ name }: PlacedBlock, problem: string | undefined): void {
    if (problem !== undefined) throw new SessionFileError(`The session file is damaged: block "${name}" ${problem}.`, `its ${name.replace(/^run\d+\./, '')} ${problem}`);
  }
}

function blockCheck(manifest: SessionManifest, { block, length }: PlacedBlock): BlockCheck | undefined {
  switch (block.kind) {
    case 'input':
      return digestCheck(manifest.inputs[block.at - 1]!.sha256);
    case 'conffile':
      return digestCheck(manifest.runs[block.run - 1]!.conffile!.sha256);
    case 'ids':
      return idsCheck(manifest.tables[block.at - 1]!.records, length);
    case 'lengths':
      return numbersCheck((length, at) => (Number.isSafeInteger(length) && length >= 0 ? undefined : `gives record ${at} the length ${length}`));
    case 'stream': {
      const run = manifest.runs[block.run - 1]!;
      if (block.stream === 'hits') return hspRecords(manifest, run);
      return block.stream === 'scores' ? subjectScores(manifest, run) : undefined;
    }
    case 'found': {
      const run = manifest.runs[block.run - 1]!;
      const subjects = manifest.tables[searchedTable(run, 'subject') - 1]!.records;
      let last = -1;
      return numbersCheck((position, at) => {
        if (!Number.isInteger(position) || position <= last || position >= subjects) return `gives subject ${at} the position ${position}, not one of the ${subjects} subject records after those before it`;
        last = position;
        return undefined;
      });
    }
    case 'printed':
    case 'file':
      return undefined;
  }
}

/** Piece by piece: `crypto.subtle` would copy the whole text once more. */
function digestCheck(sha256: string): BlockCheck {
  const hash = new Sha256();
  return {
    take: (bytes) => void hash.update(bytes),
    end: () => (hash.digest() === sha256 ? undefined : 'is not the text whose SHA-256 the manifest gives'),
  };
}

/** An ID and a line feed for each record. */
function idsCheck(records: number, length: number): BlockCheck {
  let lines = 0;
  let last = LF;
  return {
    take: (bytes) => {
      for (let at = bytes.indexOf(LF); at >= 0; at = bytes.indexOf(LF, at + 1)) lines++;
      last = bytes[bytes.length - 1] ?? last;
      return undefined;
    },
    end: () => (lines === records && last === LF && (records > 0 || length === 0) ? undefined : `does not have the IDs of ${records} records`),
  };
}

/** 64-bit little-endian floating-point numbers: `problem` says why one, the `at`th from 1, is not one that the block can have. */
function numbersCheck(problem: (value: number, at: number) => string | undefined): BlockCheck {
  const one = new DataView(new ArrayBuffer(8));
  let at = 0;
  return {
    take: (bytes) => {
      for (const byte of bytes) {
        one.setUint8(at++ % 8, byte);
        if (at % 8 !== 0) continue;
        const wrong = problem(one.getFloat64(0, true), at / 8);
        if (wrong !== undefined) return wrong;
      }
      return undefined;
    },
    end: () => undefined,
  };
}

/** A block of JSON Lines: `line` says why the parsed JSON of a line is not one that the block can have, `end` why they are not all. */
function linesCheck(what: string, line: (value: unknown) => string | undefined, end: () => string | undefined): BlockCheck {
  // A byte order mark is part of the line, as `parseHitLines` reads it on every line but the first.
  const decoder = new TextDecoder('utf-8', { fatal: true, ignoreBOM: true });
  let begun: Uint8Array[] = [];
  let held = 0;
  let number = 0;
  const read = (last: Uint8Array): string | undefined => {
    number++;
    let value: unknown;
    try {
      const text = begun.map((part) => decoder.decode(part, { stream: true })).join('') + decoder.decode(last);
      value = JSON.parse(text);
    } catch (error) {
      return `has a ${what} ${number} that is not JSON (${failureText(error).message})`;
    }
    begun = [];
    held = 0;
    const problem = typeof value === 'object' && value !== null && !Array.isArray(value) ? line(value) : 'is not a JSON object';
    return problem === undefined ? undefined : `has a ${what} ${number} that ${problem}`;
  };
  return {
    take: (bytes) => {
      let start = 0;
      for (let lf = bytes.indexOf(LF); lf >= 0; lf = bytes.indexOf(LF, start)) {
        const problem = read(bytes.subarray(start, lf));
        if (problem !== undefined) return problem;
        start = lf + 1;
      }
      held += bytes.length - start;
      // The Data worker reads a line as one text.
      if (held > MOST_TEXT) return `has a ${what} ${number + 1} of more than ${MOST_TEXT} bytes`;
      if (start < bytes.length) begun.push(bytes.slice(start));
      return undefined;
    },
    end: () => (held > 0 ? 'ends inside a line' : end()),
  };
}

const isCount = (value: unknown, most = Number.MAX_SAFE_INTEGER): value is number => typeof value === 'number' && Number.isSafeInteger(value) && value >= 0 && value <= most;
const isNumber = (value: unknown) => value === null || (typeof value === 'number' && Number.isFinite(value));
const isRange = (value: unknown, length: number) =>
  value === null || (Array.isArray(value) && value.length === 2 && isCount(value[0]) && isCount(value[1]) && value[0] <= value[1] && value[1] <= length);
const absent = (value: unknown) => value === undefined || value === null;
/** A round or a pattern occurrence: from 1, in a column of 32 bits. */
const isOrdinal = (value: unknown) => absent(value) || (isCount(value, MOST_HSP_RECORDS) && value > 0);

type Rule = readonly [holds: boolean, expected: string];

/** The first field of `row` whose rule does not hold. */
function wrongField(row: Readonly<Record<string, unknown>>, rules: Readonly<Record<string, Rule>>): string | undefined {
  for (const [field, [holds, expected]] of Object.entries(rules)) {
    if (!holds) return row[field] === undefined ? `has no ${field}` : `has ${field} ${shown(row[field])}, not ${expected}`;
  }
  return undefined;
}

const COORDINATE = `a coordinate (a whole number from 0 to ${MOST_HSP_RECORDS})`;
const ORDINAL = `a whole number from 1 to ${MOST_HSP_RECORDS}`;
const NUMBER = 'null or a number';

/** The rules of `q_idx` and `s_idx`: records that the run searched; those of a database are its OIDs. */
function recordRules(manifest: SessionManifest, run: SessionRun): (row: Readonly<Record<string, unknown>>) => Readonly<Record<string, Rule>> {
  const queries = searchedRecords(manifest, run, 'query') ?? 0;
  const subjects = searchedRecords(manifest, run, 'subject');
  const [mostSubject, subjectWords] = subjects === undefined ? [MOST_HSP_RECORDS, 'a sequence of a database'] : [subjects - 1, `one of the ${subjects} subject records of the run`];
  return ({ q_idx, s_idx }) => ({
    q_idx: [isCount(q_idx, queries - 1), `one of the ${queries} query records of the run`],
    s_idx: [isCount(s_idx, mostSubject), subjectWords],
  });
}

/**
 * The HSP records of a run (docs/web/abi_v2.md §8): each field as domain/hsp-table.ts puts it into typed arrays, which would
 * wrap a number that is too large. They stand by rising `index`, and the HSPs of a query and round by rising `rank`, as the
 * adapter counts them (web/adapter/src/run.rs `emit_hit_records`): the identity of an HSP is its run, query, round and rank.
 * A coordinate can be 0: BLASTP's HSP of length 0 at the first letter (`-ungapped -window_size 0`) ends one before it starts,
 * and a BLASTN alignment of `-db` can begin left of its query record. Fields that the ABI may add later are left alone.
 */
function hspRecords(manifest: SessionManifest, run: SessionRun): BlockCheck {
  const { hitCount } = run.result;
  const { out0, out6 } = run.blocks;
  const records = recordRules(manifest, run);
  let index = 0;
  /** The next rank of each query by round (0: none). The results keep a Map of the same queries. */
  const ranks = new Map<number, Map<number, number>>();
  return linesCheck(
    'HSP record',
    (value) => {
      const record = value as Record<string, unknown>;
      if (index === hitCount) return `is more than the ${hitCount} of the manifest`;
      const problem = wrongField(record, {
        index: [record.index === index, `${index}, as they rise by 1`],
        ...records(record),
        round: [isOrdinal(record.round), ORDINAL],
        rank: [isCount(record.rank), 'a whole number of 0 or more'],
        ...Object.fromEntries(['q_start', 'q_end', 's_start', 's_end'].map((field): [string, Rule] => [field, [isCount(record[field], MOST_HSP_RECORDS), COORDINATE]])),
        ...Object.fromEntries(
          ['query_frame', 'subject_frame'].map((field): [string, Rule] => {
            const frame = record[field];
            return [field, [frame === null || (Number.isInteger(frame) && frame !== 0 && Math.abs(frame as number) <= 3), 'null or a frame of -3 to 3 other than 0']];
          }),
        ),
        // The adapter writes null for a value that is not finite (web/adapter/src/json.rs `number`).
        ...Object.fromEntries(['raw_score', 'bit_score', 'e_value'].map((field): [string, Rule] => [field, [isNumber(record[field]), NUMBER]])),
        subject_length: [record.subject_length === null || isCount(record.subject_length), 'null or a whole number of 0 or more'],
        query_length: [absent(record.query_length) || isCount(record.query_length), 'null or a whole number of 0 or more'],
        ...Object.fromEntries(
          ['query_aligned', 'subject_aligned'].map((field): [string, Rule] => [field, [record[field] === null || typeof record[field] === 'string', 'null or text']]),
        ),
        out6: [isRange(record.out6, out6), `null or a byte range within the run's ${out6} bytes of outfmt 6`],
        ...Object.fromEntries(
          ['out0', 'out0_subject'].map((field): [string, Rule] => [field, [isRange(record[field], out0), `null or a byte range within the run's ${out0} bytes of outfmt 0`]]),
        ),
        occurrence: [isOrdinal(record.occurrence), ORDINAL],
        occurrences: [
          absent(record.occurrences) || (Array.isArray(record.occurrences) && record.occurrences.every((position) => isCount(position, MOST_HSP_RECORDS))),
          `a list of positions in the query (whole numbers from 0 to ${MOST_HSP_RECORDS})`,
        ],
      });
      if (problem !== undefined) return problem;
      index++;
      const [round, query] = [(record.round ?? 0) as number, record.q_idx as number];
      let next = ranks.get(round);
      if (next === undefined) ranks.set(round, (next = new Map()));
      const rank = next.get(query) ?? 0;
      next.set(query, rank + 1);
      return record.rank === rank ? undefined : `has rank ${shown(record.rank)}, not ${rank}, the next one of its query and round`;
    },
    () => (index === hitCount ? undefined : `has ${index} HSP records, but the manifest gives ${hitCount}`),
  );
}

const VALUES = ['max_score', 'total_score', 'query_cover', 'e_value', 'percent_identity'];

/** The values of the subjects (stream 15, docs/web/abi_v2.md §8). */
function subjectScores(manifest: SessionManifest, run: SessionRun): BlockCheck {
  const records = recordRules(manifest, run);
  return linesCheck(
    'line',
    (value) => {
      const row = value as Record<string, unknown>;
      const problem = wrongField(row, {
        ...records(row),
        round: [isOrdinal(row.round), ORDINAL],
        occurrence: [isOrdinal(row.occurrence), ORDINAL],
        ...Object.fromEntries(VALUES.map((field): [string, Rule] => [field, [isNumber(row[field]), NUMBER]])),
        text: [typeof row.text === 'object' && !Array.isArray(row.text), 'null or a JSON object'],
      });
      if (problem !== undefined || row.text === null) return problem;
      const text = row.text as Record<string, unknown>;
      const field = VALUES.find((one) => typeof text[one] !== 'string');
      if (field === undefined) return undefined;
      return text[field] === undefined ? `has no text.${field}` : `has text.${field} ${shown(text[field])}, not text`;
    },
    () => undefined,
  );
}
