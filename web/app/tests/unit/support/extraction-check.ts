// The files of the candidates of a real search (support/node-engine.ts) against outfmt 6 of the same run and the letters of
// its records. For every HSP and both roles,
// - each sequence is the letters of the interval that the HSP's coordinates in outfmt 6 give, with flanks cut at the
//   record's ends, joined, or of the whole record,
// - the letters of the HSP's own interval, turned to its strand and translated in its frame where the program translates
//   (genetic-code.ts), are qseq and sseq of outfmt 6 without their gaps, letter by letter.
import { expect } from 'vitest';
import type { InputRole, ProgramId } from 'losat/domain';
import type { HspRecord } from 'losat/ports';
import type { CandidateSource, ExtractOptions } from '../../../src/application/candidates';
import type { SearchRequest } from '../../../src/application/coordinator';
import { headingTitle } from '../../../src/domain/outfmt0';
import { reverseComplement, translate } from './genetic-code';
import type { engineSession } from './node-engine';

export type EngineSession = ReturnType<typeof engineSession>;

/** An HSP's row of outfmt 6 with these fields, for the CLI's own coordinates and aligned letters, and its subject's title in a database. */
const FIELDS = '6 qstart qend sstart send qframe sframe qseq sseq stitle';
interface Row {
  readonly query: Side;
  readonly subject: Side;
  /** The subject's definition as the results show it, with its ID or without; empty for a record without a title. */
  readonly title: string;
}
interface Side {
  readonly start: number;
  readonly end: number;
  readonly frame: number;
  readonly aligned: string;
}
function rowOf(line: string): Row {
  const [qstart, qend, sstart, send, qframe, sframe, qseq, sseq, stitle] = line.split('\t');
  return {
    query: { start: Number(qstart), end: Number(qend), frame: Number(qframe), aligned: qseq! },
    subject: { start: Number(sstart), end: Number(send), frame: Number(sframe), aligned: sseq! },
    title: stitle === 'N/A' ? '' : stitle!,
  };
}

/**
 * The letters of each record as the reader stores them, by its position in the input, or by its OID in the database; for a
 * subject that the run finds as a query, that query's. Without them for a role, the letters of the whole records that the
 * run's own files give take their place.
 */
export type RecordLetters = Readonly<Partial<Record<InputRole, readonly string[]>>>;

export interface Searched {
  readonly session: EngineSession;
  readonly program: ProgramId;
  readonly codes: Readonly<Record<InputRole, number>>;
  readonly letters: RecordLetters;
  readonly hsps: readonly HspRecord[];
  readonly rows: readonly Row[];
  readonly sources: readonly CandidateSource[];
}

/** The sides whose letters the program translates. */
export const TRANSLATED: Readonly<Record<ProgramId, readonly InputRole[]>> = { blastn: [], blastp: [], blastx: ['query'], tblastn: ['subject'], tblastx: ['query', 'subject'], psiblast: [] };

/** Runs a search, with the HSPs of its results and their rows of outfmt 6. */
export async function searched(session: EngineSession, request: Omit<SearchRequest, 'requestedThreads' | 'extra'>, letters: RecordLetters): Promise<Searched> {
  const { snapshot } = await session.search({ ...request, extra: ['-outfmt', FIELDS] });
  const output = new TextDecoder().decode(await session.data.readOutput(snapshot.runId, 4));
  const hsps = await session.data.readHits(snapshot.runId);
  const sources = await session.sources(snapshot.runId);
  // PSI-BLAST ends a round with an empty line, and with a line of words where it found nothing new.
  const rows = output.split('\n').filter((line) => line.includes('\t')).map(rowOf);
  if (request.database === undefined) {
    // stitle is N/A for every subject here. The heading of outfmt 0 has the title, on lines that end with the space before the
    // next word, or words of its own for a protein without one.
    for (const [i, { out0_subject: range }] of hsps.entries()) {
      const heading = new TextDecoder().decode(await session.data.readOutputRange(snapshot.runId, 0, ...range!));
      rows[i] = { ...rows[i]!, title: headingTitle(heading).replaceAll('\n', '').replace(/(?:^| )unnamed protein product$/, '') };
    }
  }
  const code = (flag: string) => Number(request.parameters.find(([option]) => option === flag)?.[1] ?? 1);
  return {
    ...{ session, program: request.program, letters },
    ...{ hsps, rows, sources },
    codes: { query: code('-query_gencode'), subject: code('-db_gencode') },
  };
}

/** The sequences of the file that `options` make of a run's HSPs. */
async function sequences({ session, sources }: Pick<Searched, 'session' | 'sources'>, options: ExtractOptions): Promise<ReadonlyArray<{ readonly header: string; readonly letters: string }>> {
  const made = await session.candidates.extract({ sources, ...options });
  if (!made.ok) throw new Error(made.message);
  expect(made.summary.notWritten).toEqual([]);
  const file = new TextDecoder().decode(session.saved.at(-1)!.bytes);
  // A title can have a `>` too.
  const records = file.split(/^>/m).slice(1).map((record) => {
    const [header, ...lines] = record.split('\n');
    return { header: header!, letters: lines.join('') };
  });
  expect(made.summary.sequences).toBe(records.length);
  return records;
}

/** Compares two texts, and shows only where they differ: they may be long. */
function same(got: string, wanted: string, where: string): void {
  if (got === wanted) return;
  let at = 0;
  while (got[at] === wanted[at]) at++;
  expect.fail(`${where}: ${got.length} letters for ${wanted.length}, which differ at ${at + 1}: ${got.slice(at, at + 30)} for ${wanted.slice(at, at + 30)}`);
}

/** What the checks of a run saw. */
export interface Seen {
  /** Where the record cut the flanks of an HSP. */
  readonly ends: Readonly<Record<InputRole, Set<'none' | 'left' | 'right' | 'both'>>>;
  readonly strands: Readonly<Record<InputRole, Set<'plus' | 'minus'>>>;
  /** The positions of the records that have an HSP. */
  readonly records: Readonly<Record<InputRole, Set<number>>>;
  /** The frames of the HSPs of 40 aligned letters or more, "query/subject": short ones are chance. */
  readonly frames: Set<string>;
  gaps: number;
}

export async function checkExtraction(run: Searched, flanks = { left: 90, right: 150 }): Promise<Seen> {
  const { program, hsps, rows, codes } = run;
  expect(hsps.length).toBeGreaterThan(0);
  expect(rows.map(({ query, subject }) => [query.start, query.end, subject.start, subject.end])).toEqual(hsps.map((hsp) => [hsp.q_start, hsp.q_end, hsp.s_start, hsp.s_end]));
  const seen: Seen = {
    ends: { query: new Set(), subject: new Set() },
    strands: { query: new Set(), subject: new Set() },
    records: { query: new Set(), subject: new Set() },
    frames: new Set(rows.filter(({ query }) => query.aligned.length >= 40).map(({ query, subject }) => `${query.frame}/${subject.frame}`)),
    gaps: 0,
  };
  for (const role of ['query', 'subject'] as const) {
    const sides = rows.map((row) => row[role]);
    const position = (i: number) => (role === 'query' ? hsps[i]!.q_idx : hsps[i]!.s_idx);
    const where = (i: number) => `${program} HSP ${i} ${role} ${position(i) + 1}`;

    // One sequence for each record of a round (0 without rounds), at the place of its first HSP.
    const round = (i: number) => hsps[i]!.round ?? 0;
    const record = (i: number) => `${round(i)}/${position(i)}`;
    const records = new Map<string, number[]>();
    hsps.forEach((_, i) => records.set(record(i), [...(records.get(record(i)) ?? []), i]));
    const whole = await sequences(run, { role, region: { kind: 'whole' } });
    expect(whole).toHaveLength(records.size);
    const letters = new Map([...records].map(([key, [first]], at) => [key, run.letters[role]?.[position(first!)] ?? whole[at]!.letters]));
    const written = (i: number) => letters.get(record(i))!;
    hsps.forEach((_, i) => seen.records[role].add(position(i)));

    const hits = await sequences(run, { role });
    expect(hits).toHaveLength(hsps.length);
    const turnedHits = await sequences(run, { role, direction: 'hit' });
    expect(turnedHits).toHaveLength(hsps.length);
    sides.forEach(({ start, end, frame, aligned }, i) => {
      const [from, to] = [Math.min(start, end), Math.max(start, end)];
      const got = hits[i]!.letters;
      same(got, written(i).slice(from - 1, to), where(i));
      const translated = TRANSLATED[program].includes(role);
      const minus = start > end;
      const { run: { number, database }, subject } = run.sources[i]!;
      const foundAs = role === 'subject' ? subject.foundAs : undefined;
      const origin = `run=${number}${round(i) === 0 ? '' : ` round=${round(i)}`}`;
      const numbered = role === 'subject' && database === true ? `subject_oid=${position(i)}` : `${role}_record=${position(i) + 1}${foundAs == null ? '' : ` found_as=query_record_${foundAs + 1}`}`;
      const size = `length=${written(i).length} unit=${program === 'blastn' || translated ? 'nt' : 'aa'}`;
      const place = `${origin} ${numbered} ${size} hsps=${hsps[i]!.q_idx + 1}.${hsps[i]!.rank + 1} hit_strand=${minus ? 'minus' : 'plus'}`;
      // The subject's title is the one that the run's results show, which begins with the ID in outfmt 0, and in stitle for a
      // database without IDs of its own. They have no title of the query, and that of a subject found as a query is the query's.
      const { title } = rows[i]!;
      const own = title === subject.id ? '' : title.startsWith(`${subject.id} `) ? title.slice(subject.id.length + 1) : title;
      const ends = `${place}${own === '' ? '' : ` ${own}`}`;
      const [header, turnedHeader] = [hits[i]!.header, turnedHits[i]!.header].map((each) => each.slice(each.indexOf(` ${origin}`) + 1)) as [string, string];
      if (role === 'subject' && foundAs == null) expect(header, where(i)).toBe(ends);
      expect(turnedHeader).toBe(header);
      expect(hits[i]!.header).toContain(`:${from}-${to} ${place}`);
      expect(turnedHits[i]!.header).toContain(`:${minus ? `c${to}-${from}` : `${from}-${to}`} ${place}`);
      expect(minus, where(i)).toBe(translated ? frame < 0 : program === 'blastn' && role === 'subject' && frame < 0);
      const turned = minus ? reverseComplement(got) : got;
      same(turnedHits[i]!.letters, turned, `${where(i)} in its own direction`);
      same(translated ? translate(turned, codes[role]) : turned, aligned.replaceAll('-', ''), `${where(i)} aligned`);
      seen.strands[role].add(minus ? 'minus' : 'plus');
      if (aligned.includes('-')) seen.gaps++;
    });

    const flanked = await sequences(run, { role, region: { kind: 'flanked', flanks } });
    sides.forEach(({ start, end }, i) => {
      const [from, to] = [Math.min(start, end) - flanks.left, Math.max(start, end) + flanks.right];
      const { length } = written(i);
      same(flanked[i]!.letters, written(i).slice(Math.max(from, 1) - 1, to), `${where(i)} with flanks`);
      expect(flanked[i]!.header.match(/ requested=(\S+)/)?.[1]).toBe(from < 1 || to > length ? `${from}-${to}` : undefined);
      seen.ends[role].add(from < 1 ? (to > length ? 'both' : 'left') : to > length ? 'right' : 'none');
    });

    const joined = await sequences(run, { role, join: 'spanning' });
    expect(joined).toHaveLength(records.size);
    [...records.values()].forEach((members, at) => {
      const ends = members.flatMap((i) => [sides[i]!.start, sides[i]!.end]);
      same(joined[at]!.letters, written(members[0]!).slice(Math.min(...ends) - 1, Math.max(...ends)), `${where(members[0]!)} joined`);
      same(whole[at]!.letters, written(members[0]!), `${where(members[0]!)} whole`);
    });
  }
  return seen;
}
