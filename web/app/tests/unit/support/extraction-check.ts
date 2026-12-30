// The FASTA files of the hits of a real search (support/node-engine.ts) against outfmt 6 of the same run and the letters of
// its subjects. For every HSP,
// - its sequence is the letters of the interval that its coordinates in outfmt 6 give, with flanks cut at the record's
//   ends, or of the whole record,
// - the letters of its own interval, turned to its strand and translated in its frame where the program translates
//   (genetic-code.ts), are sseq of outfmt 6 without its gaps, letter by letter.
import { expect } from 'vitest';
import type { InputRole, ProgramId } from 'losat/domain';
import type { HspRecord } from 'losat/ports';
import type { SearchRequest } from '../../../src/application/coordinator';
import type { ExtractOptions, HitSource } from '../../../src/application/sequence-files';
import { recordLabel } from '../../../src/domain/extraction';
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

export interface Searched {
  readonly session: EngineSession;
  readonly program: ProgramId;
  /** The genetic code of the subjects. */
  readonly code: number;
  /**
   * The letters of each subject as the reader stores them, by its position in the input, or by its OID in the database; for
   * one that the run finds as a query, that query's.
   */
  readonly letters: readonly string[];
  readonly hsps: readonly HspRecord[];
  readonly rows: readonly Row[];
  readonly sources: readonly HitSource[];
}

/** The sides whose letters the program translates. */
export const TRANSLATED: Readonly<Record<ProgramId, readonly InputRole[]>> = { blastn: [], blastp: [], blastx: ['query'], tblastn: ['subject'], tblastx: ['query', 'subject'], psiblast: [] };

/** Runs a search, with the HSPs of its results and their rows of outfmt 6. */
export async function searched(session: EngineSession, request: Omit<SearchRequest, 'requestedThreads'>, letters: readonly string[]): Promise<Searched> {
  const { snapshot } = await session.search({ ...request, extra: [...(request.extra ?? []), '-outfmt', FIELDS] });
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
  return {
    ...{ session, program: request.program, letters },
    ...{ hsps, rows, sources },
    code: Number(request.parameters.find(([option]) => option === '-db_gencode')?.[1] ?? 1),
  };
}

/** The sequences of the file of a run's HSPs with this region. */
async function sequences({ session, sources }: Pick<Searched, 'session' | 'sources'>, region: ExtractOptions['region']): Promise<ReadonlyArray<{ readonly header: string; readonly letters: string }>> {
  const made = await session.files.extract({ sources, fileName: 'run.sequences.fa', region });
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

/** What the checks of a run saw of its subjects. */
export interface Seen {
  /** Where the record cut the flanks of an HSP. */
  readonly ends: Set<'none' | 'left' | 'right' | 'both'>;
  readonly strands: Set<'plus' | 'minus'>;
  /** The positions of the records that have an HSP. */
  readonly records: Set<number>;
  /** The frames of the HSPs of 40 aligned letters or more, "query/subject": short ones are chance. */
  readonly frames: Set<string>;
  gaps: number;
}

export async function checkExtraction(run: Searched, flanks = { left: 90, right: 150 }): Promise<Seen> {
  const { program, hsps, rows, code } = run;
  expect(hsps.length).toBeGreaterThan(0);
  expect(rows.map(({ query, subject }) => [query.start, query.end, subject.start, subject.end])).toEqual(hsps.map((hsp) => [hsp.q_start, hsp.q_end, hsp.s_start, hsp.s_end]));
  const seen: Seen = {
    ends: new Set(),
    strands: new Set(),
    records: new Set(hsps.map((hsp) => hsp.s_idx)),
    frames: new Set(rows.filter(({ query }) => query.aligned.length >= 40).map(({ query, subject }) => `${query.frame}/${subject.frame}`)),
    gaps: 0,
  };
  const position = (i: number) => hsps[i]!.s_idx;
  const where = (i: number) => `${program} HSP ${i} subject ${position(i) + 1}`;
  const written = (i: number) => run.letters[position(i)]!;

  // One sequence for each record of a round (0 without rounds), at the place of its first HSP.
  const firsts = new Map<string, number>();
  hsps.forEach((hsp, i) => {
    const record = `${hsp.round ?? 0}/${hsp.s_idx}`;
    if (!firsts.has(record)) firsts.set(record, i);
  });
  const whole = await sequences(run, { kind: 'whole' });
  expect(whole).toHaveLength(firsts.size);
  [...firsts.values()].forEach((first, at) => same(whole[at]!.letters, written(first), `${where(first)} whole`));

  const hits = await sequences(run, { kind: 'hit' });
  expect(hits).toHaveLength(hsps.length);
  rows.forEach(({ subject: { start, end, frame, aligned }, title }, i) => {
    const [from, to] = [Math.min(start, end), Math.max(start, end)];
    const got = hits[i]!.letters;
    same(got, written(i).slice(from - 1, to), where(i));
    const translated = TRANSLATED[program].includes('subject');
    const minus = start > end;
    const { run: { database }, subject } = run.sources[i]!;
    // NCBI's header (web-publish DECISIONS 69): `{id}:{from}-{to} {title}`, the space kept without a title. The title is the
    // one that the run's results show, which begins with the ID in outfmt 0; that of a subject found as a query is the
    // query's, which they do not show.
    const place = `${recordLabel(subject.id, { source: database === true ? 'database' : 'subject', position: position(i) })}:${from}-${to}`;
    const own = title === subject.id ? '' : title.startsWith(`${subject.id} `) ? title.slice(subject.id.length + 1) : title;
    if (subject.foundAs == null) expect(hits[i]!.header, where(i)).toBe(`${place} ${own}`);
    expect(hits[i]!.header.startsWith(`${place} `), where(i)).toBe(true);
    expect(minus, where(i)).toBe(translated ? frame < 0 : program === 'blastn' && frame < 0);
    // The letters in the direction of the search, as its alignment has them.
    const turned = minus ? reverseComplement(got) : got;
    same(translated ? translate(turned, code) : turned, aligned.replaceAll('-', ''), `${where(i)} aligned`);
    seen.strands.add(minus ? 'minus' : 'plus');
    if (aligned.includes('-')) seen.gaps++;
  });

  const flanked = await sequences(run, { kind: 'flanked', flanks });
  expect(flanked).toHaveLength(hsps.length);
  rows.forEach(({ subject: { start, end } }, i) => {
    const [from, to] = [Math.min(start, end) - flanks.left, Math.max(start, end) + flanks.right];
    const { length } = written(i);
    same(flanked[i]!.letters, written(i).slice(Math.max(from, 1) - 1, to), `${where(i)} with flanks`);
    // The header is the hit's, but that it names the interval written, within the record.
    const hit = `:${Math.min(start, end)}-${Math.max(start, end)} `;
    expect(flanked[i]!.header, `${where(i)} with flanks`).toBe(hits[i]!.header.replace(hit, () => `:${Math.max(from, 1)}-${Math.min(to, length)} `));
    seen.ends.add(from < 1 ? (to > length ? 'both' : 'left') : to > length ? 'right' : 'none');
  });
  return seen;
}
