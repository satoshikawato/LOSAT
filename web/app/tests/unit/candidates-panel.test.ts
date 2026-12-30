// The Candidates tab (ui/CandidatesPanel.vue) over the real list of candidates (application/candidates.ts): what its rows,
// its form and its runs say, drawn to HTML, and what its buttons do to the list, the focus and the files. The browser
// tests (tests/e2e/candidates.spec.ts) do the same with a page, its keys and real files.
import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { computed, nextTick, shallowRef } from 'vue';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { ALIGNMENTS_FILE, Candidates, SEQUENCES_FILE, type CandidateSource } from '../../src/application/candidates';
import type { AppState, RunView } from '../../src/application/coordinator';
import type { SequenceFiles, SequenceFilesState } from '../../src/application/sequence-files';
import { Store } from '../../src/application/store';
import type { ProgramId } from 'losat/domain';
import { told } from '../../src/ui/announcer';
import CandidatesPanel from '../../src/ui/CandidatesPanel.vue';
import { CANDIDATES_PLACE, type FastaFiles } from '../../src/ui/fasta-files';
import { runSetup } from './support/component-setup';
import { inputTag, inputValue, renderHtml } from './support/ssr';
import { withoutTags } from '../../src/domain/made-outfmt0';

/** The window is as narrow as a phone's. */
let narrow = false;
let stop = () => {};
beforeEach(() => {
  narrow = false;
  for (const kind of ['status', 'alert'] as const) told[kind].value = { key: told[kind].value.key, text: '' };
  vi.stubGlobal('window', { matchMedia: () => ({ matches: narrow, addEventListener: () => {}, removeEventListener: () => {} }) });
});
afterEach(() => {
  stop();
  stop = () => {};
  vi.unstubAllGlobals();
});

interface RunSpec {
  readonly runId: string;
  readonly number: number;
  readonly program?: ProgramId;
  readonly title?: string;
  readonly database?: string;
  readonly queryFile?: '-in_pssm' | '-in_msa';
  readonly options?: readonly string[];
  /** The program that searched, of the search strategy file `strategy.asn` (`-import_search_strategy`). */
  readonly strategyOf?: ProgramId;
}
const RUN: RunSpec = { runId: 'r1', number: 1 };

const runView = ({ runId, number, program = 'blastn', title, database, queryFile, options = [], strategyOf }: RunSpec): RunView =>
  ({
    snapshot: {
      runId,
      number,
      program,
      ...(title === undefined ? {} : { title }),
      argv: [program, '-query', 'query.fa', database === undefined ? '-subject' : '-db', 'target', ...options],
      query: { name: 'q.fa', records: [], bytes: new Uint8Array(), revisionIds: [], sha256: '' },
      ...(queryFile === undefined ? {} : { queryFile: { flag: queryFile, name: 'family.asn', size: 1 } }),
      subject: { name: 's.fa', records: [], bytes: new Uint8Array(), revisionIds: [], sha256: '' },
      ...(database === undefined ? {} : { database: { name: database, kind: 'nucleotide', fileCount: 3, totalBytes: 9, taxdb: false, sqlite: false } }),
      ...(strategyOf === undefined ? {} : { strategy: { name: 'strategy.asn', fileName: 'strategy.asn', size: 1, sha256: '0' } }),
      requestedThreads: 1,
      queuedAt: 0,
    },
    status: 'completed',
    record: { messages: '', engineBuild: 'losat-web 0.2.0', ...(strategyOf === undefined ? {} : { program: strategyOf }) },
  }) as unknown as RunView;

interface HspSpec {
  readonly rank: number;
  readonly s?: readonly [number, number];
  readonly subject?: Partial<CandidateSource['subject']>;
  readonly round?: number;
}
const hsp = (run: RunSpec, { rank, s = [1, 60], subject, round = 0 }: HspSpec): CandidateSource => ({
  id: { runId: run.runId, qIdx: 0, round, rank },
  index: rank,
  alignmentLength: 60,
  run: {
    runId: run.runId,
    number: run.number,
    program: run.program ?? 'blastn',
    ...(run.title === undefined ? {} : { title: run.title }),
    ...(run.database === undefined ? {} : { database: true as const }),
    ...(run.queryFile === undefined ? {} : { queryFile: run.queryFile }),
  },
  query: { position: 0, id: 'q1', length: 300, unit: 'nt' },
  subject: { position: rank, id: `NC_00${rank}.1`, length: 4000, unit: 'nt', ...subject },
  coordinates: { q_start: 1, q_end: 60, s_start: s[0], s_end: s[1], query_frame: null, subject_frame: null },
  row: { evalue: `1e-${10 + rank}`, bitscore: String(100 - rank) } as unknown as CandidateSource['row'],
});

/** The list with these HSPs, and the props of the tab over it. */
function tab(runs: readonly RunSpec[], ...added: readonly CandidateSource[]) {
  const views = runs.map(runView);
  // What the list asks of the writer of the files, which writes nothing here.
  const ended = { ok: false, cancelled: true, message: 'not written in this test' } as const;
  const extract = vi.fn<SequenceFiles['extract']>(async () => ended);
  const exportAlignments = vi.fn<SequenceFiles['exportAlignments']>(async () => ended);
  const candidates = new Candidates({ runs: new Store<AppState>({ runs: views }), files: { extract, exportAlignments }, now: () => 0 });
  if (added.length > 0) expect(candidates.add(added).ok).toBe(true);
  const state = shallowRef(candidates.state.get());
  candidates.state.subscribe((now) => (state.value = now));
  const writing = shallowRef<SequenceFilesState>({});
  const places: string[] = [];
  const write: FastaFiles['write'] = (place, file) => {
    places.push(place);
    void file();
  };
  const files: FastaFiles = { state: writing, asked: shallowRef(), phase: computed(() => undefined), extract: () => {}, write, cancel: () => {}, problem: () => undefined };
  const open = shallowRef(true);
  const props = () => ({ candidates, state: state.value, files, runs: views, shown: open.value });
  return { candidates, state, writing, places, open, extract, exportAlignments, props, html: () => renderHtml(CandidatesPanel, props()) };
}
const three = () => tab([RUN], ...[0, 1, 2].map((rank) => hsp(RUN, { rank })));

interface Bindings {
  list: unknown;
  heading: unknown;
  removeButton: unknown;
  readonly asked: { readonly notes: number } | undefined;
  order: string;
  sorts: number;
  role: 'subject' | 'query';
  whole: boolean;
  flanks: { left: string; right: string };
  join: string;
  readonly region: unknown;
  readonly flankError: string | undefined;
  flankMark(flank: number | string): object;
  readonly left: number | string;
  readonly right: number | string;
  readonly flankUnit: string;
  sort(event: unknown): void;
  move(position: number, by: -1 | 1): Promise<void>;
  remove(position: number): Promise<void>;
  removeSelected(): Promise<void>;
  removeNow(removal: unknown): Promise<void>;
  keepAsked(): Promise<void>;
  selectAll(event: unknown): Promise<void>;
  downloadSequences(): void;
  downloadAlignments(): void;
}
/** The tab in the page, with the calls that move the focus: a row's control, or the heading. */
function shown(made: ReturnType<typeof tab>) {
  const focus: unknown[] = [];
  const mounted = runSetup<Bindings>(CandidatesPanel, made.props);
  stop = mounted.stop;
  const { state: panel } = mounted;
  panel.list = { focusRow: async (...to: unknown[]) => void focus.push(to) };
  panel.heading = { focus: () => focus.push('heading') };
  panel.removeButton = { focus: () => focus.push('Remove selected') };
  const ranks = () => made.state.value.candidates.map((candidate) => candidate.id.rank);
  return { ...made, panel, focus, ranks, sortBy: (value: string) => panel.sort({ target: { value } }) };
}

/** The element of a row's cell, as text without tags. */
function cell(html: string, row: number, field: string): string {
  const from = html.indexOf(`data-testid="candidate-${row}"`);
  expect(from, `row ${row}`).toBeGreaterThan(0);
  const start = html.indexOf(`data-field="${field}"`, from);
  const end = html.indexOf('role="gridcell"', start);
  return withoutTags(html.slice(html.indexOf('>', start) + 1, end < 0 ? undefined : html.lastIndexOf('<', end)))
    .replace(/&#32;|\s+/g, ' ')
    .trim();
}
/** The opening tag of the element with this test ID. */
function tag(html: string, testid: string): string {
  const match = new RegExp(`<[a-z0-9]+\\b[^>]*data-testid="${testid}"[^>]*>`).exec(html);
  expect(match, `expected data-testid="${testid}"`).not.toBeNull();
  return match![0];
}

describe('what the Candidates tab shows', () => {
  it('says that there are none, and offers no file then', async () => {
    const html = await tab([RUN]).html();
    expect(html).toContain('No candidates');
    expect(html).not.toContain('Download');
  });

  it('a row: the range from its smaller end, the strand of a nucleotide subject only, the HSP and its round, and the note', async () => {
    const psi: RunSpec = { runId: 'p', number: 2, program: 'psiblast' };
    const made = tab(
      [RUN, psi],
      hsp(RUN, { rank: 0, s: [120, 90] }),
      hsp(psi, { rank: 3, round: 2, s: [7, 66], subject: { unit: 'aa', length: 1234 } }),
    );
    made.candidates.setNote('r1/0/0/0', 'near "tRNA" <5 kb');
    const html = await made.html();
    expect([1, 2].map((row) => cell(html, row, 'range'))).toEqual(['90 to 120', '7 to 66']);
    expect([1, 2].map((row) => cell(html, row, 'strand'))).toEqual(['minus', '']);
    expect([1, 2].map((row) => cell(html, row, 'query'))).toEqual(['HSP 1.1, query q1', 'HSP 1.4, round 2, query q1']);
    expect([cell(html, 1, 'bitscore'), cell(html, 1, 'evalue')]).toEqual(['100', '1e-10']);
    expect(html).toContain('title="7 to 66 of 1,234 aa"');
    expect(inputValue(html, 'candidate-note-1')).toBe('near &quot;tRNA&quot; &lt;5 kb');
    // One Tab stop: the first row with its controls.
    expect(inputTag(html, 'candidate-mark-1')).toContain('tabindex="0"');
    expect(inputTag(html, 'candidate-mark-2')).toContain('tabindex="-1"');
    // Up of the first and Down of the last do nothing.
    expect(['up-1', 'down-1', 'up-2', 'down-2'].map((button) => tag(html, `candidate-${button}`).includes('aria-disabled="true"'))).toEqual([true, false, false, true]);
  });

  it('says of a run whose results are lost why, and does not offer to show them', async () => {
    const other: RunSpec = { runId: 'r2', number: 2 };
    const made = tab([RUN, other], hsp(RUN, { rank: 0 }), hsp(other, { rank: 0 }));
    made.candidates.resultsLost({ removed: ['r1'], unreadable: ['r2'] } as unknown as Parameters<Candidates['resultsLost']>[0]);
    const html = await made.html();
    expect(cell(html, 1, 'run')).toBe('Run 1 results removed');
    expect(cell(html, 2, 'run')).toBe('Run 2 results not readable');
    expect(html).toContain('title="The browser removed the results of the run."');
    for (const row of [1, 2]) expect(tag(html, `candidate-reveal-${row}`)).toContain('aria-disabled="true"');
    // Their letters come from the inputs, which the page still has.
    expect(tag(html, 'extract-download')).not.toContain('aria-disabled');
  });

  it('gives a phone a card for each: no heads of columns, the names of its numbers, and an ID that can break', async () => {
    narrow = true;
    const html = await three().html();
    expect(/class="([^"]*\btable-head\b[^"]*)"/.exec(html)![1]!.split(' ')).toContain('visually-hidden');
    expect([cell(html, 1, 'bitscore'), cell(html, 1, 'evalue')]).toEqual(['Bit score 100', 'E value 1e-10']);
    expect(html).toContain('NC_<wbr>');
    expect(html).toContain('height:212px');
  });

  it('names the runs of the candidates once each: mode, options as given, inputs or database, and build', async () => {
    const db: RunSpec = { runId: 'd', number: 3, program: 'tblastn', title: 'plastid', database: 'nt', queryFile: '-in_pssm', options: ['-evalue', '1e-5'] };
    // Its search strategy file names another program than the command: the one that searched is the mode.
    const other: RunSpec = { runId: 's', number: 4, program: 'blastx', strategyOf: 'tblastx' };
    const html = await tab([db, RUN, other], hsp(db, { rank: 0 }), hsp(RUN, { rank: 0 }), hsp(db, { rank: 1 }), hsp(other, { rank: 0 })).html();
    // Each name and its value apart; the parts of a value as they stand.
    const text = (number: number) => {
      const from = html.indexOf(`data-testid="candidate-origin-${number}"`);
      const list = html.slice(html.indexOf('>', from) + 1, html.indexOf('</dl>', from));
      return withoutTags(list.replaceAll('</dt>', ' ').replaceAll('</dd>', ' ')).replace(/\s+/g, ' ').trim();
    };
    expect(html.indexOf('candidate-origin-1')).toBeLessThan(html.indexOf('candidate-origin-3'));
    expect(text(1)).toMatch(/^Mode BLASTN Options defaults Query q\.fa Subject s\.fa Build losat-web 0\.2\.0 Submitted /);
    expect(text(3)).toMatch(/^Mode TBLASTN Options -evalue 1e-5 Query family\.asn Database nt Build /);
    expect(text(4)).toMatch(/^Mode TBLASTX \(search strategy strategy\.asn\) Options /);
    expect(html).toContain('Run 3<!--[-->: plastid<!--]-->');
    expect(html).toContain('2 candidates');
  });
});

describe('the form of the files', () => {
  it('names its three groups of radio buttons, so that the arrow keys stay in one', async () => {
    const html = await three().html();
    const names = ['role-subject', 'role-query', 'region-hit', 'region-whole', 'join-separate', 'join-spanning'].map((id) => /\bname="([^"]+)"/.exec(inputTag(html, `extract-${id}`))?.[1]);
    expect(names).not.toContain(undefined);
    expect([names[0], names[2], names[4]]).toEqual([names[1], names[3], names[5]]);
    expect(new Set(names).size).toBe(3);
  });
});

describe('the layout of the rows', () => {
  it('has two lines at every width up to 1199 px, also between 800 and 801 px, as in a zoomed window', () => {
    const css = readFileSync(resolve(import.meta.dirname, '../../src/ui/styles.css'), 'utf8');
    const conditions = [...css.matchAll(/^@media ([^{]*)\{\n([\s\S]*?)^\}/gm)].filter(([, , rules]) => rules!.includes('.candidate-grid.table-row {')).map(([, condition]) => condition!);
    /** How many of those parts of styles.css apply: the rows' two lines, and over them a phone's card. */
    const layouts = (width: number) =>
      conditions.filter((condition) => [...condition.matchAll(/\((min|max)-width: (\d+)px\)/g)].every(([, side, px]) => (side === 'min' ? width >= Number(px) : width <= Number(px)))).length;
    expect([1200, 1199, 801, 800.8, 800, 390].map(layouts)).toEqual([0, 1, 1, 1, 2, 2]);
  });
});

describe('the order of the candidates', () => {
  it('Up and Down move a candidate and the focus with it, on the same button; the list stays where it is scrolled', async () => {
    const { panel, focus, ranks } = shown(three());
    await panel.move(0, 1);
    expect(ranks()).toEqual([1, 0, 2]);
    await panel.move(2, -1);
    expect(ranks()).toEqual([1, 2, 0]);
    expect(focus).toEqual([[1, 'down'], [1, 'up']]);
    expect([panel.order, panel.sorts]).toEqual(['moved', 0]);
  });

  it('Up of the first and Down of the last do nothing', async () => {
    const { panel, focus, ranks } = shown(three());
    await panel.move(0, -1);
    await panel.move(2, 1);
    expect(ranks()).toEqual([0, 1, 2]);
    expect(focus).toEqual([]);
    expect(panel.order).toBe('added');
  });

  it('"Sort by" names the order while the list has it: not after a move, nor when candidates come after a sort', async () => {
    const { panel, candidates, sortBy, ranks } = shown(tab([RUN], hsp(RUN, { rank: 2 }), hsp(RUN, { rank: 0 })));
    sortBy('subject');
    expect(ranks()).toEqual([0, 2]);
    expect([panel.order, panel.sorts]).toEqual(['subject', 1]);
    candidates.add([hsp(RUN, { rank: 1 })]);
    await nextTick();
    expect(panel.order).toBe('moved');
    sortBy('added');
    expect(ranks()).toEqual([2, 0, 1]);
    // In the order of addition, a new candidate has its place at the end.
    candidates.add([hsp(RUN, { rank: 3 })]);
    await nextTick();
    expect(panel.order).toBe('added');
    sortBy('run');
    candidates.remove(candidates.state.get().candidates.map(({ key }) => key));
    await nextTick();
    expect(panel.order).toBe('added');
  });
});

describe('selecting and removing candidates', () => {
  it('Remove gives the focus to the candidate that takes the place, else to the one before, else to the heading', async () => {
    const { panel, focus, ranks } = shown(three());
    await panel.remove(1);
    await panel.remove(1);
    expect(ranks()).toEqual([0]);
    expect(focus).toEqual([[1, 'remove'], [0, 'remove']]);
    await panel.remove(0);
    expect(focus.slice(2)).toEqual(['heading']);
  });

  it('"Remove selected" removes those only, keeps the focus while candidates are left, and does nothing with none selected', async () => {
    const { panel, candidates, focus, ranks } = shown(three());
    candidates.select(['r1/0/0/1'], false);
    await nextTick();
    await panel.removeSelected();
    expect(ranks()).toEqual([1]);
    await panel.removeSelected();
    expect(ranks()).toEqual([1]);
    expect(focus).toEqual(['Remove selected']);
    candidates.selectAll(true);
    await nextTick();
    await panel.removeSelected();
    expect(focus.slice(1)).toEqual(['heading']);
  });

  it('asks once before notes are lost, saying how many, and Cancel changes nothing', async () => {
    const { panel, candidates, focus, ranks } = shown(three());
    candidates.setNote('r1/0/0/0', 'check this one');
    candidates.setNote('r1/0/0/2', 'and this');
    await nextTick();
    await panel.removeSelected();
    expect(panel.asked).toMatchObject({ notes: 2 });
    expect(ranks()).toEqual([0, 1, 2]);
    await panel.keepAsked();
    expect(panel.asked).toBeUndefined();
    expect(ranks()).toEqual([0, 1, 2]);
    expect(focus).toEqual(['Remove selected']);
    await panel.removeSelected();
    await panel.removeNow(panel.asked);
    expect(panel.asked).toBeUndefined();
    expect(ranks()).toEqual([]);
    expect(focus.slice(1)).toEqual(['heading']);
  });

  it('asks for the candidate of a row as well, and gives the focus back to its Remove', async () => {
    const { panel, candidates, focus, ranks } = shown(three());
    candidates.setNote('r1/0/0/1', 'check this one');
    await nextTick();
    await panel.remove(1);
    expect(panel.asked).toMatchObject({ notes: 1 });
    await panel.keepAsked();
    expect(ranks()).toEqual([0, 1, 2]);
    await panel.remove(1);
    await panel.removeNow(panel.asked);
    expect(ranks()).toEqual([0, 2]);
    expect(focus).toEqual([[1, 'remove'], [1, 'remove']]);
  });

  it('does not ask where no note goes: the candidate has none, or one of spaces, or keeps it', async () => {
    const { panel, candidates, ranks } = shown(three());
    candidates.setNote('r1/0/0/0', 'check this one');
    candidates.setNote('r1/0/0/1', '  ');
    await nextTick();
    await panel.remove(1);
    candidates.select(['r1/0/0/0'], false);
    await nextTick();
    await panel.removeSelected();
    expect(panel.asked).toBeUndefined();
    expect(ranks()).toEqual([0]);
  });

  it('takes the question away when another tab is shown', async () => {
    const { panel, candidates, open, ranks } = shown(three());
    candidates.setNote('r1/0/0/1', 'check this one');
    await nextTick();
    await panel.removeSelected();
    expect(panel.asked).toBeDefined();
    open.value = false;
    await nextTick();
    expect(panel.asked).toBeUndefined();
    expect(ranks()).toEqual([0, 1, 2]);
  });

  it('"select all" selects or deselects them, and tells how many', async () => {
    const { panel, state } = shown(three());
    await panel.selectAll({ target: { checked: false } });
    await nextTick();
    expect(state.value.selected.size).toBe(0);
    expect(told.status.value.text).toBe('0 of 3 candidates selected');
    await panel.selectAll({ target: { checked: true } });
    await nextTick();
    expect(told.status.value.text).toBe('3 of 3 candidates selected');
  });
});

describe('the files of the selected candidates', () => {
  it('asks the hit ranges, flanks in whole numbers, or complete sequences, for this tab', () => {
    const { panel, extract, exportAlignments, places, candidates } = shown(three());
    panel.downloadSequences();
    panel.flanks.left = ' 10 ';
    panel.join = 'spanning';
    panel.role = 'query';
    panel.downloadSequences();
    panel.whole = true;
    panel.downloadSequences();
    // The tab's own file form (FastaDownload asks NCBI's), of the selected candidates.
    const given = { sources: candidates.state.get().candidates, fileName: SEQUENCES_FILE };
    expect(extract.mock.calls).toEqual([
      [{ ...given, role: 'subject', region: { kind: 'hit' }, join: 'separate', form: 'candidates' }],
      [{ ...given, role: 'query', region: { kind: 'flanked', flanks: { left: 10, right: 0 } }, join: 'spanning', form: 'candidates' }],
      // Complete sequences have no flanks and nothing to join.
      [{ ...given, role: 'query', region: { kind: 'whole' }, join: 'separate', form: 'candidates' }],
    ]);
    panel.downloadAlignments();
    expect(exportAlignments.mock.calls).toEqual([[{ sources: given.sources, fileName: ALIGNMENTS_FILE }]]);
    expect(places).toEqual(Array.from({ length: extract.mock.calls.length + 1 }, () => CANDIDATES_PLACE));
  });

  it.each([
    ['-1', 'A flank is a whole number, 0 or more.'],
    ['1.5', 'A flank is a whole number, 0 or more.'],
    ['1e3', 'A flank is a whole number, 0 or more.'],
    ['ten', 'A flank is a whole number, 0 or more.'],
    ['1000000000000001', 'A flank is at most 1,000,000,000,000,000.'],
  ])('asks no file with the flank "%s", and says why at its box', async (text, reason) => {
    const { panel, extract, exportAlignments } = shown(three());
    panel.flanks.right = text;
    await nextTick();
    expect(panel.region).toBeUndefined();
    expect(panel.flankError).toBe(reason);
    expect(told.alert.value.text).toBe(reason);
    expect(panel.flankMark(panel.left)).toEqual({});
    expect(panel.flankMark(panel.right)).toMatchObject({ 'aria-invalid': 'true', 'aria-describedby': expect.any(String) as string });
    panel.downloadSequences();
    expect(extract).not.toHaveBeenCalled();
    // The alignments have no flanks; neither have complete sequences.
    panel.downloadAlignments();
    expect(exportAlignments).toHaveBeenCalledTimes(1);
    panel.whole = true;
    expect(panel.flankError).toBeUndefined();
    expect(panel.flankMark(panel.right)).toEqual({});
    panel.downloadSequences();
    expect(extract).toHaveBeenCalledTimes(1);
  });

  it('says how the letters are written: the direction and T for U only where a sequence is of nucleotides', async () => {
    const words = async (made: ReturnType<typeof tab>) => /data-testid="extract-letters"[^>]*>([^<]*)</.exec(await made.html())?.[1];
    const nucleotide = 'Download FASTA writes the sequences in the direction of their records, for hits on the minus strand too, in upper case, with T for U.';
    expect(await words(three())).toBe(nucleotide);
    const protein = { subject: { unit: 'aa' } } as const;
    expect(await words(tab([RUN], hsp(RUN, { rank: 0, ...protein })))).toBe('Download FASTA writes the letters in upper case.');
    expect(await words(tab([RUN], hsp(RUN, { rank: 0, ...protein }), hsp(RUN, { rank: 1 })))).toBe(nucleotide);
  });

  it('takes an empty flank as 0 and a long one as it is: the ends of a record stop it', () => {
    const { panel } = shown(three());
    panel.flanks.left = '';
    expect(panel.region).toEqual({ kind: 'hit' });
    panel.flanks.right = '1234567890';
    expect(panel.region).toEqual({ kind: 'flanked', flanks: { left: 0, right: 1_234_567_890 } });
    expect(panel.flankError).toBeUndefined();
  });

  it('asks none with no candidate selected, nor while another file is written', async () => {
    const made = shown(three());
    made.candidates.selectAll(false);
    await nextTick();
    made.panel.downloadSequences();
    made.panel.downloadAlignments();
    made.candidates.selectAll(true);
    made.writing.value = { busy: 'sequences' };
    await nextTick();
    made.panel.downloadSequences();
    made.panel.downloadAlignments();
    expect(made.extract).not.toHaveBeenCalled();
    expect(made.exportAlignments).not.toHaveBeenCalled();
    expect(tag(await made.html(), 'extract-download')).toContain('aria-disabled="true"');
  });

  it('says beforehand which queries are no sequences, and asks no file when none is', async () => {
    const msa: RunSpec = { runId: 'm', number: 2, program: 'psiblast', queryFile: '-in_msa' };
    const { panel, extract, candidates } = shown(tab([RUN, msa], hsp(msa, { rank: 0 }), hsp(RUN, { rank: 0 })));
    panel.role = 'query';
    panel.downloadSequences();
    expect(extract).toHaveBeenCalledTimes(1);
    candidates.select(['r1/0/0/0'], false);
    await nextTick();
    panel.downloadSequences();
    expect(extract).toHaveBeenCalledTimes(1);
    panel.role = 'subject';
    panel.downloadSequences();
    expect(extract).toHaveBeenCalledTimes(2);
  });

  it('names the unit of the flanks, or both where the selected sequences differ', async () => {
    const { panel, candidates } = shown(tab([RUN], hsp(RUN, { rank: 0 }), hsp(RUN, { rank: 1, subject: { unit: 'aa' } })));
    expect(panel.flankUnit).toBe('nt or aa');
    candidates.select(['r1/0/0/0'], false);
    await nextTick();
    expect(panel.flankUnit).toBe('aa');
    panel.role = 'query';
    expect(panel.flankUnit).toBe('nt');
  });
});
