// A search strategy file (`-import_search_strategy`) whose own query, subject or database the form's search takes, on the
// engine: what the form says and gives to the argv, the run, and "Edit Search". It needs LOSAT_WEB_REACTORS.
import { readdirSync, readFileSync } from 'node:fs';
import { join } from 'node:path';
import { sha256Hex } from 'losat';
import type { ProgramId } from 'losat/domain';
import { beforeAll, describe, expect, it, vi } from 'vitest';
import { shallowRef } from 'vue';
import { findReactors } from '../../build/reactors';
import { SearchDraft, subjectForDatabase, tooLargeText } from '../../src/application/draft';
import { SearchSettingsFiles } from '../../src/application/search-settings';
import { SessionFile } from '../../src/application/session-file';
import { sessionFileWork } from '../../src/application/session-file-work';
import { recordName } from '../../src/domain/dataset';
import { inputFileLabel } from '../../src/domain/input-parts';
import { htmlShownText } from '../../src/domain/outfmt0-html';
import type { RunRecord, RunSnapshot } from '../../src/domain/run';
import type { DatabaseMemory } from '../../src/ports/db-memory';
import InputPanel from '../../src/ui/InputPanel.vue';
import OutputsView from '../../src/ui/OutputsView.vue';
import ResultsPanel from '../../src/ui/ResultsPanel.vue';
import RunDetails from '../../src/ui/RunDetails.vue';
import SearchPanel from '../../src/ui/SearchPanel.vue';
import { fastaFiles } from '../../src/ui/fasta-files';
import { NO_MARKS } from '../../src/ui/subject-marks';
import { strategyInputText } from '../../src/ui/strategy-input';
import { Store } from '../../src/application/store';
import { UnavailableError } from 'losat/ports';
import { REPOSITORY } from '../e2e/support/harness-server';
import { browserCompression } from '../../src/infra/browser/compression';
import { FakeAccessionFetcher } from '../../src/infra/fake/fake-fetcher';
import type { EngineSession } from './support/extraction-check';
import { memoryDownloader, type SavedFile } from './support/memory-downloader';
import { engineSession } from './support/node-engine';
import { renderHtml } from './support/ssr';
import { until } from './support/wait';

const STRATEGIES = join(REPOSITORY, 'LOSAT/tests/fixtures/strategy/import/ss');
const DATABASES = join(REPOSITORY, 'LOSAT/tests/db_search');
const NAMED = 'tests/db_search/arch_snucl';
const OTHER = 'tests/db_search/acbs_n';
const NAMES = `The search strategy file names the database ${NAMED}`;
const NOT_USED = 'Any lists and masks that the file sets are not used.';
const strategyFile = (name: string) => new File([readFileSync(join(STRATEGIES, `${name}.ss`))], `${name}.ss`);
const databaseFiles = (name: string) => readdirSync(DATABASES).filter((each) => each.startsWith(`${name}.n`)).map((each) => new File([readFileSync(join(DATABASES, each))], each, { lastModified: 1000 }));
/** The file of blastn.db with another name in the place of its database's. */
const renamed = (name: string) => new File([readFileSync(join(STRATEGIES, 'blastn.db.ss'), 'latin1').replace(`"${NAMED}"`, `"${name}"`)], 'renamed.ss');

/** The file of blastx.sub with the kinds of its query and its subject swapped: the engine takes neither. */
function swapped(): File {
  const [query, subject] = readFileSync(join(STRATEGIES, 'blastx.sub.ss'), 'latin1').split('subject sequences');
  return new File([`${query!.replaceAll('mol na', 'mol aa')}subject sequences${subject!.replaceAll('mol aa', 'mol na')}`], 'swapped.ss');
}

/** A file of the disk, as Firefox reads it: as it is at each reading, and not at all once it is gone. */
class DiskFile extends File {
  constructor(name: string, public content: Uint8Array<ArrayBuffer> | undefined) {
    super(content === undefined ? [] : [content], name);
  }
  private get now(): Blob {
    return this.content === undefined ? new Blob() : new Blob([this.content]);
  }
  override slice(start?: number, end?: number): Blob {
    return this.content === undefined ? Object.assign(new Blob(), { arrayBuffer: () => this.arrayBuffer() }) : this.now.slice(start, end);
  }
  override stream(): ReadableStream<Uint8Array<ArrayBuffer>> {
    return this.content === undefined ? new ReadableStream({ start: (controller) => controller.error(new Error('The file is gone')) }) : this.now.stream();
  }
  override arrayBuffer(): Promise<ArrayBuffer> {
    return this.content === undefined ? Promise.reject(new Error('The file is gone')) : new Blob([this.content]).arrayBuffer();
  }
}
const OWN = '>own form sequence\nATGACCGCTGGTCGTGTTGAACTGGTTACCGGTCCGATGTTTGCTGGTAAATCTACCTACCTGAAAAACATCTACCAG\n';

const PROTEIN = '>p1\nMFPCDVENWCTHCDQQDIDVQCWEIWCWWPCICVFLQFVEWLVGEWWHNEVDWCYHSVQM\n';

const reactors = findReactors();
let openedIds = 0;

describe.skipIf(reactors === undefined)('the inputs of a search strategy file in the form', () => {
  let session: EngineSession;
  let draft: SearchDraft;
  let settings: SearchSettingsFiles;
  let fetcher: FakeAccessionFetcher;
  /** The database that the browser remembers for the next visit. */
  let databaseMemory: DatabaseMemory | undefined;
  beforeAll(() => {
    session = engineSession(reactors!.serial.bytes);
  });

  const runs = () => session.coordinator.state.get().runs as never as Array<{ snapshot: RunSnapshot; status: string; record: RunRecord }>;
  async function form(strategy: string | File, program: ProgramId = 'blastn', extra = '-outfmt 6 -import_search_strategy s.ss') {
    draft = new SearchDraft({
      engine: session.engine as never,
      data: session.data,
      enqueueAll: (requests) => session.coordinator.enqueueAll(requests),
      runInput: (revisionIds) => session.coordinator.runInput(revisionIds),
      digest: sha256Hex,
      fetcher: (fetcher = new FakeAccessionFetcher()),
      now: () => 1000,
      debounceMs: 0,
      ...(databaseMemory === undefined ? {} : { databaseMemory }),
    });
    settings = new SearchSettingsFiles({ draft, runs, downloader: { save: () => undefined }, counts: { downloading: () => undefined }, maxThreads: () => 4 } as never);
    draft.setProgram(program);
    draft.setExtra(extra);
    draft.setStrategy(typeof strategy === 'string' ? strategyFile(strategy) : strategy);
    await draft.idle();
  }
  /** Chooses the folder that has the database of blastn.db and another one. */
  async function chooseBoth() {
    const files = [...databaseFiles('acbs_n'), ...databaseFiles('arch_snucl')];
    await draft.setSubjectDatabaseFiles(files, files.map(({ name }) => `tests/db_search/${name}`));
    await draft.idle();
  }
  async function edit(snapshot: RunSnapshot) {
    let ended = false;
    const done = settings.edit(snapshot).finally(() => (ended = true));
    await until(() => ended || settings.state.get().question !== undefined, 5_000);
    if (!ended) settings.answer(true);
    expect(await done).toBe(true);
    await draft.idle();
  }
  const says = (role: 'query' | 'subject') => strategyInputText(draft, role);
  /** The run of a press of Run LOSAT, once it has ended. */
  async function run() {
    const queued = await draft.submit();
    expect(queued).toMatchObject({ ok: true });
    await until(() => ['completed', 'failed'].includes(runs().at(-1)!.status), 60_000);
    const { snapshot, status, record } = runs().at(-1)!;
    expect(record.error).toBeUndefined();
    expect(status).toBe('completed');
    return { snapshot, rows: (await session.coordinator.readOutput(snapshot.runId, 6)).trim().split('\n') };
  }
  const text = (input: RunSnapshot['query']) => new TextDecoder().decode(input.bytes);

  it('searches the query and the subject of the file, which the form names, and Edit Search gives the file back alone', async () => {
    await form('blastn.sub');
    expect(draft.readiness()).toBeUndefined();
    expect(says('query')).toBe('2 sequences from the search strategy file: lcl|Query_1 qn1 query nucleotide one; lcl|Query_2 qn2 unrelated nucleotide (no hits expected)');
    expect(says('subject')).toMatch(/^\d+ sequences from the search strategy file: sn1 /);
    const { snapshot, rows } = await run();
    expect(snapshot.argv).toEqual(['blastn', '-outfmt', '6', '-import_search_strategy', 's.ss']);
    expect(rows[0]).toMatch(/^lcl\|Query_1\tsn1\t92\.706\t425\t/);
    // The run's input is the text of the file's sequences, with the titles that the reports show.
    expect(text(snapshot.query)).toMatch(/^>lcl\|Query_1 qn1 query nucleotide one\n[ACGTN]+/);
    expect(snapshot.query.records.count).toBe(2);
    expect(snapshot.query.from).toEqual([{ name: 'the search strategy file blastn.sub.ss', records: 2, leftOut: [], leftOutCount: 0 }]);
    const pairwise = await session.coordinator.readOutput(snapshot.runId, 0);
    expect(pairwise).toContain('Query= lcl|Query_1 qn1 query nucleotide one');

    // The form has gone on to a query of its own and to another file.
    draft.setPaste('query', OWN);
    draft.setStrategy(strategyFile('blastn.sub_range'));
    await draft.idle();
    const edit = settings.edit(snapshot);
    await until(() => settings.state.get().question !== undefined, 5_000);
    settings.answer(true);
    expect(await edit).toBe(true);
    await draft.idle();
    const state = draft.state.get();
    expect([state.query.sources, state.query.paste, state.subject.sources, state.strategies.blastn?.name]).toEqual([[], '', [], 'blastn.sub.ss']);
    expect(draft.supplied()).toEqual(['query', 'subject']);
    expect((await run()).rows).toEqual(rows);
  }, 60_000);

  it('has the searches of a session file again as they were, and Edit Search of one asks for the file', async () => {
    // One with both inputs from the file, and one whose file is of another program than the form, with a subject of the form.
    await form('blastn.sub');
    const both = await run();
    await form('blastx.sub', 'tblastx');
    draft.setPaste('subject', '>p1\nMFPCDVENWCTHCDQQDIDVQCWEIWCWWPCICVFLQFVEWLVGEWWHNEVDWCYHSVQM\n');
    await draft.idle();
    const mixed = await run();
    const saved: SavedFile[] = [];
    const file = () => new SessionFile(() => Promise.resolve(sessionFileWork({ coordinator: session.coordinator, data: session.data, compression: browserCompression, downloader: memoryDownloader((one) => saved.push(one)), app: { version: '0.3.0', build: 'test' }, now: () => 1000, newId: () => `opened-${++openedIds}`, show: () => undefined })));
    const before = session;
    const saving = file();
    await saving.save();
    expect(saving.state.get().message?.text).toMatch(/^Saved /);
    try {
      session = engineSession(reactors!.serial.bytes);
      const opening = file();
      await opening.open(new File([saved[0]!.bytes as BlobPart], saved[0]!.name));
      expect(opening.state.get().message?.lists.some(({ title }) => title.startsWith('In the file, but'))).toBe(false);
      for (const { snapshot, rows } of [both, mixed]) {
        const opened = runs().find((each) => each.snapshot.number === snapshot.number)!.snapshot;
        expect(opened.supplied).toEqual(snapshot.supplied);
        expect([text(opened.query), text(opened.subject), opened.argv]).toEqual([text(snapshot.query), text(snapshot.subject), snapshot.argv]);
        expect((await session.coordinator.readOutput(opened.runId, 6)).trim().split('\n')).toEqual(rows);

        const name = snapshot.program === 'blastn' ? 'blastn.sub' : 'blastx.sub';
        await form('blastn.sub_range', snapshot.program, '');
        await edit(opened);
        const state = draft.state.get();
        // The file is not in the session file: it is asked for, and the inputs that it supplies are not.
        expect(settings.state.get().message).toMatchObject({ kind: 'partial', text: `Loaded Run ${snapshot.number}.`, notApplied: [`-import_search_strategy s.ss (choose the file ${name}.ss)`] });
        expect([state.strategies[snapshot.program], state.query.sources.length, state.subject.sources.length]).toEqual([undefined, 0, snapshot === both.snapshot ? 0 : 1]);
        expect(draft.readiness()).toBeDefined();
        draft.setStrategy(strategyFile(name));
        await draft.idle();
        const again = await run();
        expect(again.snapshot.supplied).toEqual(snapshot.supplied);
        expect(again.rows).toEqual(rows);
      }
    } finally {
      session = before;
    }
  }, 60_000);

  it('gives a sequence of the form the place of the file\'s, each on its own', async () => {
    await form('blastn.sub');
    draft.setPaste('query', OWN);
    await draft.idle();
    expect(draft.supplied()).toEqual(['subject']);
    expect(says('query')).toBe('The query given here is searched, not the 2 sequences of the search strategy file.');
    const own = await run();
    expect(own.snapshot.argv.slice(0, 3)).toEqual(['blastn', '-query', own.snapshot.query.name]);
    expect(own.snapshot.argv).not.toContain('-subject');
    expect(own.rows.every((row) => row === '' || row.startsWith('own\t'))).toBe(true);
    draft.setPaste('query', '');
    draft.setPaste('subject', '>s form subject\n' + text(runs()[0]!.snapshot.query).split('\n').slice(1).filter((line) => !line.startsWith('>')).join(''));
    await draft.idle();
    expect(draft.supplied()).toEqual(['query']);
    const other = await run();
    expect(other.snapshot.argv.slice(0, 2)).toEqual(['blastn', '-subject']);
    expect(other.rows[0]).toMatch(/^lcl\|Query_1\ts\t100\.000\t/);
  }, 60_000);

  it('says the range of the query that the engine searches', async () => {
    await form('blastn.sub_qloc');
    const { queryRange } = draft.supply()!;
    expect(queryRange).toBeDefined();
    expect(says('query')).toContain(`2 sequences from the search strategy file, letters ${queryRange!.from} to ${queryRange!.to} of each: `);
  });

  it('searches the database of exactly the name that the file has, and says before the search when there is none', async () => {
    await form('blastn.db');
    expect(draft.state.get().subjectSource).toBe('database');
    expect(says('subject')).toBe(`${NAMES}. Choose the folder tests, which holds it.`);
    expect(draft.readiness()).toBe(says('subject'));
    // The last part of the name is another name.
    await draft.setSubjectDatabaseFiles(databaseFiles('arch_snucl'));
    await draft.idle();
    expect(says('subject')).toBe(`The database arch_snucl is searched, not the database ${NAMED} that the search strategy file names, which is not in the files chosen. ${NOT_USED}`);
    expect(draft.supplied()).toEqual(['query']);

    await chooseBoth();
    expect(draft.state.get().database.selected).toBe(NAMED);
    expect(says('subject')).toBe(`The database ${NAMED} that the search strategy file names is searched, with any lists and masks that the file sets for it.`);
    const { snapshot, rows } = await run();
    expect(snapshot.argv).toEqual(['blastn', '-outfmt', '6', '-import_search_strategy', 's.ss']);
    expect(snapshot.database?.name).toBe(NAMED);
    expect(rows[0]).toMatch(/^lcl\|Query_1\t/);

    // A filter of the form is of -db: the engine does not read it without.
    draft.setDatabaseFilter('-taxids', '9606');
    await draft.idle();
    expect(draft.supplied()).toEqual(['query']);
    expect(says('subject')).toBe(`The database ${NAMED} that the search strategy file names is searched with the lists and masks set here, not with those of the file.`);
    draft.setDatabaseFilter('-taxids', '');

    draft.setStrategy(undefined);
    draft.clearSubjectDatabase();
    await chooseBoth();
    await edit(snapshot);
    expect([draft.state.get().subjectSource, draft.state.get().database.selected, draft.supplied()]).toEqual(['database', NAMED, ['query', 'subject']]);
  }, 60_000);

  describe('the database that the user selected', () => {
    const subject = () => [draft.state.get().subjectSource, draft.state.get().database.selected, draft.giver('subject')];
    async function selectedOther() {
      await form('blastn.db');
      await chooseBoth();
      draft.selectSubjectDatabase(OTHER);
      await draft.idle();
    }

    it('stays when another strategy file is chosen, and Edit Search of its run brings it back', async () => {
      await selectedOther();
      expect(says('subject')).toBe(`The database ${OTHER} is searched, not the database ${NAMED} that the search strategy file names. ${NOT_USED}`);
      const { snapshot } = await run();
      expect(snapshot.argv.slice(0, 3)).toEqual(['blastn', '-db', OTHER]);
      for (const next of ['blastn.sub', 'blastn.dbmaskk']) {
        draft.setStrategy(strategyFile(next));
        await draft.idle();
        expect(subject()).toEqual(['database', OTHER, 'database']);
      }
      draft.setStrategy(undefined);
      draft.setExtra('');
      await draft.idle();
      await edit(snapshot);
      expect(settings.state.get().message).toBeUndefined();
      expect(subject()).toEqual(['database', OTHER, 'database']);
      expect((await run()).snapshot.argv).toEqual(snapshot.argv);
    }, 60_000);

    it.each(['blastn.db', 'blastn.sub'])('is asked for where Edit Search does not find it: a run with %s', async (strategy) => {
      await form(strategy);
      await chooseBoth();
      draft.selectSubjectDatabase(OTHER);
      const { snapshot } = await run();
      draft.clearSubjectDatabase();
      draft.setStrategy(undefined);
      await edit(snapshot);
      expect(settings.state.get().message?.text).toBe(`Loaded Run ${snapshot.number}. Choose the database ${OTHER} again.`);
      expect(subject()).toEqual(['database', undefined, undefined]);
      expect(draft.state.get().database.remembered?.name).toBe(OTHER);
      expect((await draft.submit()).ok).toBe(false);
      expect(draft.readiness()).toMatch(/^Choose the (folder|files) again\.$/);
      expect(says('subject')).toMatch(strategy === 'blastn.db' ? /acbs_n is searched once it is chosen again, not the database / : /sequences for the subject\. To search them, choose FASTA sequences\.$/);
      await chooseBoth();
      expect(subject()).toEqual(['database', OTHER, 'database']);
    }, 60_000);

    it('stays after a look at a program of the other kind, as the one of the file does', async () => {
      await selectedOther();
      draft.setProgram('blastx');
      await draft.idle();
      draft.setProgram('blastn');
      await draft.idle();
      expect(subject()).toEqual(['database', OTHER, 'database']);

      await form('blastn.db');
      await chooseBoth();
      draft.setProgram('blastx');
      await draft.idle();
      draft.setProgram('blastn');
      await draft.idle();
      expect(subject()).toEqual(['database', NAMED, 'strategy']);

      // Without a file that names it, one that is not the first of the folder.
      await form('blastn.sub', 'blastn', '');
      await chooseBoth();
      draft.selectSubjectDatabase(NAMED);
      draft.setProgram('blastx');
      await draft.idle();
      draft.setProgram('blastn');
      await draft.idle();
      expect(subject()).toEqual(['database', NAMED, 'database']);
    }, 60_000);
  });

  it('goes back from the Database tab whenever the file that opened it goes, and there again with it', async () => {
    const tab = () => draft.state.get().subjectSource;
    await form('blastn.db');
    expect(tab()).toBe('database');
    draft.setExtra('');
    await draft.idle();
    expect(tab()).toBe('fasta');
    draft.setExtra('-import_search_strategy s.ss');
    await draft.idle();
    expect(tab()).toBe('database');
    draft.setProgram('blastp');
    await draft.idle();
    expect(tab()).toBe('fasta');
    draft.setProgram('blastn');
    await draft.idle();
    expect(tab()).toBe('database');
    // Not from the tab that the user opened.
    draft.setSubjectSource('fasta');
    draft.setSubjectSource('database');
    draft.setProgram('blastp');
    await draft.idle();
    expect(tab()).toBe('database');
  }, 60_000);

  it('asks before Edit Search replaces a strategy file that no search has used', async () => {
    await form('blastn.sub');
    const { snapshot } = await run();
    const question = async () => {
      const done = settings.edit(snapshot);
      await until(() => settings.state.get().question !== undefined, 5_000);
      const asked = settings.state.get().question;
      settings.answer(false);
      expect(await done).toBe(false);
      return asked;
    };
    draft.setStrategy(strategyFile('blastn.sub_strand'));
    await draft.idle();
    expect(await question()).toMatchObject({
      title: `Replace the search strategy file with the search of Run ${snapshot.number}?`,
      text: 'The search strategy file (blastn.sub_strand.ss) in the form has not been searched. This cannot be undone.',
    });
    expect(draft.state.get().strategies.blastn!.name).toBe('blastn.sub_strand.ss');
    draft.setPaste('query', '>never searched\nATGGTTACCAACTGGACGTACCATTGACCTAGG\n');
    await draft.idle();
    expect(await question()).toMatchObject({ title: `Replace the query and the search strategy file with the search of Run ${snapshot.number}?` });
    // Another file chosen while the question is open is not replaced by the answer to it.
    const done = settings.edit(snapshot);
    await until(() => settings.state.get().question !== undefined, 5_000);
    draft.setStrategy(strategyFile('blastn.sub_strand'));
    await draft.idle();
    settings.answer(true);
    await done;
    expect(draft.state.get().strategies.blastn!.name).toBe('blastn.sub_strand.ss');
    // The run of a -version has no inputs, but its options replace the file's too.
    draft.setExtra('-version');
    await draft.idle();
    expect(await draft.submit()).toMatchObject({ ok: true });
    draft.setExtra('-import_search_strategy s.ss');
    await draft.idle();
    const again = settings.edit(runs().at(-1)!.snapshot);
    await until(() => settings.state.get().question !== undefined, 5_000);
    expect(settings.state.get().question!.title).toMatch(/^Replace the search strategy file with/);
    settings.answer(false);
    await again;
    // One that a search has used comes back with that search.
    await run();
    await edit(snapshot);
    expect(await settings.edit(runs().at(-1)!.snapshot)).toBe(true);
    expect(settings.state.get().question).toBeUndefined();
  }, 60_000);

  describe('while another strategy file is being read', () => {
    /** The subjects as they stand: how long the records are, and what the check says. */
    const subjects = () => draft.state.get().subject.sources.map(({ status, base, check }) => [status, base === undefined ? undefined : Array.from(base.records.lengths), check?.state]);
    const another = () => new File([readFileSync(join(STRATEGIES, 'blastx.sub.ss'))], 'another.ss');
    /** Holds the engine's answer of what a file supplies, until the function that it gives is called. */
    function holdAnswer() {
      const real = session.engine.strategyInputs;
      let answer = () => {};
      const held = new Promise<void>((resolve) => (answer = resolve));
      const asked = vi.spyOn(session.engine, 'strategyInputs').mockImplementationOnce(async (...args) => held.then(() => real(...args)));
      return { answer: () => answer(), asked };
    }

    it('reads the sequences that Edit Search puts back as the program of the run does, with their range', async () => {
      await form('blastx.sub', 'tblastx');
      draft.setPaste('subject', PROTEIN);
      await draft.idle();
      draft.setRegion('subject', { start: '10', stop: '55' });
      const { snapshot } = await run();
      expect(snapshot.argv.join(' ')).toContain('-subject_loc 10-55');
      draft.setPaste('subject', '');
      draft.setStrategy(another());
      await draft.idle();
      await edit(snapshot);
      expect(subjects()).toEqual([['ready', [60], 'ok']]);
      expect(settings.state.get().message).toBeUndefined();
      expect((await run()).snapshot.argv).toEqual(snapshot.argv);
    }, 60_000);

    it('reads a file that is opened then, and one that is being read then, as the program of the file does', async () => {
      await form('blastx.sub', 'tblastx');
      const real = session.data.indexSource;
      let go = () => {};
      const slow = new Promise<void>((resolve) => (go = resolve));
      const index = vi.spyOn(session.data, 'indexSource').mockImplementationOnce(async (...args) => slow.then(() => real.apply(session.data, args)));
      draft.addFiles('subject', [new File([PROTEIN], 'before.fa')]);
      await until(() => index.mock.calls.length === 1, 5_000);
      const { answer, asked } = holdAnswer();
      draft.setStrategy(another());
      draft.addFiles('subject', [new File([PROTEIN.replace('p1', 'p2')], 'then.fa')]);
      await until(() => asked.mock.calls.length > 0, 5_000);
      go();
      await until(() => subjects().every(([status, , check]) => status === 'ready' && check !== 'pending'), 5_000);
      // Until the file is known, the form reads them as its own program does.
      expect(subjects().map(([, lengths]) => lengths)).toEqual([[40], [40]]);
      // A query, whose letters both programs read alike, is checked again by the one that searches.
      const check = vi.spyOn(session.data, 'checkInput');
      draft.addFiles('query', [new File([OWN], 'q.fa')]);
      await until(() => draft.state.get().query.sources[0]?.check?.state === 'ok', 5_000);
      answer();
      await draft.idle();
      expect(subjects()).toEqual([['ready', [60], 'ok'], ['ready', [60], 'ok']]);
      expect(check.mock.calls.flatMap(([{ role, program }]) => (role === 'query' ? [program] : []))).toEqual(['tblastx', 'blastx']);
      check.mockRestore();
      index.mockRestore();
      asked.mockRestore();
    }, 60_000);

    it('keeps the range of a run whose subject is still being read as the program of a wrong file', async () => {
      await form('blastx.sub', 'tblastx');
      draft.setPaste('subject', PROTEIN);
      await draft.idle();
      draft.setRegion('subject', { start: '10', stop: '55' });
      const { snapshot } = await run();
      await edit(snapshot);
      const real = session.data.indexSource;
      let go = () => {};
      const slow = new Promise<void>((resolve) => (go = resolve));
      const index = vi.spyOn(session.data, 'indexSource').mockImplementation(async (...args) => {
        if (args[1].role === 'subject' && args[1].program === 'tblastx') await slow;
        return real.apply(session.data, args);
      });
      draft.setStrategy(new DiskFile('gone.ss', undefined));
      await until(() => index.mock.calls.length > 0, 5_000);
      draft.setStrategy(another());
      go();
      await draft.idle();
      expect([subjects(), draft.region('subject')]).toEqual([[['ready', [60], 'ok']], { start: '10', stop: '55' }]);
      index.mockRestore();
    }, 60_000);

    it('checks an input again whose check ends then', async () => {
      await form('blastx.sub', 'tblastx');
      const real = session.data.checkInput;
      let go = () => {};
      const slow = new Promise<void>((resolve) => (go = resolve));
      const check = vi.spyOn(session.data, 'checkInput').mockImplementationOnce(async (...args) => slow.then(() => real.apply(session.data, args)));
      draft.addFiles('subject', [new File([PROTEIN], 'p.fa')]);
      await until(() => check.mock.calls.length === 1, 5_000);
      const { answer, asked } = holdAnswer();
      draft.setStrategy(another());
      await until(() => asked.mock.calls.length > 0, 5_000);
      go();
      await until(() => subjects()[0]![2] !== 'pending', 5_000);
      answer();
      await draft.idle();
      expect(subjects()).toEqual([['ready', [60], 'ok']]);
      check.mockRestore();
      asked.mockRestore();
    }, 60_000);

    it('stops a fetch of records that the program of the file does not read', async () => {
      await form('blastx.sub', 'tblastx');
      const { answer, asked } = holdAnswer();
      draft.setStrategy(another());
      await until(() => asked.mock.calls.length > 0, 5_000);
      fetcher.hold();
      draft.setPaste('subject', 'NM_000518.5');
      draft.fetchAccessions('subject');
      await until(() => fetcher.requests.length > 0, 5_000);
      expect(fetcher.requests.at(-1)!.kind).toBe('nucleotide');
      answer();
      await until(() => draft.supply() !== undefined, 5_000);
      expect(draft.state.get().subject.fetch).toBeUndefined();
      fetcher.release();
      await draft.idle();
      expect(draft.state.get().subject.paste).toBe('NM_000518.5');
      asked.mockRestore();
    }, 60_000);
  });

  it('reads the sequences of a run whose strategy file is not there as the run did, with their range', async () => {
    const plain = '-outfmt 6 -import_search_strategy s.ss';
    const parsed = `-parse_deflines ${plain}`;
    // `has`: the form has the subject already, and keeps it.
    for (const [extra, has] of [[plain, false], [plain, true], [parsed, false]] as const) {
      await form('blastx.sub', 'tblastx', extra);
      draft.setPaste('subject', PROTEIN);
      await draft.idle();
      draft.setRegion('subject', { start: '10', stop: '55' });
      const { snapshot, rows } = await run();
      expect(snapshot.argv).toContain('10-55');
      // The form of another page, which has not searched with the file.
      await form('blastn.sub', 'tblastx', '');
      draft.setStrategy(undefined);
      if (has) draft.setPaste('subject', PROTEIN);
      await draft.idle();
      await edit(snapshot);
      expect(draft.state.get().subject.paste).toBe(has ? PROTEIN : '');
      const subject = () => [Array.from(draft.state.get().subject.sources[0]!.base!.records.lengths), draft.region('subject')];
      const left = '-import_search_strategy s.ss (choose the file blastx.sub.ss)';
      expect([subject(), settings.state.get().message!.notApplied]).toEqual([[[60], { start: '10', stop: '55' }], [left]]);
      expect(draft.state.get().parseDeflines).toBe(extra === parsed);
      expect(draft.readiness()).toBe('Choose the file that the search reads as s.ss (-import_search_strategy).');
      draft.setStrategy(strategyFile('blastx.sub'));
      await draft.idle();
      expect(subject()).toEqual([[60], { start: '10', stop: '55' }]);
      const again = await run();
      expect(again.snapshot.argv).toContain('10-55');
      expect(again.rows).toEqual(rows);
      // Without the file and its option the form's own program searches.
      draft.setStrategy(undefined);
      draft.setExtra('-outfmt 6');
      await draft.idle();
      expect(subject()).toEqual([[40], undefined]);
    }
  }, 60_000);

  it('reads the sequences as its own program does once the file is removed while a search is being started', async () => {
    await form('blastx.sub', 'tblastx');
    draft.setPaste('subject', PROTEIN);
    const { snapshot } = await run();
    await edit(snapshot);
    const real = session.coordinator.enqueueAll.bind(session.coordinator);
    let go = () => {};
    const slow = new Promise<void>((resolve) => (go = resolve));
    const queue = vi.spyOn(session.coordinator, 'enqueueAll').mockImplementation(async (...args) => slow.then(() => real(...args)));
    const press = draft.submit();
    await until(() => queue.mock.calls.length > 0, 5_000);
    draft.setStrategy(undefined);
    await draft.idle();
    go();
    expect(await press).toMatchObject({ ok: true });
    await draft.idle();
    expect(Array.from(draft.state.get().subject.sources[0]!.base!.records.lengths)).toEqual([40]);
    queue.mockRestore();
  }, 60_000);

  it('asks for the subject that a run searched, not for the database that its strategy file names', async () => {
    await form('blastn.db');
    draft.setSubjectSource('fasta');
    draft.setPaste('subject', OWN);
    const { snapshot } = await run();
    // Of a session file that was saved without its sequences.
    const { subject } = snapshot;
    const opened: RunSnapshot = { ...snapshot, subject: { ...subject, bytes: new Uint8Array(0), notHeld: { size: subject.bytes.length }, revisionIds: [] } };
    await form('blastn.sub', 'blastn', '');
    draft.setStrategy(undefined);
    await draft.idle();
    await edit(opened);
    expect(settings.state.get().message!.text).toBe(`Loaded Run ${snapshot.number}. Choose the subject ${subject.plainName ?? subject.name} again.`);
    draft.setStrategy(strategyFile('blastn.db'));
    await draft.idle();
    expect([draft.state.get().subjectSource, draft.readiness()]).toEqual(['fasta', `${NAMES}. To search it, choose Database, or add the subject sequences.`]);
    draft.setPaste('subject', OWN);
    const again = (await run()).snapshot;
    expect([again.supplied, text(again.subject)]).toEqual([snapshot.supplied, text(subject)]);
    // The search is started, and the next file is the user's own.
    draft.setPaste('subject', '');
    draft.setStrategy(renamed(OTHER));
    await draft.idle();
    expect(draft.state.get().subjectSource).toBe('database');
  }, 60_000);

  it('checks a sequence again for each program that comes to search it', async () => {
    await form('blastx.sub', 'tblastx');
    // Each program refuses it in its own words.
    const check = vi.spyOn(session.data, 'checkInput').mockImplementation(({ program }) => Promise.resolve({ ok: false, message: `${program} refuses it` }));
    draft.addFiles('query', [new File([OWN], 'q.fa')]);
    await draft.idle();
    const says = () => draft.state.get().query.sources[0]!.check;
    expect(says()).toMatchObject({ state: 'refused', message: 'blastx refuses it' });
    const file = draft.state.get().strategies.tblastx;
    draft.setStrategy(undefined);
    await draft.idle();
    expect(says()).toMatchObject({ message: 'tblastx refuses it' });
    draft.setStrategy(file);
    await draft.idle();
    expect(says()).toMatchObject({ message: 'blastx refuses it' });
    check.mockRestore();
  }, 60_000);

  it('asks for the strategy file, not for sequences, where the file is what is missing', async () => {
    await form('blastn.sub');
    draft.setStrategy(undefined);
    await draft.idle();
    const message = 'Choose the file that the search reads as s.ss (-import_search_strategy).';
    expect(draft.readiness()).toBe(message);
    expect(await draft.submit()).toEqual({ ok: false, message });
    // Also beside sequences of the form.
    draft.setPaste('query', OWN);
    draft.setPaste('subject', OWN);
    await draft.idle();
    expect(await draft.submit()).toEqual({ ok: false, message });
  }, 60_000);

  it('says that a part of LOSAT could not be downloaded, where that keeps the file from being read', async () => {
    const asked = vi.spyOn(session.engine, 'strategyInputs').mockRejectedValue(new UnavailableError('LOSAT could not be downloaded.'));
    await form('blastn.sub');
    const { validation } = draft.state.get();
    expect(validation.state).toBe('unavailable');
    expect(draft.readiness()).toMatch(/^LOSAT could not be downloaded\./);
    const refused = await draft.submit();
    expect(refused).toMatchObject({ ok: false, message: expect.stringMatching(/^LOSAT could not be downloaded\./) });
    asked.mockRestore();
    expect((await run()).snapshot.supplied).toMatchObject({ roles: ['query', 'subject'] });
  }, 60_000);

  it('advises no database of a subject that the form could not search', async () => {
    const large = { key: 'k', name: 'p.fa', status: 'failed', tooLarge: true, error: 'Too large.' } as never;
    await form('blastx.sub', 'tblastx');
    expect(tooLargeText(draft.state.get(), 'subject', large)).toBe('Too large. To search it, use the search strategy file with BLASTX and make a BLAST database of it there.');
    await form('blastx.sub', 'blastx');
    expect(tooLargeText(draft.state.get(), 'subject', large)).toBe('Too large. Make a BLAST database of it to search it.');
  }, 60_000);

  it('goes back from the Database tab that the file before opened, not from the one that the user chose', async () => {
    await form('blastn.db');
    draft.setStrategy(strategyFile('blastn.sub'));
    await draft.idle();
    expect([draft.state.get().subjectSource, draft.supplied()]).toEqual(['fasta', ['query', 'subject']]);
    // A user who goes back from it is not sent there again when the file is read again.
    draft.setStrategy(strategyFile('blastn.db'));
    await draft.idle();
    draft.setSubjectSource('fasta');
    draft.setExtra('-outfmt 6 -parse_deflines -import_search_strategy s.ss');
    await draft.idle();
    expect(draft.state.get().subjectSource).toBe('fasta');
    expect(draft.readiness()).toBe(`${NAMES}. To search it, choose Database, or add the subject sequences.`);
    // The Subject says the same: the button for a folder is on Database.
    expect(says('subject')).toBe(draft.readiness());
    draft.setSubjectSource('database');
    draft.setStrategy(strategyFile('blastn.sub_range'));
    await draft.idle();
    expect([draft.state.get().subjectSource, draft.supplied()]).toEqual(['database', ['query']]);
    expect(draft.readiness()).toBe('Choose a local BLAST database folder or files. To search the subject of the search strategy file, choose FASTA sequences.');
  }, 60_000);

  it('reads the name of the database as -db does, and says what to choose for it', async () => {
    await form(renamed('""My Databases/arch_snucl""'));
    expect(says('subject')).toBe('The search strategy file names the database My Databases/arch_snucl. Choose the folder My Databases, which holds it.');
    const files = databaseFiles('arch_snucl');
    await draft.setSubjectDatabaseFiles(files, files.map(({ name }) => `My Databases/${name}`));
    await draft.idle();
    expect(draft.supplied()).toEqual(['query', 'subject']);
    const { snapshot, rows } = await run();
    expect(snapshot.argv).toEqual(['blastn', '-outfmt', '6', '-import_search_strategy', 's.ss']);
    expect(rows[0]).toMatch(/^lcl\|Query_1\tsn1\t/);

    await form(renamed('arch_snucl'));
    expect(says('subject')).toBe('The search strategy file names the database arch_snucl. Choose its files.');
    for (const path of ['/data/blast/nt', '../nt', './nt']) {
      await form(renamed(path));
      expect(says('subject')).toContain(`names the database ${path}, a path that a web page cannot open. Choose `);
      expect(draft.readiness()).toBe(says('subject'));
    }
    await form(renamed(`${NAMED} ${OTHER}`));
    expect(says('subject')).toContain(`the databases ${NAMED} and ${OTHER}, but a search here takes one. Choose `);
    await chooseBoth();
    expect(draft.giver('subject')).toBe('database');
  }, 60_000);

  it('reads the sequences as the program of the file does, also in the form of a program that reads the other kind', async () => {
    await form('blastx.sub', 'tblastx');
    expect(draft.supplied()).toEqual(['query', 'subject']);
    const { snapshot, rows } = await run();
    expect([snapshot.program, snapshot.query.reader?.program, snapshot.subject.reader?.program]).toEqual(['tblastx', 'blastx', 'blastx']);
    expect(rows[0]).toMatch(/^lcl\|Query_1\t/);
    // The engine found what the page has read.
    const { readRecords } = runs().at(-1)!.record;
    for (const role of ['query', 'subject'] as const) expect(readRecords?.[role]?.lengths ?? snapshot[role].records.lengths).toEqual(snapshot[role].records.lengths);
  }, 60_000);

  it('starts no search of a database that the program of the file cannot read, whatever is selected', async () => {
    for (const [strategy, has] of [['blastx.db', ' and names the protein database '], ['blastx.sub', ', which searches protein databases. To search one, ']] as const) {
      await form(strategy, 'tblastx');
      await chooseBoth();
      expect(draft.state.get().database.selected).toBeDefined();
      expect(says('subject')).toContain(`The search strategy file is for BLASTX${has}`);
      expect(says('subject')).toMatch(/\. To search (it|one), use the file with BLASTX\.$/);
      expect(draft.readiness()).toBe(says('subject'));
      expect(await draft.submit()).toEqual({ ok: false, message: says('subject') });
    }
  }, 60_000);

  it('says why a file supplies nothing, whatever the check says, and asks nothing of it for the help', async () => {
    await form('blastn.sub');
    draft.setStrategy(new File(['not a strategy'], 'broken.ss'));
    await draft.idle();
    const refused = draft.supply()!.refused.query!;
    expect(refused).toMatch(/\S/);
    expect(draft.state.get().validation.state).toBe('invalid');
    expect(await draft.submit()).toEqual({ ok: false, message: refused });
    draft.setExtra('-outfmt 11 -import_search_strategy s.ss');
    await draft.idle();
    expect(draft.state.get().validation).toEqual({ state: 'ok' });
    expect(draft.readiness()).toBe(refused);
    expect(await draft.submit()).toEqual({ ok: false, message: refused });

    const asked = vi.spyOn(session.engine, 'strategyInputs');
    draft.setStrategy(strategyFile('blastn.sub'));
    draft.setExtra('-version -import_search_strategy s.ss');
    await draft.idle();
    expect(asked).not.toHaveBeenCalled();
    expect([draft.state.get().validation, draft.printsKind(), draft.readiness()]).toEqual([{ state: 'ok' }, 'version', undefined]);
    asked.mockRestore();
  }, 60_000);

  it('keeps what the file supplies beside an option that the engine refuses, and reads it once', async () => {
    // The option is wrong when the file is chosen: the database is shown all the same.
    await form('blastn.db', 'blastn', '-word_size 1 -import_search_strategy s.ss');
    expect(draft.state.get().subjectSource).toBe('database');
    await form('blastn.sub', 'blastn', '-no_such_option -import_search_strategy s.ss');
    expect(draft.supplied()).toEqual(['query', 'subject']);
    const asked = vi.spyOn(session.engine, 'strategyInputs');
    draft.setExtra('-word_size 1 -import_search_strategy s.ss');
    await draft.idle();
    expect(says('query')).toMatch(/^2 sequences from the search strategy file: /);
    const { validation } = draft.state.get();
    expect(validation).toMatchObject({ state: 'invalid' });
    expect(await draft.submit()).toMatchObject({ ok: false, message: (validation as { message: string }).message });
    draft.setExtra('-evalue 1e-5 -import_search_strategy s.ss');
    await draft.idle();
    expect(draft.readiness()).toBeUndefined();
    expect(asked).not.toHaveBeenCalled();
    asked.mockRestore();
  }, 60_000);

  it('reads the subjects again for -parse_deflines typed after the file, as the engine does', async () => {
    await form('blastn.sub');
    const before = says('subject');
    draft.setExtra('-outfmt 6 -parse_deflines -import_search_strategy s.ss');
    const { snapshot, rows } = await run();
    expect(says('subject')).not.toBe(before);
    expect(snapshot.subject.reader?.parseDeflines).toBe(true);
    // The record table and the report have the same subjects: the ID that the results show for each is the report's.
    const { shownIds, readRecords } = runs().at(-1)!.record;
    const ids = [0, 1].map((at) => recordName('', 'subject', at, shownIds));
    expect([snapshot.subject.records.count, readRecords?.subject]).toEqual([2, undefined]);
    expect(rows.map((row) => row.split('\t')[1])).toEqual(ids);
  }, 60_000);

  it('takes the database of a file whose query LOSAT cannot read, with the query of the form', async () => {
    await form('blastn.pd');
    const { refused, databases } = draft.supply()!;
    expect(refused).toEqual({ query: "a search strategy whose queries are a list of sequence locations is not supported by LOSAT's BLASTN" });
    expect([draft.readiness(), draft.state.get().subjectSource, databases.length]).toEqual([refused.query, 'database', 1]);
    draft.setPaste('query', OWN);
    const files = databaseFiles('arch_snucl');
    await draft.setSubjectDatabaseFiles(files, files.map(({ name }) => `${databases[0]!.replace(/[^/]*$/, '')}${name}`));
    await draft.idle();
    expect([draft.giver('query'), draft.giver('subject')]).toEqual(['sequences', 'strategy']);
    expect((await run()).snapshot.argv).not.toContain('-db');
  }, 60_000);

  it('searches the file that was chosen, and has no results once it is another one on the disk', async () => {
    const [chosen, later] = ['blastn.sub', 'blastn.sub_range'].map((name) => new Uint8Array(readFileSync(join(STRATEGIES, `${name}.ss`))));
    const disk = new DiskFile('disk.ss', chosen);
    await form(disk);
    /** A run that ends once its file was compared with the disk. */
    const changed = async () => {
      expect(await draft.submit()).toMatchObject({ ok: true });
      await until(() => ['completed', 'failed'].includes(runs().at(-1)!.status), 60_000);
      const { status, record } = runs().at(-1)!;
      expect([status, record.error]).toEqual(['failed', 'The file disk.ss was changed, moved or deleted after it was chosen. Choose it again.']);
    };
    disk.content = later;
    await changed();
    disk.content = undefined;
    await changed();
    disk.content = chosen;
    const { snapshot } = await run();
    expect(snapshot.strategy).toMatchObject({ fileName: 'disk.ss', size: chosen!.length, sha256: await sha256Hex(chosen!) });
    expect(snapshot.supplied).toEqual({ roles: ['query', 'subject'], program: 'blastn' });
    // The same file chosen again is not held a second time.
    const held = draft.state.get().strategies.blastn;
    draft.setStrategy(new File([chosen!], 'disk.ss'));
    await draft.idle();
    expect(draft.state.get().strategies.blastn).toBe(held);
    // "Edit Search" keeps to the file on the disk while it is the one of the run, and gives the run's back where it is not.
    draft.setStrategy(disk);
    await draft.idle();
    await edit(snapshot);
    disk.content = later;
    await changed();
    await edit(snapshot);
    expect(draft.state.get().strategies.blastn).toBe(held);
    expect((await run()).snapshot.strategy).toEqual(snapshot.strategy);
    disk.content = undefined;
    draft.setStrategy(undefined);
    await edit(snapshot);
    expect(settings.state.get().message).toBeUndefined();
    expect((await run()).snapshot.strategy).toEqual(snapshot.strategy);

    // A file that cannot be read when it is chosen is not read later either, also where the form has its own inputs.
    const gone = new DiskFile('gone.ss', undefined);
    draft.setStrategy(gone);
    draft.setPaste('query', OWN);
    draft.setPaste('subject', OWN);
    await draft.idle();
    gone.content = chosen;
    const message = 'The file chosen for -import_search_strategy s.ss (gone.ss) could not be read: The file is gone. Choose it again.';
    expect(draft.readiness()).toBe(message);
    expect(await draft.submit()).toEqual({ ok: false, message });
  }, 60_000);

  it('gives the sequences of the file as text that the page holds, which no run reads again to look for changes', async () => {
    await form('blastn.sub');
    const { query, subject } = draft.supply()!;
    expect([query, subject].map((input) => input!.source.inMemory)).toEqual([true, true]);
    const streams = vi.spyOn(File.prototype, 'stream');
    try {
      // The second one has the bytes of the first, and would read a file of the disk for changes alone.
      await run();
      const { snapshot } = await run();
      expect(snapshot.supplied?.roles).toEqual(['query', 'subject']);
      expect(streams.mock.contexts).not.toContain(query!.source.file);
      expect(streams.mock.contexts).not.toContain(subject!.source.file);
    } finally {
      streams.mockRestore();
    }
  }, 60_000);

  it('reads the sequences of the form as its own program does beside a file that cannot be read', async () => {
    await form('blastx.sub', 'tblastx');
    draft.setPaste('subject', PROTEIN);
    await draft.idle();
    draft.setStrategy(new DiskFile('gone.ss', undefined));
    await draft.idle();
    expect(draft.supply()?.unread).toMatch(/gone\.ss/);
    expect(Array.from(draft.state.get().subject.sources[0]!.base!.records.lengths)).toEqual([40]);
  });

  it('searches the empty file that a run read again after Edit Search, also where the box holds the same white space', async () => {
    await form('blastn.sub');
    draft.addFiles('query', [new File([' \n\n'], 'blank.fa')]);
    const { snapshot } = await run();
    expect(snapshot.supplied?.roles).toEqual(['subject']);
    expect(snapshot.query.records.count).toBe(0);
    draft.removeSource('query', draft.state.get().query.sources[0]!.key);
    draft.setPaste('query', ' \n\n');
    await draft.idle();
    expect(draft.giver('query')).toBe('strategy');
    await edit(snapshot);
    expect(draft.giver('query')).toBe('sequences');
    const again = (await run()).snapshot;
    expect(again.argv).toEqual(snapshot.argv);
    expect(again.query.records.count).toBe(0);
    expect(again.supplied?.roles).toEqual(['subject']);
  });

  it('searches what the file supplies beside a box of spaces and line ends, which is an input without records where it supplies nothing', async () => {
    const card = async (role: 'query' | 'subject') =>
      (await renderHtml(InputPanel, { draft, state: draft.state.get(), role, subjectDatabase: { state: new Store({ status: 'idle' }), runs: session.coordinator.state } })).includes(`${role}-source-0`);
    await form('blastn.sub');
    draft.setPaste('query', ' \n');
    draft.setPaste('subject', '\n\n');
    await draft.idle();
    expect([draft.supplied(), draft.readiness(), draft.runCount(), await card('query'), await card('subject')]).toEqual([['query', 'subject'], undefined, 1, false, false]);
    const { snapshot, rows } = await run();
    expect([snapshot.argv, snapshot.query.records.count]).toEqual([['blastn', '-outfmt', '6', '-import_search_strategy', 's.ss'], 2]);
    expect(rows[0]).toMatch(/^lcl\|Query_1\tsn1\t/);
    // A file that names a database supplies the subject too.
    draft.setStrategy(strategyFile('blastn.db'));
    await draft.idle();
    expect([draft.state.get().subjectSource, draft.giver('subject')]).toEqual(['database', undefined]);
    draft.setSubjectSource('fasta');
    await draft.idle();
    expect([draft.readiness(), await card('subject')]).toEqual([`${NAMES}. To search it, choose Database, or add the subject sequences.`, false]);
    // Without the file the box is what it is on the command line.
    draft.setExtra('');
    draft.setPaste('subject', OWN);
    await draft.idle();
    expect([draft.giver('query'), draft.readiness(), await card('query')]).toEqual(['sequences', undefined, true]);
    const own = await run();
    expect([own.snapshot.query.records.count, own.rows]).toEqual([0, ['']]);
  }, 60_000);

  /** The text of the part of a drawn component that has this test ID; undefined where it is not drawn. */
  function shownIn(html: string, testid: string): string | undefined {
    const at = html.indexOf(`data-testid="${testid}"`);
    if (at < 0) return undefined;
    const tag = /<(\w+)[^<]*$/.exec(html.slice(0, at))![1]!;
    let depth = 1;
    const tags = new RegExp(`<(/?)${tag}\\b[^>]*>`, 'g');
    tags.lastIndex = html.indexOf('>', at) + 1;
    for (let match = tags.exec(html); match !== null; match = tags.exec(html)) {
      depth += match[1] === '/' ? -1 : 1;
      if (depth === 0) return htmlShownText(html.slice(html.indexOf('>', at) + 1, match.index)).replace(/\s+/g, ' ').trim();
    }
    throw new Error(`the ${tag} of ${testid} does not end`);
  }
  const panel = (role: 'query' | 'subject') => renderHtml(InputPanel, { draft, state: draft.state.get(), role, subjectDatabase: { state: new Store({ status: 'idle' }), runs: session.coordinator.state } });

  describe('on the page', () => {
    /** The line beside Run LOSAT. */
    async function summary(): Promise<string> {
      const html = await renderHtml(SearchPanel, {
        draft, settings, examples: { state: new Store({ saved: {}, deleting: {} }), refresh: () => undefined }, counts: { state: new Store({}) }, subjectDatabase: { state: new Store({ status: 'idle' }), runs: session.coordinator.state },
        engineDownloads: new Store({}), attention: {}, attentionState: {}, resultsHeld: false, shown: true,
      });
      return shownIn(html, 'search-summary-line')!;
    }

    it('the line beside Run LOSAT names the program of the file, and no task', async () => {
      await form('tblastx.sub', 'blastn');
      expect(await summary()).toBe('Search translated nucleotide subjects with TBLASTX (translated nucleotide query), the program of the search strategy file.');
      await form('blastn.db');
      await chooseBoth();
      expect(await summary()).toBe(`Search database ${NAMED} with BLASTN, the program of the search strategy file.`);
      // The database that the user selected is not the file's.
      draft.selectSubjectDatabase(OTHER);
      await draft.idle();
      expect(await summary()).toBe(`Search database ${OTHER} with BLASTN, the program of the search strategy file.`);
      // A file that supplies nothing says nothing.
      draft.setStrategy(new File(['not a strategy'], 'broken.ss'));
      await draft.idle();
      expect(await summary()).toContain('with BLASTN, task megablast');
      // The program of a file of which the engine takes neither input searches all the same.
      await form(swapped(), 'tblastx');
      expect(await summary()).toBe('Search protein subjects with BLASTX (translated nucleotide query), the program of the search strategy file.');
      // Nor is the program unknown while "Edit Search" asks for the file.
      await form('blastx.sub', 'tblastx');
      const { snapshot } = await run();
      await form('blastn.sub', 'tblastx', '');
      draft.setStrategy(undefined);
      await draft.idle();
      await edit(snapshot);
      expect(await summary()).toBe('Search protein subjects with BLASTX (translated nucleotide query), the program of the search strategy file.');
      // One that this program cannot search is not said to be searched.
      await form('blastx.sub', 'tblastx');
      await chooseBoth();
      expect(await summary()).toBe('Search protein database with BLASTX (translated nucleotide query), the program of the search strategy file.');
    }, 60_000);

    it('the results and the outputs of a run name the options and the files that its command does', async () => {
      await form('blastn.sub_qloc');
      const { snapshot } = await run();
      const { from, to } = draft.supply()!.queryRange!;
      const opened = await session.opened(snapshot.runId);
      const { loaded } = opened.state.get();
      // What the page does as the state changes needs a document: the state as it is now.
      const results = Object.assign(Object.create(opened) as object, { state: new Store(opened.state.get()) });
      const view = runs().at(-1)!;
      const html = await renderHtml(ResultsPanel, { coordinator: session.coordinator, results, session: new SessionFile(() => Promise.reject(new Error('not used'))), files: fastaFiles(session.files, shallowRef(session.files.state.get()), shallowRef(session.coordinator.state.get())), runs: runs(), marks: NO_MARKS, editBusy: false, editReading: false });
      expect(shownIn(html, 'results-run-options')).toBe('-outfmt 6 -import_search_strategy s.ss');
      expect(['query', 'subject'].map((role) => inputFileLabel(snapshot, role as 'query'))).toEqual([`${snapshot.query.name} (query)`, `${snapshot.subject.name} (subject)`]);
      expect(shownIn(await renderHtml(RunDetails, { run: view, loaded }), 'run-input-query')).toContain(`2 records, ${snapshot.query.bytes.length} bytes, letters ${from} to ${to} of each`);
      const outputs = await renderHtml(OutputsView, { coordinator: session.coordinator, run: view });
      for (const role of ['query', 'subject']) expect(shownIn(outputs, `outputs-${role}-file`)).toBeUndefined();

      // A query of the form is a file of the command, and has no range of the file.
      draft.setPaste('query', OWN);
      const { snapshot: own } = await run();
      expect([inputFileLabel(own, 'query'), own.supplied]).toEqual([`${own.query.name} (-query)`, { roles: ['subject'], program: 'blastn' }]);
      const ownOutputs = await renderHtml(OutputsView, { coordinator: session.coordinator, run: runs().at(-1)! });
      expect(shownIn(ownOutputs, 'outputs-query-file')).toContain(own.query.name);
      expect(shownIn(ownOutputs, 'outputs-subject-file')).toBeUndefined();
    }, 60_000);
  });

  it('leaves the database that the browser remembers for the next visit as it is, until the user chooses one', async () => {
    let kept: unknown = 'none written';
    databaseMemory = { read: () => undefined, write: (_, value) => void (kept = value) };
    try {
      await form('blastn.db');
      expect(draft.state.get().subjectSource).toBe('database');
      draft.setStrategy(strategyFile('blastn.sub'));
      await draft.idle();
      expect(draft.state.get().subjectSource).toBe('fasta');
      expect(kept).toBe('none written');
      await chooseBoth();
      expect(kept).toMatchObject({ name: OTHER });
    } finally {
      databaseMemory = undefined;
    }
  }, 60_000);

  it('reads the sequences of the form as the program of the file does, which searches them', async () => {
    const lengths = () => Array.from(draft.state.get().subject.sources[0]!.base!.records.lengths);
    await form('blastx.sub', 'tblastx', '');
    draft.setPaste('subject', PROTEIN);
    await draft.idle();
    // TBLASTX counts the letters that are codes of nucleotides.
    expect(lengths()).toEqual([40]);
    expect(await panel('subject')).toContain('TBLASTX reads the subject as nucleotide.');

    draft.setExtra('-outfmt 6 -import_search_strategy s.ss');
    await draft.idle();
    expect([lengths(), draft.supplied(), draft.readiness()]).toEqual([[60], ['query'], undefined]);
    const html = await panel('subject');
    expect(html).not.toContain('reads the subject as');
    expect(html).toContain('<span class="kind">protein</span>');
    // The check mark of an accepted input; a protein database of it is for BLASTX, not for this form.
    expect(html).toContain('data-check="ok"');
    expect(subjectForDatabase(draft.state.get())).toBeUndefined();
    expect(html).not.toContain('Make database');
    expect(says('subject')).toBe('The subject given here is searched, not the 2 sequences of the search strategy file.');
    const { snapshot } = await run();
    expect([snapshot.subject.reader?.program, Array.from(snapshot.subject.records.lengths), runs().at(-1)!.record.readRecords]).toEqual(['blastx', [60], undefined]);
    expect(snapshot.supplied).toEqual({ roles: ['query'], program: 'blastx' });

    // Sequences of the form's kind: the card says before the search how they are read.
    draft.setPaste('subject', OWN);
    await draft.idle();
    expect(htmlShownText(await panel('subject')).replace(/\s+/g, ' ')).toContain('BLASTX reads the subject as protein.');
    // With an own query too, the file still gives the program.
    draft.setPaste('query', OWN);
    draft.setPaste('subject', PROTEIN);
    expect((await run()).snapshot).toMatchObject({ supplied: { roles: [], program: 'blastx' }, query: { reader: { program: 'blastx' } }, subject: { reader: { program: 'blastx' } } });
    const both = runs().at(-1)!.snapshot;

    draft.setStrategy(undefined);
    await draft.idle();
    expect(lengths()).toEqual([40]);
    // Edit Search finds the run's own sequences in the form, and they are read by the program of the file again.
    await edit(both);
    expect([lengths(), draft.supplied(), draft.supply()?.program]).toEqual([[60], [], 'blastx']);
    // Words that cannot be read name no file.
    draft.setExtra('-import_search_strategy "s.ss');
    await draft.idle();
    expect([lengths(), draft.state.get().validation.state]).toEqual([[40], 'invalid']);
  }, 60_000);

  it('reads the sequences of the form as the program of a file does of which the engine takes neither input', async () => {
    await form(swapped(), 'tblastx');
    expect(draft.supply()).toMatchObject({ program: 'blastx', databases: [], refused: { query: expect.stringMatching(/./), subject: expect.stringMatching(/./) } });
    expect(draft.supplied()).toEqual([]);
    draft.setPaste('query', OWN);
    draft.setPaste('subject', '>p1\nMFPCDVENWCTHCDQQDIDVQ\n');
    await draft.idle();
    // The 21 letters of a protein, as BLASTX reads them; read as nucleotides they are fewer.
    expect(Array.from(draft.state.get().subject.sources[0]!.base!.records.lengths)).toEqual([21]);
    expect((await run()).snapshot).toMatchObject({ supplied: { roles: [], program: 'blastx' }, subject: { reader: { program: 'blastx' } } });
  }, 60_000);

  it('keeps no file of a search that did not start', async () => {
    await form('blastn.sub_strand');
    const { blastn: refused } = draft.state.get().strategies;
    vi.spyOn(session.coordinator, 'enqueueAll').mockResolvedValueOnce({ ok: false, reason: 'argv', message: 'refused' });
    expect(await draft.submit()).toMatchObject({ ok: false });
    draft.setStrategy(strategyFile('blastn.sub_strand'));
    await draft.idle();
    expect(draft.state.get().strategies.blastn).not.toBe(refused);
  }, 60_000);

  it('compares, fetches and keeps the sequences of the form as the program of the file reads them', async () => {
    await form('blastx.sub', 'tblastx');
    draft.setPaste('subject', '>p1\nMFPCDVENWCTHCDQQDIDVQ\n>p2\nMKVLAAGIVGLLLAQWERTYIP\n');
    await draft.idle();
    const { key } = draft.state.get().subject.sources[0]!;
    draft.setIncluded('subject', key, [1], false);
    const { snapshot } = await run();
    expect(snapshot.subject.records.count).toBe(1);
    // The form has the run's subject, a record left out: Edit Search asks nothing and leaves it.
    expect(await settings.edit(snapshot)).toBe(true);
    await draft.idle();
    expect(draft.state.get().subject.sources[0]).toMatchObject({ key, excluded: [1] });

    draft.setPaste('subject', 'NP_000509.1');
    draft.fetchAccessions('subject');
    await draft.idle();
    expect([...new Set(fetcher.requests.map(({ kind }) => kind))]).toEqual(['protein']);
  }, 60_000);

  it('reads no sequences of an answer that comes after the form has gone on', async () => {
    await form('blastn.sub');
    const added = vi.spyOn(session.data, 'addSource');
    const real = session.engine.strategyInputs;
    let answer = () => {};
    const held = new Promise<void>((resolve) => (answer = resolve));
    const asked = vi.spyOn(session.engine, 'strategyInputs').mockImplementationOnce(async (...args) => held.then(() => real(...args)));
    draft.setStrategy(strategyFile('blastn.sub_range'));
    await until(() => asked.mock.calls.length > 0, 5_000);
    draft.setStrategy(undefined);
    answer();
    await draft.idle();
    expect(added).not.toHaveBeenCalled();
    added.mockRestore();
    asked.mockRestore();
  }, 60_000);
});
