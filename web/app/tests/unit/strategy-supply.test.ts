// A search strategy file (`-import_search_strategy`) whose own query, subject or database the form's search takes, on the
// engine: what the form says and gives to the argv, the run, and "Edit Search". It needs LOSAT_WEB_REACTORS.
import { readdirSync, readFileSync } from 'node:fs';
import { join } from 'node:path';
import { sha256Hex } from 'losat';
import type { ProgramId } from 'losat/domain';
import { beforeAll, describe, expect, it, vi } from 'vitest';
import { findReactors } from '../../build/reactors';
import { SearchDraft } from '../../src/application/draft';
import { SearchSettingsFiles } from '../../src/application/search-settings';
import type { RunRecord, RunSnapshot } from '../../src/domain/run';
import { strategyInputText } from '../../src/ui/strategy-input';
import { REPOSITORY } from '../e2e/support/harness-server';
import { FakeAccessionFetcher } from '../../src/infra/fake/fake-fetcher';
import type { EngineSession } from './support/extraction-check';
import { engineSession } from './support/node-engine';
import { until } from './support/wait';

const STRATEGIES = join(REPOSITORY, 'LOSAT/tests/fixtures/strategy/import/ss');
const DATABASES = join(REPOSITORY, 'LOSAT/tests/db_search');
const NAMED = 'tests/db_search/arch_snucl';
const OTHER = 'tests/db_search/acbs_n';
const NAMES = `The search strategy file names the database ${NAMED}:`;
const WITHOUT = 'without the lists and masks that the file may have for its own';
const strategyFile = (name: string) => new File([readFileSync(join(STRATEGIES, `${name}.ss`))], `${name}.ss`);
const databaseFiles = (name: string) => readdirSync(DATABASES).filter((each) => each.startsWith(`${name}.n`)).map((each) => new File([readFileSync(join(DATABASES, each))], each, { lastModified: 1000 }));
/** The file of blastn.db with another name in the place of its database's. */
const renamed = (name: string) => new File([readFileSync(join(STRATEGIES, 'blastn.db.ss'), 'latin1').replace(`"${NAMED}"`, `"${name}"`)], 'renamed.ss');

/** A file of the disk, as Firefox reads it: as it is at each reading, and not at all once it is gone. */
class DiskFile extends File {
  constructor(name: string, public content: Uint8Array<ArrayBuffer> | undefined) {
    super(content === undefined ? [] : [content], name);
  }
  override arrayBuffer(): Promise<ArrayBuffer> {
    return this.content === undefined ? Promise.reject(new Error('The file is gone')) : new Blob([this.content]).arrayBuffer();
  }
}
const OWN = '>own form sequence\nATGACCGCTGGTCGTGTTGAACTGGTTACCGGTCCGATGTTTGCTGGTAAATCTACCTACCTGAAAAACATCTACCAG\n';

const reactors = findReactors();

describe.skipIf(reactors === undefined)('the inputs of a search strategy file in the form', () => {
  let session: EngineSession;
  let draft: SearchDraft;
  let settings: SearchSettingsFiles;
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
      fetcher: new FakeAccessionFetcher(),
      now: () => 1000,
      debounceMs: 0,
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
    expect(says('query')).toBe('From the search strategy file: 2 sequences: lcl|Query_1 qn1 query nucleotide one; lcl|Query_2 qn2 unrelated nucleotide (no hits expected)');
    expect(says('subject')).toMatch(/^From the search strategy file: \d+ sequences: sn1 /);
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

  it('gives a sequence of the form the place of the file\'s, each on its own', async () => {
    await form('blastn.sub');
    draft.setPaste('query', OWN);
    await draft.idle();
    expect(draft.supplied()).toEqual(['subject']);
    expect(says('query')).toBe('The search strategy file has 2 sequences for the query too: the query chosen here is searched instead.');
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
    expect(says('query')).toContain(`sequences, letters ${queryRange!.from} to ${queryRange!.to} of each: `);
  });

  it('searches the database of exactly the name that the file has, and says before the search when there is none', async () => {
    await form('blastn.db');
    expect(draft.state.get().subjectSource).toBe('database');
    expect(says('subject')).toBe(`${NAMES} choose the folder tests, which holds it.`);
    expect(draft.readiness()).toBe(says('subject'));
    // The last part of the name is another name.
    await draft.setSubjectDatabaseFiles(databaseFiles('arch_snucl'));
    await draft.idle();
    expect(says('subject')).toBe(`${NAMES.slice(0, -1)}, which is not in the files chosen: arch_snucl is searched instead, ${WITHOUT}.`);
    expect(draft.supplied()).toEqual(['query']);

    await chooseBoth();
    expect(draft.state.get().database.selected).toBe(NAMED);
    expect(says('subject')).toBe(`${NAMES} it is searched, with the lists and masks that the file may have for it.`);
    const { snapshot, rows } = await run();
    expect(snapshot.argv).toEqual(['blastn', '-outfmt', '6', '-import_search_strategy', 's.ss']);
    expect(snapshot.database?.name).toBe(NAMED);
    expect(rows[0]).toMatch(/^lcl\|Query_1\t/);

    // A filter of the form is of -db: the engine does not read it without.
    draft.setDatabaseFilter('-taxids', '9606');
    await draft.idle();
    expect(draft.supplied()).toEqual(['query']);
    expect(says('subject')).toBe(`${NAMES} it is searched with the lists and masks set here, not with those of the file.`);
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
      expect(says('subject')).toBe(`${NAMES} ${OTHER} is searched instead, ${WITHOUT}.`);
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
      expect(says('subject')).toMatch(strategy === 'blastn.db' ? /acbs_n is searched instead once it is chosen again/ : /sequences for the subject too: choose FASTA sequences to search them\.$/);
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
    }, 60_000);
  });

  it('goes back from the Database tab that the file before opened, not from the one that the user chose', async () => {
    await form('blastn.db');
    draft.setStrategy(strategyFile('blastn.sub'));
    await draft.idle();
    expect([draft.state.get().subjectSource, draft.supplied()]).toEqual(['fasta', ['query', 'subject']]);
    draft.setSubjectSource('database');
    draft.setStrategy(strategyFile('blastn.sub_range'));
    await draft.idle();
    expect([draft.state.get().subjectSource, draft.supplied()]).toEqual(['database', ['query']]);
    expect(draft.readiness()).toBe('Choose a local BLAST database folder or files, or FASTA sequences to search those of the search strategy file.');
  }, 60_000);

  it('reads the name of the database as -db does, and says what to choose for it', async () => {
    await form(renamed('""My Databases/arch_snucl""'));
    expect(says('subject')).toBe('The search strategy file names the database My Databases/arch_snucl: choose the folder My Databases, which holds it.');
    const files = databaseFiles('arch_snucl');
    await draft.setSubjectDatabaseFiles(files, files.map(({ name }) => `My Databases/${name}`));
    await draft.idle();
    expect(draft.supplied()).toEqual(['query', 'subject']);
    const { snapshot, rows } = await run();
    expect(snapshot.argv).toEqual(['blastn', '-outfmt', '6', '-import_search_strategy', 's.ss']);
    expect(rows[0]).toMatch(/^lcl\|Query_1\tsn1\t/);

    await form(renamed('arch_snucl'));
    expect(says('subject')).toBe('The search strategy file names the database arch_snucl: choose its files.');
    for (const path of ['/data/blast/nt', '../nt', './nt']) {
      await form(renamed(path));
      expect(says('subject')).toContain(`the database ${path}: the page cannot open that path: `);
      expect(draft.readiness()).toBe(says('subject'));
    }
    await form(renamed(`${NAMED} ${OTHER}`));
    expect(says('subject')).toContain(`the databases ${NAMED} and ${OTHER}: a search here takes one: `);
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
    for (const [strategy, has] of [['blastx.db', 'names the protein database '], ['blastx.sub', 'searches protein databases: ']] as const) {
      await form(strategy, 'tblastx');
      await chooseBoth();
      expect(draft.state.get().database.selected).toBeDefined();
      expect(says('subject')).toContain(`The search strategy file is of BLASTX and ${has}`);
      expect(says('subject')).toMatch(/: choose BLASTX to search (it|one)\.$/);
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
    expect(says('query')).toMatch(/^From the search strategy file: 2 sequences: /);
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
    expect(rows[0]).not.toBe('');
  }, 60_000);

  it('takes the database of a file whose query LOSAT cannot read, with the query of the form', async () => {
    await form('blastn.pd');
    const { refused, databases } = draft.supply()!;
    expect(refused).toEqual({ query: expect.stringContaining('not supported') });
    expect([draft.readiness(), draft.state.get().subjectSource, databases.length]).toEqual([refused.query, 'database', 1]);
    draft.setPaste('query', OWN);
    const files = databaseFiles('arch_snucl');
    await draft.setSubjectDatabaseFiles(files, files.map(({ name }) => `${databases[0]!.replace(/[^/]*$/, '')}${name}`));
    await draft.idle();
    expect([draft.giver('query'), draft.giver('subject')]).toEqual(['sequences', 'strategy']);
    expect((await run()).snapshot.argv).not.toContain('-db');
  }, 60_000);

  it('searches what the file held when it was chosen, though it changes on the disk', async () => {
    const [chosen, later] = ['blastn.sub', 'blastn.sub_range'].map((name) => new Uint8Array(readFileSync(join(STRATEGIES, `${name}.ss`))));
    const disk = new DiskFile('disk.ss', chosen);
    await form(disk);
    disk.content = later;
    const { snapshot } = await run();
    expect(snapshot.strategy).toMatchObject({ fileName: 'disk.ss', size: chosen!.length, sha256: await sha256Hex(chosen!) });
    expect(snapshot.supplied).toEqual({ roles: ['query', 'subject'], program: 'blastn' });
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

  it('takes a box of spaces and line ends as an empty one', async () => {
    await form('blastn.sub');
    draft.setPaste('query', ' \n');
    await draft.idle();
    expect([draft.state.get().query.sources, draft.giver('query'), draft.readiness()]).toEqual([[], 'strategy', undefined]);
  });
});
