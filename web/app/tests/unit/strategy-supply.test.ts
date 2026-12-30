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
const strategyFile = (name: string) => new File([readFileSync(join(STRATEGIES, `${name}.ss`))], `${name}.ss`);
const databaseFiles = (name: string) => readdirSync(DATABASES).filter((each) => each.startsWith(`${name}.n`)).map((each) => new File([readFileSync(join(DATABASES, each))], each));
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
  async function form(strategy: string, program: ProgramId = 'blastn') {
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
    draft.setExtra('-outfmt 6 -import_search_strategy s.ss');
    draft.setStrategy(strategyFile(strategy));
    await draft.idle();
    return draft;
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
    expect(says('subject')).toBe(`The search strategy file names the database ${NAMED}: choose its folder or files.`);
    expect(draft.readiness()).toBe(`Choose the folder or files of the database ${NAMED}, which the search strategy file names.`);
    // The last part of the name is another name.
    await draft.setSubjectDatabaseFiles(databaseFiles('arch_snucl'));
    await draft.idle();
    expect(says('subject')).toBe(`The search strategy file names the database ${NAMED}, which is not in the files chosen: arch_snucl is searched instead.`);
    expect(draft.supplied()).toEqual(['query']);

    const files = [...databaseFiles('acbs_n'), ...databaseFiles('arch_snucl')];
    await draft.setSubjectDatabaseFiles(files, files.map(({ name }) => `tests/db_search/${name}`));
    await draft.idle();
    expect(draft.state.get().database.selected).toBe(NAMED);
    expect(says('subject')).toBe(`The search strategy file names the database ${NAMED}: it is searched.`);
    const { snapshot, rows } = await run();
    expect(snapshot.argv).toEqual(['blastn', '-outfmt', '6', '-import_search_strategy', 's.ss']);
    expect(snapshot.database?.name).toBe(NAMED);
    expect(rows[0]).toMatch(/^lcl\|Query_1\t/);

    // A filter of the form is of -db: the engine does not read it without.
    draft.setDatabaseFilter('-taxids', '9606');
    await draft.idle();
    expect(draft.supplied()).toEqual(['query']);
    draft.setDatabaseFilter('-taxids', '');

    draft.setStrategy(undefined);
    draft.clearSubjectDatabase();
    await draft.setSubjectDatabaseFiles(files, files.map(({ name }) => `tests/db_search/${name}`));
    await draft.idle();
    expect(await settings.edit(snapshot)).toBe(true);
    await draft.idle();
    expect([draft.state.get().subjectSource, draft.state.get().database.selected, draft.supplied()]).toEqual(['database', NAMED, ['query', 'subject']]);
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
    await form('blastx.db', 'tblastx');
    const said = `The search strategy file is of BLASTX and names the protein database ${draft.supply()!.database}: choose BLASTX to search it.`;
    expect([says('subject'), draft.readiness()]).toEqual([said, said]);
  }, 60_000);

  it('says why a file supplies nothing where the check of -outfmt 11 passes it, and asks nothing of it for the help', async () => {
    await form('blastn.sub');
    draft.setStrategy(new File(['not a strategy'], 'broken.ss'));
    await draft.idle();
    expect(draft.state.get().validation.state).toBe('invalid');
    draft.setExtra('-outfmt 11 -import_search_strategy s.ss');
    await draft.idle();
    expect(draft.state.get().validation).toEqual({ state: 'ok' });
    const { refused } = draft.supply()!;
    expect(refused).toMatch(/\S/);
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
});
