// "Edit Search" (line WPUB, S15B): which file and which database of the form are those of the run (domain/run-file.ts). A run
// keeps no file that the user chose for an option, only what tells it from another one of its name.
import { createHash } from 'node:crypto';
import { describe, expect, it, vi } from 'vitest';
import { chosenFor, givenOptions } from '../../src/application/draft';
import { COUNTS_EDGE_BYTES } from 'losat/domain';
import type { CountsOrigin } from '../../src/domain/counts';
import type { RunSnapshot, RunStatus } from '../../src/domain/run';
import { DiskFile } from './support/disk-file';
import { fasta, folderFile, settingsForm, type SettingsForm, type SettingsFormOptions } from './support/settings-form';

const Q = '>q1\nACGTACGTACGTACGTACGTACGTACGT\n';
const S = '>s1\nTTGGCCAATTGGCCAATTGGCCAATTGG\n';
const T = 1_764_100_000_000;
const message = (form: SettingsForm) => form.files.state.get().message;

/** "Edit Search", with "Replace" where it asks: the text of its question. */
async function edit(form: SettingsForm, run: RunSnapshot): Promise<string | undefined> {
  let asked: string | undefined;
  const stop = form.files.state.subscribe(({ question }) => {
    if (question === undefined) return;
    stop();
    asked = question.text;
    queueMicrotask(() => form.files.answer(true));
  });
  expect(await form.files.edit(run)).toBe(true);
  stop();
  return asked;
}

/** "Run LOSAT", once the form is read: the run. */
async function search(form: SettingsForm, title: string): Promise<RunSnapshot> {
  form.draft.setTitle(title);
  await form.draft.idle();
  const runs = await form.search();
  expect(runs).toHaveLength(1);
  return runs[0]!;
}

function nucleotide(options?: SettingsFormOptions): SettingsForm {
  const form = settingsForm(options);
  form.draft.addFiles('query', [fasta('q.fasta', Q)]);
  form.draft.addFiles('subject', [fasta('s.fasta', S)]);
  return form;
}

function profile(source: 'pssm' | 'msa'): SettingsForm {
  const form = settingsForm();
  form.draft.setProgram('psiblast');
  form.draft.addFiles('subject', [fasta('s.fasta', '>s\nMKVLAAGIVG\n')]);
  form.draft.setQuerySource(source);
  return form;
}

interface FileOption {
  readonly flag: string;
  readonly form: () => SettingsForm | Promise<SettingsForm>;
  readonly choose: (form: SettingsForm, file: File) => void;
  readonly read: (run: RunSnapshot) => string | undefined;
  /** What the message of "Edit Search" says of the file that has to be chosen again. */
  readonly asks: { readonly text: string; readonly notApplied: readonly string[] };
  /** The form puts the run's file back: the page has a copy of it. */
  readonly comesBack?: true;
}

const queryFile = (flag: string, source: 'pssm' | 'msa'): FileOption => ({
  flag,
  form: () => profile(source),
  choose: (form, file) => form.draft.setQueryFile(file),
  read: (run) => run.queryFile?.sha256,
  asks: { text: 'Loaded Run 1. Choose the query file my.txt again.', notApplied: [] },
});
const option = (flag: string): FileOption['asks'] => ({ text: 'Loaded Run 1.', notApplied: [`${flag} my.txt (choose the file)`] });

const FILES: readonly FileOption[] = [
  queryFile('-in_pssm', 'pssm'),
  queryFile('-in_msa', 'msa'),
  {
    flag: '-conffile',
    form: () => {
      const form = nucleotide({
        validate: (argv) => (argv.includes('-conffile') ? { ok: true, dataLoaders: true, parseDeflines: false } : undefined),
        start: (argv) =>
          argv.includes('-conffile')
            ? { ok: true, start: { conffile: 'my.txt', logFile: null, strategyFile: null, dryRun: false, registerInputs: false, prints: null, database: false } }
            : undefined,
      });
      form.draft.setExtra('-conffile my.txt');
      return form;
    },
    choose: (form, file) => form.draft.setConffile(file),
    read: (run) => run.conffile?.sha256,
    asks: option('-conffile'),
  },
  {
    flag: '-import_search_strategy',
    form: () => {
      const form = nucleotide();
      form.draft.setExtra('-import_search_strategy my.txt');
      return form;
    },
    choose: (form, file) => form.draft.setStrategy(file),
    read: (run) => run.strategy?.sha256,
    asks: option('-import_search_strategy'),
    // The file can be the run's query and subject, so it comes back as they do.
    comesBack: true,
  },
  {
    flag: '-taxidlist',
    form: async () => {
      const form = nucleotide();
      await form.draft.setSubjectDatabaseFiles([folderFile('mydb/nt.nin')]);
      return form;
    },
    choose: (form, file) => form.draft.setDatabaseFilterFile('-taxidlist', file),
    read: (run) => run.database?.filterFiles?.[0]?.sha256,
    asks: option('-taxidlist'),
  },
  {
    flag: '-phi_pattern',
    form: () => {
      const form = settingsForm();
      form.draft.setProgram('psiblast');
      form.draft.addFiles('query', [fasta('q.fasta', '>q\nMKVLAAGIVG\n')]);
      form.draft.addFiles('subject', [fasta('s.fasta', '>s\nMKVLAAGIVG\n')]);
      return form;
    },
    choose: (form, file) => form.draft.setFile('-phi_pattern', file),
    read: (run) => run.optionFiles?.[0]?.sha256,
    asks: option('-phi_pattern'),
  },
];

/** The file that the form has for the option. */
const chosen = (form: SettingsForm, flag: string) => chosenFor(form.draft.state.get())[flag];

describe.each(FILES)('Edit Search of a run with $flag', ({ flag, form: opened, choose, read, asks, comesBack }) => {
  const file = (text: string, lastModified = T) => new File([text], 'my.txt', { lastModified });

  it('asks for its file, or puts it back, where the form has another one of that name, size and time', async () => {
    const form = await opened();
    choose(form, file('9606'));
    const run = await search(form, 'first');
    choose(form, file('9598'));
    const second = await search(form, 'second');
    expect(read(second)).not.toBe(read(run));

    // Both files were searched, so nothing is lost.
    expect(await edit(form, run)).toBeUndefined();
    if (comesBack) {
      expect(message(form)).toBeUndefined();
      expect(read(await search(form, 'third'))).toBe(read(run));
      return;
    }
    expect(message(form)).toMatchObject({ kind: 'partial', ...asks });
    expect(chosen(form, flag)).toBeUndefined();

    // Chosen, it is not asked for any more, and the search is the run's.
    choose(form, file('9606'));
    expect(chosen(form, flag)).toBeInstanceOf(File);
    form.files.given(asks.notApplied.length === 0 ? ['query'] : [], [flag]);
    expect(message(form)).toBeUndefined();
    expect(read(await search(form, 'third'))).toBe(read(run));
  });

  it('keeps a copy of its file, which has another time', async () => {
    const form = await opened();
    choose(form, file('9606'));
    const run = await search(form, 'first');
    const copy = file('9606', T + 86_400_000);
    choose(form, copy);
    await form.draft.idle();
    expect(await edit(form, run)).toBeUndefined();
    expect(message(form)).toBeUndefined();
    // The page holds the bytes of a strategy file once (`SearchDraft.setStrategy`).
    if (comesBack) expect(read(await search(form, 'second'))).toBe(read(run));
    else expect(chosen(form, flag)).toBe(copy);
  });

  it('asks for its file, or puts it back, where the form has it under another name', async () => {
    const form = await opened();
    choose(form, file('9606'));
    const run = await search(form, 'first');
    choose(form, new File(['9606'], 'other.txt', { lastModified: T }));
    await search(form, 'second');
    expect(await edit(form, run)).toBeUndefined();
    if (comesBack) expect((chosen(form, flag) as File).name).toBe('my.txt');
    else expect(message(form)).toMatchObject({ kind: 'partial', ...asks });
  });

  it('asks for its file, or puts its copy back, where the one of the form cannot be read any more', async () => {
    const form = await opened();
    const mine = file('9606');
    choose(form, mine);
    const run = await search(form, 'first');
    mine.arrayBuffer = () => Promise.reject(new Error('The requested file could not be read'));
    await edit(form, run);
    if (comesBack) {
      expect(message(form)).toBeUndefined();
      expect(read(await search(form, 'second'))).toBe(read(run));
      return;
    }
    expect(message(form)).toMatchObject({ kind: 'partial', ...asks });
    expect(chosen(form, flag)).toBeUndefined();
  });
});

it.each<'pssm' | 'msa'>(['pssm', 'msa'])('Edit Search asks before it lets a %s go that no run has read, though one read another of its name and size', async (source) => {
  const form = profile(source);
  form.draft.setQueryFile(new File(['1111'], 'first.txt', { lastModified: T }));
  const run = await search(form, 'first');
  form.draft.setQueryFile(new File(['2222'], 'other.txt', { lastModified: T }));
  await search(form, 'second');
  form.draft.setQueryFile(new File(['3333'], 'other.txt', { lastModified: T }));
  await form.draft.idle();
  expect(await edit(form, run)).toBe('The query (other.txt) in the form has not been searched. This cannot be undone.');
});

interface DatabaseOption {
  readonly flag: string;
  readonly choose: (form: SettingsForm, files: File[]) => Promise<void>;
  readonly asks: { readonly text: string; readonly notApplied: readonly string[] };
}

const DATABASES: readonly DatabaseOption[] = [
  {
    flag: '-db',
    choose: (form, files) => form.draft.setSubjectDatabaseFiles(files),
    asks: { text: 'Loaded Run 1. Choose the database mydb/nt again.', notApplied: [] },
  },
  {
    flag: '-filtering_db',
    choose: async (form, files) => {
      form.draft.setFilteringDbEnabled(true);
      await form.draft.setFilteringDbFiles(files);
    },
    asks: { text: 'Loaded Run 1.', notApplied: ['-filtering_db mydb/nt (choose the database)'] },
  },
];

describe.each(DATABASES)('Edit Search of a run with $flag', ({ flag, choose, asks }) => {
  const files = (time = T, bytes = 'data', folder = 'mydb') => [folderFile(`${folder}/nt.nin`, 'data'), folderFile(`${folder}/nt.nsq`, bytes, time)];

  it('keeps the same files, chosen again', async () => {
    const form = nucleotide();
    await choose(form, files());
    const run = await search(form, 'first');
    await choose(form, files());
    await form.draft.idle();
    const mine = chosen(form, flag);
    expect(await edit(form, run)).toBeUndefined();
    expect(message(form)).toBeUndefined();
    expect(chosen(form, flag)).toBe(mine);
  });

  it.each<[string, () => File[]]>([
    ['one of its files was made anew with the same size', () => files(T + 1000)],
    ['one of its files has another size', () => files(T, 'more data')],
    ['it is in another folder', () => files(T, 'data', 'copy')],
    ['it has one file more', () => [...files(), folderFile('mydb/nt.nhr')]],
    ['it has one file less', () => files().slice(0, 1)],
  ])('asks for the database of the run where %s', async (_, others) => {
    const form = nucleotide();
    await choose(form, files());
    const run = await search(form, 'first');
    await choose(form, others());
    await form.draft.idle();
    // The database of the form has not been searched, as far as anyone can tell.
    const question = await edit(form, run);
    if (flag === '-db') expect(question).toMatch(/^The subject \(database (mydb|copy)\/nt\) in the form has not been searched\./);
    expect(message(form)).toMatchObject({ kind: 'partial', ...asks });
    expect(chosen(form, flag)).toBeUndefined();
    await choose(form, files());
    expect(chosen(form, flag)).toBeDefined();
    form.files.given(asks.notApplied.length === 0 ? ['subject'] : [], [flag]);
    expect(message(form)).toBeUndefined();
    expect((await search(form, 'second')).argv).toEqual(run.argv);
  });
});

it('Edit Search tells a database that a makeblastdb run made by that run', async () => {
  const form = nucleotide();
  const made = (runNumber: number, lastModified: number) =>
    form.draft.useMadeDatabase({ kind: 'nucleotide', files: [new File(['data'], 'db.nin', { lastModified })], names: ['db.nin'], runNumber });
  await made(7, T);
  const run = await search(form, 'first');
  // The number of the run decides, not the time that the store gives its files.
  await made(7, T + 1000);
  await form.draft.idle();
  expect(await edit(form, run)).toBeUndefined();
  expect(message(form)).toBeUndefined();
  expect(form.draft.state.get().database).toMatchObject({ selected: 'db', madeBy: 7 });
  // By another run, the same names, sizes and times are another database.
  await made(8, T);
  await form.draft.idle();
  await edit(form, run);
  expect(message(form)!.text).toBe('Loaded Run 1. Choose the database db (made by run 7) again.');
  expect(form.draft.state.get().database.selected).toBeUndefined();
});

const COUNTS = '-window_masker_db';
const COUNTS_ID = '-window_masker_taxid';

/** A file that the browser reads as `text` from now on: Firefox does so with one that changed on the disk, name, size and time as before. */
const changesTo = (file: File, text: string): void => {
  const now = new Blob([text]);
  file.arrayBuffer = () => now.arrayBuffer();
  file.slice = (start, end) => now.slice(start, end);
};
const cannotBeRead = (file: File): void => {
  file.arrayBuffer = () => Promise.reject(new Error('The requested file could not be read'));
  file.slice = () => {
    const part = new Blob();
    part.arrayBuffer = file.arrayBuffer;
    return part;
  };
};

describe(`Edit Search of a run with ${COUNTS}`, () => {
  const file = (text: string, name = 'c.obinary', lastModified = T) => new File([text], name, { lastModified });
  const ASKED = { kind: 'partial', text: 'Loaded Run 1.', notApplied: [`${COUNTS} c.obinary (choose the file)`] };
  /** What the engine read for the option in a new search of the form. */
  const readNow = async (form: SettingsForm): Promise<string> => {
    await search(form, 'again');
    return form.engineRuns.at(-1)!.windowMasker!.file.text();
  };

  it.each<[string, File]>([
    ['another one of that name, size and time', file('2222')],
    ['one of another name', file('1111', 'd.obinary')],
  ])('gives the file of the run back where the form has %s', async (_, other) => {
    const form = nucleotide();
    form.draft.setFile(COUNTS, file('1111'));
    const run = await search(form, 'first');
    form.draft.setFile(COUNTS, other);
    await search(form, 'second');
    await edit(form, run);
    expect(message(form)).toBeUndefined();
    expect(form.draft.state.get().values.blastn[COUNTS]).toBe('c.obinary');
    expect(await readNow(form)).toBe('1111');
  });

  it.each<[string, (mine: File) => void]>([
    ['the browser reads it as it is now', (mine) => changesTo(mine, '2222')],
    ['the browser reads it no more', cannotBeRead],
  ])('asks for the file where it changed on the disk and %s', async (_, change) => {
    const form = nucleotide();
    const mine = file('1111');
    form.draft.setFile(COUNTS, mine);
    const run = await search(form, 'first');
    change(mine);
    await edit(form, run);
    expect(message(form)).toMatchObject(ASKED);
    expect(chosen(form, COUNTS)).toBeUndefined();
    await form.draft.idle();
    expect(await form.draft.submit()).toEqual({ ok: false, message: 'Choose the WindowMasker counts file.' });

    form.draft.setFile(COUNTS, file('1111', 'c.obinary', T + 1000));
    form.files.given([], [COUNTS]);
    expect(message(form)).toBeUndefined();
    expect(await readNow(form)).toBe('1111');

    // The copy with another time is the run's file too.
    await edit(form, run);
    expect(message(form)).toBeUndefined();
    expect(await readNow(form)).toBe('1111');
  });

  /** Counts of more bytes than the two ends that the page reads, `middle` between them. */
  const large = (middle: string, lastModified = T, end = 'z') => file('a'.repeat(COUNTS_EDGE_BYTES) + middle + end.repeat(COUNTS_EDGE_BYTES), 'c.obinary', lastModified);

  it('does not read the file of the run whole, nor the same file chosen again, nor one of another size or with other ends', async () => {
    const form = nucleotide();
    const mine = large('1');
    form.draft.setFile(COUNTS, mine);
    const run = await search(form, 'first');
    const again = large('1');
    for (const chosenNow of [mine, again]) {
      form.draft.setFile(COUNTS, chosenNow);
      const whole = vi.spyOn(chosenNow, 'arrayBuffer');
      await edit(form, run);
      expect(message(form)).toBeUndefined();
      expect(chosen(form, COUNTS)).toBe(chosenNow);
      expect(whole).not.toHaveBeenCalled();
    }
    cannotBeRead(mine);
    for (const other of [large('11', T + 1000), large('1', T + 1000, 'y'), large('1', T, 'y')]) {
      form.draft.setFile(COUNTS, other);
      const whole = vi.spyOn(other, 'arrayBuffer');
      await edit(form, run);
      expect(message(form)).toMatchObject(ASKED);
      expect(whole).not.toHaveBeenCalled();
    }
  });

  it('reads a file with the size and the ends of the run\'s, and another time, whole to tell it', async () => {
    const form = nucleotide();
    const mine = large('1');
    form.draft.setFile(COUNTS, mine);
    const run = await search(form, 'first');
    cannotBeRead(mine);
    form.draft.setFile(COUNTS, large('2', T + 1000));
    await edit(form, run);
    expect(message(form)).toMatchObject(ASKED);
    const copy = large('1', T + 1000);
    form.draft.setFile(COUNTS, copy);
    await edit(form, run);
    expect(message(form)).toBeUndefined();
    expect(chosen(form, COUNTS)).toBe(copy);
  });

  /** "Run LOSAT" with the file, whose run is left as it is in the state `status`. */
  const leftIn = async (form: SettingsForm, status: RunStatus, mine: File): Promise<RunSnapshot> => {
    form.draft.setTitle('first');
    await form.draft.idle();
    if (status === 'failed') form.engine.run = () => Promise.reject(new Error('out of memory'));
    else form.engine.run = () => new Promise(() => undefined);
    if (status === 'queued') await form.draft.submit();
    form.draft.setFile(COUNTS, mine);
    await form.draft.idle();
    const runId = (await form.draft.submit()).runIds![0]!;
    const view = () => form.coordinator.state.get().runs.find(({ snapshot }) => snapshot.runId === runId)!;
    if (status === 'cancelled') form.coordinator.cancel(runId);
    await vi.waitFor(() => expect(view().status).toBe(status));
    return view().snapshot as RunSnapshot;
  };

  it.each<RunStatus>(['queued', 'preparing', 'failed', 'cancelled'])(
    'tells the file of a run that is %s by its name, its size, its time and its ends at "Run LOSAT"',
    async (status) => {
      const form = nucleotide();
      const mine = file('1111');
      const run = await leftIn(form, status, mine);
      const asked = { ...ASKED, text: `Loaded Run ${run.number}.` };
      const again = file('1111');
      form.draft.setFile(COUNTS, again);
      cannotBeRead(mine);
      await edit(form, run);
      expect(message(form)).toBeUndefined();
      expect(chosen(form, COUNTS)).toBe(again);
      for (const other of [file('2222'), file('1111', 'c.obinary', T + 1000), file('11111'), file('1111', 'd.obinary')]) {
        form.draft.setFile(COUNTS, other);
        await edit(form, run);
        expect(message(form)).toMatchObject(asked);
        expect(chosen(form, COUNTS)).toBeUndefined();
      }
      // The file of the run itself, which the browser reads as it is now.
      changesTo(mine, '2222');
      form.draft.setFile(COUNTS, mine);
      await edit(form, run);
      expect(message(form)).toMatchObject(asked);
      expect(chosen(form, COUNTS)).toBeUndefined();
    },
  );

  it('does not start a search with a file that the browser reads no more, and says what to do', async () => {
    const form = nucleotide();
    const mine = file('1111');
    form.draft.setFile(COUNTS, mine);
    await form.draft.idle();
    cannotBeRead(mine);
    expect(await form.draft.submit()).toEqual({
      ok: false,
      message: 'The file c.obinary was changed, moved or deleted after it was chosen. Choose it again.',
    });
    expect(form.coordinator.state.get().runs).toHaveLength(0);
  });
});

describe(`Edit Search of a run with ${COUNTS_ID}`, () => {
  const downloaded = (lastModified: string): CountsOrigin => ({ kind: 'downloaded', taxid: 562, url: 'https://ftp.ncbi.nlm.nih.gov/562', lastModified });
  const made = (run: number, madeAt: number): CountsOrigin => ({ kind: 'made', taxid: 562, made: { run, madeAt, argv: [], inputs: [], engineBuild: 'e' } });
  /** The origin of a copy of `text`, with the SHA-256 that the copy took while its bytes were saved. */
  const copied = (text: string, origin: CountsOrigin): CountsOrigin => ({ ...origin, sha256: createHash('sha256').update(text).digest('hex') });
  const keeps = (form: SettingsForm, text: string, origin: CountsOrigin): File => {
    const file = new File([text], 'wmasker.obinary');
    form.draft.setCounts(562, { file, origin: copied(text, origin) });
    return file;
  };
  const OCTOBER = 'Thu, 01 Oct 2026 08:00:00 GMT';
  const DECEMBER = 'Fri, 11 Dec 2026 08:00:00 GMT';
  const searched = async (origin: CountsOrigin, options?: SettingsFormOptions) => {
    const form = nucleotide(options);
    keeps(form, '1111', origin);
    form.draft.setRepeats('taxid');
    form.draft.setTaxid('562');
    const run = await search(form, 'first');
    expect(run.windowMasker?.origin).toEqual(copied('1111', origin));
    return { form, run };
  };

  it.each<[string, CountsOrigin, string, CountsOrigin]>([
    ['downloaded anew', downloaded(OCTOBER), '1111', downloaded(DECEMBER)],
    ['downloaded anew from a site that names no time', downloaded(''), '1111', downloaded('')],
    ['made in this browser', downloaded(OCTOBER), '1111', made(3, T)],
  ])('takes counts with the same bytes that were %s', async (_, before, text, origin) => {
    const { form, run } = await searched(before);
    keeps(form, text, origin);
    await edit(form, run);
    expect(message(form)).toBeUndefined();
    expect(form.draft.state.get().values.blastn[COUNTS_ID]).toBe('562');
    expect((await search(form, 'again')).argv).toEqual(run.argv);
  });

  it.each<[string, CountsOrigin]>([
    ['the same file of the site', downloaded(OCTOBER)],
    ['those of the same WindowMasker run', made(3, T)],
  ])('does not read %s to tell them', async (_, origin) => {
    const { form, run } = await searched(origin);
    // The page opens the copy again (another tab changed it back, or the line was looked up anew).
    const read = vi.spyOn(keeps(form, '1111', { ...origin }), 'arrayBuffer');
    await edit(form, run);
    expect(message(form)).toBeUndefined();
    expect(read).not.toHaveBeenCalled();
  });

  it.each<[string, CountsOrigin, (form: SettingsForm) => void]>([
    ['the site has other ones', downloaded(OCTOBER), (form) => keeps(form, '2222', downloaded(DECEMBER))],
    ['the site has other ones and names no time', downloaded(''), (form) => keeps(form, '2222', downloaded(''))],
    ['other ones were made', downloaded(OCTOBER), (form) => keeps(form, '2222', made(3, T))],
    ['another WindowMasker run made them', made(3, T), (form) => keeps(form, '2222', made(4, T))],
    ['they were made in another session', made(3, T), (form) => keeps(form, '2222', made(3, T + 1))],
    ['the site sent other bytes with the same Last-Modified', downloaded(OCTOBER), (form) => keeps(form, '2222', downloaded(OCTOBER))],
    ['they were deleted', downloaded(OCTOBER), (form) => form.draft.setCounts(562, undefined)],
  ])('says that its counts are gone where %s, and waits for a taxonomy ID', async (_, origin, change) => {
    const { form, run } = await searched(origin);
    change(form);
    await edit(form, run);
    expect(message(form)).toEqual({ kind: 'partial', from: 'run', text: 'Loaded Run 1.', notApplied: [`${COUNTS_ID} 562 (this browser does not have the counts of Run 1)`] });
    await form.draft.idle();
    expect(form.draft.readiness()).toBe('Enter a taxonomy ID.');
    expect(await form.draft.submit()).toEqual({ ok: false, message: 'Enter a taxonomy ID.' });

    const before = form.draft.state.get();
    form.draft.setTaxid('562');
    form.files.given([], givenOptions(before, form.draft.state.get()));
    expect(message(form)).toBeUndefined();
  });

  it('leaves the taxonomy ID in the box while its counts are being downloaded, and says that those of the run are gone', async () => {
    let downloading: number | undefined;
    const { form, run } = await searched(downloaded(OCTOBER), { downloading: () => downloading });
    form.draft.setCounts(562, undefined);
    downloading = 562;
    const boxes: unknown[] = [];
    const stop = form.draft.state.subscribe(({ values }) => boxes.push(values.blastn[COUNTS_ID]));
    await edit(form, run);
    stop();
    // The box never has another ID, or none, on the way: either would stop the download.
    expect(new Set(boxes)).toEqual(new Set(['562']));
    const gone = { kind: 'partial', from: 'run', text: 'Loaded Run 1.', notApplied: [`${COUNTS_ID} 562 (this browser does not have the counts of Run 1)`] };
    expect(message(form)).toEqual(gone);
    await form.draft.idle();
    expect(await form.draft.submit()).toEqual({ ok: false, message: 'Download the counts for 562.' });

    // The download ends: the search can start, and what was said of the run stays true.
    const before = form.draft.state.get();
    keeps(form, '2222', downloaded(DECEMBER));
    form.files.given([], givenOptions(before, form.draft.state.get()));
    expect(message(form)).toEqual(gone);
    expect(form.draft.readiness()).toBeUndefined();

    // A download of another ID is not one of the run's.
    form.draft.setCounts(562, undefined);
    downloading = 9606;
    await edit(form, run);
    expect(form.draft.state.get().values.blastn[COUNTS_ID]).toBe(true);
  });

  it.each<[string, CountsOrigin]>([
    ['the same file of the site', downloaded(OCTOBER)],
    ['those of the same WindowMasker run', made(3, T)],
  ])('no longer says that the counts of the run are gone once the form keeps %s again', async (_, origin) => {
    let downloading: number | undefined;
    const { form, run } = await searched(origin, { downloading: () => downloading });
    form.draft.setCounts(562, undefined);
    downloading = 562;
    await edit(form, run);
    expect(message(form)?.notApplied).toEqual([`${COUNTS_ID} 562 (this browser does not have the counts of Run 1)`]);

    const before = form.draft.state.get();
    keeps(form, '1111', { ...origin });
    downloading = undefined;
    // The box keeps its ID: no option got anything new.
    expect(givenOptions(before, form.draft.state.get())).toEqual([]);
    form.files.given([], givenOptions(before, form.draft.state.get()));
    expect(message(form)).toBeUndefined();
    await form.draft.idle();
    expect((await search(form, 'again')).argv).toEqual(run.argv);
  });

  it.each<[string, string, string, CountsOrigin, string[]]>([
    ['takes them, and no longer says that they are gone,', 'the same bytes', '1111', downloaded(DECEMBER), []],
    ['still says that they are gone', 'other bytes', '2222', downloaded(DECEMBER), [`${COUNTS_ID} 562 (this browser does not have the counts of Run 1)`]],
    ['still says that they are gone', 'other bytes and no time', '2222', downloaded(''), [`${COUNTS_ID} 562 (this browser does not have the counts of Run 1)`]],
  ])('%s where a download of the run\'s ID ends with another Last-Modified and %s', async (_, _bytes, text, origin, notApplied) => {
    const gone = [`${COUNTS_ID} 562 (this browser does not have the counts of Run 1)`];
    let downloading: number | undefined;
    const { form, run } = await searched(downloaded(OCTOBER), { downloading: () => downloading });
    form.draft.setCounts(562, undefined);
    downloading = 562;
    await edit(form, run);
    expect(message(form)?.notApplied).toEqual(gone);

    const before = form.draft.state.get();
    keeps(form, text, origin);
    downloading = undefined;
    form.files.given([], givenOptions(before, form.draft.state.get()));
    expect(message(form)?.notApplied ?? []).toEqual(notApplied);
    // Edit Search tells them by the same rule, without reading them.
    const read = vi.spyOn(form.draft.state.get().counts[562]!.file, 'arrayBuffer');
    await edit(form, run);
    expect(message(form)?.notApplied ?? []).toEqual(notApplied);
    expect(read).not.toHaveBeenCalled();
  });

  it('does not say that the counts of the run are gone when their download ends while the form takes the run', async () => {
    let downloading: number | undefined;
    let ends: (() => void) | undefined;
    const { form, run } = await searched(downloaded(OCTOBER), {
      downloading: () => {
        // The settings are planned with the download running; it ends before the form has read its inputs.
        if (ends !== undefined) queueMicrotask(ends);
        ends = undefined;
        return downloading;
      },
    });
    form.draft.setCounts(562, undefined);
    // The form has the run's query to read.
    form.draft.setPaste('query', '');
    for (const { key } of form.sources('query')) form.draft.removeSource('query', key);
    downloading = 562;
    ends = () => {
      keeps(form, '1111', downloaded(OCTOBER));
      downloading = undefined;
    };
    await edit(form, run);
    expect(ends).toBeUndefined();
    expect(message(form)).toBeUndefined();
  });

  const STOPPED = 'The download of the counts for 9606 was stopped.';
  /** The form downloads the counts of 9606, of which `saved` says whether a part is saved. */
  const whileDownloading = async (saved: boolean) => {
    let downloading: number | undefined;
    const { form, run } = await searched(downloaded(OCTOBER), { downloading: () => downloading, savedPart: () => saved });
    const start = () => {
      form.draft.setTaxid('9606');
      downloading = 9606;
    };
    return { form, run, start };
  };

  it.each<[string, (form: SettingsForm) => void, string[]]>([
    ['whose counts are there', () => undefined, []],
    ['whose counts are gone', (form) => form.draft.setCounts(562, undefined), [`${COUNTS_ID} 562 (this browser does not have the counts of Run 1)`]],
  ])('says that it stopped the download for another taxonomy ID, for a run %s', async (_, change, notApplied) => {
    const { form, run, start } = await whileDownloading(true);
    change(form);
    start();
    await edit(form, run);
    const text = `Loaded Run 1. ${STOPPED} What was saved stays for Continue.`;
    expect(message(form)).toEqual({ kind: notApplied.length === 0 ? 'info' : 'partial', from: 'run', text, notApplied });
    // It stays true once the run's ID is typed again.
    const before = form.draft.state.get();
    form.draft.setTaxid('562');
    form.files.given([], givenOptions(before, form.draft.state.get()));
    expect(message(form)).toEqual({ kind: 'info', from: 'run', text, notApplied: [] });
  });

  it('says that it stopped the download for a run without counts, for one with a counts file and for one of another program', async () => {
    const { form, start } = await whileDownloading(false);
    form.draft.setRepeats('off');
    const plain = await search(form, 'plain');
    form.draft.setRepeats('file');
    form.draft.setFile(COUNTS, new File(['1111'], 'c.obinary', { lastModified: T }));
    const withFile = await search(form, 'with a file');
    form.draft.setRepeats('off');
    form.draft.setProgram('tblastx');
    const other = await search(form, 'other');
    for (const run of [plain, withFile, other]) {
      form.draft.setProgram('blastn');
      form.draft.setRepeats('taxid');
      start();
      await edit(form, run);
      // Nothing of it was saved: there is nothing to continue.
      expect(message(form)).toEqual({ kind: 'info', from: 'run', text: `Loaded Run ${run.number}. ${STOPPED}`, notApplied: [] });
    }
  });

  it('takes a file chosen while the stopped download reads back what it saved, and leaves the message away once a search starts', async () => {
    let downloading: number | undefined;
    let readBack: (saved: boolean) => void = () => undefined;
    const form = nucleotide({ downloading: () => downloading, savedPart: () => new Promise<boolean>((resolve) => (readBack = resolve)) });
    form.draft.setRepeats('file');
    form.draft.setFile(COUNTS, new File(['1111'], 'c.obinary', { lastModified: T }));
    const run = await search(form, 'with a file');
    /** "Edit Search" of the run, whose file the browser reads no more, while 9606 downloads: what the edit says first. */
    const editWhileReadBack = async (): Promise<{ readonly editing: Promise<unknown> }> => {
      cannotBeRead(chosen(form, COUNTS) as File);
      form.draft.setRepeats('taxid');
      form.draft.setTaxid('9606');
      downloading = 9606;
      const editing = edit(form, run);
      const said = { kind: 'partial', from: 'run', text: `Loaded Run 1. ${STOPPED}`, notApplied: [`${COUNTS} c.obinary (choose the file)`] };
      await vi.waitFor(() => expect(message(form)).toEqual(said));
      expect(form.files.state.get().busy).toBe(false);
      return { editing };
    };

    const { editing } = await editWhileReadBack();
    // The form takes the file chosen meanwhile.
    const before = form.draft.state.get();
    form.draft.setFile(COUNTS, new File(['1111'], 'c.obinary', { lastModified: T + 1000 }));
    form.files.given([], givenOptions(before, form.draft.state.get()));
    expect(message(form)).toEqual({ kind: 'info', from: 'run', text: `Loaded Run 1. ${STOPPED}`, notApplied: [] });
    readBack(true);
    await editing;
    expect(message(form)).toEqual({ kind: 'info', from: 'run', text: `Loaded Run 1. ${STOPPED} What was saved stays for Continue.`, notApplied: [] });

    // "Run LOSAT" before the download has read back: the message does not come back.
    const again = await editWhileReadBack();
    form.files.dismiss();
    readBack(true);
    await again.editing;
    expect(message(form)).toBeUndefined();
  });

  it('says that a settings file stopped the download, unless the file has its taxonomy ID', async () => {
    const { form, start } = await whileDownloading(true);
    const of562 = form.save();
    start();
    const of9606 = form.save();
    await form.files.load(of9606);
    expect(message(form)).toEqual({ kind: 'info', from: 'file', text: `Loaded ${of9606.name}.`, notApplied: [] });
    await form.files.load(of562);
    expect(message(form)).toEqual({
      kind: 'info',
      from: 'file',
      text: `Loaded ${of562.name}. ${STOPPED} What was saved stays for Continue.`,
      notApplied: [],
    });
  });

  /** "Edit Search" and "Replace", with `meanwhile` before the answer. */
  const editWhile = async (form: SettingsForm, run: RunSnapshot, meanwhile: () => void) => {
    form.draft.addFiles('query', [fasta('new.fasta', '>n\nACGTACGTAAAACCCC\n')]);
    await form.draft.idle();
    const stop = form.files.state.subscribe(({ question }) => {
      if (question === undefined) return;
      stop();
      meanwhile();
      queueMicrotask(() => form.files.answer(true));
    });
    expect(await form.files.edit(run)).toBe(true);
  };

  it('keeps the counts where the page opens the same copy again while Edit Search asks about the inputs', async () => {
    const { form, run } = await searched(downloaded(OCTOBER));
    await editWhile(form, run, () => keeps(form, '1111', downloaded(OCTOBER)));
    expect(message(form)).toBeUndefined();
    expect(form.draft.state.get().values.blastn[COUNTS_ID]).toBe('562');
    // So with a copy that was downloaded anew with the bytes of the run's.
    keeps(form, '1111', downloaded(DECEMBER));
    await editWhile(form, run, () => keeps(form, '1111', downloaded(DECEMBER)));
    expect(message(form)).toBeUndefined();
    expect(form.draft.state.get().values.blastn[COUNTS_ID]).toBe('562');
  });

  it('says it where the counts are replaced while Edit Search asks about the inputs', async () => {
    const { form, run } = await searched(downloaded(OCTOBER));
    await editWhile(form, run, () => keeps(form, '2222', downloaded(DECEMBER)));
    expect(message(form)).toMatchObject({ notApplied: [`${COUNTS_ID} 562 (this browser does not have the counts of Run 1)`] });
  });
});

it('Edit Search does not ask for a file that was chosen while it read the inputs, and still names the others', async () => {
  const form = nucleotide();
  await form.draft.setSubjectDatabaseFiles([folderFile('mydb/nt.nin')]);
  const list = (text: string) => new File([text], 'taxa.txt', { lastModified: T });
  form.draft.setDatabaseFilterFile('-taxidlist', list('9606'));
  form.draft.setFile(COUNTS, list('1111'));
  const run = await search(form, 'first');
  form.draft.setDatabaseFilterFile('-taxidlist', undefined);
  cannotBeRead(form.engineRuns.at(-1)!.windowMasker!.file as File);
  form.draft.clearSubjectDatabase();
  for (const { key } of form.sources('query')) form.draft.removeSource('query', key);
  await form.draft.idle();
  const stop = form.draft.state.subscribe(() => {
    if (form.sources('query')[0]?.name !== 'q.fasta') return;
    stop();
    queueMicrotask(() => {
      form.draft.setDatabaseFilterFile('-taxidlist', list('9606'));
      void form.draft.setSubjectDatabaseFiles([folderFile('mydb/nt.nin')]);
    });
  });
  await edit(form, run);
  expect(message(form)).toMatchObject({ kind: 'partial', text: 'Loaded Run 1.', notApplied: [`${COUNTS} taxa.txt (choose the file)`] });
});

it('Edit Search of a run that printed the help keeps the registry file that it was given', async () => {
  const form = nucleotide({
    validate: (argv) => (argv.includes('-help') ? { ok: true, dataLoaders: true, parseDeflines: false } : undefined),
    start: (argv) =>
      argv.includes('-help')
        ? { ok: true, start: { conffile: 'my.txt', logFile: null, strategyFile: null, dryRun: false, registerInputs: false, prints: 'help', database: false } }
        : undefined,
  });
  form.draft.setExtra('-help -conffile my.txt');
  const registry = new File(['[BLAST]'], 'my.txt', { lastModified: T });
  form.draft.setConffile(registry);
  const run = await search(form, 'first');
  expect(run).toMatchObject({ prints: 'help', conffile: { name: 'my.txt' } });
  await edit(form, run);
  expect(message(form)).toBeUndefined();
  expect(chosen(form, '-conffile')).toBe(registry);
});

it('a file that is chosen after Save settings leaves what it said of the saved file', async () => {
  const form = nucleotide();
  form.draft.setFile(COUNTS, new File(['1111'], 'c.obinary', { lastModified: T }));
  const run = await search(form, 'first');
  cannotBeRead(form.engineRuns.at(-1)!.windowMasker!.file as File);
  await edit(form, run);
  form.files.save();
  const saved = message(form);
  expect(saved).toMatchObject({ saved: true, notApplied: [`${COUNTS} (no file chosen)`] });
  form.files.given([], [COUNTS]);
  expect(message(form)).toBe(saved);
});

it('a settings file with a subrange puts it on the input that the user opens while the form reads', async () => {
  const form = nucleotide();
  await form.draft.idle();
  const settings = new File(
    [JSON.stringify({ format: 'LOSAT Web search settings', schema: 1, program: 'blastn', threads: 'auto', options: ['-query_loc', '3-12'] })],
    's.json',
  );
  const stop = form.draft.state.subscribe(() => {
    if (form.sources('query').length !== 1) return;
    stop();
    queueMicrotask(() => {
      for (const { key } of form.sources('query')) form.draft.removeSource('query', key);
      form.draft.addFiles('query', [fasta('mine.fa', '>m\nGGGGCCCCGGGGCCCCGGGG\n')]);
    });
  });
  await form.files.load(settings);
  expect(form.sources('query').map(({ name }) => name)).toEqual(['mine.fa']);
  expect(message(form)).toMatchObject({ kind: 'info', notApplied: [] });
  expect(form.draft.region('query')).toEqual({ start: '3', stop: '12' });
});

it('searches with one list or one PSSM share the copy of it, until it changes on the disk', async () => {
  for (const { form: made, choose } of FILES.filter(({ flag }) => flag === '-in_pssm' || flag === '-taxidlist')) {
    const form = await made();
    const file = new DiskFile('9606\n', 'my.txt');
    choose(form, file);
    const given = async () => {
      await form.search();
      return form.engineRuns.at(-1)!.files!.find(({ name }) => name === 'my.txt')!.file;
    };
    const first = await given();
    expect(await given()).toBe(first);
    file.now = '10090\n10116\n';
    const second = await given();
    expect([await first.text(), await second.text()]).toEqual(['9606\n', '10090\n10116\n']);
    expect(await given()).toBe(second);
  }
});
