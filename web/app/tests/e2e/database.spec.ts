// -db in the browsers through the package's API, without the application's screens (line WQA D12a, 2026-11-20): the
// db_search rows that the wasm-threading check runs (LOSAT/tests/check_wasm_threading.py) and two of the filters
// (-seqidlist, -taxids), each with the files of its database's folder given to the run as Files, on the serial module
// and on the threaded one at 4 threads, whose threads read the descriptors that another thread opened. Outfmt 6 is NCBI
// BLAST+ 2.17.0's frozen bytes (LOSAT/tests/fixtures/db_search) in LOSAT's words. Each search logs its time and the
// engine's memory after it; BLASTP's and BLASTX's rows run twice more on one thread at the end, when the browser has
// compiled their code, for the time of a search without the compilation (line WQA D12a's measurement, P4). Two more
// tests give the run the user's picked Files (an `<input type=file>` that Playwright sets from the disk), which the
// Engine worker and the thread workers read from the disk with FileReaderSync, and one of them changed or removed after
// its pick, which fails the run with the error of a file that cannot be read or, where the browser still reads a
// changed File, writes the frozen output (review of D12a, low 5).
import { spawnSync } from 'node:child_process';
import { createHash } from 'node:crypto';
import { appendFileSync, copyFileSync, mkdirSync, mkdtempSync, readdirSync, readFileSync, rmSync, statSync, utimesSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { dirname, join } from 'node:path';
import type { Page } from '@playwright/test';
import { expect } from '@playwright/test';
import type { ProgramId } from 'losat/domain';
import type { DatabaseResult, DatabaseSearch } from './harness/engine';
import { buildHarness } from './support/browser';
import { ENGINE, NO_ENGINE_REASON } from './support/engine';
import { openHarness, REPOSITORY, startHarnessServer, type HarnessServer } from './support/harness-server';
import { watched } from './support/harness-watch';
import { test } from './support/test';

test.skip(ENGINE === undefined, NO_ENGINE_REASON);
test.setTimeout(600_000);

const LOSAT = join(REPOSITORY, 'LOSAT');
// The error of a database's sequence file that cannot be read where the search opens it (the host gives the browser's
// NotReadableError as EIO): NCBI's error of a sequence file that it cannot map, as the command line reports it, since
// LOSAT reads the first byte of each file where NCBI maps it (line WQA D18, #1441). The engine's prefix of the error is
// left out.
const CHANGED_FILE_ERROR = /engine error: Database memory map file error/;
const ROWS = ['db.blastn.mega.6', 'db.d1.6', 'db.blastx.default.6', 'db.tblastn.default.6', 'db.tblastx.default.6', 'db.sl.bp.bsl.6', 'db.tf.bp.nosql.6'];

/** The SHA-256 of a row's frozen NCBI outfmt 6 in LOSAT's words (LOSAT/tests/losat_wording.py map-output, line NW2). */
function frozenInLosatWords(id: string): string {
  const mapped = spawnSync('python3', ['-I', join(LOSAT, 'tests/losat_wording.py'), 'map-output', join(LOSAT, 'tests/fixtures/db_search', `${id}.out`)]);
  if (mapped.error) throw mapped.error;
  if (mapped.status !== 0) throw new Error(`losat_wording.py map-output ${id}: ${mapped.stderr.toString()}`);
  return createHash('sha256').update(mapped.stdout).digest('hex');
}

interface Row {
  readonly id: string;
  readonly program: ProgramId;
  readonly db: string;
  readonly query: string;
  readonly extra: readonly string[];
}

function manifestRows(): Row[] {
  const rows = new Map<string, Row>();
  const directory = join(LOSAT, 'tests/db_search_manifest');
  for (const name of readdirSync(directory).filter((file) => file.endsWith('.tsv'))) {
    const lines = readFileSync(join(directory, name), 'utf8')
      .split('\n')
      .filter((line) => line !== '' && !line.startsWith('#'));
    const header = lines[0]!.split('\t');
    for (const line of lines.slice(1)) {
      const cell = Object.fromEntries(line.split('\t').map((value, i) => [header[i], value])) as Record<string, string>;
      const extra = cell['extra_args'] === '' ? [] : cell['extra_args']!.split(' ');
      rows.set(cell['row_id']!, { id: cell['row_id']!, program: cell['program'] as ProgramId, db: cell['db']!, query: cell['query']!, extra });
    }
  }
  return ROWS.map((id) => rows.get(id)!);
}

/** The files of a folder of LOSAT/ (not its subfolders), by their paths under LOSAT/. */
function folder(relative: string): string[] {
  return readdirSync(join(LOSAT, relative))
    .filter((name) => statSync(join(LOSAT, relative, name)).isFile())
    .map((name) => `${relative}/${name}`);
}

function searchOf(row: Row, threads: number): DatabaseSearch {
  const list = row.extra.indexOf('-seqidlist');
  const files = [...folder(dirname(row.db)), ...(list < 0 ? [] : [row.extra[list + 1]!])];
  return { id: row.id, program: row.program, argv: [row.program, '-db', row.db, '-query', row.query, ...row.extra], query: row.query, files, threads };
}

let server: HarnessServer;

test.beforeAll(async () => {
  server = await startHarnessServer(await buildHarness());
});

test.afterAll(async () => {
  await server?.close();
});

test('-db searches read the database in place and write NCBI frozen outfmt 6, on one and on four threads', async ({ context, browserName }) => {
  const page = await openHarness(context, server);
  const rows = manifestRows();
  const again = rows.filter((row) => row.id === 'db.d1.6' || row.id === 'db.blastx.default.6');
  const list = [
    ...[1, 4].flatMap((threads) => rows.map((row) => searchOf(row, threads))),
    ...[...again, ...again].map((row) => searchOf(row, 1)),
  ];
  const results: DatabaseResult[] = await watched(page, (searches) => window.losatHarness!.engine.databaseSearches(searches), list, { total: list.length });
  for (const [i, result] of results.entries()) {
    const label = `${browserName} ${result.id} n=${result.threads}`;
    expect.soft(result.error, label).toBeUndefined();
    const frozen = frozenInLosatWords(result.id);
    expect.soft(result.sha256, `${label}: outfmt 6 = NCBI frozen`).toBe(frozen);
    expect.soft(result.runtime?.path, label).toBe(list[i]!.threads === 1 ? 'serial' : 'threaded');
    expect.soft(result.runtime?.threads, label).toBe(list[i]!.threads);
    console.log(
      `${label}: run ${Math.round(result.runMs ?? 0)} ms, search ${Math.round(result.totalMs)} ms, ` +
        `engine memory after ${((result.runtime?.memory?.linearBytesAfter ?? 0) / 2 ** 20).toFixed(1)} MiB`,
    );
  }
});

/** A file input of the harness page that holds the picked files, `#db-pick`, set from the disk. */
async function pick(page: Page, paths: readonly string[]): Promise<void> {
  await page.evaluate(() => {
    if (document.querySelector('#db-pick') !== null) return;
    const input = Object.assign(document.createElement('input'), { type: 'file', multiple: true, id: 'db-pick' });
    document.body.append(input);
  });
  await page.setInputFiles('#db-pick', [...paths]);
}

test("-db searches read the user's picked Files from the disk, in the Engine worker and in the thread workers", async ({ context, browserName }) => {
  const page = await openHarness(context, server);
  const rows = manifestRows().filter((row) => row.id === 'db.d1.6' || row.id === 'db.blastx.default.6');
  const list = [1, 4].flatMap((threads) => rows.map((row) => searchOf(row, threads)));
  const files = [...new Set(list.flatMap((search) => search.files))];
  // Each name once: the harness finds a picked File by its name.
  expect(new Set(files.map((path) => path.slice(path.lastIndexOf('/') + 1))).size).toBe(files.length);
  await pick(page, files.map((path) => join(LOSAT, path)));
  const results: DatabaseResult[] = await watched(page, (searches) => window.losatHarness!.engine.databaseSearches(searches, '#db-pick'), list, { total: list.length });
  for (const [i, result] of results.entries()) {
    const label = `${browserName} picked ${result.id} n=${result.threads}`;
    expect.soft(result.error, label).toBeUndefined();
    const frozen = frozenInLosatWords(result.id);
    expect.soft(result.sha256, `${label}: outfmt 6 = NCBI frozen`).toBe(frozen);
    expect.soft(result.runtime?.path, label).toBe(list[i]!.threads === 1 ? 'serial' : 'threaded');
  }
});

test('a database file changed after its pick fails the run as a file that cannot be read or gives the frozen output, and one removed fails it', async ({ context, browserName }) => {
  const page = await openHarness(context, server);
  const row = manifestRows().find((candidate) => candidate.id === 'db.d1.6')!;
  const search = searchOf(row, 1);
  // A copy of the folder, so that the repository's files stay as they are.
  const copy = mkdtempSync(join(tmpdir(), 'losat-e2e-pick-'));
  const sequences = join(copy, `${row.db}.psq`);
  const run = async () => {
    const [result] = await watched(page, (searches) => window.losatHarness!.engine.databaseSearches(searches, '#db-pick'), [search]);
    return result!;
  };
  try {
    const paths = search.files.map((path) => {
      const target = join(copy, path);
      mkdirSync(dirname(target), { recursive: true });
      copyFileSync(join(LOSAT, path), target);
      return target;
    });
    await pick(page, paths);
    // The sequences change after the pick: one byte is appended, which leaves the records and NCBI's output as they
    // were, and the modification time moves to a later whole second. Whether a browser still reads a picked File that
    // changed is the browser's choice:
    // - Chromium refuses it (NotReadableError, which the host gives the engine as EIO).
    // - Firefox reads the file's bytes as they are now (observed 2026-11-21).
    // - WebKit refused it here once the time had moved to a later second, but CI's WebKit read it with the time 2 s
    //   later (2026-11-22, dev Web run 45039519014) and its run wrote the frozen output.
    // So a run either fails with the error of a file that cannot be read or writes the frozen output; it never writes
    // other bytes.
    const picked = statSync(sequences).mtimeMs;
    appendFileSync(sequences, Buffer.from([0]));
    const later = new Date((Math.floor(picked / 1000) + 2) * 1000);
    utimesSync(sequences, later, later);
    const changed = await run();
    console.log(`${browserName} changed ${search.id}: ${changed.error ?? `ran, outfmt 6 ${changed.sha256}`}`);
    if (browserName === 'chromium') expect(changed.error, browserName).toMatch(CHANGED_FILE_ERROR);
    else if (browserName === 'firefox' || changed.error === undefined) {
      expect(changed.error, browserName).toBeUndefined();
      expect(changed.sha256, browserName).toBe(frozenInLosatWords(search.id));
    } else expect(changed.error, browserName).toMatch(CHANGED_FILE_ERROR);
    // Removed after the pick: no browser reads it.
    rmSync(sequences);
    const removed = await run();
    console.log(`${browserName} removed ${search.id}: ${removed.error ?? `ran, outfmt 6 ${removed.sha256}`}`);
    expect(removed.error, browserName).toMatch(CHANGED_FILE_ERROR);
  } finally {
    rmSync(copy, { recursive: true, force: true });
  }
});
