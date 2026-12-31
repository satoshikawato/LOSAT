// A chosen file that changes on the disk before "Run LOSAT" (domain/chosen-file.ts). Chromium and WebKit refuse to read it;
// Firefox reads it as it is now, a part of it cut at its old size, so that it searched other sequences than the page showed, or
// a list without its last IDs. The files are on the disk (`openFiles` gives the browser files in memory, which cannot change).
import { copyFileSync, mkdirSync, readFileSync, readdirSync, utimesSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { gzipSync } from 'node:zlib';
import { expect, type Page, type TestInfo } from '@playwright/test';
import { axeViolations } from './support/axe';
import { tabForward } from './support/keyboard';
import { test } from './support/test';
import { BUILD_HAS_ENGINE } from './support/browser';
import { REPOSITORY } from './support/harness-server';
import { openParameters, openSearch, paste, pickRun, program, result, runMessage, settled, submit, waitStatus, type Role } from './support/search';

test.setTimeout(120_000);

const QUERY = '>q1\nTTGACCGATCAAGGCATTACGGTTGACCGATCAAGGCATTACGG\n>q2\nGGCATTACGGTTGACCGATCAAGGCATTACGGTTGACCGATCAA\n';
/** Edits of the file; the first keeps its size and the names and lengths of its records. */
const EDITS = {
  'the same names, lengths and size': QUERY.replace('TTGACCGATCAAGGCA', 'ACACGTGTACACGTGT'),
  'one more record': `${QUERY}>q3\nACACGTGTACACGTGTACACGTGT\n`,
  'one record less': QUERY.slice(0, QUERY.indexOf('>q2')),
};
const CHANGED = (name: string, then = 'Remove it and choose it again.') => `The file ${name} was changed, moved or deleted after it was chosen. ${then}`;

/** Writes a file on the disk, dated `seconds` after a fixed time: WebKit tells a changed file by the second of its time. */
function write(info: TestInfo, name: string, text: string | Uint8Array, seconds: number): string {
  const folder = info.outputPath('files');
  mkdirSync(folder, { recursive: true });
  const path = join(folder, name);
  writeFileSync(path, text);
  utimesSync(path, 1_700_000_000 + seconds, 1_700_000_000 + seconds);
  return path;
}

const message = (page: Page) => page.getByTestId('search-message');

for (const role of ['query', 'subject'] as const satisfies readonly Role[]) {
  test(`a ${role} file that changed on the disk is not searched, and is searched once it is chosen again`, async ({ page }, info) => {
    await openSearch(page);
    await paste(page, role === 'query' ? 'subject' : 'query', QUERY);
    const name = `${role}.fa`;
    let seconds = 0;
    for (const [edit, text] of Object.entries(EDITS)) {
      await page.getByTestId(`${role}-files`).setInputFiles(write(info, name, QUERY, (seconds += 10)));
      await settled(page, role);
      write(info, name, text, (seconds += 10));
      await submit(page);
      await expect(message(page), edit).toHaveText(`${role === 'query' ? 'Query' : 'Subject'} FASTA: ${CHANGED(name)}`);
      await page.getByTestId(`${role}-source-0-remove`).click();
    }
    // No run was made of any of them.
    await page.getByTestId(`${role}-files`).setInputFiles(join(info.outputPath('files'), name));
    await settled(page, role);
    await submit(page);
    await waitStatus(page, 1, 'completed');
  });
}

for (const name of ['s.fa', 's.fa.gz']) {
  test(`${name}: a subject file that changed on the disk after a search gives no results of a second one, nor a database`, async ({ page }, info) => {
    test.skip(name.endsWith('.gz') && !BUILD_HAS_ENGINE, 'the FakeEngine inflates no file');
    const bytes = (text: string) => (name.endsWith('.gz') ? gzipSync(text) : text);
    await openSearch(page);
    await paste(page, 'query', QUERY);
    let seconds = 0;
    let run = 0;
    for (const [edit, text] of Object.entries(EDITS)) {
      await page.getByTestId('subject-files').setInputFiles(write(info, name, bytes(QUERY), (seconds += 10)));
      await settled(page, 'subject');
      await submit(page);
      await waitStatus(page, (run += 1), 'completed');
      await page.getByTestId('tab-search').click();
      write(info, name, bytes(text), (seconds += 10));
      // The search starts, and ends when its file was read.
      await submit(page);
      await waitStatus(page, (run += 1), 'failed');
      expect(await runMessage(page, run), edit).toContain(`Subject FASTA: ${CHANGED(name)}`);
      await page.getByTestId('tab-search').click();
      await page.getByTestId('subject-source-0-make-db-button').click();
      await expect(page.getByTestId('subject-source-0-make-db-error'), edit).toHaveText(`Database not made: ${CHANGED(name)}`);
      // Its run failed.
      run += 1;
      await page.getByTestId('subject-source-0-remove').click();
    }
  });
}

test('a search whose file could not be read again for changes keeps its results, which say so', async ({ page }, info) => {
  // The workers that read a file again do not start. The Data worker starts them, so the page's own `Worker` does not see them.
  await page.context().route('**/assets/data-worker-*.js', async (route) => {
    const response = await route.fetch();
    const none = `self.Worker = class extends self.Worker {
      constructor(url, options) { super(options?.name === 'losat-compare' ? '/assets/none.js' : url, options); }
    };`;
    await route.fulfill({ response, body: `${none}\n${await response.text()}` });
  });
  await openSearch(page);
  await paste(page, 'query', QUERY);
  await page.getByTestId('subject-files').setInputFiles(write(info, 's.fa', QUERY, 0));
  await settled(page, 'subject');
  const hits = page.getByTestId('results-hits');
  const unchecked = page.getByTestId('results-unchecked-files');
  await submit(page);
  await expect(hits).toHaveAttribute('data-run', '1');
  await expect(unchecked).toHaveCount(0);
  await page.getByTestId('tab-search').click();
  await submit(page);
  await expect(hits).toHaveAttribute('data-run', '2');
  const words = 'The file s.fa could not be checked for changes.';
  await expect(unchecked).toHaveText(words);
  await expect(page.getByTestId('announce-status')).toHaveText(new RegExp(`^Run 2 completed: .+ ${words.replaceAll('.', '\\.')}$`));
});

/** A blastp search of a database with the list ids.txt of -seqidlist. */
async function chooseList(page: Page, info: TestInfo): Promise<void> {
  const from = join(REPOSITORY, 'LOSAT/tests/db_search/taxfilter');
  mkdirSync(info.outputPath('files'), { recursive: true });
  const database = readdirSync(from)
    .filter((name) => name.startsWith('tfp.'))
    .map((name) => {
      copyFileSync(join(from, name), info.outputPath('files', name));
      return info.outputPath('files', name);
    });
  await openSearch(page);
  await program(page, 'blastp');
  await paste(page, 'query', readFileSync(join(from, 'q.faa'), 'utf8'));
  await page.getByTestId('subject-source-database').check();
  await page.getByTestId('subject-db-files-input').setInputFiles(database);
  await page.getByTestId('subject-db-filters-toggle').click();
  await page.getByTestId('db-filter-seqidlist-input').setInputFiles(write(info, 'ids.txt', 'P69905.2\nP01942.2\n', 0));
  await expect(page.getByTestId('db-filter-seqidlist-name')).toContainText('ids.txt');
}

test('a list of -seqidlist that changed on the disk is read whole, or the search stops', async ({ page, browserName }, info) => {
  test.skip(!BUILD_HAS_ENGINE, 'the FakeEngine reads no database');
  await chooseList(page, info);
  write(info, 'ids.txt', 'Q9TS35.2\nP63107.2\nP67818.1\n', 10);
  await submit(page);
  if (browserName === 'firefox') {
    await waitStatus(page, 1, 'completed');
    const { output } = await result(page, 1, 6);
    expect(output.trim().split('\n').map((line) => line.split('\t')[1])).toEqual(['Q9TS35.2', 'P63107.2', 'P67818.1']);
  } else {
    await expect(message(page)).toHaveText(CHANGED('ids.txt', 'Choose it again.'));
  }
});

/** Has the page's readings of the file `name` wait, as those of a share that does not answer, until `answer`. */
const holdReads = (page: Page, name: string) =>
  page.evaluate((held) => {
    const read = Blob.prototype.arrayBuffer;
    const gate = new Promise<void>((resolve) => Object.assign(window, { answer: resolve }));
    Blob.prototype.arrayBuffer = async function (this: Blob) {
      if (this instanceof File && this.name === held) await gate;
      return read.call(this);
    };
  }, name);
const answer = (page: Page) => page.evaluate(() => (window as unknown as { answer: () => void }).answer());

test('Cancel beside "Starting…" ends the start of a search whose list lies on a share that does not answer', async ({ page }, info) => {
  test.skip(!BUILD_HAS_ENGINE, 'the FakeEngine reads no database');
  await chooseList(page, info);
  await holdReads(page, 'ids.txt');
  const run = page.getByTestId('run-losat');
  const cancel = page.getByTestId('start-cancel');
  await run.click();
  await expect(cancel).toHaveText('Cancel');
  await expect(run).toHaveText('Starting…');
  for (const width of [1280, 390]) {
    await page.setViewportSize({ width, height: 844 });
    expect(await page.evaluate(() => document.documentElement.scrollWidth > window.innerWidth), `overflow at ${width}`).toBe(false);
    expect(await axeViolations(page, ['main']), `axe at ${width}`).toEqual([]);
  }
  await tabForward(page);
  await expect(cancel).toBeFocused();
  await page.keyboard.press('Enter');
  await expect(cancel).toHaveCount(0);
  await expect(run).toBeFocused();
  await expect(run).toHaveText('Run LOSAT');
  await expect(message(page)).toHaveCount(0);
  // Cancel is where the start is shown: beside the button above once the options with the one below are closed.
  await openParameters(page);
  const bottom = page.getByTestId('run-losat-bottom');
  await bottom.click();
  await expect(cancel).toHaveCount(1);
  await expect(page.getByTestId('announce-status')).toContainText('Starting…');
  expect((await cancel.boundingBox())!.y).toBeGreaterThan((await page.getByTestId('algorithm-parameters-toggle').boundingBox())!.y);
  await page.getByTestId('algorithm-parameters-toggle').click();
  await expect(bottom).toHaveCount(0);
  await expect(run).toHaveText('Starting…');
  await cancel.click();
  await expect(run).toHaveText('Run LOSAT');
  await answer(page);
  await submit(page);
  await waitStatus(page, 1, 'completed');
});

const settingsText = (evalue: string, ...options: readonly string[]) =>
  JSON.stringify({ format: 'LOSAT Web search settings', schema: 1, program: 'blastn', options: ['-evalue', evalue, ...options], threads: 'auto' });

test('Cancel beside "Load settings…" ends the wait for a settings file, or a file that it names, on a share that does not answer', async ({ page }, info) => {
  await openSearch(page);
  await program(page, 'blastn');
  await openParameters(page);
  const evalue = page.getByTestId('param-evalue');
  await evalue.fill('3');
  const button = page.getByTestId('settings-load');
  const cancel = page.getByTestId('settings-cancel');
  const load = async (name: string, text: string) => {
    await button.focus();
    const [chooser] = await Promise.all([page.waitForEvent('filechooser'), page.keyboard.press('Enter')]);
    await chooser.setFiles(write(info, name, text, 0));
  };
  const cancelled = async () => {
    await expect(cancel).toBeVisible();
    await tabForward(page);
    await expect(cancel).toBeFocused();
    await page.keyboard.press('Enter');
    await expect(cancel).toHaveCount(0);
    await expect(button).toBeFocused();
    for (const id of ['settings-load', 'settings-save']) await expect(page.getByTestId(id)).not.toHaveAttribute('aria-disabled');
    await expect(page.getByTestId('settings-message')).toHaveCount(0);
    await expect(evalue).toHaveValue('3');
  };
  await holdReads(page, 'share.json');
  await load('share.json', settingsText('1'));
  await expect(cancel).toHaveText('Cancel');
  await expect(page.getByTestId('announce-status')).toHaveText('Loading settings…');
  await expect(button).toHaveAttribute('aria-disabled', 'true');
  for (const width of [1280, 390]) {
    await page.setViewportSize({ width, height: 844 });
    expect(await page.evaluate(() => document.documentElement.scrollWidth > window.innerWidth), `overflow at ${width}`).toBe(false);
    expect(await axeViolations(page, ['main']), `axe at ${width}`).toEqual([]);
  }
  await cancelled();
  await answer(page);
  // The file in Additional options goes with its words, and is still being read when a settings file names it again.
  await holdReads(page, 's.ss');
  await page.getByTestId('param-extra').fill('-import_search_strategy s.ss');
  await page.getByTestId('param-strategy-file').setInputFiles(write(info, 's.ss', 'x', 0));
  await page.getByTestId('param-extra').fill('');
  await load('named.json', settingsText('1', '-import_search_strategy', 's.ss'));
  await cancelled();
  await load('local.json', settingsText('2'));
  await expect(page.getByTestId('settings-message')).toHaveText('Loaded local.json.');
  await expect(cancel).toHaveCount(0);
  await expect(evalue).toHaveValue('2');
});

/**
 * On a share that does not answer: no reading of a file whose name starts with "dead" ends, on the page or in a worker, nor of one
 * whose name starts with "share" once the share is gone (`shareGoes`); the text of a run, which has the same name, has another date.
 */
const DEAD_FILES = `(() => {
  const [dead, share] = [new WeakSet(), new WeakSet()];
  let gone = false;
  new BroadcastChannel('share').onmessage = () => { gone = true; };
  const isOf = (blob, name, parts) => (blob instanceof File && blob.name.startsWith(name) && blob.lastModified === 1_700_000_000_000) || parts.has(blob);
  const isDead = (blob) => isOf(blob, 'dead', dead) || (gone && isOf(blob, 'share', share));
  const { arrayBuffer, slice, stream } = Blob.prototype;
  Blob.prototype.slice = function (...range) { const part = slice.apply(this, range); if (isOf(this, 'dead', dead)) dead.add(part); if (isOf(this, 'share', share)) share.add(part); return part; };
  Blob.prototype.arrayBuffer = function () { return isDead(this) ? new Promise(() => {}) : arrayBuffer.call(this); };
  Blob.prototype.stream = function () { return isDead(this) ? new ReadableStream({}) : stream.call(this); };
})();`;

async function deadFiles(page: Page): Promise<void> {
  await page.addInitScript(DEAD_FILES);
  await page.context().route(/\/assets\/data-worker-[^/]*\.js/, async (route) => {
    const response = await route.fetch();
    await route.fulfill({ response, body: `${DEAD_FILES}\n${await response.text()}` });
  });
}
const shareGoes = (page: Page) =>
  page.evaluate(async () => {
    new BroadcastChannel('share').postMessage('gone');
    await new Promise((resolve) => setTimeout(resolve, 200));
  });

test('Edit Search gives back the text of the run, and says so, when the disk of its one FASTA file does not answer any more', async ({ page }, info) => {
  await deadFiles(page);
  await openSearch(page);
  await program(page, 'blastn');
  await paste(page, 'query', QUERY);
  await page.getByTestId('subject-files').setInputFiles(write(info, 'share.fa', QUERY, 0));
  await settled(page, 'subject');
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await shareGoes(page);
  await page.getByTestId('results-edit-search').click();
  await expect(page.getByTestId('results-edit-wait')).toBeVisible();
  await expect(page.getByTestId('settings-message')).toHaveText(
    'Loaded Run 1. The file share.fa could not be read in time, so the subject is now the text that Run 1 searched. To use the file, remove that text and choose it again.',
    { timeout: 30_000 },
  );
  await submit(page);
  await waitStatus(page, 2, 'completed');
});

// As many as are read at once (MAX_SCANS, MAX_INFLATIONS): each kept its place, and no later file was read before a reload.
for (const suffix of ['.fa', '.fa.gz']) {
  test(`eight ${suffix} files and a search strategy file on a share that does not answer hold nothing once the form lets them go`, async ({ page }, info) => {
    test.skip(!BUILD_HAS_ENGINE, 'the FakeEngine reads no search strategy file');
    await deadFiles(page);
    const bytes = suffix === '.fa' ? QUERY : gzipSync(QUERY);
    await openSearch(page);
    await program(page, 'blastn');
    await paste(page, 'query', QUERY);
    await page.getByTestId('subject-files').setInputFiles(Array.from({ length: 8 }, (_, i) => write(info, `dead${i}${suffix}`, bytes, 0)));
    await expect(page.getByTestId('subject-source-7')).toHaveAttribute('data-status', 'indexing');
    for (let i = 0; i < 8; i++) await page.getByTestId('subject-source-0-remove').click();
    await expect(page.getByTestId('subject-source-0')).toHaveCount(0);
    await page.getByTestId('subject-files').setInputFiles(write(info, `local${suffix}`, bytes, 0));
    await expect(page.getByTestId('subject-source-0')).toHaveAttribute('data-status', 'ready');
    // Its row goes with the words that name it, and the button to remove it with the row.
    await openParameters(page);
    await page.getByTestId('param-extra').fill('-import_search_strategy s.ss');
    await page.getByTestId('param-strategy-file').setInputFiles(write(info, 'dead.ss', 'x', 0));
    await page.getByTestId('run-losat').click();
    await expect(page.getByTestId('run-losat')).toHaveText('Starting…');
    await page.getByTestId('param-extra').fill('');
    await waitStatus(page, 1, 'completed');
  });
}

const STRATEGIES = join(REPOSITORY, 'LOSAT/tests/fixtures/strategy/import/ss');

/** Chooses a search strategy file of the disk, with a query and a subject of its own, in an empty form. */
async function chooseStrategy(page: Page, info: TestInfo): Promise<void> {
  await openSearch(page);
  await program(page, 'blastn');
  await openParameters(page);
  await page.getByTestId('param-extra').fill('-import_search_strategy s.ss');
  await page.getByTestId('param-strategy-file').setInputFiles(write(info, 's.ss', readFileSync(join(STRATEGIES, 'blastn.sub.ss')), 0));
  await expect(page.getByTestId('query-strategy')).toHaveText(/^2 sequences from the search strategy file: /);
}

test('a search with a search strategy file that changed on the disk has no results, and has them once the file is chosen again', async ({ page }, info) => {
  test.skip(!BUILD_HAS_ENGINE, 'the FakeEngine reads no search strategy file');
  await chooseStrategy(page, info);
  const path = write(info, 's.ss', readFileSync(join(STRATEGIES, 'blastn.sub_range.ss')), 10);
  await submit(page);
  await waitStatus(page, 1, 'failed');
  expect(await runMessage(page, 1)).toContain(CHANGED('s.ss', 'Choose it again.'));
  await page.getByTestId('tab-search').click();
  await page.getByTestId('param-strategy-file').setInputFiles(path);
  await submit(page);
  await waitStatus(page, 2, 'completed');
});

test('Edit Search says that it reads the files once that takes a moment, and Cancel leaves the form', async ({ page }, info) => {
  test.skip(!BUILD_HAS_ENGINE, 'the FakeEngine reads no search strategy file');
  await chooseStrategy(page, info);
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await pickRun(page, 1);
  await holdReads(page, 's.ss');
  const edit = page.getByTestId('results-edit-search');
  const line = page.getByTestId('results-edit-wait');
  await edit.click();
  await expect(line).toHaveText(/^Reading the files…\s*Cancel$/);
  await expect(page.getByTestId('announce-status')).toHaveText('Reading the files…');
  await expect(edit).toHaveAttribute('aria-disabled', 'true');
  for (const width of [1280, 390]) {
    await page.setViewportSize({ width, height: 844 });
    expect(await page.evaluate(() => document.documentElement.scrollWidth > window.innerWidth), `overflow at ${width}`).toBe(false);
    expect(await axeViolations(page, ['main']), `axe at ${width}`).toEqual([]);
  }
  await page.getByTestId('results-edit-cancel').focus();
  await page.keyboard.press('Enter');
  await expect(line).toHaveCount(0);
  await expect(edit).toBeFocused();
  await expect(edit).not.toHaveAttribute('aria-disabled');
  await expect(page.getByTestId('tab-results')).toHaveAttribute('aria-selected', 'true');
  await edit.click();
  await expect(line).toBeVisible();
  await answer(page);
  await expect(page.getByTestId('tab-search')).toHaveAttribute('aria-selected', 'true');
  await expect(page.getByTestId('query-strategy')).toHaveText(/^2 sequences from the search strategy file: /);
});

test('Edit Search takes the run where a database folder, which the run does not replace, answers while its question is open', async ({ page }, info) => {
  await openSearch(page);
  await program(page, 'blastn');
  await paste(page, 'query', QUERY);
  await paste(page, 'subject', QUERY);
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await page.getByTestId('tab-search').click();
  await paste(page, 'query', '>new\nCATGCATGGACCTTAAGGCCTAGCATCGATCG\n');
  await holdReads(page, 'all.nal');
  await page.getByTestId('subject-source-database').check();
  await page.getByTestId('subject-db-files-input').setInputFiles([write(info, 'a.nin', 'data', 0), write(info, 'all.nal', 'TITLE all\nDBLIST a\n', 0)]);
  await pickRun(page, 1);
  await page.getByTestId('results-edit-search').click();
  const dialog = page.locator('dialog[open]');
  await expect(dialog).toContainText('Replace the query with that of Run 1?');
  await answer(page);
  await dialog.getByRole('button', { name: 'Replace' }).click();
  await expect(page.getByTestId('tab-search')).toHaveAttribute('aria-selected', 'true');
  await expect(page.getByTestId('query-input')).toHaveValue('');
  await settled(page, 'query');
  await expect(page.getByTestId('query-source-0')).toBeVisible();
  await expect(page.getByTestId('settings-message')).toHaveCount(0);
});

/** Starts a tblastx run that holds the queue until it is cancelled (`release`), and goes back to an empty Query on Search. */
async function holdQueue(page: Page, info: TestInfo): Promise<void> {
  let seed = 7;
  const base = (): string => 'ACGT'[((seed = (seed * 1103515245 + 12345) % 2147483648) >> 16) & 3]!;
  const long = Array.from({ length: 200 }, (_, i) => `>s${i}\n${Array.from({ length: 20_000 }, base).join('')}\n`).join('');
  await program(page, 'tblastx');
  for (const role of ['query', 'subject'] as const) {
    await page.getByTestId(`${role}-files`).setInputFiles(write(info, `long-${role}.fa`, long, 0));
    await settled(page, role);
  }
  await submit(page);
  await expect(page.getByTestId('run-1-option')).toHaveAttribute('data-status', 'running', { timeout: 60_000 });
  await page.getByTestId('tab-search').click();
  await page.getByTestId('query-source-0-remove').click();
}

/** Cancels the run of `holdQueue`. */
async function release(page: Page): Promise<void> {
  await pickRun(page, 1);
  await page.getByTestId('run-status-cancel').first().click();
}

// Firefox gives the run a file with one more record cut at its old size: only a reading that ends after the run began finds it.
for (const edit of ['the same names, lengths and size', 'one more record'] as const) {
  test(`"Make database" makes no database of a file that changes while its run waits: ${edit}`, async ({ page }, info) => {
    test.skip(!BUILD_HAS_ENGINE, 'the FakeEngine makes no database');
    await openSearch(page);
    await holdQueue(page, info);
    await page.getByTestId('subject-source-0-remove').click();
    await program(page, 'blastn');
    await page.getByTestId('subject-files').setInputFiles(write(info, 'subject.fa', QUERY, 0));
    await settled(page, 'subject');
    await page.getByTestId('subject-source-0-make-db-button').click();
    await expect(page.getByTestId('subject-source-0-make-db-status')).toHaveAttribute('data-make-db', 'waiting', { timeout: 60_000 });
    write(info, 'subject.fa', EDITS[edit], 10);
    await release(page);
    await waitStatus(page, 2, 'failed');
    expect(await runMessage(page, 2)).toContain(CHANGED('subject.fa'));
    await page.getByTestId('tab-search').click();
    await expect(page.getByTestId('subject-source-0-make-db-error')).toHaveText(`Database not made: ${CHANGED('subject.fa')}`);
    await expect(page.getByTestId('subject-source-database')).not.toBeChecked();
  });
}
