// Line WQA's D21 (2026-11-23, S3-3 of the third sweep and F1/F2 of the review of D20): a run of a compressed query or subject
// names the file as the user gave it where the command line writes a file name: the command shown, the run picker, outfmt 0 and 7's
// `Input:` line of a subject set, and SAM's command line. Run on the shown command in a folder with the user's files, the native CLI
// writes the bytes that the application stored, for outfmt 0, 6, 7 and 17 (the engine build, LOSAT_WEB_REACTORS and LOSAT_WEB_NATIVE).
import { spawnSync } from 'node:child_process';
import { existsSync, mkdirSync, mkdtempSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { gunzipSync, gzipSync, zstdCompressSync } from 'node:zlib';
import { expect, type Page } from '@playwright/test';
import { test } from './support/test';
import { BUILD_HAS_ENGINE } from './support/browser';
import { REPOSITORY } from './support/harness-server';
import { NATIVE, NO_NATIVE_REASON } from './support/native';
import { chooseRun, fasta, openFiles, openParameters, openSearch, paste, pickRun, program, storedOutputs, submit, waitStatus } from './support/search';

test.setTimeout(240_000);
test.skip(!BUILD_HAS_ENGINE, 'the FakeEngine inflates no file: the engine build runs these tests');

test.beforeEach(async ({ page }) => {
  await openSearch(page);
});

/** An input of a run: its bytes under the name that the user's file has. */
interface UserFile {
  readonly name: string;
  readonly bytes: Buffer;
}

/** The native CLI's standard output for the command that the application showed, run from a folder with the user's files. */
function nativeShown(command: string, files: readonly UserFile[], threads = '1'): Buffer {
  mkdirSync(test.info().outputPath(), { recursive: true });
  const directory = mkdtempSync(join(test.info().outputPath(), 'user-'));
  for (const file of files) writeFileSync(join(directory, file.name), file.bytes);
  const words = command.split(' ');
  expect(words[0], command).toBe('losat');
  // The program is named `losat`, as typed (SAM's command line holds argv[0]).
  const run = spawnSync(NATIVE!, [...words.slice(1), '-num_threads', threads], { cwd: directory, maxBuffer: 1 << 28, argv0: 'losat' });
  expect(run.status, `${command}: ${run.stderr.toString('utf8')}`).toBe(0);
  return run.stdout;
}

/** The command that Outputs shows for run `run`'s format `format` (a number, or the run's own -outfmt value, choice `own`). */
async function shownCommand(page: Page, run: number, format: 0 | 6 | 7 | { readonly own: string }): Promise<string> {
  await chooseRun(page, run);
  await page.getByTestId('results-view-outputs').click();
  await page.getByTestId('output-format').selectOption(typeof format === 'number' ? String(format) : 'own');
  await expect(page.getByTestId('result-output')).toHaveAttribute('data-shown', `${run}:${typeof format === 'number' ? format : format.own}`);
  return ((await page.getByTestId('result-command').textContent()) ?? '').trim();
}

test('a compressed query or subject is named as the user gave it: the command, the run picker, outfmt 0, 6, 7 and 17 equal the CLI run on it (S3-3, F1, F2; D21)', async ({ page }) => {
  const query = fasta('LC738884.fasta');
  const bz2 = spawnSync('bzip2', ['-9c'], { input: query, maxBuffer: 1 << 26 });
  expect(bz2.status, String(bz2.error ?? bz2.stderr)).toBe(0);
  const CASES: ReadonlyArray<{ readonly query: UserFile; readonly subject: UserFile }> = [
    { query: { name: 'q.fa.gz', bytes: gzipSync(query) }, subject: { name: 's.fa.zst', bytes: zstdCompressSync(query) } },
    { query: { name: 'q.fa.bz2', bytes: bz2.stdout }, subject: { name: 's.fa', bytes: query } },
    { query: { name: 'Q.FA.ZST', bytes: zstdCompressSync(query) }, subject: { name: 's.fa.bz2', bytes: bz2.stdout } },
  ];
  await program(page, 'blastn');
  let run = 0;
  for (const c of CASES) {
    // The previous case's files go, this case's come.
    if (run > 0) {
      await page.getByTestId('tab-search').click();
      await page.getByTestId('query-source-0-remove').click();
      await page.getByTestId('subject-source-0-remove').click();
    }
    await openFiles(page, 'query', [{ name: c.query.name, text: c.query.bytes }]);
    await openFiles(page, 'subject', [{ name: c.subject.name, text: c.subject.bytes }]);
    const files = [c.query, c.subject];
    const shown = `losat blastn -query ${c.query.name} -subject ${c.subject.name}`;
    // A run of the form's defaults: outfmt 0, 6 and 7.
    await submit(page);
    run += 1;
    await waitStatus(page, run, 'completed');
    // The run picker, Outputs' command lines, Run details' arguments and command line all name the user's files.
    await expect(page.getByTestId(`run-${run}-option`)).toHaveText(new RegExp(`^Run ${run} · BLASTN · ${c.query.name} vs ${c.subject.name}$`));
    for (const format of [0, 6, 7] as const) expect(await shownCommand(page, run, format)).toBe(`${shown} -outfmt ${format}`);
    await page.getByTestId('results-view-details').click();
    await expect(page.getByTestId('run-argv')).toHaveText(shown.replace('losat ', ''));
    await expect(page.getByTestId('run-command-0')).toHaveText(`${shown} -outfmt 0`);
    // NCBI BLAST+ does not read a compressed file: its command names the decompressed ones, and says which file to decompress to
    // which name (`zstd -d Q.FA.ZST` does not know the suffix: REV-NCBICMD1 N1).
    const plain = files.map(({ name }) => name.replace(/\.(gz|bz2|zst)$/i, ''));
    await expect(page.getByTestId('run-command-ncbi')).toHaveText(`blastn -query ${plain[0]} -subject ${plain[1]} -outfmt 0`);
    const decompressed = files.flatMap(({ name }, i) => (name === plain[i] ? [] : [`${name} to ${plain[i]!}`]));
    await expect(page.getByTestId('run-command-inputs')).toHaveText(`NCBI BLAST+ does not read compressed files: decompress ${decompressed.join(' and ')} first.`);
    if (NATIVE === undefined) test.info().annotations.push({ type: 'skip', description: `The CLI's bytes: ${NO_NATIVE_REASON}` });
    else {
      const stored = (await storedOutputs(page, run)).outputs;
      for (const format of [0, 6, 7] as const) {
        expect(stored[format].length).toBeGreaterThan(0);
        expect(nativeShown(`${shown} -outfmt ${format}`, files).equals(stored[format]), `${shown} -outfmt ${format}: the native CLI's standard output`).toBe(true);
      }
    }
    // A run of its own -outfmt 17 (SAM, whose command line names both files).
    await page.getByTestId('tab-search').click();
    await openParameters(page);
    await page.getByTestId('param-extra').fill('-outfmt 17');
    await submit(page);
    run += 1;
    await waitStatus(page, run, 'completed');
    expect(await shownCommand(page, run, { own: '17' })).toBe(`${shown} -outfmt 17`);
    if (NATIVE !== undefined) {
      const text = (await page.getByTestId('result-output').textContent()) ?? '';
      expect(text).toContain('@PG');
      // SAM's command line holds the run's thread count too (the form's, which the bytes do not depend on): the CLI gets the same.
      const threads = /-num_threads (\d+) /.exec(text)?.[1];
      expect(threads, 'the @PG command line holds the thread count').toBeDefined();
      expect(text, `${shown} -outfmt 17: the native CLI's standard output`).toBe(nativeShown(`${shown} -outfmt 17`, files, threads).toString('utf8'));
    }
    await page.getByTestId('tab-search').click();
    await page.getByTestId('param-extra').fill('');
  }
  await pickRun(page, 1);
});

// REV-NCBICMD1 S1 (2026-12-22): with a query x.fa.gz and a subject x.fa, NCBI BLAST+'s command was `-query x.fa -subject x.fa`;
// gunzip left x.fa.gz as it was ("already exists"), and BLAST+ searched the subject against itself. The decompressed query gets a
// name of its own, and the line says it. Run in a folder with the user's files and the query decompressed as the line says, the
// command reads what the run read: the native CLI, in place of BLAST+, writes the stored outfmt 0.
test("a compressed query whose decompressed name is the subject's gets a name of its own in NCBI BLAST+'s command (REV-NCBICMD1 S1)", async ({ page }) => {
  const query: UserFile = { name: 'x.fa.gz', bytes: gzipSync(fasta('outfmt0/multi_query.fasta')) };
  const subject: UserFile = { name: 'x.fa', bytes: fasta('outfmt0/multi_subject.fasta') };
  await program(page, 'blastn');
  await openFiles(page, 'query', [{ name: query.name, text: query.bytes }]);
  await openFiles(page, 'subject', [{ name: subject.name, text: subject.bytes }]);
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  await page.getByTestId('results-view-details').click();
  const command = page.getByTestId('run-command-ncbi');
  await expect(command).toHaveText('blastn -query x_1.fa -subject x.fa -outfmt 0');
  const line = page.getByTestId('run-command-inputs');
  await expect(line).toHaveText('NCBI BLAST+ does not read compressed files: decompress x.fa.gz to x_1.fa first.');
  if (NATIVE === undefined) {
    test.info().annotations.push({ type: 'skip', description: `The command's bytes: ${NO_NATIVE_REASON}` });
    return;
  }
  mkdirSync(test.info().outputPath(), { recursive: true });
  const directory = mkdtempSync(join(test.info().outputPath(), 'user-'));
  for (const file of [query, subject]) writeFileSync(join(directory, file.name), file.bytes);
  const [, from, to] = /decompress (\S+) to (\S+) first\.$/.exec((await line.textContent()) ?? '') ?? [];
  expect(from).toBe(query.name);
  expect(existsSync(join(directory, to!)), `${to!} is a name of its own`).toBe(false);
  writeFileSync(join(directory, to!), gunzipSync(query.bytes));
  const words = ((await command.textContent()) ?? '').trim().split(' ');
  const run = spawnSync(NATIVE, [...words, '-num_threads', '1'], { cwd: directory, maxBuffer: 1 << 28, argv0: 'losat' });
  expect(run.status, run.stderr.toString('utf8')).toBe(0);
  const stored = (await storedOutputs(page, 1)).outputs;
  expect(stored[0].length).toBeGreaterThan(0);
  expect(run.stdout.equals(stored[0]), `${words.join(' ')}: the native CLI's standard output`).toBe(true);
});

// Two files of one name as query and subject (x.fa from two folders): both commands were `-query x.fa -subject x.fa`, which reads
// one file for both. What the two hold tells them apart: the subject gets a name of its own in both commands, in Run details and in
// Outputs, and one line says to copy it there; one file given twice keeps its name and has no line. Run in a folder with the query
// and the subject copied as the line says, the command reads what the run read: the native CLI, in place of BLAST+, writes the
// stored outfmt 0 but for the name of the subject set's file, which outfmt 0 prints.
test('two files of one name as query and subject get two names in both commands, one file given twice one name', async ({ page }) => {
  const query: UserFile = { name: 'x.fa', bytes: fasta('outfmt0/multi_query.fasta') };
  const subject: UserFile = { name: 'x.fa', bytes: fasta('outfmt0/multi_subject.fasta') };
  await program(page, 'blastn');
  await openFiles(page, 'query', [{ name: query.name, text: query.bytes }]);
  await openFiles(page, 'subject', [{ name: subject.name, text: subject.bytes }]);
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  await page.getByTestId('results-view-details').click();
  const losat = page.getByTestId('run-command-0');
  await expect(losat).toHaveText('losat blastn -query x.fa -subject x_1.fa -outfmt 0');
  const command = page.getByTestId('run-command-ncbi');
  await expect(command).toHaveText('blastn -query x.fa -subject x_1.fa -outfmt 0');
  const copyFirst = 'The query and the subject are two files of one name: copy the subject x.fa to x_1.fa first.';
  const line = page.getByTestId('run-command-inputs');
  await expect(line).toHaveText(copyFirst);
  if (NATIVE === undefined) test.info().annotations.push({ type: 'skip', description: `The command's bytes: ${NO_NATIVE_REASON}` });
  else {
    mkdirSync(test.info().outputPath(), { recursive: true });
    const directory = mkdtempSync(join(test.info().outputPath(), 'user-'));
    writeFileSync(join(directory, query.name), query.bytes);
    const [, from, to] = /copy the subject (\S+) to (\S+) first\.$/.exec((await line.textContent()) ?? '') ?? [];
    expect(from).toBe(subject.name);
    expect(existsSync(join(directory, to!)), `${to!} is a name of its own`).toBe(false);
    writeFileSync(join(directory, to!), subject.bytes);
    const words = ((await command.textContent()) ?? '').trim().split(' ');
    const run = spawnSync(NATIVE, [...words, '-num_threads', '1'], { cwd: directory, maxBuffer: 1 << 28, argv0: 'losat' });
    expect(run.status, run.stderr.toString('utf8')).toBe(0);
    const stored = (await storedOutputs(page, 1)).outputs;
    expect(stored[0].length).toBeGreaterThan(0);
    // Outfmt 0 of a subject set names the file that the command read: "Database: User specified sequence set (Input: x_1.fa)."
    // where the run read x.fa. That line, at the top and in the footer, is the one difference the copy makes; every other line
    // is the same.
    const input = (name: string): string => `Database: User specified sequence set (Input: ${name}).`;
    const native = run.stdout.toString('utf8').split('\n');
    const copied = native.filter((text) => text.trimStart() === input(to!));
    expect(copied.length, `${words.join(' ')}: outfmt 0 names the subject set's file`).toBeGreaterThan(0);
    const asRead = native.map((text) => (text.trimStart() === input(to!) ? text.replace(input(to!), input(subject.name)) : text));
    expect(asRead, `${words.join(' ')}: the native CLI's standard output`).toEqual(stored[0].toString('utf8').split('\n'));
  }
  // Outputs: the command of the stored outfmt 0 reads the copy too, and says so.
  expect(await shownCommand(page, 1, 0)).toBe('losat blastn -query x.fa -subject x_1.fa -outfmt 0');
  await expect(page.getByTestId('result-command-inputs')).toHaveText(copyFirst);
  // One file as query and subject: one name, as the user has it, and no line.
  await page.getByTestId('tab-search').click();
  await page.getByTestId('subject-source-0-remove').click();
  await openFiles(page, 'subject', [{ name: query.name, text: query.bytes }]);
  await submit(page);
  await waitStatus(page, 2, 'completed');
  await chooseRun(page, 2);
  await page.getByTestId('results-view-details').click();
  await expect(losat).toHaveText('losat blastn -query x.fa -subject x.fa -outfmt 0');
  await expect(command).toHaveText('blastn -query x.fa -subject x.fa -outfmt 0');
  await expect(line).toHaveCount(0);
  expect(await shownCommand(page, 2, 0)).toBe('losat blastn -query x.fa -subject x.fa -outfmt 0');
  await expect(page.getByTestId('result-command-inputs')).toHaveCount(0);
});

// A page shows spaces in a row as one unless it is told otherwise, and what is copied from it has one too: the command would then
// read another file. The names are read as the browser shows them (`innerText`), not from the document (`textContent`).
test('two spaces in a row in a file name are shown in the commands and in the line under them', async ({ page }) => {
  const name = 'my  x.fa';
  await program(page, 'blastn');
  await openFiles(page, 'query', [{ name, text: fasta('outfmt0/multi_query.fasta') }]);
  await openFiles(page, 'subject', [{ name, text: fasta('outfmt0/multi_subject.fasta') }]);
  await openParameters(page);
  // A word that starts with a hyphen is drawn as an option's name, and holds its value here.
  await page.getByTestId('param-extra').fill("'-outfmt=6  delim=;  std' -conffile 'my  set.ini'");
  await page.getByTestId('param-conffile-file').setInputFiles({ name: 'my  set.ini', mimeType: 'text/plain', buffer: Buffer.from('[BLAST]\n') });
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  await page.getByTestId('results-view-details').click();
  const shown = (id: string): Promise<string> => page.getByTestId(id).evaluate((element) => (element as HTMLElement).innerText);
  const command = "blastn -query 'my  x.fa' -subject 'my  x_1.fa' '-outfmt=6  delim=;  std' -conffile 'my  set.ini'";
  expect(await shown('run-command-custom')).toBe(`losat ${command}`);
  expect(await shown('run-command-ncbi')).toBe(command);
  const copyFirst = "The query and the subject are two files of one name: copy the subject 'my  x.fa' to 'my  x_1.fa' first.";
  expect(await shown('run-command-inputs')).toBe(copyFirst);
  expect(await shown('run-conffile')).toContain('my  set.ini: my  set.ini,');
  await page.getByTestId('results-view-outputs').click();
  expect(await shown('result-command')).toContain("-query 'my  x.fa' -subject 'my  x_1.fa'");
  expect(await shown('result-command-inputs')).toBe(copyFirst);
});

/** What a paste gives after the page's selection was copied. */
async function pasted(page: Page): Promise<string> {
  await page.keyboard.press('ControlOrMeta+c');
  await page.evaluate(() => {
    const box = document.createElement('textarea');
    box.id = 'pasted';
    document.body.append(box);
    box.focus();
  });
  await page.keyboard.press('ControlOrMeta+v');
  const box = page.locator('#pasted');
  await expect(box).not.toHaveValue('');
  const text = await box.inputValue();
  await box.evaluate((element) => element.remove());
  return text;
}
/** The same after the text from the start of `first` to the end of `last` was selected. */
async function copied(page: Page, first: string, last = first): Promise<string> {
  await page.evaluate(
    ([first, last]) => {
      const end = document.querySelector(last!)!;
      document.getSelection()!.setBaseAndExtent(document.querySelector(first!)!, 0, end, end.childNodes.length);
    },
    [first, last],
  );
  return pasted(page);
}
const nbsp = '\u00a0';

// The browsers copy a no-break space of a page as a plain space: the command copied would read another file (copy-command.ts).
test('a command with no-break spaces in a file name and in the delimiter is copied with them', async ({ page }) => {
  await program(page, 'blastn');
  await openFiles(page, 'query', [{ name: `my${nbsp}x.fa`, text: fasta('outfmt0/multi_query.fasta') }]);
  await openFiles(page, 'subject', [{ name: 'my s.fa', text: fasta('outfmt0/multi_subject.fasta') }]);
  await openParameters(page);
  await page.getByTestId('param-extra').fill(`'-outfmt=6 delim=;${nbsp} std'`);
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  await page.getByTestId('results-view-details').click();
  const command = `blastn -query 'my${nbsp}x.fa' -subject 'my s.fa' '-outfmt=6 delim=;${nbsp} std'`;
  const own = '[data-testid="run-command-custom"]';
  const ncbi = 'p:has([data-testid="run-command-ncbi"])';
  expect(await copied(page, own)).toBe(`losat ${command}`);
  // The line of a command with the words before it.
  expect(await copied(page, ncbi)).toBe(`NCBI BLAST+: ${command}`);
  // A triple click on the last command, as a user selects it: in Chromium the selection ends past the hidden Tools.
  await page.getByTestId('run-command-ncbi').click({ clickCount: 3 });
  expect((await pasted(page)).trim()).toBe(`NCBI BLAST+: ${command}`);
  // Part of a command: the file's name.
  await page.locator(own).evaluate((code, name) => {
    const texts = document.createNodeIterator(code, NodeFilter.SHOW_TEXT);
    let text = texts.nextNode() as Text;
    while (!text.data.includes(name)) text = texts.nextNode() as Text;
    const from = text.data.indexOf(name);
    document.getSelection()!.setBaseAndExtent(text, from, text, from + name.length);
  }, `my${nbsp}x.fa`);
  expect(await pasted(page)).toBe(`my${nbsp}x.fa`);
  // Two commands are the browser's own copy, with plain spaces.
  expect(await copied(page, own, ncbi)).toContain(command.replaceAll(nbsp, ' '));
});

// The size has a no-break space on the page for the line's break.
test("a file's name with a no-break space is copied with it, and its size beside it with a plain one", async ({ page }) => {
  await program(page, 'psiblast');
  await page.getByTestId('query-source-msa').check();
  await page.getByTestId('query-file-input').setInputFiles({
    name: `my${nbsp}seed.aln`,
    mimeType: 'text/plain',
    buffer: readFileSync(join(REPOSITORY, 'LOSAT/tests/fixtures/msa/ps6_b_db_0.aln')),
  });
  await page.getByTestId('query-msa-master-idx').fill('1');
  await paste(page, 'subject', '>s1\nTMAGRVELVTGPMFAGKSTYLKNIYQQENGGNKHCLFVKHSLETRYGCGTGTIVTHAGEV\n');
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  await page.getByTestId('results-view-details').click();
  const file = page.getByTestId('run-query-file');
  await expect.poll(() => file.evaluate((element) => element.textContent)).toMatch(/\([\d.,]+\u00a0\S+\)/);
  expect(await copied(page, '[data-testid="run-query-file"]')).toMatch(/^-in_msa 'my\u00a0seed\.aln' \([\d.,]+ \S+\)$/);
});
