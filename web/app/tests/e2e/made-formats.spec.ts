// Outputs made from a run's archive (WUX-3 design §5.3, §5.4, §7): the bytes that the Outputs save for a format made by
// blast_formatter are those of the two-step command that its Command: line shows, run by the native CLI of the same build
// (LOSAT_WEB_NATIVE). Every search writes its archive (the adapter's stream 13, ABI v2 version 19; line WUX's WUX-3 step W1):
// the Outputs make the other formats from it, for a run whose own -outfmt is 11 and for a default run alike.
import { spawnSync } from 'node:child_process';
import { copyFileSync, mkdirSync, mkdtempSync, readdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { expect, type Download, type Page } from '@playwright/test';
import { test } from './support/test';
import { BUILD_HAS_ENGINE } from './support/browser';
import { REPOSITORY } from './support/harness-server';
import { NATIVE, NO_NATIVE_REASON } from './support/native';
import { checked, chooseRun, inputNames, madeName, openParameters, openSearch, openToolTab, paste, program, submit, waitStatus } from './support/search';
import { resultsFiles, storedZipEntries } from './support/zip';
import { parseShellWords } from './walk/model';

test.setTimeout(300_000);

test.beforeEach(async ({ page }) => {
  test.skip(!BUILD_HAS_ENGINE, 'the engine makes the formats (engine build)');
  test.skip(NATIVE === undefined, NO_NATIVE_REASON);
  await openSearch(page);
});

/** The records of a FASTA file of LOSAT/tests/fasta: definition line and residues on one line. */
function records(name: string): Array<{ readonly defline: string; readonly residues: string }> {
  const text = readFileSync(join(REPOSITORY, 'LOSAT/tests/fasta', name), 'utf8');
  return text
    .split(/^>/m)
    .filter((record) => record !== '')
    .map((record) => {
      const [defline, ...lines] = record.split('\n');
      return { defline: defline!, residues: lines.join('').replace(/\s/g, '') };
    });
}
const fasta = (list: ReadonlyArray<{ readonly defline: string; readonly residues: string }>): string =>
  list.map((record) => `>${record.defline}\n${record.residues}\n`).join('');

const GENOME = records('LC738868.fasta')[0]!.residues;
/** One HSP of 500 letters: the query's last third is the subject's start. */
const NUCLEOTIDE = { query: `>q1\n${GENOME.slice(0, 1500)}\n`, subject: `>s1\n${GENOME.slice(1000, 4000)}\n` };
/** Three proteins against thirty (15 HSPs). */
const PROTEIN = { query: fasta(records('ChdeNMV.faa').slice(0, 3)), subject: fasta(records('HtNMV.faa').slice(0, 30)) };
/** A nucleotide query against the proteins that it codes for (3 HSPs). */
const TRANSLATED = { query: `>qx\n${records('AvCLPV.fasta')[0]!.residues.slice(0, 3000)}\n`, subject: fasta(records('AvCLPV.faa').slice(0, 5)) };

/** A search's inputs: a pasted query, and a pasted subject or none (a database, `-db`). */
interface Inputs {
  readonly query: string;
  readonly subject?: string;
}

/** The formats of each program (the engine's *describe* of it, `outfmts`; the describe snapshot, as results.spec.ts reads it). */
const OUTFMTS = Object.fromEntries(
  Object.entries(JSON.parse(readFileSync(join(REPOSITORY, 'web/app/src/infra/fake/describe.json'), 'utf8')) as Record<string, { outfmts: number[] }>).map(
    ([id, { outfmts }]) => [id, outfmts.map(String)],
  ),
) as Record<string, string[]>;

/** Runs search `run` of `programName` with `-outfmt <own>` (none: a default run) and form fields `fields`, and opens its Outputs. */
async function searchRun(
  page: Page,
  run: number,
  programName: string,
  inputs: Inputs & { readonly subject: string },
  own?: string,
  fields: Readonly<Record<string, string>> = {},
): Promise<void> {
  await program(page, programName);
  await paste(page, 'query', inputs.query);
  await paste(page, 'subject', inputs.subject);
  await openParameters(page);
  // A form field's option is set in its field (Additional options refuses it: "-num_alignments is set in the form").
  for (const [name, value] of Object.entries(fields)) await page.getByTestId(`param-${name}`).fill(value);
  await page.getByTestId('param-extra').fill(own === undefined ? '' : `-outfmt ${own}`);
  await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', 'ok');
  await submit(page);
  await openOutputs(page, run, own);
}

/** Waits for search `run` and opens its Outputs: the run's own -outfmt value is chosen first, else its outfmt 0. */
async function openOutputs(page: Page, run: number, own: string | undefined): Promise<void> {
  await waitStatus(page, run, 'completed');
  await chooseRun(page, run);
  await page.getByTestId('results-view-outputs').click();
  await expect(page.getByTestId('output-format')).toHaveValue(own === undefined ? '0' : 'own');
}

/** Runs search `run` of `programName` with `-outfmt 11` and form fields `fields`, and opens its Outputs. */
const archiveRun = (
  page: Page,
  run: number,
  programName: string,
  inputs: Inputs & { readonly subject: string },
  fields: Readonly<Record<string, string>> = {},
): Promise<void> => searchRun(page, run, programName, inputs, '11', fields);

/** The file that `click` downloads: its bytes and the name that the page gives it. */
async function download(page: Page, click: () => Promise<void>): Promise<{ readonly bytes: Buffer; readonly name: string }> {
  const [file]: [Download, void] = await Promise.all([page.waitForEvent('download', { timeout: 120_000 }), click()]);
  return { bytes: readFileSync((await file.path())!), name: file.suggestedFilename() };
}

/** The bytes of the file that `click` downloads. */
const downloaded = async (page: Page, click: () => Promise<void>): Promise<Buffer> => (await download(page, click)).bytes;

/** The steps of the Command: line shown (`A && B`), each as its words. */
async function commandSteps(page: Page): Promise<string[][]> {
  const text = ((await page.getByTestId('result-command').textContent()) ?? '').trim();
  return text.split(' && ').map((step) => parseShellWords(step));
}

/** The words of a step from `losat` on (without the `BLASTDB=` before it). */
const fromLosat = (words: readonly string[]): readonly string[] => words.slice(words.indexOf('losat'));

/**
 * Runs `steps` (the Command: line's words) with the native CLI in a new folder that holds the run's inputs under the names
 * that its first step gives them (and the files that `setUp` puts there: a database), as a shell runs `A && B` there,
 * and gives the standard output of the last step and the folder, where the files that the steps wrote are.
 */
function nativeSteps(
  steps: readonly (readonly string[])[],
  inputs: Inputs,
  setUp: (directory: string) => void = () => {},
): { readonly stdout: Buffer; readonly directory: string } {
  mkdirSync(test.info().outputPath(), { recursive: true });
  const directory = mkdtempSync(join(test.info().outputPath(), 'native-'));
  const names = inputNames(fromLosat(steps[0]!).join(' '));
  writeFileSync(join(directory, names.query), inputs.query);
  if (inputs.subject !== undefined) writeFileSync(join(directory, names.subject), inputs.subject);
  setUp(directory);
  let stdout = Buffer.alloc(0);
  for (const words of steps) {
    const at = words.indexOf('losat');
    expect(at, `the step names losat: ${words.join(' ')}`).toBeGreaterThanOrEqual(0);
    const env = Object.fromEntries(words.slice(0, at).map((word) => [word.slice(0, word.indexOf('=')), word.slice(word.indexOf('=') + 1)]));
    const cli = spawnSync(NATIVE!, words.slice(at + 1), { cwd: directory, env: { ...process.env, ...env }, maxBuffer: 1 << 28 });
    if (cli.error) throw cli.error;
    expect(cli.status, `${words.join(' ')}: ${cli.stderr.toString()}`).toBe(0);
    stdout = cli.stdout;
  }
  return { stdout, directory };
}

/**
 * SAM (`-outfmt 17`) without its `@PG` line's `CL:` tag (NCBI's `CL:`, before `PN:`): the command line writes the process's
 * own command line there, the Web `losat blast_formatter` and the run's words (#2014; the test of `CL:` below).
 */
function withoutSamCommandLine(bytes: Buffer): Buffer {
  return Buffer.from(bytes.toString('latin1').replace(/^(@PG\t[^\n]*?)\tCL:[^\n]*?(\tPN:)/m, '$1$2'), 'latin1');
}

/** The archive's name in a made format's command: the run's prefix and `.outfmt11.asn` (`archiveFileName`). */
const archiveName = (run: number, programName: string): RegExp =>
  new RegExp(`^${madeName(run, programName, 'query').replace(String.raw`\.query\.fa`, String.raw`\.outfmt11\.asn`)}$`);

/**
 * Chooses -outfmt `value`, checks its two-step Command: line (each step with the run's `BLASTDB=`, `env`, where it has one),
 * makes it with Download, and gives the saved bytes and file name, and the native CLI's standard output and folder.
 */
async function made(
  page: Page,
  run: number,
  programName: string,
  inputs: Inputs,
  choose: () => Promise<unknown>,
  outfmt: string,
  { env = [], setUp }: { readonly env?: readonly string[]; readonly setUp?: (directory: string) => void } = {},
): Promise<{ readonly web: Buffer; readonly file: string; readonly cli: Buffer; readonly directory: string; readonly steps: string[][] }> {
  await choose();
  // The command of a format not made yet: the run's archive under its name, then blast_formatter (WUX-3 design §5.4).
  const steps = await commandSteps(page);
  expect(steps, 'two steps').toHaveLength(2);
  const name = steps[0]![steps[0]!.length - 1]!;
  expect(name).toMatch(archiveName(run, programName));
  expect(steps[0]!.slice(0, env.length + 2)).toEqual([...env, 'losat', programName]);
  expect(steps[0]!.slice(-4)).toEqual(['-outfmt', '11', '-out', name]);
  expect(steps[1]!.slice(0, env.length + 4)).toEqual([...env, 'losat', 'blast_formatter', '-archive', name]);
  expect(steps[1]![steps[1]!.indexOf('-outfmt') + 1]).toBe(outfmt);
  const web = await download(page, () => page.getByTestId('export-output').click());
  await expect(page.getByTestId('format-progress')).toHaveCount(0);
  // Made: the same command, and a second Download saves the same bytes at once (nothing is made again).
  expect(await commandSteps(page)).toEqual(steps);
  const again = await downloaded(page, () => page.getByTestId('export-output').click());
  await expect(page.getByTestId('format-progress')).toHaveCount(0);
  expect(again.equals(web.bytes), 'the second Download').toBe(true);
  const cli = nativeSteps(steps, inputs, setUp);
  return { web: web.bytes, file: web.name, cli: cli.stdout, directory: cli.directory, steps };
}

test('blastn: made 5, 6 with a delimiter and columns, and 17 SQ are the bytes of their Command: line on the CLI', async ({ page }) => {
  await archiveRun(page, 1, 'blastn', NUCLEOTIDE);
  const format = page.getByTestId('output-format');

  const xml = await made(page, 1, 'blastn', NUCLEOTIDE, () => format.selectOption('5'), '5');
  expect(xml.web.equals(xml.cli), 'blastn outfmt 5').toBe(true);
  await expect(page.getByTestId('result-output')).toHaveAttribute('data-shown', '1:5');

  const delimited = await made(
    page,
    1,
    'blastn',
    NUCLEOTIDE,
    async () => {
      await format.selectOption('6');
      await page.getByTestId('column-add').selectOption('qcovs');
      await page.getByTestId('output-delimiter').fill(',');
      await page.getByTestId('output-delimiter').press('Tab');
    },
    // No column chosen is the engine's keyword std (line WUX's D-W1b-3), and qcovs is added after it.
    '6 delim=, std qcovs',
  );
  expect(delimited.web.equals(delimited.cli), 'blastn outfmt 6 delim=, std qcovs').toBe(true);
  expect(delimited.web.toString('utf8').split('\n')[0]!.split(',')).toHaveLength(13);

  const sam = await made(
    page,
    1,
    'blastn',
    NUCLEOTIDE,
    async () => {
      await format.selectOption('17');
      await page.getByTestId('output-tag-SQ').check();
    },
    '17 SQ',
  );
  expect(withoutSamCommandLine(sam.web).equals(withoutSamCommandLine(sam.cli)), 'blastn outfmt 17 SQ without CL:').toBe(true);
  expect(sam.web.toString('utf8')).toMatch(/^@SQ\t/m);

  // The stored archive is unchanged: still the run's own output, under its name.
  await format.selectOption('own');
  await expect(page.getByTestId('result-output')).toContainText('Blast4-archive');
});

// The engine's blast_formatter writes `CL:losat blast_formatter <words> ` in the Web's SAM (PR-1, #2014, E2), each word
// followed by one space: those of the Command: line's blast_formatter step.
test('blastn: a made 17 carries CL:losat blast_formatter and the Command: line\'s words', async ({ page }) => {
  await archiveRun(page, 1, 'blastn', NUCLEOTIDE);
  const sam = await made(page, 1, 'blastn', NUCLEOTIDE, () => page.getByTestId('output-format').selectOption('17'), '17');
  const words = sam.steps[1]!.slice(sam.steps[1]!.indexOf('blast_formatter') + 1);
  const line = sam.web.toString('latin1').split('\n').find((text) => text.startsWith('@PG\t'));
  expect(line).toContain(`\tCL:losat blast_formatter ${words.map((word) => `${word} `).join('')}\t`);
});

// A default run keeps its archive (the adapter's stream 13 for every search, line WUX's WUX-3 step W1): it offers every
// format of its program (the engine's describe, `outfmts`), its made 5 is the bytes of its two-step Command: line on the
// CLI (line WUX's D-33-1, the acceptance of W1), and its 11 is that archive, served as stored: the bytes of the first step,
// which Format Archive lists under its name.
test('blastn: a default run offers every format of the program, its made 5 is the bytes of its Command: line on the CLI, and its 11 is the stored archive', async ({
  page,
}) => {
  await searchRun(page, 1, 'blastn', NUCLEOTIDE);
  const format = page.getByTestId('output-format');
  const values = await format.locator('option').evaluateAll((list) => list.map((option) => (option as HTMLOptionElement).value));
  expect(values).toEqual(OUTFMTS['blastn']);
  await expect(page.getByTestId('outputs-archive-lost')).toHaveCount(0);

  const xml = await made(page, 1, 'blastn', NUCLEOTIDE, () => format.selectOption('5'), '5');
  expect(xml.web.equals(xml.cli), 'blastn default run, outfmt 5').toBe(true);
  await expect(page.getByTestId('result-output')).toHaveAttribute('data-shown', '1:5');

  // 11: the run's archive as stored, whose one-step command is the first step of a made format without its -out.
  await format.selectOption('11');
  await expect(page.getByTestId('outputs-not-made')).toHaveCount(0);
  await expect(page.getByTestId('result-output')).toContainText('Blast4-archive');
  expect(await commandSteps(page)).toEqual([xml.steps[0]!.slice(0, -2)]);
  const archive = await downloaded(page, () => page.getByTestId('export-output').click());
  const name = xml.steps[0]![xml.steps[0]!.length - 1]!;
  expect(archive.equals(readFileSync(join(xml.directory, name))), 'the stored archive is the bytes of -outfmt 11 on the CLI').toBe(true);
  await expect(page.getByTestId('format-archive-action')).toBeVisible();
  await openToolTab(page, 'blast-formatter');
  await expect(page.getByTestId('bf-session-count')).toHaveText('(1)');
  await page.getByTestId('bf-source-session').check();
  await expect(page.getByTestId('bf-session-select').locator('option')).toHaveText([`Run 1 · blastn (${name})`]);
});

// Made 13 and 14 (line WUX's W5-b): Download saves blast_formatter's files as the one ZIP that the engine gives
// (`results.zip`, ABI v2 §5 row 12) under the format's name (`…outfmt13.zip`, `…outfmt14.zip`). Its entries are named as
// those of the search's own 13 and 14 (runs 1 and 2), and hold the bytes of the files of `blast_formatter -outfmt 13|14
// -out results` on the CLI, which may differ from those that the search writes, as NCBI's do.
test("blastn: a made 13 and 14 are the one ZIP of the files of their Command: line on the CLI, named as the search's own", async ({ page }) => {
  const own: Record<string, string[]> = {};
  for (const [index, outfmt] of ['13', '14'].entries()) {
    const run = index + 1;
    if (run > 1) await page.getByTestId('tab-search').click();
    await searchRun(page, run, 'blastn', NUCLEOTIDE, outfmt);
    const stored = await download(page, () => page.getByTestId('export-output').click());
    expect(stored.name).toMatch(new RegExp(`^losat-run${run}-blastn-.*\\.outfmt${outfmt}\\.zip$`));
    own[outfmt] = storedZipEntries(stored.bytes).map(([entry]) => entry);
  }
  await page.getByTestId('tab-search').click();
  await searchRun(page, 3, 'blastn', NUCLEOTIDE);
  for (const outfmt of ['13', '14']) {
    const files = await made(page, 3, 'blastn', NUCLEOTIDE, () => page.getByTestId('output-format').selectOption(outfmt), outfmt);
    expect(files.steps[1]!.slice(-2)).toEqual(['-out', 'results']);
    expect(files.file).toMatch(new RegExp(`^losat-run3-blastn-.*\\.outfmt${outfmt}\\.zip$`));
    const entries = storedZipEntries(files.web);
    const cli = resultsFiles(files.directory, outfmt);
    expect(entries.map(([entry]) => entry), `outfmt ${outfmt}: the names of the search's own ZIP`).toEqual(own[outfmt]);
    expect(entries.map(([entry]) => entry)).toEqual(cli.map(([entry]) => entry));
    for (const [index, [entry, bytes]] of entries.entries()) expect(bytes.equals(cli[index]![1]), `outfmt ${outfmt}: ${entry}`).toBe(true);
  }
});

/** The protein database of LOSAT/tests/db_search/taxfilter (`tfp`), with its taxonomy (taxonomy4blast.sqlite3, taxdb). */
function proteinDatabase(directory: string): string[] {
  mkdirSync(directory, { recursive: true });
  const taxfilter = join(REPOSITORY, 'LOSAT/tests/db_search/taxfilter');
  const sources = [
    ...readdirSync(taxfilter)
      .filter((name) => name.startsWith('tfp.') || name === 'taxonomy4blast.sqlite3')
      .map((name) => join(taxfilter, name)),
    join(REPOSITORY, 'LOSAT/tests/seqdb/taxdb/good/taxdb.bti'),
    join(REPOSITORY, 'LOSAT/tests/seqdb/taxdb/good/taxdb.btd'),
  ];
  return sources.map((source) => {
    const target = join(directory, source.slice(source.lastIndexOf('/') + 1));
    copyFileSync(source, target);
    return target;
  });
}

// A made format of a -db run (line WUX's W5-c): blast_formatter reads the database and its taxonomy as the search did,
// with the run's BLASTDB. Chromium picks the database's folder, whose taxonomy files the command finds along
// `BLASTDB=protdb`; the other browsers pick its files, found in the current directory (as database-ui.spec.ts does).
test("blastp -db: a made 1, and a made 6 with sscinames, are the bytes of their Command: line on the CLI with the run's BLASTDB", async ({
  page,
  browserName,
}) => {
  const folderPick = browserName === 'chromium';
  const protdb = test.info().outputPath('protdb');
  const files = proteinDatabase(protdb);
  const query = readFileSync(join(REPOSITORY, 'LOSAT/tests/db_search/taxfilter/q.faa'), 'utf8');
  await program(page, 'blastp');
  await paste(page, 'query', query);
  await page.getByTestId('subject-source-database').check();
  if (folderPick) await page.getByTestId('subject-db-folder-input').setInputFiles(protdb);
  else await page.getByTestId('subject-db-files-input').setInputFiles(files);
  await expect(page.getByTestId('subject-db-selected')).toContainText(folderPick ? 'protdb/tfp' : 'tfp');
  await submit(page);
  await openOutputs(page, 1, undefined);

  const env = folderPick ? ['BLASTDB=protdb'] : [];
  // The CLI's folder holds the database as the page picked it: the folder `protdb`, or its files.
  const setUp = (directory: string) => void proteinDatabase(folderPick ? join(directory, 'protdb') : directory);
  const format = page.getByTestId('output-format');
  const pairwise = await made(page, 1, 'blastp', { query }, () => format.selectOption('1'), '1', { env, setUp });
  expect(pairwise.steps[0]).toContain(folderPick ? 'protdb/tfp' : 'tfp');
  expect(pairwise.web.equals(pairwise.cli), 'blastp -db outfmt 1').toBe(true);

  const names = await made(
    page,
    1,
    'blastp',
    { query },
    async () => {
      await format.selectOption('6');
      await page.getByTestId('column-add').selectOption('sscinames');
    },
    '6 std sscinames',
    { env, setUp },
  );
  expect(names.web.equals(names.cli), 'blastp -db outfmt 6 std sscinames').toBe(true);
  // The taxonomy names of taxdb: found by blast_formatter, as by the search.
  expect(names.web.toString('utf8')).toContain('Homo sapiens');
});

// Format Archive's archive of a -db search of this session (line WPUB-COLTITLE, F1): its blast_formatter reads the
// database that the search read, under the same names and with the search's BLASTDB, as a made format does, and its
// Command: line shows that BLASTDB. Before, it had only the archive: blast_formatter found no database and failed.
test("blastp -db: Format Archive's 0 and 6 with sseq and sscinames of the search's archive are the bytes of its Command: line on the CLI", async ({
  page,
  browserName,
}) => {
  const folderPick = browserName === 'chromium';
  const protdb = test.info().outputPath('protdb');
  const files = proteinDatabase(protdb);
  const query = readFileSync(join(REPOSITORY, 'LOSAT/tests/db_search/taxfilter/q.faa'), 'utf8');
  await program(page, 'blastp');
  await paste(page, 'query', query);
  await page.getByTestId('subject-source-database').check();
  if (folderPick) await page.getByTestId('subject-db-folder-input').setInputFiles(protdb);
  else await page.getByTestId('subject-db-files-input').setInputFiles(files);
  await expect(page.getByTestId('subject-db-selected')).toContainText(folderPick ? 'protdb/tfp' : 'tfp');
  await submit(page);
  await openOutputs(page, 1, undefined);
  const env = folderPick ? ['BLASTDB=protdb'] : [];
  const setUp = (directory: string) => void proteinDatabase(folderPick ? join(directory, 'protdb') : directory);
  // The search's command that writes its archive: the first step of a made format's Command: line.
  const pairwise = await made(page, 1, 'blastp', { query }, () => page.getByTestId('output-format').selectOption('1'), '1', { env, setUp });
  const archiveStep = pairwise.steps[0]!;
  const archive = archiveStep[archiveStep.length - 1]!;

  for (const [run, outfmt] of [[2, '0'], [3, '6 std sseq sscinames']] as const) {
    await openToolTab(page, 'blast-formatter');
    await page.getByTestId('bf-source-session').check();
    await expect(page.getByTestId('bf-session-select')).toHaveValue(/.+/);
    if (outfmt === '0') await page.getByTestId('bf-outfmt-select').selectOption('0');
    else {
      await page.getByTestId('bf-outfmt-select').selectOption('other');
      await page.getByTestId('bf-outfmt-custom').fill(outfmt);
    }
    await checked(page, 'bf-panel', 'ok');
    await page.getByTestId('bf-run-losat').click();
    const option = page.getByTestId(`run-${run}-option`);
    await expect(option).toHaveAttribute('data-status', /^(completed|cancelled|failed)$/, { timeout: 120_000 });
    await expect(page.getByTestId('tool-run-view')).toHaveAttribute('data-run', String(run));
    if ((await option.getAttribute('data-status')) !== 'completed') {
      await page.getByTestId('tool-tab-stderr').click();
      throw new Error(`Format Archive run ${run} (-outfmt ${outfmt}): ${await page.getByTestId('tool-run-view').innerText()}`);
    }
    const steps = await commandSteps(page);
    expect(steps, 'one step').toHaveLength(1);
    expect(steps[0]!.slice(0, env.length + 4)).toEqual([...env, 'losat', 'blast_formatter', '-archive', archive]);
    const web = await downloaded(page, () => page.getByTestId('tool-output-download').click());
    const cli = nativeSteps([archiveStep, steps[0]!], { query }, setUp).stdout;
    expect(web.equals(cli), `Format Archive of the -db search, outfmt ${outfmt}`).toBe(true);
    // The subjects' residues and the taxonomy names of taxdb: read from the database, as by the search.
    if (outfmt !== '0') expect(web.toString('utf8')).toContain('Homo sapiens');
  }
  // Run details lists, beside its archive, the files given to the search, by where they come from: none of them is said to
  // be read, as blastp -db never opens some (the FASTA and the taxid map that made the database; review F1 round 1, F-2).
  await page.getByTestId('results-view-details').click();
  await expect(page.getByTestId('tool-details-files')).toContainText(`${archive} `);
  await expect(page.getByTestId('tool-details-files')).toContainText('given to run 1');
  await expect(page.getByTestId('tool-details-files')).not.toContainText('read by');
});

test('blastp: a made 1 of a -num_alignments 3 run is the bytes of its Command: line on the CLI', async ({ page }) => {
  await archiveRun(page, 1, 'blastp', PROTEIN, { num_alignments: '3' });
  const pairwise = await made(page, 1, 'blastp', PROTEIN, () => page.getByTestId('output-format').selectOption('1'), '1');
  expect(pairwise.steps[0]).toContain('-num_alignments');
  expect(pairwise.web.equals(pairwise.cli), 'blastp -num_alignments 3 outfmt 1').toBe(true);
});

test('psiblast and blastx: a made 5 and 1, and Format Archive\'s 0 of a blastx search, are the bytes of their command on the CLI', async ({ page }) => {
  await archiveRun(page, 1, 'psiblast', PROTEIN);
  const xml = await made(page, 1, 'psiblast', PROTEIN, () => page.getByTestId('output-format').selectOption('5'), '5');
  expect(xml.web.equals(xml.cli), 'psiblast outfmt 5').toBe(true);

  await page.getByTestId('tab-search').click();
  await archiveRun(page, 2, 'blastx', TRANSLATED);
  // 0, 6 and 7 are kept by every run (`storedOutputOf`), so the Outputs make 1 and 5 of blastx; its 0 from the archive
  // (PR #1852) is Format Archive's, below.
  const queryAnchored = await made(page, 2, 'blastx', TRANSLATED, () => page.getByTestId('output-format').selectOption('1'), '1');
  expect(queryAnchored.web.equals(queryAnchored.cli), 'blastx outfmt 1').toBe(true);
  const blastxXml = await made(page, 2, 'blastx', TRANSLATED, () => page.getByTestId('output-format').selectOption('5'), '5');
  expect(blastxXml.web.equals(blastxXml.cli), 'blastx outfmt 5').toBe(true);

  // Format Archive lists both searches under their archive's name (`archiveFileName`), the latest first or last as it lists runs.
  await openToolTab(page, 'blast-formatter');
  await expect(page.getByTestId('bf-session-count')).toHaveText('(2)');
  await page.getByTestId('bf-source-session').check();
  const names = (await page.getByTestId('bf-session-select').locator('option').allTextContents()).map((text) => text.trim()).sort();
  const name = (run: number, programName: string) => archiveName(run, programName).source.slice(1, -1);
  expect(names).toHaveLength(2);
  expect(names[0]).toMatch(new RegExp(`^Run 1 · psiblast \\((${name(1, 'psiblast')})\\)$`));
  expect(names[1]).toMatch(new RegExp(`^Run 2 · blastx \\((${name(2, 'blastx')})\\)$`));

  // The blastx search's archive in -outfmt 0: the bytes of the search's -outfmt 11 step and blast_formatter on the CLI.
  await page.getByTestId('bf-session-select').selectOption({ label: names[1]! });
  await page.getByTestId('bf-outfmt-select').selectOption('0');
  await page.getByTestId('bf-run-losat').click();
  await waitStatus(page, 3, 'completed');
  await expect(page.getByTestId('tool-run-view')).toHaveAttribute('data-run', '3');
  const web = await downloaded(page, () => page.getByTestId('tool-output-download').click());
  const archive = blastxXml.steps[0]![blastxXml.steps[0]!.length - 1]!;
  const cli = nativeSteps([blastxXml.steps[0]!, ['losat', 'blast_formatter', '-archive', archive, '-outfmt', '0']], TRANSLATED).stdout;
  expect(web.equals(cli), 'blastx archive in Format Archive, outfmt 0').toBe(true);
});
