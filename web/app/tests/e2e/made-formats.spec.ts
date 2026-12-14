// Outputs made from a run's archive (WUX-3 design §5.3, §5.4, §7): the bytes that the Outputs save for a format made by
// blast_formatter are those of the two-step command that its Command: line shows, run by the native CLI of the same build
// (LOSAT_WEB_NATIVE). On this branch a search writes its archive only where its own -outfmt is 11 (the adapter writes stream
// 13 for every search in step W1), so these runs ask for -outfmt 11 and the Outputs make the other formats from it.
import { spawnSync } from 'node:child_process';
import { mkdirSync, mkdtempSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { expect, type Download, type Page } from '@playwright/test';
import { test } from './support/test';
import { BUILD_HAS_ENGINE } from './support/browser';
import { REPOSITORY } from './support/harness-server';
import { NATIVE, NO_NATIVE_REASON } from './support/native';
import { chooseRun, inputNames, madeName, openParameters, openSearch, openToolTab, paste, program, submit, waitStatus } from './support/search';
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

/** Runs search `run` of `programName` with `-outfmt 11` and `extra`, and opens its Outputs. */
async function archiveRun(
  page: Page,
  run: number,
  programName: string,
  inputs: { readonly query: string; readonly subject: string },
  fields: Readonly<Record<string, string>> = {},
): Promise<void> {
  await program(page, programName);
  await paste(page, 'query', inputs.query);
  await paste(page, 'subject', inputs.subject);
  await openParameters(page);
  // A form field's option is set in its field (Additional options refuses it: "-num_alignments is set in the form").
  for (const [name, value] of Object.entries(fields)) await page.getByTestId(`param-${name}`).fill(value);
  await page.getByTestId('param-extra').fill('-outfmt 11');
  await expect(page.getByTestId('argv-validation')).toHaveAttribute('data-state', 'ok');
  await submit(page);
  await waitStatus(page, run, 'completed');
  await chooseRun(page, run);
  await page.getByTestId('results-view-outputs').click();
  // The run's own value (11) is chosen first.
  await expect(page.getByTestId('output-format')).toHaveValue('own');
}

/** The bytes of the file that `click` downloads. */
async function downloaded(page: Page, click: () => Promise<void>): Promise<Buffer> {
  const [download]: [Download, void] = await Promise.all([page.waitForEvent('download', { timeout: 120_000 }), click()]);
  return readFileSync((await download.path())!);
}

/** The steps of the Command: line shown (`A && B`), each as its words. */
async function commandSteps(page: Page): Promise<string[][]> {
  const text = ((await page.getByTestId('result-command').textContent()) ?? '').trim();
  return text.split(' && ').map((step) => parseShellWords(step));
}

/**
 * Runs `steps` (the Command: line's words) with the native CLI in a new folder that holds the run's inputs under the names
 * that its first step gives them, as a shell runs `A && B` there, and gives the standard output of the last step.
 */
function nativeSteps(steps: readonly (readonly string[])[], inputs: { readonly query: string; readonly subject: string }): Buffer {
  mkdirSync(test.info().outputPath(), { recursive: true });
  const directory = mkdtempSync(join(test.info().outputPath(), 'native-'));
  const names = inputNames(steps[0]!.join(' '));
  writeFileSync(join(directory, names.query), inputs.query);
  writeFileSync(join(directory, names.subject), inputs.subject);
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
  return stdout;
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

/** Chooses -outfmt `value`, checks its two-step Command: line, makes it with Download, and gives the saved bytes and the native CLI's. */
async function made(
  page: Page,
  run: number,
  programName: string,
  inputs: { readonly query: string; readonly subject: string },
  choose: () => Promise<unknown>,
  outfmt: string,
): Promise<{ readonly web: Buffer; readonly cli: Buffer; readonly steps: string[][] }> {
  await choose();
  // The command of a format not made yet: the run's archive under its name, then blast_formatter (WUX-3 design §5.4).
  const steps = await commandSteps(page);
  expect(steps, 'two steps').toHaveLength(2);
  const name = steps[0]![steps[0]!.length - 1]!;
  expect(name).toMatch(archiveName(run, programName));
  expect(steps[0]!.slice(0, 2)).toEqual(['losat', programName]);
  expect(steps[0]!.slice(-4)).toEqual(['-outfmt', '11', '-out', name]);
  expect(steps[1]!.slice(0, 4)).toEqual(['losat', 'blast_formatter', '-archive', name]);
  expect(steps[1]![steps[1]!.indexOf('-outfmt') + 1]).toBe(outfmt);
  const web = await downloaded(page, () => page.getByTestId('export-output').click());
  await expect(page.getByTestId('format-progress')).toHaveCount(0);
  // Made: the same command, and a second Download saves the same bytes at once (nothing is made again).
  expect(await commandSteps(page)).toEqual(steps);
  const again = await downloaded(page, () => page.getByTestId('export-output').click());
  await expect(page.getByTestId('format-progress')).toHaveCount(0);
  expect(again.equals(web), 'the second Download').toBe(true);
  return { web, cli: nativeSteps(steps, inputs), steps };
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
    // std is blast_formatter's (its -outfmt help: `std = 'qaccver saccver pident ...'`), with qcovs added.
    '6 delim=, qaccver saccver pident length mismatch gapopen qstart qend sstart send evalue bitscore qcovs',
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

// Line WUX's D-33-1 (2026-12-09): on this branch the engine writes no archive (stream 13) for a run without -outfmt 11
// (the adapter writes it in step W1; ENGINE_WRITES_ARCHIVE of support/browser.ts), so a default run offers only the
// outputs that it stored: no format made from an archive, no "Format archive…", no word of a lost archive, and Format
// Archive lists none of it. W1 turns this test into a default run's made 5 == the two-step CLI (PLAN §4 W1).
test('blastn: a default run whose engine wrote no archive offers only its stored formats, and Format Archive lists none', async ({ page }) => {
  await program(page, 'blastn');
  await paste(page, 'query', NUCLEOTIDE.query);
  await paste(page, 'subject', NUCLEOTIDE.subject);
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await chooseRun(page, 1);
  await page.getByTestId('results-view-outputs').click();
  const values = await page.getByTestId('output-format').locator('option').evaluateAll((list) => list.map((option) => (option as HTMLOptionElement).value));
  expect(values).toEqual(['0', '6', '7']);
  await expect(page.getByTestId('outputs-not-made')).toHaveCount(0);
  await expect(page.getByTestId('outputs-archive-lost')).toHaveCount(0);
  await expect(page.getByTestId('format-archive-action')).toHaveCount(0);
  await openToolTab(page, 'blast-formatter');
  await expect(page.getByTestId('bf-session-count')).toHaveText('(0)');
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
  const cli = nativeSteps([blastxXml.steps[0]!, ['losat', 'blast_formatter', '-archive', archive, '-outfmt', '0']], TRANSLATED);
  expect(web.equals(cli), 'blastx archive in Format Archive, outfmt 0').toBe(true);
});
