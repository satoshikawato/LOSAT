// LOSAT Web PSIBLAST & TBLASTN -in_pssm UI, PSSM download, and responsive viewport E2E tests (PSW1).
import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import { expect } from '@playwright/test';
import { axeViolations } from './support/axe';
import { BUILD_HAS_ENGINE } from './support/browser';
import { REPOSITORY } from './support/harness-server';
import { openParameters, openSearch, paste, pickRun, program, showDotPlot, submit, waitStatus } from './support/search';
import { test } from './support/test';

const MSA_FIXTURE = 'LOSAT/tests/fixtures/msa/ps6_b_db_0.aln';
const PSSM_FIXTURE = 'LOSAT/tests/fixtures/pssm/q1b_gi.asn';
const TBLASTN_SUBJECT_FIXTURE = 'LOSAT/tests/fasta/psiblast/q1b_gi_nt.fna';
const PSIBLAST_QUERY_FIXTURE = 'LOSAT/tests/fasta/psiblast/q1b_gi.faa';
const PSIBLAST_SUBJ_IDS_FIXTURE = 'LOSAT/tests/fasta/psiblast/q1_subj_ids.faa';
// PHI-BLAST: the P-loop pattern occurs twice in the query (positions 20 and 209), and each occurrence has its result.
const PHI_QUERY_FIXTURE = 'LOSAT/tests/fasta/psiblast/tk.faa';
const PHI_SUBJECT_FIXTURE = 'LOSAT/tests/fasta/psiblast/ps5_subj_two.faa';
// BDT63550.1 alone: at -evalue 0.1 it has an alignment at occurrence 1 only, and occurrence 2's table is empty.
const PHI_SUBJECT_ONE_FIXTURE = 'LOSAT/tests/fasta/psiblast/ps5_subj_one.faa';
const PHI_PATTERN_FIXTURE = 'LOSAT/tests/fixtures/phi/ploop.pat';

const PSIBLAST_SUBJECT_FASTA = [
  '>s1',
  'TMAGRVELVTGPMFAGKSTYLKNIYQQENGGNKHCLFVKHSLETRYGCGTGTIVTHAGEV',
  '>s2',
  'TNIGKIHLVIGPMFAGKSSTIIKIYQKKIKMQKRCVFIKHVKDNRYGCELTETVTHSGQT',
  '',
].join('\n');

async function attachQueryFile(page: import('@playwright/test').Page, name: string, fixturePath: string): Promise<void> {
  await page.getByTestId('query-file-input').setInputFiles({
    name,
    mimeType: 'text/plain',
    buffer: readFileSync(join(REPOSITORY, fixturePath)),
  });
  await expect(page.getByTestId('query-file-name')).toContainText(name);
}

/** Gives the PHI pattern file beside Task Selection's box (checked). */
async function choosePhiPattern(page: import('@playwright/test').Page): Promise<void> {
  await page.getByTestId('param-phi_pattern-file').setInputFiles({
    name: 'ploop.pat',
    mimeType: 'text/plain',
    buffer: readFileSync(join(REPOSITORY, PHI_PATTERN_FIXTURE)),
  });
  await expect(page.getByTestId('param-phi_pattern-name')).toContainText('PHI pattern file: ploop.pat');
}

async function setNumIterations(page: import('@playwright/test').Page, count: number): Promise<void> {
  await openParameters(page);
  await page.getByTestId('param-num_iterations').fill(String(count));
}

test.describe('PSIBLAST and TBLASTN -in_pssm UI', () => {
  test('selects PSI-BLAST under BLASTP Algorithm radios, configures MSA query + iterations + PSSM outputs, runs, and offers PSSM downloads', async ({ page }) => {
    await openSearch(page);

    // Top-level mode tabs stay at NCBI's 5 tabs (no 6th PSIBLAST tab).
    await expect(page.locator('[data-testid="program-tabs"] label')).toHaveCount(5);
    await expect(page.getByTestId('program-psiblast')).toHaveCount(0);

    await program(page, 'psiblast');
    await expect(page.getByTestId('program-blastp')).toBeChecked();
    await expect(page.getByTestId('param-task-psiblast')).toBeChecked();

    // Query source radiogroup offers FASTA, MSA (-in_msa), and PSSM (-in_pssm)
    await expect(page.getByTestId('query-source')).toBeVisible();
    await page.getByTestId('query-source-msa').check();
    await expect(page.getByTestId('query-file-picker')).toBeVisible();
    await expect(page.getByTestId('query-file-block')).toContainText('Multiple sequence alignment');
    await expect(page.getByTestId('query-file-block')).not.toContainText('Multiple sequence alignment (FASTA)');

    await attachQueryFile(page, 'seed.aln', MSA_FIXTURE);
    await page.getByTestId('query-msa-master-idx').fill('1');

    await paste(page, 'subject', PSIBLAST_SUBJECT_FASTA);

    await setNumIterations(page, 2);
    await page.getByTestId('param-out_pssm').fill('out.asn');
    await page.getByTestId('param-out_ascii_pssm').fill('out.ascii');
    await page.getByTestId('param-save_pssm_after_last_round').check();

    await expect(page.getByTestId('search-summary-line')).toContainText('PSIBLAST (MSA seed.aln)');

    await submit(page);
    await waitStatus(page, 1, 'completed');
    await pickRun(page, 1);

    await expect(page.getByTestId('results-query-file')).toContainText('-in_msa seed.aln');

    // Run details shows Query file instead of FASTA record count
    await page.getByTestId('results-view-details').click();
    await expect(page.getByTestId('run-query-file')).toContainText('-in_msa seed.aln');

    // Outputs tab shows generated PSSM files sub-tab with download buttons
    await page.getByTestId('results-view-outputs').click();
    await page.getByRole('tab', { name: /-out_pssm out\.asn, -out_ascii_pssm out\.ascii/ }).click();
    await expect(page.getByTestId('run-files')).toBeVisible();
    await expect(page.getByTestId('run-file-download-0')).toContainText('Download out.asn');
    await expect(page.getByTestId('run-file-download-1')).toContainText('Download out.ascii');
  });

  test('shows Iterations in Task Selection under the Algorithm radios, once, outside Algorithm parameters and its count', async ({ page }) => {
    await openSearch(page);
    await program(page, 'psiblast');
    const selection = page.getByTestId('program-selection');
    const iterations = page.getByTestId('param-num_iterations');
    const toggle = page.getByTestId('algorithm-parameters-toggle');
    // Shown at once, after the Algorithm radios, with Algorithm parameters closed.
    await expect(toggle).toHaveAttribute('aria-expanded', 'false');
    await expect(selection.getByTestId('param-num_iterations')).toBeVisible();
    const radios = await selection.getByTestId('param-task').boundingBox();
    const box = await iterations.boundingBox();
    expect(box!.y).toBeGreaterThan(radios!.y);
    await iterations.fill('3');
    await expect(page.getByTestId('algorithm-parameters-changed')).toHaveCount(0);
    await expect(toggle).toHaveAttribute('aria-expanded', 'false');
    // Algorithm parameters has the other PSI-BLAST Parameters, not a second Iterations box.
    await openParameters(page);
    await expect(iterations).toHaveCount(1);
    await expect(page.getByTestId('parameter-form').getByTestId('param-num_iterations')).toHaveCount(0);
    await expect(page.getByTestId('param-inclusion_ethresh')).toBeVisible();
    await page.getByTestId('param-evalue').fill('1e-4');
    await expect(page.getByTestId('algorithm-parameters-changed')).toHaveText('(1 changed)');
    // Restore default search parameters restores Algorithm parameters only.
    await page.getByTestId('restore-defaults').click();
    await expect(page.getByTestId('algorithm-parameters-changed')).toHaveCount(0);
    await expect(page.getByTestId('param-evalue')).not.toHaveValue('1e-4');
    await expect(iterations).toHaveValue('3');
  });

  test('shows multi-round PSI-BLAST results one round at a time, defaulting to the last round and switching to Round 1', async ({ page }) => {
    await openSearch(page);
    await program(page, 'psiblast');
    await paste(page, 'query', readFileSync(join(REPOSITORY, PSIBLAST_QUERY_FIXTURE), 'utf8'));
    await paste(page, 'subject', readFileSync(join(REPOSITORY, PSIBLAST_SUBJ_IDS_FIXTURE), 'utf8'));
    await setNumIterations(page, 2);

    await submit(page);
    await waitStatus(page, 1, 'completed');
    await pickRun(page, 1);

    const roundSelect = page.getByTestId('results-round');
    await expect(roundSelect).toBeVisible();
    await expect(roundSelect).toHaveValue('2');

    if (BUILD_HAS_ENGINE) {
      // The rows show NCBI's description table: what NCBI BLAST+ 2.17.0's `psiblast -query q1b_gi.faa -subject q1_subj_ids.faa
      // -num_iterations 2 -outfmt 0` writes for each round (Score and E value; an E value from 1e-180 up to 0.0009 has no decimal there).
      const checkRound = async (round: string, s0Score: string, s0Evalue: string, s0Order?: string) => {
        await expect(roundSelect).toHaveValue(round);
        await expect(page.getByTestId('subject-count')).toHaveText('8 shown');
        const row0 = page.getByTestId('subject-row-0');
        await expect(row0.locator('[data-field="maxscore"]')).toHaveText(s0Score);
        await expect(row0.locator('[data-field="evalue"]')).toHaveText(s0Evalue);
        // One HSP: the total is its score.
        await expect(row0.locator('[data-field="totalscore"]')).toHaveText(s0Score);
        if (s0Order !== undefined) await expect(row0).toHaveAttribute('data-order', s0Order);
      };
      // Round 2: 8 subjects x 1 HSP each; NP_000549.1 (sIdx 0) has 59.3 bits and E value 8e-18 (rank #2 behind gnl|db|tag7, 59.7 and 6e-18).
      await checkRound('2', '59.3', '8e-18');
      await expect(page.getByTestId('subject-row-3').locator('[data-field="maxscore"]')).toHaveText('59.7');
      await expect(page.getByTestId('subject-row-3').locator('[data-field="evalue"]')).toHaveText('6e-18');

      // Switch to Round 1: 8 subjects x 1 HSP each; NP_000549.1 (sIdx 0) is #1 with 63.9 bits and E value 1e-19.
      await roundSelect.selectOption('1');
      await checkRound('1', '63.9', '1e-19', '1');
    } else {
      await roundSelect.selectOption('1');
      await expect(roundSelect).toHaveValue('1');
    }
  });

  test('takes a PHI pattern file and shows a description table per pattern occurrence, as outfmt 0 writes them', async ({ page }) => {
    await openSearch(page);
    await program(page, 'psiblast');
    await paste(page, 'query', readFileSync(join(REPOSITORY, PHI_QUERY_FIXTURE), 'utf8'));
    await paste(page, 'subject', readFileSync(join(REPOSITORY, PHI_SUBJECT_FIXTURE), 'utf8'));
    // Task Selection: the box asks for the file beside it, and the run waits for it.
    await page.getByTestId('param-phi_pattern').check();
    await expect(page.getByTestId('param-phi_pattern-missing')).toHaveText('Choose the PHI pattern file.');
    await choosePhiPattern(page);

    await submit(page);
    await waitStatus(page, 1, 'completed');
    await pickRun(page, 1);

    if (BUILD_HAS_ENGINE) {
      // The CLI's `psiblast -query tk.faa -subject ps5_subj_two.faa -phi_pattern ploop.pat -outfmt 0`: its two description
      // tables ("Significant alignments for pattern occurrence N at position P") with each row's Score (Bits) and E Value
      // (Max Score and E value here), and the occurrence's alignments of each subject: the sum of their bit scores (Total
      // Score) and the part of the 398 query letters they cover (Query Cover). Per. Ident is 0.00%: NCBI's PHI-BLAST
      // traceback counts no identities, so the Seq-align that NCBI's table reads has `num_ident` 0 (docs/web/abi_v2.md §8).
      await expect(page.getByTestId('subject-table')).toHaveCount(2);
      type Row = readonly [sseqid: string, max: string, total: string, cover: string, evalue: string, ident: string];
      const expectTable = async (occurrence: number, position: number, rows: readonly Row[]) => {
        const table = page.locator(`[data-testid="subject-table"][data-occurrence="${occurrence}"]`);
        await expect(table.getByTestId('subject-occurrence')).toHaveText(`for pattern occurrence ${occurrence} at position ${position}`);
        await expect(table.getByTestId('subject-count')).toHaveText(`${rows.length} shown`);
        // The heading reads as words, the count apart from the position.
        await expect(table.locator('.tool-band h3')).toHaveText(
          `Sequences producing significant alignments for pattern occurrence ${occurrence} at position ${position} ${rows.length} shown`,
        );
        await expect(table.getByRole('grid')).toHaveAccessibleName(`Subjects, pattern occurrence ${occurrence}`);
        const shown = table.locator('[role="row"][data-order]');
        await expect(shown).toHaveCount(rows.length);
        for (const [at, [sseqid, max, total, cover, evalue, ident]] of rows.entries()) {
          const row = shown.nth(at);
          await expect(row).toHaveAttribute('data-order', String(at + 1));
          await expect(row.locator('[data-field="sseqid"]')).toHaveText(sseqid);
          await expect(row.locator('[data-field="maxscore"]')).toHaveText(max);
          await expect(row.locator('[data-field="totalscore"]')).toHaveText(total);
          await expect(row.locator('[data-field="querycover"]')).toHaveText(cover);
          await expect(row.locator('[data-field="evalue"]')).toHaveText(evalue);
          await expect(row.locator('[data-field="pident"]')).toHaveText(ident);
        }
        // Every row has its values: none reads "No value".
        await expect(table.locator('.visually-hidden', { hasText: 'No value' })).toHaveCount(0);
      };
      // Occurrence 1: BDT63550.1 one alignment (query 10-191); BDT63556.1 two (3.6 bits, query 20-33; 1.3 bits, query
      // 18-29).
      await expectTable(1, 20, [
        ['BDT63550.1', '116', '116', '46%', '7e-35', '0.00%'],
        ['BDT63556.1', '3.6', '4.9', '4%', '0.50', '0.00%'],
      ]);
      // Occurrence 2: BDT63556.1 two (5.8 bits, query 207-284; 4.5 bits, query 207-223); BDT63550.1 one (query 200-217).
      await expectTable(2, 209, [
        ['BDT63556.1', '5.8', '10.3', '20%', '0.11', '0.00%'],
        ['BDT63550.1', '3.9', '3.9', '5%', '0.40', '0.00%'],
      ]);

      // Each table has marks and a Download of its own, made from its occurrence's HSPs alone (three here, of the round's six).
      const table = (occurrence: number) => page.locator(`[data-testid="subject-table"][data-occurrence="${occurrence}"]`);
      await table(2).getByTestId('subject-mark-all').check();
      await expect(table(2).getByTestId('subject-marked')).toHaveText('2 sequences selected');
      await expect(table(1).getByTestId('subject-marked')).toHaveText('0 sequences selected');
      await table(2).getByTestId('subject-download').click();
      const saving = page.waitForEvent('download');
      await table(2).getByTestId('subject-download-aligned').click();
      const headers = readFileSync((await (await saving).path())!, 'utf8').match(/^>[^:\s]+/gm);
      expect(headers).toEqual(['>BDT63556.1', '>BDT63556.1', '>BDT63550.1']);
      await expect(table(2).getByTestId('fasta-saved')).toContainText('3\u00a0sequences');
      await expect(table(1).getByTestId('fasta-saved')).toHaveCount(0);
      // Its CSV file has its own rows and values, not the other occurrence's of the same subjects. NCBI writes a score below 10
      // with a space before it (docs/web/abi_v2.md §8), which neither the cells nor the file show.
      await table(2).getByTestId('subject-download').click();
      const savingTable = page.waitForEvent('download');
      await table(2).getByTestId('subject-download-descriptions').click();
      const lines = readFileSync((await (await savingTable).path())!, 'utf8').split('\r\n');
      expect(lines.slice(1).map((line) => /,([^,]+,[^,]+,[^,]+,[^,]+,[^,]+),\d+,([^,]+)$/.exec(line)?.slice(1))).toEqual([
        ['5.8,10.3,20%,0.11,0.00%', 'BDT63556.1'],
        ['3.9,3.9,5%,0.40,0.00%', 'BDT63550.1'],
        undefined,
      ]);
      await expect(table(2).getByTestId('fasta-saved')).toContainText('2\u00a0sequences');
      await expect(table(1).getByTestId('fasta-saved')).toHaveCount(0);
    }

    // The Outputs: what the run wrote and its -outfmt 11 can be had; a format that blast_formatter would make cannot, and
    // the page says why and what to do.
    await page.getByTestId('results-view-outputs').click();
    const problem = page.getByTestId('outputs-archive-problem');
    const download = page.getByTestId('export-output');
    await expect(download).toBeEnabled();
    await expect(problem).toHaveCount(0);
    await page.getByTestId('output-format').selectOption('11');
    await expect(download).toBeEnabled();
    await expect(problem).toHaveCount(0);
    await expect(page.getByTestId('format-archive-action')).toHaveCount(0);
    await page.getByTestId('output-format').selectOption('5');
    await expect(problem).toContainText("blast_formatter cannot read a PHI-BLAST search's -outfmt 11");
    await expect(problem).toContainText('run the search again with that -outfmt in Additional options');
    await expect(download).toBeDisabled();
    await expect(page.getByTestId('result-command')).toHaveCount(0);
  });

  test('shows PHI-BLAST hits under their own query after a record without letters, which has no hits', async ({ page }) => {
    test.skip(!BUILD_HAS_ENGINE, 'the FakeEngine writes no PHI-BLAST pattern occurrence');
    await openSearch(page);
    await program(page, 'psiblast');
    // e1 has no letters. NCBI's reports name the next query's hits by it (`Query= e1`, `Length=0`); LOSAT's name the query
    // that was searched (rows db.phi.e1.* of the CLI's fixtures).
    await paste(page, 'query', `>e1 empty\n${readFileSync(join(REPOSITORY, PHI_QUERY_FIXTURE), 'utf8')}`);
    await paste(page, 'subject', readFileSync(join(REPOSITORY, PHI_SUBJECT_FIXTURE), 'utf8'));
    await page.getByTestId('param-phi_pattern').check();
    await choosePhiPattern(page);
    await submit(page);
    await waitStatus(page, 1, 'completed');
    await pickRun(page, 1);

    // The page opens at the first query with hits, the second one; e1 is in the list without hits.
    await expect(page.getByTestId('query-row-0')).toContainText('no hits');
    await expect(page.getByTestId('query-row-1')).toHaveAttribute('aria-pressed', 'true');
    // Its tables and their Query Cover are those of the search without e1 (the test above).
    await expect(page.getByTestId('subject-table')).toHaveCount(2);
    await expect(page.locator('[data-testid="subject-table"] [role="row"][data-order] [data-field="querycover"]')).toHaveText(['46%', '4%', '20%', '5%']);
    // The query axis is as long as the query, 398 letters.
    await showDotPlot(page);
    await expect(page.getByTestId('dotplot')).toContainText(/Query YP_009220601\.1 \(398\u00a0aa\) against subject /);
    await expect(page.getByTestId('dotplot-canvas')).toHaveAttribute('data-view', /^0,398,0,\d+$/);
  });

  test("measures each pattern occurrence's description table by its own rows: an empty one by its headers, and no number cut at 390 px", async ({
    page,
  }) => {
    test.skip(!BUILD_HAS_ENGINE, 'the FakeEngine writes no PHI-BLAST pattern occurrence');
    await openSearch(page);
    await program(page, 'psiblast');
    await paste(page, 'query', readFileSync(join(REPOSITORY, PHI_QUERY_FIXTURE), 'utf8'));
    await paste(page, 'subject', readFileSync(join(REPOSITORY, PHI_SUBJECT_ONE_FIXTURE), 'utf8'));
    await page.getByTestId('param-phi_pattern').check();
    await choosePhiPattern(page);
    await openParameters(page);
    await page.getByTestId('param-evalue').fill('0.1');
    await submit(page);
    await waitStatus(page, 1, 'completed');
    await pickRun(page, 1);

    // What NCBI BLAST+ 2.17.0's `psiblast -query tk.faa -subject ps5_subj_one.faa -phi_pattern ploop.pat -evalue 0.1
    // -outfmt 0` writes: BDT63550.1 (116 bits, 2e-35) for occurrence 1 at 20, and an empty table for occurrence 2 at 209.
    // The round's list holds BDT63550.1; each table measures the subjects of its own occurrence, as every other table
    // measures its own rows (SubjectTable.vue), so the empty table's columns are as wide as their headers' words.
    const table = (occurrence: number) => page.locator(`[data-testid="subject-table"][data-occurrence="${occurrence}"]`);
    await expect(page.getByTestId('subject-table')).toHaveCount(2);
    await expect(table(1).getByTestId('subject-occurrence')).toHaveText('for pattern occurrence 1 at position 20');
    await expect(table(1).locator('[role="row"][data-order] [data-field="sseqid"]')).toHaveText(['BDT63550.1']);
    await expect(table(2).getByTestId('subject-occurrence')).toHaveText('for pattern occurrence 2 at position 209');
    await expect(table(2).getByTestId('subject-none')).toHaveText('No hits found for this pattern occurrence.');
    await expect(table(2).locator('[role="row"][data-order]')).toHaveCount(0);

    const MEASURED = ['order', 'maxscore', 'totalscore', 'querycover', 'evalue', 'pident', 'length', 'sseqid'];
    // What says that a table is not measured by its own rows: a column without its width on the table's scroller
    // (`--w-<column>`, useColumnWidths), a column of the empty table wider than occurrence 1's, or its Subject ID column
    // as wide (it would then hold BDT63550.1, which only occurrence 1 lists), and a number that its column cuts, in the
    // rows of either table.
    const notOwnRows = async (): Promise<string[]> => {
      const tables = await page.locator('[data-testid="subject-table"]').evaluateAll(
        (elements, fields) =>
          elements.map((element) => {
            const scroller = element.querySelector<HTMLElement>('.table-scroll')!;
            const rows = [...scroller.querySelectorAll<HTMLElement>('[role="row"][data-order]')];
            return {
              occurrence: element.getAttribute('data-occurrence'),
              widths: Object.fromEntries(fields.map((field) => [field, parseFloat(scroller.style.getPropertyValue(`--w-${field}`))])),
              rows: rows.length,
              cut: rows.flatMap((row) =>
                fields
                  .filter((field) => field !== 'sseqid')
                  .flatMap((field) => {
                    const cell = row.querySelector<HTMLElement>(`[data-field="${field}"]`);
                    if (cell === null) return [`${field}: no cell`];
                    return cell.scrollWidth > cell.clientWidth ? [`${field}: "${cell.textContent}" is cut (${cell.scrollWidth} px in ${cell.clientWidth} px)`] : [];
                  }),
              ),
            };
          }),
        MEASURED,
      );
      const one = tables.find((t) => t.occurrence === '1');
      const two = tables.find((t) => t.occurrence === '2');
      if (one === undefined || two === undefined) return [`the tables of occurrences ${tables.map((t) => t.occurrence).join(', ')}`];
      const problems: string[] = one.rows === 0 ? ['occurrence 1: no rows drawn'] : [];
      for (const field of MEASURED) {
        for (const t of [one, two]) if (!(t.widths[field]! > 0)) problems.push(`occurrence ${t.occurrence}: no --w-${field}`);
        if (two.widths[field]! > one.widths[field]!) problems.push(`--w-${field}: the empty occurrence 2's ${two.widths[field]} px, wider than occurrence 1's ${one.widths[field]} px`);
      }
      if (!(two.widths['sseqid']! < one.widths['sseqid']!))
        problems.push(`--w-sseqid: the empty occurrence 2's ${two.widths['sseqid']} px, not narrower than occurrence 1's ${one.widths['sseqid']} px (BDT63550.1)`);
      for (const t of [one, two]) problems.push(...t.cut.map((cut) => `occurrence ${t.occurrence}, ${cut}`));
      return problems;
    };
    await page.setViewportSize({ width: 390, height: 844 });
    await expect(table(1).locator('[role="row"][data-order]')).toBeVisible();
    await expect(table(2).getByRole('grid')).toBeVisible();
    await expect.poll(notOwnRows, { message: 'each occurrence table measured by its own rows, at 390 px', timeout: 10_000 }).toEqual([]);
  });

  test('supports TBLASTN -in_pssm query upload, executes search, and keeps layout overflow-free from 320px to 1280px', async ({ page }) => {
    await openSearch(page);
    await program(page, 'tblastn');
    await expect(page.getByTestId('query-source-pssm')).toBeVisible();
    await expect(page.getByTestId('query-source-msa')).toHaveCount(0);

    await page.getByTestId('query-source-pssm').check();
    await attachQueryFile(page, 'profile.asn', PSSM_FIXTURE);

    for (const width of [320, 768, 900, 1280]) {
      await page.setViewportSize({ width, height: 800 });
      const overflow = await page.evaluate(() => document.documentElement.scrollWidth - document.documentElement.clientWidth);
      expect(overflow, `viewport width ${width}px`).toBeLessThanOrEqual(0);
    }

    await page.setViewportSize({ width: 1280, height: 800 });
    expect(await axeViolations(page, ['main'])).toEqual([]);

    await paste(page, 'subject', readFileSync(join(REPOSITORY, TBLASTN_SUBJECT_FIXTURE), 'utf8'));
    await submit(page);
    await waitStatus(page, 1, 'completed');
    await pickRun(page, 1);
    await expect(page.getByTestId('results-query-file')).toContainText('-in_pssm profile.asn');
    await expect(page.getByTestId('results-hits')).toBeVisible();
  });
});
