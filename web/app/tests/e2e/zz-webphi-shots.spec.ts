// TEMPORARY (WUX-WEB-PHI step B4 screens, local only; not committed).
import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import { expect } from '@playwright/test';
import { REPOSITORY } from './support/harness-server';
import { openParameters, openSearch, paste, pickRun, program, submit, waitStatus } from './support/search';
import { test } from './support/test';

const SHOTS = '/home/kawato/losat-baselines/web-ux-20261201/wux71/webphi/shots';
const LOSAT = join(REPOSITORY, 'LOSAT');

async function pattern(page: import('@playwright/test').Page): Promise<void> {
  await page.getByTestId('param-phi_pattern').check();
  await page.getByTestId('param-phi_pattern-file').setInputFiles({
    name: 'ploop.pat',
    mimeType: 'text/plain',
    buffer: readFileSync(join(LOSAT, 'tests/fixtures/phi/ploop.pat')),
  });
}

test('shots: -subject, 1 round', async ({ page }) => {
  await page.setViewportSize({ width: 1280, height: 900 });
  await openSearch(page);
  await program(page, 'psiblast');
  await paste(page, 'query', readFileSync(join(LOSAT, 'tests/fasta/psiblast/tk.faa'), 'utf8'));
  await paste(page, 'subject', readFileSync(join(LOSAT, 'tests/fasta/psiblast/ps5_subj_two.faa'), 'utf8'));
  await pattern(page);
  await page.getByTestId('program-selection').screenshot({ path: `${SHOTS}/form-task-selection.png` });
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await pickRun(page, 1);
  await expect(page.getByTestId('subject-table')).toHaveCount(2);
  await page.getByTestId('section-descriptions').screenshot({ path: `${SHOTS}/subj-n1-descriptions.png` });
  await page.screenshot({ path: `${SHOTS}/subj-n1-page.png`, fullPage: true });
});

test('shots: -db paja, 3 rounds', async ({ page }) => {
  await page.setViewportSize({ width: 1280, height: 900 });
  await openSearch(page);
  await program(page, 'psiblast');
  await paste(page, 'query', readFileSync(join(LOSAT, 'tests/fasta/psiblast/tk.faa'), 'utf8'));
  await page.getByTestId('subject-source-database').check();
  await page.getByTestId('subject-db-files-input').setInputFiles(['phr', 'pin', 'psq'].map((ext) => join(LOSAT, `tests/db_search/paja.${ext}`)));
  await expect(page.getByTestId('subject-db-selected')).toContainText('paja');
  await openParameters(page);
  await page.getByTestId('param-num_iterations').fill('3');
  await pattern(page);
  await submit(page);
  await waitStatus(page, 1, 'completed');
  await pickRun(page, 1);
  const roundSelect = page.getByTestId('results-round');
  await roundSelect.selectOption('1');
  await expect(page.getByTestId('subject-table')).toHaveCount(2);
  await page.getByTestId('section-descriptions').screenshot({ path: `${SHOTS}/db-n3-round1-descriptions.png` });
  await page.screenshot({ path: `${SHOTS}/db-n3-round1-page.png`, fullPage: true });
  await roundSelect.selectOption('2');
  await expect(page.getByTestId('subject-table')).toHaveCount(1);
  await page.getByTestId('section-descriptions').screenshot({ path: `${SHOTS}/db-n3-round2-descriptions.png` });
});
