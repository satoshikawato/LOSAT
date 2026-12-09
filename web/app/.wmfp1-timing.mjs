// Temporary timing harness for WMF-P1 (not committed): dev (4791) vs head (4792), same run.
import { readFileSync } from 'node:fs';
import { chromium, firefox, webkit } from '@playwright/test';
const COUNTS = readFileSync('/home/kawato/losat-work/.worktrees/wux-wmfp1/LOSAT/tests/winmask/counts/mg1655_u9.obinary');
const URL562 = 'https://ftp.ncbi.nlm.nih.gov/blast/windowmasker_files/562/wmasker.obinary';
const engines = { firefox, chromium, webkit };
const names = (process.argv[2] ?? 'firefox,chromium,webkit').split(',');
const rounds = Number(process.argv[3] ?? 6);
const arms = { dev: 'http://127.0.0.1:4791', head: 'http://127.0.0.1:4792' };
const FLAG = 'window_masker_db';
const init = () => {
  const t = { notes: [], storage: undefined, line: undefined };
  globalThis.__t = t;
  new MutationObserver(() => {
    const now = performance.now();
    if (t.storage === undefined && document.querySelector('[data-testid="storage-status"][data-backend]')) t.storage = now;
    const el = document.querySelector('[data-testid="counts-note"]');
    if (el && t.line === undefined) t.line = now;
    const text = el?.textContent;
    if (text && (t.notes.length === 0 || t.notes[t.notes.length - 1][0] !== text)) t.notes.push([text, now]);
  }).observe(document, { subtree: true, childList: true, characterData: true, attributes: true });
};
async function stub(page, cut) {
  await page.route(/^https:\/\/ftp\.ncbi\.nlm\.nih\.gov\//, async (route) => {
    const cors = { 'Access-Control-Allow-Origin': '*', 'Access-Control-Expose-Headers': 'Content-Range, Content-Length, Last-Modified' };
    if (route.request().url() !== URL562) return route.fulfill({ status: 404, headers: cors, body: 'Not Found' });
    const headers = { ...cors, 'Content-Type': 'application/octet-stream', 'Content-Length': String(COUNTS.length), 'Last-Modified': 'Thu, 01 Oct 2026 08:00:00 GMT' };
    await route.fulfill({ status: 200, headers, body: COUNTS.subarray(0, cut.value) });
  });
}
async function toLine(page, id) {
  await page.waitForSelector('[data-testid="search-panel"][data-describe="ready"], [data-testid="search-panel"][data-describe="failed"]', { timeout: 120000 });
  await page.getByTestId('program-blastn').check();
  const toggle = page.getByTestId('algorithm-parameters-toggle');
  if ((await toggle.getAttribute('aria-expanded')) !== 'true') await toggle.click();
  await page.getByTestId(`param-${FLAG}`).check();
  await page.getByTestId(`param-${FLAG}-taxid`).fill(String(id));
}
const rows = [];
let kinds;
for (const name of names) {
  const browser = await engines[name].launch();
  const pages = {};
  kinds = [[562, 'copy'], [9606, 'none']];
  for (const [arm, origin] of Object.entries(arms)) {
    const context = await browser.newContext({ baseURL: origin, viewport: { width: 1280, height: 900 } });
    await context.addInitScript(init);
    const page = await context.newPage();
    const cut = { value: 200000 };
    await stub(page, cut);
    await page.goto('/');
    await toLine(page, 562);
    const backend = await page.getByTestId('storage-status').getAttribute('data-backend', { timeout: 120000 });
    console.log(JSON.stringify({ setup: name, arm, backend }));
    if (backend === 'opfs') {
      await page.getByTestId('counts-download').click();
      await page.getByTestId('counts-continue').waitFor({ timeout: 120000 });
    } else kinds = [[9606, 'none']];
    pages[arm] = page;
  }
  for (let r = 0; r < rounds; r++) {
    for (const [id, kind] of kinds) {
      for (const arm of r % 2 === 0 ? ['dev', 'head'] : ['head', 'dev']) {
        const page = pages[arm];
        await page.reload();
        await toLine(page, id);
        const final = kind === 'copy' ? /^Downloaded / : /^Downloads wmasker\.obinary for 9606/;
        await page.waitForFunction((src) => globalThis.__t.notes.some(([t]) => new RegExp(src).test(t)), final.source, { timeout: 120000 });
        await page.waitForFunction(() => globalThis.__t.storage !== undefined, null, { timeout: 120000 });
        const t = await page.evaluate(() => globalThis.__t);
        const answer = t.notes.find(([text]) => final.test(text))[1];
        const wrong = kind === 'copy' ? t.notes.filter(([text]) => /^Downloads /.test(text)).length > 0 : false;
        rows.push({ browser: name, arm, kind, typed: Math.round(t.line), answer: Math.round(answer), storage: Math.round(t.storage), wrongShown: wrong, notes: t.notes.map(([x]) => x.slice(0, 24)).join(' | ') });
        console.log(JSON.stringify(rows[rows.length - 1]));
      }
    }
  }
  await browser.close();
}
