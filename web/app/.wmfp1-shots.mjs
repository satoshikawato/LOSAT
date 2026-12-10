// Temporary (not committed): the counts line while the storage is held closed, dev (4791) vs head (4792).
import { readFileSync, mkdirSync } from 'node:fs';
import { chromium } from '@playwright/test';
const COUNTS = readFileSync('/home/kawato/losat-work/.worktrees/wux-wmfp1/LOSAT/tests/winmask/counts/mg1655_u9.obinary');
const OUT = '/home/kawato/losat-baselines/web-ux-20261201/wmfp1/shots/before-after';
mkdirSync(OUT, { recursive: true });
const FLAG = 'window_masker_db';
const browser = await chromium.launch();
for (const [arm, origin] of [['dev', 'http://127.0.0.1:4791'], ['head', 'http://127.0.0.1:4792']]) {
  const context = await browser.newContext({ baseURL: origin, viewport: { width: 1280, height: 900 } });
  const page = await context.newPage();
  await page.route(/^https:\/\/ftp\.ncbi\.nlm\.nih\.gov\//, (route) => route.fulfill({ status: 200, headers: { 'Access-Control-Allow-Origin': '*', 'Access-Control-Expose-Headers': 'Content-Range, Content-Length, Last-Modified', 'Content-Length': String(COUNTS.length), 'Last-Modified': 'Thu, 01 Oct 2026 08:00:00 GMT' }, body: COUNTS.subarray(0, 200000) }));
  const toLine = async () => {
    await page.waitForSelector('[data-testid="search-panel"][data-describe="ready"], [data-testid="search-panel"][data-describe="failed"]');
    await page.getByTestId('program-blastn').check();
    const toggle = page.getByTestId('algorithm-parameters-toggle');
    if ((await toggle.getAttribute('aria-expanded')) !== 'true') await toggle.click();
    await page.getByTestId(`param-${FLAG}`).check();
    await page.getByTestId(`param-${FLAG}-taxid`).fill('562');
  };
  await page.goto('/');
  await toLine();
  await page.getByTestId('counts-download').click();
  await page.getByTestId('counts-continue').waitFor();
  await context.route('**/assets/data-worker-*.js', async (route) => {
    const response = await route.fetch();
    const hold = "{ const gate = new Promise((resolve) => { const c = new BroadcastChannel('gate'); c.onmessage = () => { c.close(); resolve(); }; }); const request = LockManager.prototype.request; LockManager.prototype.request = function (...args) { return gate.then(() => request.apply(this, args)); }; }\n";
    await route.fulfill({ response, body: hold + (await response.text()) });
  });
  await page.reload();
  await toLine();
  await page.waitForTimeout(1500);
  const section = page.getByRole('group', { name: 'Filters and Masking' });
  for (const width of [390, 1280]) {
    await page.setViewportSize({ width, height: 900 });
    await section.screenshot({ path: `${OUT}/${arm}-waiting-${width}.png` });
  }
  console.log(arm, 'waiting:', await page.getByTestId('counts-note').textContent(), '| download buttons:', await page.getByTestId('counts-download').count());
  await page.evaluate(() => { const c = new BroadcastChannel('gate'); c.postMessage('open'); c.close(); });
  await page.getByTestId('counts-continue').waitFor();
  await section.screenshot({ path: `${OUT}/${arm}-opened-1280.png` });
  console.log(arm, 'opened:', await page.getByTestId('counts-note').textContent());
  await context.close();
}
await browser.close();
