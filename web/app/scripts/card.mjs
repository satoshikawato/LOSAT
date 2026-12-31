// Draws public/card.png (1200x630), the picture of a shared link to the site (og:image in index.html), with Playwright's
// Chromium: the logo (src/ui/logo.ts), one line of text, and the page itself after a search of its blastp "Small example",
// at the Graphic Summary. It opens the build in dist/, which must have the engine.
// Run after a change of these: LOSAT_WEB_REACTORS=<output dir> npm run build && node scripts/card.mjs
import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { chromium } from '@playwright/test';
import { preview } from 'vite';
import { LOGO_A, LOGO_LETTERS, LOGO_VIEWBOX } from '../src/ui/logo.ts';

const LINE = 'BLAST in your browser. Sequences stay local.';
const [WIDTH, HEIGHT] = [1200, 630];
const APP = resolve(import.meta.dirname, '..');
const font = readFileSync(resolve(APP, 'src/ui/fonts/inter/inter-latin-600-normal.woff2')).toString('base64');

const server = await preview({ root: APP, preview: { port: 4199, strictPort: false } });
const browser = await chromium.launch();

// The page in a narrow window, so that its letters stay large in the picture.
const app = await browser.newPage({ viewport: { width: 700, height: 1400 }, deviceScaleFactor: 2 });
await app.goto(server.resolvedUrls.local[0]);
await app.getByTestId('program-blastp').check();
await app.getByTestId('example-small-proteins').click();
await app.locator('[data-testid="subject-source-0"][data-status="ready"]').waitFor();
await app.getByTestId('run-losat').click();
await app.locator('[data-testid="run-1-option"][data-status="completed"]').waitFor({ state: 'attached', timeout: 120_000 });
await app.getByTestId('tab-results').click();
if ((await app.getByTestId('fake-engine-banner').count()) > 0) throw new Error('dist/ has no engine: build it with LOSAT_WEB_REACTORS');
const summary = app.getByTestId('graphic-summary');
await summary.scrollIntoViewIfNeeded();
await app.mouse.move(0, 0);
const shot = (await summary.screenshot()).toString('base64');

const card = await browser.newPage({ viewport: { width: WIDTH, height: HEIGHT } });
await card.setContent(`<style>
  @font-face { font-family: Inter; font-weight: 600; src: url(data:font/woff2;base64,${font}); }
  body { margin: 0; height: ${HEIGHT}px; overflow: hidden; background: #0b3a5e; font: 600 46px/1.2 Inter; color: #fff; text-align: center; }
  svg { display: block; height: 96px; margin: 0 auto; padding: 30px 0 14px; fill: #fff; }
  img { display: block; box-sizing: border-box; width: 1080px; margin: 26px auto 0; padding: 14px 20px; background: #fff; border-radius: 16px; }
</style>
<svg viewBox="${LOGO_VIEWBOX}">${[...LOGO_LETTERS, ...LOGO_A].map((d) => `<path d="${d}"/>`).join('')}</svg>
${LINE}
<img src="data:image/png;base64,${shot}">`);
await card.locator('img').evaluate((img) => img.decode());
await card.evaluate(() => document.fonts.ready);
await card.screenshot({ path: resolve(APP, 'public/card.png') });
await browser.close();
await server.close();
