// The site of the WindowMasker counts (ftp.ncbi.nlm.nih.gov), stubbed at its real address for window-masker-taxid.spec.ts and
// settings.spec.ts: the page runs under the deployed CSP, the tests count every request that leaves the site, and none
// reaches NCBI.
import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import type { Page } from '@playwright/test';
import { REPOSITORY } from './harness-server';
import { E2E_ORIGIN } from './origin';

export const COUNTS_PATH = 'LOSAT/tests/winmask/counts/mg1655_u9.obinary';
/** The counts that the site has for each of its taxonomy IDs. */
export const COUNTS = readFileSync(join(REPOSITORY, COUNTS_PATH));

export const countsUrl = (taxid: number): string => `https://ftp.ncbi.nlm.nih.gov/blast/windowmasker_files/${taxid}/wmasker.obinary`;

/** The file the stub serves, and how it answers: a cut ends the body after that many bytes; a gate holds the answer. */
export interface CountsSite {
  file: Buffer;
  lastModified: string;
  /** Ends the next answer's body early (the Content-Length says more than comes). */
  cutAt: number | undefined;
  /** The status the next answer has instead of the file. */
  status: number | undefined;
  /** The Range header of each request that reached the site. */
  readonly ranges: Array<string | undefined>;
  /** Every request that left the application's origin. */
  readonly away: string[];
  /** Holds the next answer until the function that it gives is called. */
  readonly hold: () => () => void;
}

/** Stubs the site of the counts at its real address (a Range is answered as NCBI's FTP does); it has the file of `taxids`. */
export async function stubCountsSite(page: Page, taxids: readonly number[] = [562]): Promise<CountsSite> {
  let gate: Promise<void> | undefined;
  const site: CountsSite = {
    file: COUNTS,
    lastModified: 'Thu, 01 Oct 2026 08:00:00 GMT',
    cutAt: undefined,
    status: undefined,
    ranges: [],
    away: [],
    hold: () => {
      let open!: () => void;
      gate = new Promise<void>((resolve) => (open = resolve));
      return open;
    },
  };
  const served = taxids.map(countsUrl);
  page.on('request', (request) => {
    const url = request.url();
    if (/^https?:/.test(url) && !url.startsWith(E2E_ORIGIN)) site.away.push(url);
  });
  await page.route(/^https:\/\/ftp\.ncbi\.nlm\.nih\.gov\//, async (route) => {
    const request = route.request();
    const cors = { 'Access-Control-Allow-Origin': '*', 'Access-Control-Expose-Headers': 'Content-Range, Content-Length, Last-Modified' };
    if (!served.includes(request.url())) {
      await route.fulfill({ status: 404, headers: cors, body: 'Not Found' });
      return;
    }
    const range = request.headers()['range'];
    site.ranges.push(range);
    const held = gate;
    gate = undefined;
    await held;
    const status = site.status;
    site.status = undefined;
    if (status !== undefined) {
      await route.fulfill({ status, headers: cors, body: 'Error' });
      return;
    }
    const match = range === undefined ? null : /^bytes=(\d+)-$/.exec(range);
    const from = match === null ? 0 : Number(match[1]);
    const rest = site.file.subarray(from);
    const cut = site.cutAt;
    site.cutAt = undefined;
    const headers: Record<string, string> = {
      ...cors,
      'Content-Type': 'application/octet-stream',
      'Content-Length': String(rest.length),
      'Last-Modified': site.lastModified,
    };
    if (match !== null) headers['Content-Range'] = `bytes ${from}-${site.file.length - 1}/${site.file.length}`;
    await route.fulfill({ status: match === null ? 200 : 206, headers, body: cut === undefined ? rest : rest.subarray(0, cut) });
  });
  return site;
}
