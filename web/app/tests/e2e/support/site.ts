// A deployed site, for the tests of what the site's service worker and Google's tag do on one: a server of one test that
// sends the files of a built site with the headers of its _headers, as Cloudflare does, and that can be stopped, deploy
// another release, lose a file or cut a transfer.
//
// The server is stopped, not emulated away: Playwright's `setOffline` does not reach the requests of a service worker in
// Firefox, and in WebKit it fails the navigations that the service worker would answer (line W7, docs/evidence).
import { createHash } from 'node:crypto';
import { cpSync, existsSync, readFileSync, renameSync, rmSync, statSync, writeFileSync } from 'node:fs';
import { createServer, type Server, type ServerResponse } from 'node:http';
import type { AddressInfo } from 'node:net';
import { basename, dirname, extname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { analyticsTag } from '../../../build/analytics';
import { HEADERS_FILE, parseHeadersFile, pathHeaders } from '../../../build/headers';
import { filesUnder, releaseErrors, writeRelease } from '../../../build/release-list';
import { isNamedByContent, parseRelease, RELEASE_LIST_PATH, RELEASE_META, SERVICE_WORKER_PATH, type Release } from '../../../src/domain/release';

/** The site that playwright.config.ts builds before the tests. */
export const DIST = fileURLToPath(new URL('../../../dist/', import.meta.url));

const HEADERS = basename(HEADERS_FILE);

const TYPES: Readonly<Record<string, string>> = {
  '.css': 'text/css; charset=utf-8',
  '.html': 'text/html; charset=utf-8',
  '.ico': 'image/x-icon',
  '.js': 'text/javascript; charset=utf-8',
  '.json': 'application/json',
  '.png': 'image/png',
  '.svg': 'image/svg+xml',
  '.txt': 'text/plain; charset=utf-8',
  '.woff2': 'font/woff2',
};

export function releaseIn(dist: string): Release {
  const release = parseRelease(JSON.parse(readFileSync(join(dist, RELEASE_LIST_PATH), 'utf8')));
  if (release === undefined) throw new Error(`${dist} has no release`);
  return release;
}

/**
 * Makes in `to` the site that a change of the application alone would give: every script has another content and so
 * another name, and the engine, the fonts and the icons are the same files. The name of a script therefore tells its
 * release. The service worker has another content too, so that the browser finds a new version of it.
 */
export function buildNextRelease(from: string, to: string): Release {
  cpSync(from, to, { recursive: true });
  const scripts = filesUnder(to).filter((file) => file.rel.endsWith('.js') && isNamedByContent(`/${file.rel}`));
  const names = new Map(scripts.map(({ rel }) => [basename(rel), `next-${createHash('sha256').update(basename(rel)).digest('hex').slice(0, 8)}.js`]));
  for (const { abs, rel } of filesUnder(to)) {
    if (!/\.(?:js|html)$/.test(rel)) continue;
    let text = readFileSync(abs, 'utf8');
    for (const [name, next] of names) text = text.replaceAll(name, next);
    writeFileSync(abs, rel.endsWith('.js') ? `${text}\n// next` : text);
  }
  for (const { abs } of scripts) renameSync(abs, join(dirname(abs), names.get(basename(abs))!));
  return listAgain(to);
}

/** Makes in `to` the site that differs from the one in `from` only in the Content-Security-Policy: it also allows `host`. */
export function buildWithOtherHeaders(from: string, to: string, host: string): Release {
  cpSync(from, to, { recursive: true });
  const path = join(to, HEADERS);
  writeFileSync(path, readFileSync(path, 'utf8').replace("connect-src 'self'", `connect-src 'self' ${host}`));
  return listAgain(to);
}

/**
 * Makes in `to` the site that differs from the one in `from` only in that its Content-Security-Policy asks the browser to
 * send a report of each request that it stops to `uri`. The release lists the policy with the rest of `_headers`, so a
 * file that the site's service worker answers from a kept release asks for the reports too.
 */
export function buildWithReports(from: string, to: string, uri: string): Release {
  cpSync(from, to, { recursive: true });
  const path = join(to, HEADERS);
  const rules = readFileSync(path, 'utf8');
  const reporting = rules.replace(/^([ \t]+Content-Security-Policy:.*\S)[ \t]*$/gm, `$1; report-uri ${uri}`);
  if (reporting === rules) throw new Error(`${path} has no Content-Security-Policy`);
  writeFileSync(path, reporting);
  return listAgain(to);
}

/** Makes in `to` the site that the build in `from` gives with the measurement ID `id` of Google Analytics (build/analytics.ts). */
export function buildWithAnalytics(from: string, to: string, id: string): Release {
  cpSync(from, to, { recursive: true });
  const page = join(to, 'index.html');
  writeFileSync(page, readFileSync(page, 'utf8').replace('</head>', `${analyticsTag(id)}</head>`));
  return listAgain(to);
}

/** Makes in `to` the site of the build in `from` as it was before a browser could keep a release. */
export function buildWithoutRelease(from: string, to: string): void {
  cpSync(from, to, { recursive: true });
  for (const path of [RELEASE_LIST_PATH, SERVICE_WORKER_PATH]) rmSync(join(to, path));
  const page = join(to, 'index.html');
  writeFileSync(page, readFileSync(page, 'utf8').replace(new RegExp(`<meta name="${RELEASE_META}"[^>]*>`), ''));
}

/** Lists the changed site in `dist` as a release of its own. */
function listAgain(dist: string): Release {
  const release = writeRelease(dist, releaseIn(dist).version);
  const errors = releaseErrors(dist);
  if (errors.length > 0) throw new Error(errors.join('\n'));
  return release;
}

export class DeployedSite {
  /** The paths that were asked for, in order. */
  readonly asked: string[] = [];
  /** The paths whose transfer breaks off in the middle. */
  readonly cut = new Set<string>();
  /** The paths whose transfer stands still in the middle, until the browser ends it or `release`. */
  readonly stalled = new Set<string>();
  /** The paths whose next transfer stands still in the middle, and whose later requests get no answer (`silent`). */
  readonly stalledOnce = new Set<string>();
  /** The paths whose requests get no answer at all, until the browser ends them or `release`. */
  readonly silent = new Set<string>();
  /** What ends the transfers that stand still and the requests that wait for an answer, by path. */
  private readonly waiting = new Map<string, (() => void)[]>();
  /** The `Range` of each request that had one, in order. */
  readonly ranges: { readonly path: string; readonly range: string }[] = [];
  /** Puts something before the script at a path; undefined: the script as built. */
  before: (path: string) => string | undefined = () => undefined;
  /** What the site answers instead of a file: undefined for "not found". */
  readonly instead = new Map<string, { readonly type: string; readonly body: string } | undefined>();
  /** Whether its pages are cross-origin isolated, as LOSAT Web's are: without it the site leaves out COOP and COEP. */
  isolated = true;
  /** Every answer says `no-store`, so that no file can come from the browser's HTTP cache. */
  noStore = false;
  private server: Server | undefined;
  private port = 0;

  /** `dist`: the folder of the release that the site serves; another one is another deployment. */
  constructor(public dist: string) {}

  get origin(): string {
    return `http://localhost:${this.port}`;
  }

  async start(): Promise<void> {
    const server = createServer((request, response) => {
      const path = new URL(request.url ?? '/', 'http://localhost').pathname;
      this.asked.push(path);
      const { range, 'if-none-match': etagHeld } = request.headers;
      if (range !== undefined) this.ranges.push({ path, range });
      const answer = () => this.answer(path, etagHeld, range, response);
      if (this.silent.has(path)) this.hold(path, response, answer);
      else answer();
    });
    await new Promise<void>((resolve, reject) => {
      server.once('error', reject);
      // The port of the first start: the origin stays.
      server.listen(this.port, 'localhost', resolve);
    });
    this.port = (server.address() as AddressInfo).port;
    this.server = server;
  }

  /** Lets `path` come: what was sent of it goes on, the requests that wait are answered, and so are the next ones. */
  release(path: string): void {
    for (const paths of [this.stalled, this.stalledOnce, this.silent]) paths.delete(path);
    for (const goOn of this.waiting.get(path) ?? []) goOn();
    this.waiting.delete(path);
  }

  private hold(path: string, response: ServerResponse, goOn: () => void): void {
    const unlessEnded = () => {
      if (!response.destroyed) goOn();
    };
    this.waiting.set(path, [...(this.waiting.get(path) ?? []), unlessEnded]);
  }

  async stop(): Promise<void> {
    const { server } = this;
    this.server = undefined;
    if (server === undefined) return;
    await new Promise<void>((resolve) => {
      server.close(() => resolve());
      server.closeAllConnections();
    });
  }

  /** The server goes away, with every connection, and is back after `ms`. What stood still goes on when it is asked again; a `silent` file still waits for `release`. */
  async goneFor(ms: number): Promise<void> {
    for (const held of [this.stalled, this.stalledOnce, this.waiting]) held.clear();
    await this.stop();
    await new Promise((resolve) => setTimeout(resolve, ms));
    await this.start();
  }

  private answer(path: string, etagHeld: string | undefined, range: string | undefined, response: ServerResponse): void {
    const rules = parseHeadersFile(readFileSync(join(this.dist, HEADERS), 'utf8'));
    const headers = pathHeaders(path, rules);
    if (this.noStore) headers['Cache-Control'] = 'no-store';
    if (!this.isolated) for (const name of Object.keys(headers)) if (/^cross-origin-(opener|embedder)-policy$/i.test(name)) delete headers[name];
    const file = join(this.dist, path === '/' ? 'index.html' : decodeURIComponent(path));
    const instead = this.instead.get(path);
    if (this.instead.has(path) ? instead === undefined : !existsSync(file) || !statSync(file).isFile()) {
      // Cloudflare gives it the headers of its path, and no Cache-Control of its own.
      response.writeHead(404, { ...headers, 'Content-Type': 'text/plain' }).end('not found');
      return;
    }
    headers['Cache-Control'] ??= 'public, max-age=0, must-revalidate';
    const before = this.before(path);
    let body = instead === undefined ? readFileSync(file) : Buffer.from(instead.body);
    if (before !== undefined) body = Buffer.concat([Buffer.from(before), body]);
    headers['Content-Type'] ??= instead?.type ?? TYPES[extname(file)] ?? 'application/octet-stream';
    headers['ETag'] = `"${createHash('sha256').update(body).digest('hex').slice(0, 16)}"`;
    if (etagHeld === headers['ETag']) {
      response.writeHead(304, headers).end();
      return;
    }
    // The rest of a file from a byte on, the only kind that LOSAT Web asks for.
    const from = /^bytes=(\d+)-$/.exec(range ?? '')?.[1];
    if (from !== undefined && Number(from) < body.length) {
      headers['Content-Range'] = `bytes ${from}-${body.length - 1}/${body.length}`;
      body = body.subarray(Number(from));
    }
    headers['Content-Length'] = String(body.length);
    response.writeHead(headers['Content-Range'] === undefined ? 200 : 206, headers);
    const half = Math.floor(body.length / 2);
    if (this.cut.has(path)) response.write(body.subarray(0, half), () => response.destroy());
    else if (this.stalled.has(path) || this.stalledOnce.has(path)) {
      if (this.stalledOnce.delete(path)) this.silent.add(path);
      response.write(body.subarray(0, half));
      this.hold(path, response, () => response.end(body.subarray(half)));
    } else response.end(body);
  }
}
