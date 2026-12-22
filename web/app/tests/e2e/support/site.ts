// A built site for analytics.spec.ts: a server of one test that sends the files of a built site with the headers of its
// _headers, as Cloudflare does.
import { cpSync, existsSync, readFileSync, statSync, writeFileSync } from 'node:fs';
import { createServer, type Server, type ServerResponse } from 'node:http';
import type { AddressInfo } from 'node:net';
import { basename, extname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { analyticsTag } from '../../../build/analytics';
import { HEADERS_FILE, parseHeadersFile, pathHeaders } from '../../../build/headers';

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

/** Makes in `to` the site that the build in `from` gives with the measurement ID `id` of Google Analytics (build/analytics.ts). */
export function buildWithAnalytics(from: string, to: string, id: string): void {
  cpSync(from, to, { recursive: true });
  const page = join(to, 'index.html');
  writeFileSync(page, readFileSync(page, 'utf8').replace('</head>', `${analyticsTag(id)}</head>`));
}

export class DeployedSite {
  private server: Server | undefined;
  private port = 0;

  /** `dist`: the folder of the built site. */
  constructor(readonly dist: string) {}

  get origin(): string {
    return `http://localhost:${this.port}`;
  }

  async start(): Promise<void> {
    const server = createServer((request, response) => {
      this.answer(new URL(request.url ?? '/', 'http://localhost').pathname, response);
    });
    await new Promise<void>((resolve, reject) => {
      server.once('error', reject);
      server.listen(0, 'localhost', resolve);
    });
    this.port = (server.address() as AddressInfo).port;
    this.server = server;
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

  private answer(path: string, response: ServerResponse): void {
    const rules = parseHeadersFile(readFileSync(join(this.dist, HEADERS), 'utf8'));
    const headers: Record<string, string> = { 'Cache-Control': 'public, max-age=0, must-revalidate', ...pathHeaders(path, rules) };
    const file = join(this.dist, path === '/' ? 'index.html' : decodeURIComponent(path));
    if (!existsSync(file) || !statSync(file).isFile()) {
      response.writeHead(404, { ...headers, 'Content-Type': 'text/plain' }).end('not found');
      return;
    }
    const body = readFileSync(file);
    headers['Content-Type'] ??= TYPES[extname(file)] ?? 'application/octet-stream';
    headers['Content-Length'] = String(body.length);
    response.writeHead(200, headers).end(body);
  }
}
