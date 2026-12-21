// The requests of a browser context, and the two checks that V-PRIV makes on each of them (privacy.spec.ts).
//
// Where the requests are read. Playwright's events do not report every kind of request in every browser (see "What the
// events miss" in privacy.spec.ts), so they are not the only source: the context goes through an HTTP proxy that the test
// starts (`NetworkLog.start`), localhost included. The proxy passes a request for the site on to `vite preview` and
// keeps its method, URL, headers and whole body as they were on the wire; it refuses anything else, a tunnel (CONNECT:
// what https and WebSocket ask of a proxy) included. A request to another site that a test expects is answered by a
// stand-in in the browser (`standIn`), so it is seen by the events, and none may reach the proxy.
//
// What no HTTP proxy sees: WebRTC and WebTransport (UDP), and a name looked up without a request (dns-prefetch,
// preconnect). The served build's code must not name them (`unseenApis`).
import { readdirSync, readFileSync } from 'node:fs';
import { createServer, request as httpRequest, type IncomingMessage, type Server } from 'node:http';
import type { AddressInfo } from 'node:net';
import { join, relative, sep } from 'node:path';
import type { BrowserContext, Request } from '@playwright/test';
import { siteHeaders } from '../../../build/headers';
import { REPOSITORY } from './harness-server';
import { E2E_ORIGIN } from './origin';

/** The build that `vite preview` serves (playwright.config.ts builds it before the tests). */
const DIST = join(REPOSITORY, 'web/app/dist');

/** The paths that the served build has as files. `_headers` is the host's configuration, not a file of the site. */
export function sitePaths(): ReadonlySet<string> {
  const files = readdirSync(DIST, { recursive: true, withFileTypes: true }).filter((entry) => entry.isFile());
  const paths = files.map((file) => `/${relative(DIST, join(file.parentPath, file.name)).split(sep).join('/')}`);
  return new Set(paths.filter((path) => path !== '/_headers'));
}

/** What a page or a worker could send that neither the events nor the proxy sees, where the build's code names it. */
export function unseenApis(): string[] {
  const code = [...sitePaths()].filter((path) => /\.(?:html|js|css|svg)$/.test(path));
  return code.flatMap((path) =>
    [...readFileSync(join(DIST, path), 'utf8').matchAll(/RTCPeerConnection|WebTransport|dns-prefetch|preconnect/g)].map((match) => `${path}: ${match[0]}`),
  );
}

/**
 * The names of the headers that the three browsers put on a request of the site by themselves. Any other name fails:
 * Cookie and Referer (public/_headers: no-referrer) among them.
 */
const BROWSER_HEADERS = new Set([
  'accept',
  'accept-encoding',
  'accept-language',
  'cache-control',
  'connection',
  'host',
  'if-modified-since',
  'if-none-match',
  'origin',
  'pragma',
  'priority',
  'proxy-connection',
  'te',
  'upgrade-insecure-requests',
  'user-agent',
]);
const isBrowserHeader = (name: string): boolean => BROWSER_HEADERS.has(name) || /^sec-(?:ch-ua|fetch-|gpc|purpose)/.test(name);

export interface SentRequest {
  /** `wire`: the proxy got it. `event`: Playwright reported it. */
  readonly seenBy: 'wire' | 'event';
  readonly method: string;
  readonly url: string;
  readonly headers: ReadonlyArray<readonly [string, string]>;
  readonly body: Buffer;
}

export interface Answer {
  readonly status?: number;
  readonly headers?: Readonly<Record<string, string>>;
  readonly body: string | Buffer;
}

const COMPLEMENT: Readonly<Record<string, string>> = { A: 'T', C: 'G', G: 'C', T: 'A' };
const reverseComplement = (residues: string): string => [...residues].reverse().map((letter) => COMPLEMENT[letter]!).join('');

/** The characters that `text` has in the base64 of any longer text that holds it: one string per position modulo 3. */
function base64Cores(text: string): string[] {
  return [0, 1, 2].map((before) => {
    const encoded = Buffer.concat([Buffer.alloc(before), Buffer.from(text)]).toString('base64');
    return encoded.slice(Math.ceil((before * 8) / 6), Math.floor(((before + text.length) * 8) / 6));
  });
}

/** `text` percent-decoded byte by byte (a malformed `%` stays), with a form's `+` as a space. */
const percentDecoded = (text: string): string =>
  text.replace(/\+/g, ' ').replace(/%([0-9a-f]{2})/gi, (_, hex: string) => String.fromCharCode(Number.parseInt(hex, 16)));

/** The marker strings of a test, looked for in any text in the forms that a leak could take. */
export class Markers {
  private readonly plain: ReadonlyArray<readonly [string, string]>;
  private readonly encoded: ReadonlyArray<readonly [string, string]>;

  /** `texts` as they are planted; those that are nucleotide sequences are looked for as their reverse complement too. */
  constructor(texts: readonly string[]) {
    const all = texts.flatMap((text) => (/^[ACGT]+$/.test(text) ? [text, reverseComplement(text)] : [text]));
    this.plain = all.map((text) => [text, text.toLowerCase()]);
    this.encoded = all.flatMap((text) =>
      [...new Set([text, text.toLowerCase(), text.toUpperCase()])].flatMap(base64Cores).map((core) => [text, core] as const),
    );
  }

  /** The markers that `text` holds: as they are (in any case), percent-encoded (once or twice), or in base64 or base64url. */
  in(text: string): string[] {
    const decoded = percentDecoded(text);
    const forms = [text, decoded, percentDecoded(decoded)];
    const found = forms.flatMap((form) => {
      const lower = form.toLowerCase();
      const base64 = form.replace(/-/g, '+').replace(/_/g, '/');
      return [
        ...this.plain.filter(([, plain]) => lower.includes(plain)).map(([marker]) => marker),
        // `percentDecoded` turns the `+` of base64 into a space: the forms before it keep it.
        ...this.encoded.filter(([, core]) => base64.includes(core)).map(([marker]) => `${marker} (base64)`),
      ];
    });
    return [...new Set(found)];
  }
}

const isSite = (url: string): boolean => URL.canParse(url) && new URL(url).origin === E2E_ORIGIN;
const describe = (sent: SentRequest): string =>
  `${sent.method} ${sent.url.slice(0, 300)}${sent.body.length > 0 ? ` (body: ${sent.body.toString('latin1').slice(0, 100)})` : ''}, seen by ${sent.seenBy === 'wire' ? 'the proxy' : "Playwright's events"}`;

/** A message's headers (Node's flat list of names and values) without those that concern one connection only. */
const endToEnd = (raw: readonly string[]): string[] =>
  raw.filter((_, i) => !/^(?:proxy-connection|connection|keep-alive|transfer-encoding)$/i.test(raw[i - (i % 2)]!));

export class NetworkLog {
  readonly sent: SentRequest[] = [];
  /** The requests to another site that a stand-in answered, or that nothing expected, in the order they were made. */
  readonly away: string[] = [];
  /** document.title, the address and history's entries, each text that they had, with where it was. */
  private readonly places: string[] = [];
  private readonly standIns = new Map<string, Answer>();
  /** Files that the proxy serves at the site's address (the control test's workers). */
  private readonly extra = new Map<string, string>();
  private readonly paths = sitePaths();
  private readonly server: Server;
  private checked = 0;
  private placesChecked = 0;

  private constructor(private readonly markers: Markers) {
    this.server = createServer((request, response) => {
      const url = request.url ?? '';
      const body: Buffer[] = [];
      request.on('data', (chunk: Buffer) => body.push(chunk));
      request.on('end', () => this.keep(request, url, Buffer.concat(body)));
      request.on('error', () => this.keep(request, url, Buffer.concat(body)));
      const extra = isSite(url) ? this.extra.get(new URL(url).pathname) : undefined;
      if (extra !== undefined) {
        response.writeHead(200, { ...siteHeaders(), 'Content-Type': 'text/javascript' }).end(extra);
        return;
      }
      if (!isSite(url)) {
        response.writeHead(403).end();
        return;
      }
      const { pathname, search } = new URL(url);
      const onward = httpRequest(
        `${E2E_ORIGIN}${pathname}${search}`,
        { method: request.method, headers: endToEnd(request.rawHeaders), agent: false },
        (answer) => {
          response.writeHead(answer.statusCode ?? 502, endToEnd(answer.rawHeaders));
          answer.pipe(response);
        },
      );
      onward.on('error', () => response.destroy());
      response.on('close', () => onward.destroy());
      request.pipe(onward);
    });
    for (const event of ['connect', 'upgrade'] as const) {
      this.server.on(event, (request, socket) => {
        this.keep(request, request.url ?? '', Buffer.alloc(0));
        socket.on('error', () => undefined);
        socket.end('HTTP/1.1 403 Forbidden\r\nContent-Length: 0\r\nConnection: close\r\n\r\n');
      });
    }
  }

  /** Starts the proxy. Give its address to the context (`proxy`), then `watch` the context before it opens a page. */
  static async start(markers: Markers): Promise<NetworkLog> {
    const log = new NetworkLog(markers);
    await new Promise<void>((resolve, reject) => {
      log.server.once('error', reject);
      log.server.listen(0, '127.0.0.1', resolve);
    });
    return log;
  }

  get proxy(): { readonly server: string } {
    return { server: `http://127.0.0.1:${(this.server.address() as AddressInfo).port}` };
  }

  /** Reads the events of `context`: its requests, its WebSockets, and what its pages put in their title, address and history. */
  async watch(context: BrowserContext): Promise<void> {
    context.on('request', (request) => this.event(request));
    context.on('page', (page) => {
      page.on('websocket', (socket) => this.sent.push({ seenBy: 'event', method: 'WebSocket', url: socket.url(), headers: [], body: Buffer.alloc(0) }));
      page.on('framenavigated', (frame) => this.places.push(`address: ${frame.url()}`));
    });
    await context.exposeBinding('__privacyPlace', (_, text: string) => void this.places.push(text));
    await context.addInitScript(watchPlaces);
    await context.route(
      (url) => /^https?:$/.test(url.protocol) && url.origin !== E2E_ORIGIN,
      async (route) => {
        const answer = this.standIns.get(route.request().url());
        if (answer === undefined) await route.abort();
        else await route.fulfill({ status: answer.status ?? 200, headers: { 'Access-Control-Allow-Origin': '*', ...answer.headers }, body: answer.body });
      },
    );
  }

  /** From now on a request to exactly `url` is expected, and gets `answer`. */
  standIn(url: string, answer: Answer): void {
    this.standIns.set(url, answer);
  }

  /** Serves `code` as a script at `path` of the site. */
  serveScript(path: string, code: string): void {
    this.extra.set(path, code);
  }

  /** What is wrong with the requests and places since the last call, one line each; none is what V-PRIV asks for. */
  take(): string[] {
    const sent = this.sent.slice(this.checked);
    const places = this.places.slice(this.placesChecked);
    this.checked = this.sent.length;
    this.placesChecked = this.places.length;
    return [
      ...sent.flatMap((request) => [...this.refused(request), ...this.marked(request)]),
      ...places.flatMap((place) => this.markers.in(place).map((marker) => `marker ${marker} in the page's ${place.slice(0, 300)}`)),
    ];
  }

  async stop(): Promise<void> {
    this.server.closeAllConnections();
    await new Promise((resolve) => this.server.close(resolve));
  }

  /** Check 1: why a request is none of those that the site makes. */
  private refused(request: SentRequest): string[] {
    const reasons: string[] = [];
    const site = isSite(request.url);
    if (site) {
      const { pathname, search } = new URL(request.url);
      if (search !== '' || request.url.includes('?')) reasons.push('it has a query');
      if (pathname !== '/' && !this.paths.has(pathname)) reasons.push('the build has no such file');
    } else if (!this.standIns.has(request.url)) reasons.push('it goes to another site and nothing asked for it');
    else if (request.seenBy === 'wire') reasons.push('it left the browser past its stand-in');
    if (request.method !== 'GET' && request.method !== 'HEAD') reasons.push(`its method is ${request.method}`);
    if (request.body.length > 0) reasons.push('it has a body');
    const names = request.headers.map(([name]) => name.toLowerCase()).filter((name) => !isBrowserHeader(name));
    if (names.length > 0) reasons.push(`it has the header ${[...new Set(names)].join(', ')}`);
    return reasons.length === 0 ? [] : [`not allowed, ${reasons.join(', ')}: ${describe(request)}`];
  }

  /** Check 2: the markers in a request's URL, headers and body. */
  private marked(request: SentRequest): string[] {
    const parts: ReadonlyArray<readonly [string, string]> = [
      ['URL', request.url],
      ...request.headers.map(([name, value]) => [`header ${name}`, `${name}: ${value}`] as const),
      ['body', request.body.toString('latin1')],
    ];
    return parts.flatMap(([part, text]) => this.markers.in(text).map((marker) => `marker ${marker} in the ${part}: ${describe(request)}`));
  }

  private keep(request: IncomingMessage, url: string, body: Buffer): void {
    const { rawHeaders } = request;
    const headers = rawHeaders.flatMap((name, i) => (i % 2 === 0 ? [[name, rawHeaders[i + 1]!] as const] : []));
    this.sent.push({ seenBy: 'wire', method: request.method ?? '', url, headers, body });
  }

  private event(request: Request): void {
    const url = request.url();
    // Read from the browser's own memory: nothing is sent.
    if (/^(?:blob|data|about):/.test(url)) return;
    if (!isSite(url)) this.away.push(url);
    this.sent.push({
      seenBy: 'event',
      method: request.method(),
      url,
      headers: Object.entries(request.headers()),
      body: request.postDataBuffer() ?? Buffer.alloc(0),
    });
  }
}

/** In each page: every state and address given to history, and every title, go to the test as they are set. */
function watchPlaces(): void {
  const tell = (globalThis as unknown as { __privacyPlace(text: string): Promise<void> }).__privacyPlace;
  for (const method of ['pushState', 'replaceState'] as const) {
    const original = history[method];
    history[method] = function (this: History, ...args: Parameters<History['pushState']>): void {
      void tell(`history.${method}: ${JSON.stringify(args)}`);
      original.apply(this, args);
    };
  }
  let title: string | undefined;
  new MutationObserver(() => {
    if (document.title === title) return;
    title = document.title;
    void tell(`document.title: ${title}`);
  }).observe(document, { subtree: true, childList: true, characterData: true });
}
