// The requests of a browser context, and the two checks that V-PRIV makes on each of them (privacy.spec.ts).
//
// Where the requests are read. Playwright's events do not report every kind of request in every browser (the head of
// privacy.spec.ts says which), so there are three sources:
// - `proxy`: the context goes through an HTTP proxy that the test starts (`NetworkLog.start`), localhost included. It
//   passes a request for the site on to `vite preview`, or to a site that the test serves (`serveFrom`), and keeps its
//   method, URL, headers and whole body as they were on the wire, also when that site is down; it refuses anything else,
//   a tunnel (CONNECT: what https and WebSocket ask of a proxy) included. A request that is not addressed to a proxy is
//   not the context's: it is for a stopped site of another test, whose port the proxy got, and finds that site down.
// - `events`: Playwright's request and websocket events. A request to another site that a test expects is answered by a
//   stand-in in the browser (`standIn`), so only the events see it, and none may reach the proxy.
// - `policy`: the reports of the site's Content-Security-Policy, for the requests that it stops in the browser. They
//   never leave it, but a page or a worker that tried them is wrong all the same. The proxy asks for the reports: it adds
//   `report-uri` to the policy of the site's answers, which changes nothing in what the policy stops. A file that the
//   site's service worker answers from a kept release has the headers that the release lists, not those of the proxy
//   (src/infra/browser/release-store.ts, `storedCopy`): the tests of its routes serve a copy of the build whose own policy
//   asks for the reports (support/site.ts, `buildWithReports`).
//
// What no HTTP proxy sees: WebRTC and WebTransport (UDP), and a name looked up without a request (dns-prefetch,
// preconnect). The served build's code must not name them (`unseenApis`).
import { lookup } from 'node:dns';
import { readdirSync, readFileSync } from 'node:fs';
import { createServer, request as httpRequest, type IncomingMessage, type Server, type ServerResponse } from 'node:http';
import type { AddressInfo, LookupFunction } from 'node:net';
import { join, relative, sep } from 'node:path';
import type { BrowserContext, Request } from '@playwright/test';
import { siteHeaders } from '../../../build/headers';
import { SERVICE_WORKER_PATH } from '../../../src/domain/release';
import { REPOSITORY } from './harness-server';
import { E2E_ORIGIN } from './origin';

/**
 * The tunnels that a browser opens for itself, by Playwright project: Microsoft Edge asks its maker's services whatever
 * the page is. In the platform run of 2026-12-30 the proxy reported 336 of them, and neither the events nor the reports of
 * the site's policy, which see what a page or a worker of the site asks, reported one. Only the proxy leaves them out: a
 * request of the site to the same host is still reported by one of the two other sources.
 */
export const BROWSERS_OWN: Readonly<Record<string, readonly string[]>> = {
  msedge: ['edge.microsoft.com:443', 'www.bing.com:443'],
};

/** Where the browser sends the reports of the site's policy, as the proxy or the served build asks it to. */
export const REPORTS = '/csp-report';

/**
 * Every address of `localhost`, as a browser tries them. Where a machine has no IPv6 address but `::1`, Node's own
 * lookup for a connection leaves that one out (AI_ADDRCONFIG), but its lookup for a server does not: in CI's container
 * `vite preview` listens on `::1` alone.
 */
const everyAddress: LookupFunction = (host, options, callback) => lookup(host, { ...options, hints: 0 }, callback);

/** The build that `vite preview` serves (playwright.config.ts builds it before the tests). */
const DIST = join(REPOSITORY, 'web/app/dist');

/** The paths that a build (by default the served one) has as files. `_headers` is the host's configuration, not a file of the site. */
export function sitePaths(dist = DIST): ReadonlySet<string> {
  const files = readdirSync(dist, { recursive: true, withFileTypes: true }).filter((entry) => entry.isFile());
  const paths = files.map((file) => `/${relative(dist, join(file.parentPath, file.name)).split(sep).join('/')}`);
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
 * The names of the headers that the three browsers (Playwright 1.65) put on the requests of the site by themselves: those
 * that the tests of V-PRIV saw, no others. Any other name fails, Cookie and Referer (public/_headers: no-referrer) among
 * them. A file that the browser has from the site it may ask for again with what the site said of it (`conditions`): its
 * service worker's script, and in a context whose HTTP cache is on (`watch`) any file.
 */
const BROWSER_HEADERS = new Set([
  'accept',
  'accept-encoding',
  'accept-language',
  'cache-control',
  'connection',
  'host',
  'origin',
  'pragma',
  'priority',
  'proxy-connection',
  'sec-ch-ua',
  'sec-ch-ua-mobile',
  'sec-ch-ua-platform',
  'sec-fetch-dest',
  'sec-fetch-mode',
  'sec-fetch-site',
  'sec-fetch-user',
  'upgrade-insecure-requests',
  'user-agent',
]);

/**
 * Those that they put on the request of the service worker's script only, with the values that they may have. After a visit
 * the browser asks by itself whether the script has changed: from the site or from the script, never from a page's address.
 */
const SERVICE_WORKER_HEADERS: Readonly<Record<string, readonly string[]>> = {
  'service-worker': ['script'],
  referer: [`${E2E_ORIGIN}/`, `${E2E_ORIGIN}${SERVICE_WORKER_PATH}`],
};

/** Where a request was read (the head of this file). */
export type Source = 'proxy' | 'events' | 'policy';

interface SentRequest {
  readonly seenBy: Source;
  readonly method: string;
  readonly url: string;
  readonly headers: ReadonlyArray<readonly [string, string]>;
  readonly body: Buffer;
}

/** What is wrong with a request, or with a text of a page that Google's tag reads (`seenBy: 'page'`, `watchPlaces`). */
export interface Problem {
  readonly check: 'allow-list' | 'marker';
  readonly seenBy: Source | 'page';
  readonly what: string;
}

export interface Answer {
  /** The headers that the app itself puts on the request, by their lower-case names: each has exactly this value. */
  readonly asks?: Readonly<Record<string, string>>;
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
  `${sent.method} ${sent.url.slice(0, 300)}${sent.body.length > 0 ? ` (body: ${sent.body.toString('latin1').slice(0, 100)})` : ''}`;

/** A message's headers (Node's flat list of names and values) without those that concern one connection only. */
const endToEnd = (raw: readonly string[]): string[] =>
  raw.filter((_, i) => !/^(?:proxy-connection|connection|keep-alive|transfer-encoding)$/i.test(raw[i - (i % 2)]!));

/** The headers of an answer of the site, as `endToEnd`, whose policy asks for reports, where it does not already. */
const reporting = (raw: readonly string[]): string[] =>
  endToEnd(raw).map((text, i, all) => {
    const policy = i % 2 === 1 && /^content-security-policy$/i.test(all[i - 1]!);
    return policy && !text.includes(`report-uri ${REPORTS}`) ? `${text}; report-uri ${REPORTS}` : text;
  });

/** The request that a policy's report is about, or undefined where `body` is no such report. */
function stopped(body: Buffer): SentRequest | undefined {
  try {
    const report = (JSON.parse(body.toString()) as { 'csp-report': Record<string, string> })['csp-report'];
    return { seenBy: 'policy', method: `(${report['effective-directive']})`, url: report['blocked-uri']!, headers: [], body: Buffer.alloc(0) };
  } catch {
    return undefined;
  }
}

export class NetworkLog {
  private readonly sent: SentRequest[] = [];
  /** The requests to another site that a stand-in answered, or that nothing expected, in the order they were made. */
  readonly away: string[] = [];
  /** The texts of the pages that Google's tag reads (`watchPlaces`) and their addresses, each with where it was. */
  private readonly places: string[] = [];
  private readonly standIns = new Map<string, Answer>();
  /** Files that the proxy serves at the site's address (the control test's workers). */
  private readonly extra = new Map<string, string>();
  /** The ETag and date that the site gave each of its files: a browser that has a file asks with them whether it has changed. */
  private readonly conditions = new Map<string, { readonly 'if-none-match': string[]; readonly 'if-modified-since': string[] }>();
  /** Whether `watch` routes the requests of the context, which turns its HTTP cache off. */
  private routed = true;
  /** Where the proxy sends the requests for the site, and the files that the site has. */
  private upstream = E2E_ORIGIN;
  /** Undefined: those of the served build, read at the first check (a unit test has no build). */
  private paths: ReadonlySet<string> | undefined;
  private readonly server: Server;
  private checked = 0;
  private placesChecked = 0;

  private constructor(
    private readonly markers: Markers,
    private readonly own: readonly string[],
  ) {
    this.server = createServer((request, response) => {
      const url = request.url ?? '';
      // A browser asks a proxy with the whole address (RFC 9112, 3.2.2), also for a page's request to the proxy's own port. A
      // path alone is what a site is asked: by the proxy or the browser of another test, for a site that it has stopped.
      if (url.startsWith('/')) {
        request.socket.destroy();
        return;
      }
      const body: Buffer[] = [];
      request.on('data', (chunk: Buffer) => body.push(chunk));
      request.on('error', () => this.keep(request, url, Buffer.concat(body)));
      // Answered only once the whole request has come and is kept: a browser may send the body after the headers, and an
      // answer (or its end, with the site down) before the body would lose it.
      request.on('end', () => {
        const whole = Buffer.concat(body);
        this.keep(request, url, whole);
        this.answer(request, response, url, whole);
      });
    });
    for (const event of ['connect', 'upgrade'] as const) {
      this.server.on(event, (request, socket) => {
        this.keep(request, request.url ?? '', Buffer.alloc(0));
        socket.on('error', () => undefined);
        socket.end('HTTP/1.1 403 Forbidden\r\nContent-Length: 0\r\nConnection: close\r\n\r\n');
      });
    }
  }

  /** Starts the proxy; `own` are the tunnels that the browser opens for itself (`BROWSERS_OWN`). Give its address to the context (`proxy`), then `watch` the context before it opens a page. */
  static async start(markers: Markers, own: readonly string[] = []): Promise<NetworkLog> {
    const log = new NetworkLog(markers, own);
    await new Promise<void>((resolve, reject) => {
      log.server.once('error', reject);
      log.server.listen(0, '127.0.0.1', resolve);
    });
    return log;
  }

  get proxy(): { readonly server: string } {
    return { server: `http://127.0.0.1:${(this.server.address() as AddressInfo).port}` };
  }

  /**
   * Reads the events of `context`: its requests, its WebSockets, and the texts of its pages that Google's tag reads (`watchPlaces`).
   * It routes the context's requests to other sites to their stand-ins, unless `routed` is false: in Chromium any route turns
   * the HTTP cache off, so that every request of a page asks past it (cache mode `reload`), and the site's service worker
   * then leaves all of them to the network (src/infra/service-worker/rules.ts). The routes of the service worker need it
   * as a user's browser has it. Without a route no request to another site has a stand-in, and Chromium's events give the
   * headers of a request as the page made it, a Referer that the site's policy then drops among them: check 1 then reads
   * the headers of what leaves the browser from the proxy alone.
   */
  async watch(context: BrowserContext, routed = true): Promise<void> {
    this.routed = routed;
    context.on('request', (request) => this.event(request));
    context.on('page', (page) => {
      page.on('websocket', (socket) => this.sent.push({ seenBy: 'events', method: 'WebSocket', url: socket.url(), headers: [], body: Buffer.alloc(0) }));
      page.on('framenavigated', (frame) => this.places.push(`address: ${frame.url()}`));
    });
    await context.exposeBinding('__privacyPlace', (_, text: string) => void this.places.push(text));
    await context.addInitScript(watchPlaces);
    if (!routed) return;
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

  /**
   * From now on the requests for the site go to the site at `origin` that the test serves (support/site.ts), which can deploy
   * another build or be down. The browser still sees them as the site's. A file of any of `builds` is a file of the site.
   */
  serveFrom(origin: string, builds: readonly string[]): void {
    this.upstream = origin;
    this.paths = new Set(builds.flatMap((build) => [...sitePaths(build)]));
  }

  /** Serves `code` as a script at `path` of the site. */
  serveScript(path: string, code: string): void {
    this.extra.set(path, code);
  }

  /** What is wrong with the requests and places since the last call; nothing is what V-PRIV asks for. */
  take(): Problem[] {
    const sent = this.sent.slice(this.checked);
    const places = this.places.slice(this.placesChecked);
    this.checked = this.sent.length;
    this.placesChecked = this.places.length;
    return [
      ...sent.flatMap((request) => [...this.refused(request), ...this.marked(request)]),
      ...places.flatMap((place) =>
        this.markers.in(place).map((marker) => ({ check: 'marker', seenBy: 'page', what: `${marker} in the ${place.slice(0, 300)}` }) as const),
      ),
    ];
  }

  async stop(): Promise<void> {
    this.server.closeAllConnections();
    await new Promise((resolve) => this.server.close(resolve));
  }

  /** Check 1: why a request is none of those that the site makes. */
  private refused(request: SentRequest): Problem[] {
    if (request.seenBy === 'policy') return [{ check: 'allow-list', seenBy: 'policy', what: `${describe(request)}: the site's policy stopped it` }];
    if (request.seenBy === 'proxy' && request.method === 'CONNECT' && this.own.includes(request.url)) return [];
    const reasons: string[] = [];
    const site = isSite(request.url);
    if (site) {
      const { pathname, search } = new URL(request.url);
      if (search !== '' || request.url.includes('?')) reasons.push('it has a query');
      if (pathname !== '/' && !(this.paths ??= sitePaths()).has(pathname)) reasons.push('the build has no such file');
    } else if (!this.standIns.has(request.url)) reasons.push('it goes to another site and nothing asked for it');
    else if (request.seenBy === 'proxy') reasons.push('it left the browser past its stand-in');
    if (request.method !== 'GET' && request.method !== 'HEAD') reasons.push(`its method is ${request.method}`);
    if (request.body.length > 0) reasons.push('it has a body');
    const asks = site ? undefined : this.standIns.get(request.url)?.asks;
    const path = site ? new URL(request.url).pathname : undefined;
    const file: Readonly<Record<string, readonly string[]>> | undefined =
      path === undefined ? undefined : { ...(path === SERVICE_WORKER_PATH ? SERVICE_WORKER_HEADERS : {}), ...this.conditions.get(path) };
    const allowed = (name: string, value: string): boolean =>
      BROWSER_HEADERS.has(name) || asks?.[name] === value || file?.[name]?.includes(value) === true;
    const sent = request.seenBy === 'events' && !this.routed ? [] : request.headers;
    const names = sent.filter(([name, value]) => !allowed(name.toLowerCase(), value)).map(([name]) => name.toLowerCase());
    if (names.length > 0) reasons.push(`it has the header ${[...new Set(names)].join(', ')}`);
    return reasons.length === 0 ? [] : [{ check: 'allow-list', seenBy: request.seenBy, what: `${describe(request)}: ${reasons.join(', ')}` }];
  }

  /** Check 2: the markers in a request's URL, headers and body. */
  private marked(request: SentRequest): Problem[] {
    const parts: ReadonlyArray<readonly [string, string]> = [
      ['URL', request.url],
      ...request.headers.map(([name, value]) => [`header ${name}`, `${name}: ${value}`] as const),
      ['body', request.body.toString('latin1')],
    ];
    return parts.flatMap(([part, text]) =>
      this.markers.in(text).map((marker) => ({ check: 'marker', seenBy: request.seenBy, what: `${describe(request)}: ${marker} in the ${part}` }) as const),
    );
  }

  /** Answers a request that has come whole, with `body`: itself, or as the site answers it. */
  private answer(request: IncomingMessage, response: ServerResponse, url: string, body: Buffer): void {
    if (url === `${E2E_ORIGIN}${REPORTS}`) {
      response.writeHead(204).end();
      return;
    }
    const extra = isSite(url) ? this.extra.get(new URL(url).pathname) : undefined;
    if (extra !== undefined) {
      response.writeHead(200, reporting(Object.entries({ ...siteHeaders(), 'Content-Type': 'text/javascript' }).flat())).end(extra);
      return;
    }
    if (!isSite(url)) {
      response.writeHead(403).end();
      return;
    }
    const { pathname, search } = new URL(url);
    const onward = httpRequest(
      `${this.upstream}${pathname}${search}`,
      { method: request.method, headers: endToEnd(request.rawHeaders), agent: false, lookup: everyAddress },
      (answer) => {
        const { etag, 'last-modified': modified } = answer.headers;
        if (!this.conditions.has(pathname)) this.conditions.set(pathname, { 'if-none-match': [], 'if-modified-since': [] });
        const said = this.conditions.get(pathname)!;
        if (etag !== undefined) said['if-none-match'].push(etag);
        if (modified !== undefined) said['if-modified-since'].push(modified);
        response.writeHead(answer.statusCode ?? 502, reporting(answer.rawHeaders));
        answer.pipe(response);
      },
    );
    onward.on('error', (error) => {
      // The browser says no more than that the answer is empty; a browser that has gone away is no error.
      if (!response.destroyed) console.warn(`the site did not answer the proxy of the test: ${url} (${error.message})`);
      response.destroy();
    });
    response.on('close', () => onward.destroy());
    onward.end(body);
  }

  private keep(request: IncomingMessage, url: string, body: Buffer): void {
    const report = url === `${E2E_ORIGIN}${REPORTS}` ? stopped(body) : undefined;
    if (report !== undefined) {
      this.sent.push(report);
      return;
    }
    const { rawHeaders } = request;
    const headers = rawHeaders.flatMap((name, i) => (i % 2 === 0 ? [[name, rawHeaders[i + 1]!] as const] : []));
    this.sent.push({ seenBy: 'proxy', method: request.method ?? '', url, headers, body });
  }

  private event(request: Request): void {
    const url = request.url();
    // Read from the browser's own memory: nothing is sent. `edge:` are the parts of Edge's own pages (its list of downloads,
    // shown after a download); a site's page cannot load them.
    if (/^(?:blob|data|about|edge):/.test(url)) return;
    // The browser's report of what the site's policy stopped: the proxy reads it (`stopped`).
    if (url === `${E2E_ORIGIN}${REPORTS}`) return;
    if (!isSite(url)) this.away.push(url);
    this.sent.push({
      seenBy: 'events',
      method: request.method(),
      url,
      headers: Object.entries(request.headers()),
      body: request.postDataBuffer() ?? Buffer.alloc(0),
    });
  }
}

/**
 * In each page, the texts that Google's tag reads (docs/web/analytics.md) go to the test as they are set: every state and
 * address given to history, every title, each link's address, text, file name (`download`), id and classes, and each form's
 * name, id, address and the text (or value) of its buttons. The address of the page is in the events (`watch`). Each change
 * of the page is read where it was made: the value that it replaced (`oldValue`), and, as they are when the changes are read,
 * the nodes that it adds or removes and the link, form, button or title that holds it (also one that a later change took it
 * out of). An element is read as what it is or was before a change: a link, if it has or had a link's address; a form's
 * button, if it is a button, or an input of a type that sends the form (submit, image) now or before a change, and a form
 * holds or held it, the browser ties it to one (`form`: also a form that the parser tied it to), or it has or had a `form`
 * attribute (the id of its form). The button that sends a form is also read when its submit event starts, before any
 * listener of the page (`submitter`), whatever ties it to the form. So each value that such an attribute or piece of text has
 * in the page is read, also one that the page sets for one task only (a link or button added and removed, or changed and set
 * back, also in what makes it a link or a form's button), except a tie that the parser made: no change marks it, so it is read
 * as it is when the changes are read and when the submit event starts. A text that its pieces make only together for a moment
 * is not read.
 */
function watchPlaces(): void {
  const tell = (globalThis as unknown as { __privacyPlace(text: string): Promise<void> }).__privacyPlace;
  for (const method of ['pushState', 'replaceState'] as const) {
    const original = history[method];
    history[method] = function (this: History, ...args: Parameters<History['pushState']>): void {
      void tell(`history.${method}: ${JSON.stringify(args)}`);
      original.apply(this, args);
    };
  }
  const told = new Set<string>();
  const once = (place: string | undefined, text: string | null | undefined): void => {
    if (place === undefined || text === null || text === undefined || text === '' || told.has(`${place}: ${text}`)) return;
    told.add(`${place}: ${text}`);
    void tell(`${place}: ${text}`);
  };
  /** The a and area elements that had an address before a change: links then, whatever they are now. */
  const hadAddress = new WeakSet<Node>();
  /** The inputs that had a type that sends the form (`sends`) before a change: a form's buttons then, whatever they are now. */
  const hadSendingType = new WeakSet<Node>();
  /** The elements that had a `form` attribute before a change: tied to a form then. */
  const hadFormAttribute = new WeakSet<Node>();
  /** Whether an input with the type attribute `type` sends its form when it is pressed, as the browser reads the attribute. */
  const typed = document.createElement('input');
  const sends = (type: string | null): boolean => {
    typed.setAttribute('type', type ?? '');
    return typed.type === 'submit' || typed.type === 'image';
  };
  /**
   * Whether `element` is a form's button: a button, or an input whose type sends the form now or before a change, that a form
   * holds or held (`inForm`), that the browser ties to a form (`form`), or that has or had a `form` attribute: the browser
   * ties nothing out of the page to a form by that attribute.
   */
  const isFormButton = (element: Element, inForm: boolean): boolean =>
    (element.matches('button') || (element.matches('input') && (sends(element.getAttribute('type')) || hadSendingType.has(element)))) &&
    (inForm || ('form' in element && element.form !== null) || element.hasAttribute('form') || hadFormAttribute.has(element));
  /** What Google's tag reads of a form's button. */
  const formButton: Readonly<Partial<Record<string, string>>> = { text: 'form button', value: 'form button' };
  /** What Google's tag reads of `element`, by attribute (`text`: its text), and as what; `inForm`: a form holds or held it. */
  const placesOf = (element: Element, inForm: boolean): Readonly<Partial<Record<string, string>>> =>
    element.matches('a[href], area[href]') || (element.matches('a, area') && hadAddress.has(element))
      ? { href: 'link address', text: 'link text', download: 'link file name', id: 'link id', class: 'link classes' }
      : element.matches('form')
        ? { name: 'form name', id: 'form id', action: 'form address' }
        : isFormButton(element, inForm)
          ? formButton
          : element instanceof HTMLTitleElement
            ? { text: 'document.title' }
            : {};
  /** Reads `element` at `places` (`placesOf`). */
  const readAt = (element: Element, places: Readonly<Partial<Record<string, string>>>): void => {
    for (const [name, place] of Object.entries(places)) once(place, name === 'text' ? element.textContent : element.getAttribute(name));
  };
  /** Reads the links, forms, form buttons and title in `root`, `root` itself among them; `inForm`: a form holds or held `root`. */
  const read = (root: Node, inForm: boolean): void => {
    if (!(root instanceof Element || root instanceof Document)) return;
    for (const element of [...(root instanceof Element ? [root] : []), ...root.querySelectorAll('a, area, form, button, input, title')]) {
      readAt(element, placesOf(element, inForm || element.closest('form') !== null));
    }
  };
  read(document, false);
  // Before any listener of the page: the button that sends a form, as its submit event starts.
  addEventListener(
    'submit',
    (event) => {
      if (event instanceof SubmitEvent && event.submitter !== null) readAt(event.submitter, formButton);
    },
    { capture: true },
  );
  new MutationObserver((changes) => {
    /** The nodes that each node was taken out of by these changes: what changed in it before is read there too. */
    const from = new Map<Node, Node[]>();
    for (const { target, removedNodes, attributeName, oldValue } of changes) {
      if (attributeName === 'href' && oldValue !== null) hadAddress.add(target);
      if (attributeName === 'type' && sends(oldValue)) hadSendingType.add(target);
      if (attributeName === 'form' && oldValue !== null) hadFormAttribute.add(target);
      for (const node of removedNodes) from.set(node, [...(from.get(node) ?? []), target]);
    }
    for (const { type, target, addedNodes, removedNodes, attributeName, oldValue } of changes) {
      const above = new Set<Node>([target]);
      for (const node of above) for (const next of [node.parentNode, ...(from.get(node) ?? [])]) if (next !== null) above.add(next);
      const holders = [...above].filter((node): node is Element => node instanceof Element);
      const inForm = holders.some((holder) => holder.matches('form'));
      /** Where the text of the changed node is read: as the text of the link, button or title that holds it. */
      const texts = holders.flatMap((holder) => placesOf(holder, inForm).text ?? []);
      for (const holder of holders) if (Object.keys(placesOf(holder, inForm)).length > 0) read(holder, inForm);
      for (const node of [...addedNodes, ...removedNodes]) {
        read(node, inForm);
        if (!(node instanceof Comment)) for (const place of texts) once(place, node.textContent);
      }
      if (type === 'attributes' && target instanceof Element) once(placesOf(target, inForm)[attributeName ?? ''], oldValue);
      if (type === 'characterData' && !(target instanceof Comment)) for (const place of texts) once(place, oldValue);
    }
  }).observe(document, {
    subtree: true,
    childList: true,
    characterData: true,
    characterDataOldValue: true,
    attributes: true,
    attributeOldValue: true,
    attributeFilter: ['href', 'download', 'id', 'class', 'name', 'action', 'value', 'type', 'form'],
  });
}
