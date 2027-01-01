// V-PRIV (docs/losat_web_gui_plan.md section 5.10, docs/web/losat_web_design_v0.1.md sections 13.1, 13.3 and 13.4,
// web/AGENTS.md rule 4): nothing that the user gives the app leaves the browser, except the accession, the taxonomy ID or
// the public file's URL of a fetch that the user asked for (and, for a download that stopped, the byte from which the rest is
// asked for), to the sites of the policy's connect-src.
//
// Two checks read every request of a test's context (support/network-log.ts), and neither relies on the other:
// 1. allow-list: a request to the site is a GET or HEAD of `/` or of a file of the served build, with no query, no body and
//    no header but the browsers' own; a request to another site is exactly a URL that the test expects, and any header
//    that the app adds to it is one that the test names with its value (the Range of the rest of a WindowMasker file, no
//    other). Two kinds of header are allowed on a file of the site, each with given values only: those that browsers put
//    on the request of the service worker's script (Service-Worker, and a Referer of the site or of the script), on that
//    file alone; and If-None-Match or If-Modified-Since, with which a browser asks whether a file that it has has changed,
//    on any file, with exactly the ETag or date that the site gave that file. It does not depend on how a leak would be
//    written. Left out is what Microsoft Edge itself asks, whatever the page is: its own tunnels at the proxy (network-log.ts,
//    BROWSERS_OWN) and the parts of its `edge:` pages in the events.
// 2. marker: the unusual strings that the tests give the app (support/privacy.ts, MARKER) are in no request's URL, headers
//    or body, plain, percent-encoded, in base64 or as the reverse complement, nor in the texts of a page that Google's tag
//    reads: document.title, the address, history, a link's address, text, file name, id and classes, and a form's name, id,
//    address and the text of its buttons (each button, and each input that sends the form, in it or tied to it, and the one
//    that sends the form, as its submit event starts), also of one that the page sets for one task only (adds and removes,
//    or changes and sets back, also in what makes it a link or a form's button, except a tie that the parser makes: that
//    one only as its submit event starts).
// `control` sends each kind of request with a marker, and each check must report it; the test after it proves that a
// problem that a test does not read fails that test.
//
// What Playwright's events do not say (its browsers of 1.65), and what does:
// - A service worker's requests, in Firefox and WebKit, and in Firefox the script of a worker that a worker starts: the
//   proxy has them. Of a service worker's request to another site it sees the site's name, not the path.
// - What the site's policy stops: the policy's reports say it, for pages and workers, also for those that the site's service
//   worker answers from a kept release, as their build asks for the reports itself (support/privacy.ts, `site`). WebKit
//   reports nothing of what the policy stops in a worker. That request does not leave the browser, and the other two
//   browsers report it.
// - A WebSocket's address is in the events of the three browsers. In Chromium and Firefox the proxy sees only that the
//   page asks for a tunnel to the site, which check 1 refuses.
// - WebRTC, WebTransport and names looked up ahead (dns-prefetch, preconnect) are in no source: the build's code must not
//   name them (`unseenApis`).
//
// The routes of section 5.10, and the file that covers each (a test that needs the engine is skipped in a build without it):
// - opening the page, its tabs, and a reload of the empty page, which the site's service worker answers; "Getting started"
//   and a whole self-test: this file.
// - a search completed, cancelled, failed; files and options that are refused, `-remote` among them; the regions; a database
//   made from the subject; the results' filters and every download; "Save settings", "Load settings" and "Edit Search"; the
//   file of -export_search_strategy and of -import_search_strategy; a reload after a run; the
//   sequences of a database's subjects: privacy-search.spec.ts.
// - the tools, their downloads, a tool run that fails, `-rid` refused, and PSI-BLAST's PSSM files: privacy-tools.spec.ts.
// - every text box and file picker of each tab and mode, and a file dropped on it; a database's files, a list of its filters,
//   the repeats, the file of -conffile, the files of a tool's run directory: privacy-inputs.spec.ts.
// - the fetches (accession, Example, WindowMasker counts of a taxonomy ID): privacy-fetch.spec.ts.
// - use without a network (opening LOSAT, a search and every download of its results with the site down), and an update (the
//   new service worker installs and takes over, and Update opens the new release): privacy-update.spec.ts. Of the site's
//   service worker, this file reads what opening the page and its reload make it and the page ask for.
// - the visit count: only a site built with a measurement ID loads Google Analytics' standard tag, and hands it that ID
//   alone (web/AGENTS.md rule 4, docs/web/analytics.md). What the page asks of Google then: analytics.spec.ts, with a
//   stand-in for the tag. V-PRIV does not run that route: no test reads what Google's own tag sends. Check 2 keeps what
//   the user gives out of the texts of the page that the tag reads (docs/web/analytics.md).
// - notes: the app has none.
import { expect } from '@playwright/test';
import { TUTORIAL_TITLE } from '../../src/application/tutorial-words';
import { SERVICE_WORKER_PATH } from '../../src/domain/release';
import { BUILD_HAS_ENGINE, ORIGIN } from './support/browser';
import { navigate, reload } from './support/navigate';
import { unseenApis, type Problem } from './support/network-log';
import { offlineReady } from './support/offline';
import { MARKER, test } from './support/privacy';
import { described, openSearch, type DescribedPanel } from './support/search';

test.setTimeout(120_000);
// As a user's browser: the page registers the site's service worker and downloads the release to keep. Of the other files
// of V-PRIV, privacy-update.spec.ts does too; the rest run without it, as the specs do by default (playwright.config.ts).
test.use({ serviceWorkers: 'allow' });

// As a user's browser: with its HTTP cache, which any route of the context turns off in Chromium; the service worker then
// leaves every request to the network (network-log.ts, `watch`). Nothing here asks another site. The site is the one that
// the test serves, whose build asks for the reports of its policy, so that the page of the reload reports them too.
test.describe(() => {
  test.use({ routed: false });

  test('opening the page', async ({ page, net, site }) => {
    /** Chooses each mode of the panel shown (its stage or tool in WindowMasker and Masking), and says how many it has. */
    const chooseModes = async (): Promise<number> => {
      const panel = page.locator('[data-describe]:visible');
      const id = (await panel.getAttribute('data-testid')) as DescribedPanel;
      await described(page, id);
      const modes = await panel.locator('.program-tabs').getByRole('radio').all();
      for (const mode of modes) {
        await mode.check();
        await described(page, id);
      }
      return modes.length;
    };

    await openSearch(page);
    expect(await chooseModes()).toBeGreaterThan(1);
    await page.getByTestId('tab-results').click();
    await expect(page.getByTestId('results-panel')).toBeVisible();
    await page.getByTestId('tab-tools').click();
    const tools = await page.getByRole('tablist', { name: 'Tools' }).getByRole('tab').all();
    expect(tools.length).toBeGreaterThan(1);
    for (const tool of tools) {
      await tool.click();
      await expect(tool).toHaveAttribute('aria-selected', 'true');
      await chooseModes();
    }
    // Until the whole release is downloaded, the service worker asks the site for a page that reloads, and WebKit puts the
    // address of the worker's script on that request. Then the service worker answers the reload from the kept release.
    await offlineReady(page);
    const asked = site.asked.length;
    await reload(page);
    await described(page);
    expect(site.asked.slice(asked), 'what the reload asked of the site').not.toContain('/');
    expect(net.take()).toEqual([]);
    expect(unseenApis(), 'code for requests that no source sees').toEqual([]);
  });
});

test('"Getting started" and a whole self-test', async ({ page, net }) => {
  test.skip(!BUILD_HAS_ENGINE, 'the self-test searches on the engine (engine build)');
  test.setTimeout(240_000);
  await openSearch(page);
  await page.getByRole('banner').getByRole('button', { name: TUTORIAL_TITLE }).click();
  await expect(page.getByTestId('getting-started-panel')).toBeVisible();
  await page.getByTestId('self-test').click();
  await page.getByTestId('self-test-start').click();
  await expect(page.getByTestId('self-test-panel')).toHaveAttribute('data-status', 'finished', { timeout: 180_000 });
  await expect(page.getByTestId('self-test-summary')).toHaveText(/^All \d+ searches gave the outputs of NCBI BLAST\+/);
  expect(net.take()).toEqual([]);
});

const WORKER = '/leak-worker.js';
const NESTED_WORKER = '/leak-nested-worker.js';
const SERVICE_WORKER = '/leak-service-worker.js';

interface Leak {
  /** Runs in the page: sends `marker` to `address`, which names the leak's kind, or puts it where no request is. */
  readonly send: (to: { readonly address: string; readonly marker: string }) => void;
  /** The reports of it that must come, each `<check> <source>`, or `<check>` where the source depends on the browser. */
  readonly reports: readonly string[];
  /** What its reports have in their text, where that is not its address. */
  readonly names?: RegExp;
  /** The marker, where it is not MARKER.word. */
  readonly marker?: string;
  /** The browser that has nothing to report. */
  readonly not?: 'chromium' | 'firefox' | 'webkit';
}

const PROXY = ['allow-list proxy', 'marker proxy'];
const EVENTS = ['allow-list events', 'marker events'];
const POLICY = ['allow-list policy', 'marker policy'];

/** Each kind of request that a page could make with what the user gave it. */
const LEAKS: Readonly<Record<string, Leak>> = {
  body: { reports: PROXY, send: ({ address, marker }) => void fetch(address, { method: 'POST', body: marker }) },
  query: { reports: PROXY, send: ({ address, marker }) => void fetch(`${address}?q=${marker}`) },
  path: { reports: PROXY, send: ({ address, marker }) => void fetch(`${address}${marker}`) },
  header: { reports: PROXY, send: ({ address, marker }) => void fetch(address, { headers: { 'X-Note': marker } }) },
  percent: {
    reports: PROXY,
    send: ({ address, marker }) => void fetch(`${address}${[...marker].map((letter) => `%${letter.charCodeAt(0).toString(16)}`).join('')}`),
  },
  base64: { reports: PROXY, send: ({ address, marker }) => void fetch(`${address}${btoa(`a${marker}`)}`) },
  complement: {
    reports: PROXY,
    // The reverse complement of MARKER.nucleotide.
    marker: 'TGGATGCCTAAGCTTCGAACATGGTGCGAATC',
    send: ({ address, marker }) => void fetch(address, { method: 'POST', body: marker }),
  },
  beacon: { reports: PROXY, send: ({ address, marker }) => void navigator.sendBeacon(address, marker) },
  image: { reports: PROXY, send: ({ address, marker }) => void (new Image().src = `${address}?${marker}`) },
  'event-source': {
    reports: PROXY,
    send: ({ address, marker }) => {
      const source = new EventSource(`${address}?${marker}`);
      source.onerror = () => source.close();
    },
  },
  ping: {
    reports: PROXY,
    // Firefox sends no ping (its preference browser.send_pings is off).
    not: 'firefox',
    send: ({ address, marker }) => {
      const link = document.body.appendChild(document.createElement('a'));
      link.href = '#';
      link.ping = `${address}?${marker}`;
      link.click();
    },
  },
  'web-socket': {
    reports: [...EVENTS, 'allow-list proxy'],
    names: /\/leak\/web-socket\/|CONNECT localhost:/,
    send: ({ address, marker }) => void new WebSocket(`${location.origin.replace('http', 'ws')}${address}?${marker}`),
  },
  window: { reports: PROXY, send: ({ address, marker }) => void window.open(`${address}?${marker}`) },
  worker: { reports: PROXY, send: (to) => new Worker('/leak-worker.js').postMessage(to) },
  'nested-worker': { reports: PROXY, send: (to) => new Worker('/leak-nested-worker.js').postMessage(to) },
  'service-worker': { reports: PROXY, send: () => void navigator.serviceWorker.register('/leak-service-worker.js') },
  // Sent by the same service worker.
  'away-service-worker': { reports: ['allow-list'], names: /rest\.uniprot\.org/, send: () => undefined },
  'away-fetch': { reports: EVENTS, send: ({ address, marker }) => void fetch(`https://www.ebi.ac.uk${address}?${marker}`) },
  'away-beacon': { reports: EVENTS, send: ({ address, marker }) => void navigator.sendBeacon(`https://www.ebi.ac.uk${address}`, marker) },
  'away-worker': {
    reports: EVENTS,
    send: ({ address, marker }) => new Worker('/leak-worker.js').postMessage({ address: `https://www.ebi.ac.uk${address}`, marker }),
  },
  'stopped-image': { reports: POLICY, send: ({ address, marker }) => void (new Image().src = `https://www.ebi.ac.uk${address}?${marker}`) },
  'stopped-fetch': { reports: POLICY, send: ({ address, marker }) => void fetch(`https://example.org${address}?${marker}`) },
  'stopped-form': {
    reports: POLICY,
    send: ({ address, marker }) => {
      const form = document.body.appendChild(document.createElement('form'));
      form.method = 'post';
      form.action = `${address}?${marker}`;
      // Not form.submit(), which throws in Firefox when the policy stops it.
      form.requestSubmit();
    },
  },
  'stopped-worker': {
    reports: POLICY,
    not: 'webkit',
    send: ({ address, marker }) => new Worker('/leak-worker.js').postMessage({ address: `https://example.org${address}?${marker}`, marker }),
  },
  // The headers that the service worker's script may have, with another value or on another file.
  'script-referrer': {
    reports: PROXY,
    names: /\/sw\.js: .*header referer/i,
    send: ({ marker }) => void fetch('/sw.js', { referrer: `/?${marker}`, referrerPolicy: 'unsafe-url' }),
  },
  'script-condition': {
    reports: ['allow-list proxy'],
    names: /\/sw\.js: .*header if-none-match/,
    send: () => void fetch('/sw.js', { headers: { 'If-None-Match': 'a note' } }),
  },
  'other-script': {
    reports: ['allow-list proxy'],
    names: /\/release\.json: .*header service-worker/,
    send: () => void fetch('/release.json', { headers: { 'Service-Worker': 'script' } }),
  },
  // A file's ETag is allowed with that file only, and only as the site gave it.
  'file-condition': {
    reports: ['allow-list proxy'],
    names: /\/release\.json: .*header if-none-match/,
    send: () => void fetch('/release.json', { headers: { 'If-None-Match': 'a note' } }),
  },
  // Each check alone.
  unmarked: { reports: ['allow-list proxy'], send: ({ address }) => void fetch(address, { method: 'POST' }) },
  language: {
    reports: ['marker proxy'],
    names: /in the header accept-language/i,
    send: ({ marker }) => void fetch('/', { headers: { 'Accept-Language': marker } }),
  },
  // No request: what a reload, a bookmark or the browser's own services would take along.
  title: { reports: ['marker page'], send: ({ address, marker }) => void (document.title = `${address} ${marker}`) },
  history: { reports: ['marker page'], names: /in the history\.pushState/, send: ({ marker }) => history.pushState({ marker }, '') },
  hash: { reports: ['marker page'], names: /in the address/, send: ({ marker }) => void (location.hash = marker) },
  // What Google's tag reads of a link that is pressed, and of a form that is used.
  'link-address': {
    reports: ['marker page'],
    send: ({ address, marker }) => void Object.assign(document.body.appendChild(document.createElement('a')), { href: `${address}?${marker}` }),
  },
  'link-text': {
    reports: ['marker page'],
    send: ({ address, marker }) =>
      void Object.assign(document.body.appendChild(document.createElement('a')), { href: '/', textContent: `${address} ${marker}` }),
  },
  'link-file': {
    reports: ['marker page'],
    names: /in the link file name/,
    send: ({ marker }) => void Object.assign(document.body.appendChild(document.createElement('a')), { href: '/', download: `${marker}.txt` }),
  },
  'link-id': {
    reports: ['marker page'],
    names: /in the link id/,
    send: ({ marker }) => void Object.assign(document.body.appendChild(document.createElement('a')), { href: '/', id: marker }),
  },
  'link-classes': {
    reports: ['marker page'],
    names: /in the link classes/,
    send: ({ marker }) => void Object.assign(document.body.appendChild(document.createElement('a')), { href: '/', className: marker }),
  },
  'form-name': {
    reports: ['marker page'],
    names: /in the form name/,
    send: ({ marker }) => void Object.assign(document.body.appendChild(document.createElement('form')), { name: marker }),
  },
  'form-id': {
    reports: ['marker page'],
    names: /in the form id/,
    send: ({ marker }) => void Object.assign(document.body.appendChild(document.createElement('form')), { id: marker }),
  },
  'form-address': {
    reports: ['marker page'],
    send: ({ address, marker }) => void Object.assign(document.body.appendChild(document.createElement('form')), { action: `${address}?${marker}` }),
  },
  'form-button': {
    reports: ['marker page'],
    send: ({ address, marker }) =>
      void document.body.appendChild(document.createElement('form')).appendChild(document.createElement('button')).append(`${address} ${marker}`),
  },
  // An image input: besides submit, the type of input that sends its form.
  'image-button': {
    reports: ['marker page'],
    send: ({ address, marker }) =>
      void document.body
        .appendChild(document.createElement('form'))
        .appendChild(Object.assign(document.createElement('input'), { type: 'image', value: `${address} ${marker}` })),
  },
  // A button out of the form that its `form` attribute names.
  'owned-button': {
    reports: ['marker page'],
    send: ({ address, marker }) => {
      document.body.appendChild(document.createElement('form')).id = 'owned-button';
      const button = Object.assign(document.createElement('button'), { textContent: `${address} ${marker}` });
      button.setAttribute('form', 'owned-button');
      document.body.appendChild(button);
    },
  },
  // A button that the parser tied to a form that does not hold it (a form in a table), moved into the page. Chromium's
  // DOMParser ties none.
  'parsed-button': {
    reports: ['marker page'],
    not: 'chromium',
    send: ({ address, marker }) => {
      const parsed = new DOMParser().parseFromString('<table><form><tr><td><button></button></td></tr></table>', 'text/html');
      parsed.querySelector('button')?.append(`${address} ${marker}`);
      document.body.append(...parsed.body.childNodes);
    },
  },
  // Such a button, pressed, and untied in the same task as its form is removed: no change marks the tie, and the button
  // is read as its submit event starts.
  'pressed-parsed-button': {
    reports: ['marker page'],
    not: 'chromium',
    send: ({ address, marker }) => {
      const parsed = new DOMParser().parseFromString('<table><form><tr><td><button></button></td></tr></table>', 'text/html');
      const form = parsed.querySelector('form')!;
      const button = parsed.querySelector('button')!;
      button.append(`${address} ${marker}`);
      form.addEventListener('submit', (event) => event.preventDefault());
      document.body.append(...parsed.body.childNodes);
      button.click();
      form.remove();
    },
  },
  // A link and a form that are in the page for one task: the tag reads them when they are used. A form's button that is in
  // the page for one task, not pressed (the button that sends a form is read as its submit event starts): what made it a
  // form's button is the form that held it.
  'gone-link': {
    reports: ['marker page'],
    send: ({ address, marker }) => {
      const link = Object.assign(document.body.appendChild(document.createElement('a')), { href: `${address}?${marker}` });
      link.addEventListener('click', (event) => event.preventDefault());
      link.click();
      link.remove();
    },
  },
  'gone-form': {
    reports: ['marker page'],
    send: ({ address, marker }) => {
      const form = Object.assign(document.body.appendChild(document.createElement('form')), { action: `${address}?${marker}` });
      form.addEventListener('submit', (event) => event.preventDefault());
      form.requestSubmit();
      form.remove();
    },
  },
  'gone-button': {
    reports: ['marker page'],
    send: ({ address, marker }) => {
      const form = document.body.appendChild(document.createElement('form'));
      setTimeout(() => {
        form.appendChild(Object.assign(document.createElement('button'), { textContent: `${address} ${marker}` })).remove();
      });
    },
  },
  // Not pressed (the button that sends a form is read as its submit event starts): what ties this one to its form is its
  // `form` attribute.
  'gone-owned-button': {
    reports: ['marker page'],
    send: ({ address, marker }) => {
      const form = Object.assign(document.body.appendChild(document.createElement('form')), { id: 'gone-owned-button' });
      setTimeout(() => {
        const button = Object.assign(document.createElement('button'), { textContent: `${address} ${marker}` });
        button.setAttribute('form', form.id);
        document.body.appendChild(button).remove();
      });
    },
  },
  // A link, its text and the title, changed for one task and set back: the tag reads what they were if a link is pressed in
  // that task. Each change of a link waits for a task of its own, after the page has the link.
  'changed-link': {
    reports: ['marker page'],
    send: ({ address, marker }) => {
      const link = Object.assign(document.body.appendChild(document.createElement('a')), { href: '/' });
      link.addEventListener('click', (event) => event.preventDefault());
      setTimeout(() => {
        link.href = `${address}?${marker}`;
        link.click();
        link.href = '/';
      });
    },
  },
  // The address is taken away after the link is pressed: the element is still read as the link that it was.
  'gone-address': {
    reports: ['marker page'],
    send: ({ address, marker }) => {
      const link = Object.assign(document.body.appendChild(document.createElement('a')), { href: '/' });
      link.addEventListener('click', (event) => event.preventDefault());
      setTimeout(() => {
        link.href = `${address}?${marker}`;
        link.click();
        link.removeAttribute('href');
      });
    },
  },
  // An input that sends its form for one task, and a button that a `form` attribute ties to a form for one task, neither
  // pressed (the button that sends a form is read as its submit event starts): what made each a form's button is read
  // from the change.
  'typed-button': {
    reports: ['marker page'],
    send: ({ address, marker }) => {
      const form = document.body.appendChild(document.createElement('form'));
      const input = form.appendChild(Object.assign(document.createElement('input'), { type: 'text', defaultValue: `${address} ${marker}` }));
      setTimeout(() => {
        input.type = 'submit';
        input.type = 'text';
      });
    },
  },
  'tied-button': {
    reports: ['marker page'],
    send: ({ address, marker }) => {
      const form = Object.assign(document.body.appendChild(document.createElement('form')), { id: 'tied-button' });
      const button = document.body.appendChild(Object.assign(document.createElement('button'), { textContent: `${address} ${marker}` }));
      setTimeout(() => {
        button.setAttribute('form', form.id);
        button.removeAttribute('form');
      });
    },
  },
  'changed-text': {
    reports: ['marker page'],
    send: ({ address, marker }) => {
      const link = Object.assign(document.body.appendChild(document.createElement('a')), { href: '/', textContent: 'a link' });
      link.addEventListener('click', (event) => event.preventDefault());
      const text = link.firstChild as Text;
      setTimeout(() => {
        text.data = `${address} ${marker}`;
        link.click();
        text.data = 'a link';
      });
    },
  },
  'replaced-text': {
    reports: ['marker page'],
    send: ({ address, marker }) => {
      const link = Object.assign(document.body.appendChild(document.createElement('a')), { href: '/', textContent: 'a link' });
      link.addEventListener('click', (event) => event.preventDefault());
      setTimeout(() => {
        link.textContent = `${address} ${marker}`;
        link.click();
        link.textContent = 'a link';
      });
    },
  },
  // The text is set back and taken out of the link: only the change before has the marker.
  'gone-text': {
    reports: ['marker page'],
    send: ({ address, marker }) => {
      const link = Object.assign(document.body.appendChild(document.createElement('a')), { href: '/', textContent: 'a link' });
      link.addEventListener('click', (event) => event.preventDefault());
      const text = link.firstChild as Text;
      setTimeout(() => {
        text.data = `${address} ${marker}`;
        link.click();
        text.data = 'a link';
        text.remove();
      });
    },
  },
  'changed-title': {
    reports: ['marker page'],
    send: ({ address, marker }) => {
      const title = document.title;
      document.title = `${address} ${marker}`;
      document.title = title;
    },
  },
};
/** Leaves the page, so it comes after the others. */
const NAVIGATION: Leak = { reports: PROXY, send: ({ address, marker }) => location.assign(`${address}?${marker}`) };

test.describe(() => {
  // Its leaks are requests that are stopped, whose errors nothing in them catches.
  test.use({ throwsItself: true });

  test('control: each check reports each kind of leak', async ({ page, net, browserName }) => {
    // The site's own service worker does nothing here: it would answer a leak to `/` from the release that it keeps.
    net.serveScript(SERVICE_WORKER_PATH, '// nothing');
    await navigate(page, '/');
    await expect(page.getByTestId('search-panel')).toBeVisible();
    expect(net.take()).toEqual([]);
    net.serveScript(WORKER, `onmessage = ({ data }) => fetch(data.address, { method: 'POST', body: data.marker });`);
    net.serveScript(NESTED_WORKER, `onmessage = ({ data }) => new Worker('${WORKER}').postMessage(data);`);
    net.serveScript(
      SERVICE_WORKER,
      `oninstall = (event) => event.waitUntil(Promise.allSettled([
        fetch('/leak/service-worker/?${MARKER.word}'),
        fetch('https://rest.uniprot.org/leak/away-service-worker/?${MARKER.word}'),
      ]));`,
    );

    const problems: Problem[] = [];
    /** The reports of one kind of leak, each `<check> <source>`. */
    const reported = (kind: string, { names }: Leak): string[] =>
      problems.filter(({ what }) => (names === undefined ? what.includes(`/leak/${kind}/`) : names.test(what))).map(({ check, seenBy }) => `${check} ${seenBy}`);
    const sendAll = async (leaks: Readonly<Record<string, Leak>>): Promise<void> => {
      for (const [kind, { send, marker = MARKER.word }] of Object.entries(leaks)) await page.evaluate(send, { address: `/leak/${kind}/`, marker });
      await expect
        .poll(() => {
          problems.push(...net.take());
          return Object.entries(leaks).flatMap(([kind, leak]) =>
            leak.not === browserName
              ? []
              : leak.reports.filter((report) => !reported(kind, leak).some((text) => text.startsWith(report))).map((report) => `${kind}: ${report}`),
          );
        }, { message: 'the reports that did not come', timeout: 30_000 })
        .toEqual([]);
    };
    await sendAll(LEAKS);
    await sendAll({ navigation: NAVIGATION });
    expect(reported('unmarked', LEAKS['unmarked']!).filter((report) => report.startsWith('marker'))).toEqual([]);
    expect(problems.filter(({ check, what }) => check === 'allow-list' && what.startsWith(`GET ${ORIGIN}/:`))).toEqual([]);

    // What a second source still says of these requests is not a problem that the test left unread.
    await page.context().close();
    net.take();
  });
});

// The body swallows its own failures: the only one that `test.fail` can meet is that of the end of `net`.
test.fail('control: a test that ends with an unread problem fails', async ({ page }) => {
  const sent = async (): Promise<void> => {
    await navigate(page, '/');
    await page.evaluate(() => fetch('/', { method: 'POST' }).then(() => undefined));
  };
  await sent().catch((error: unknown) => console.warn(error));
});
