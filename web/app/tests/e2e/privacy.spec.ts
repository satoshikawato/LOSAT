import { expect } from '@playwright/test';
import { test as base } from './support/test';
import { navigate } from './support/navigate';
import { Markers, NetworkLog, unseenApis } from './support/network-log';

const STEM = 'zqxjkv';
const NUCLEOTIDE = 'GATTCGCACCATGTTCGAAGCTTAGGCATCCA';
const PROTEIN = 'MWHKCYFWDEQNRTHWPYGKVCIL';

const test = base.extend<{ net: NetworkLog }>({
  net: async ({}, use) => {
    const net = await NetworkLog.start(new Markers([STEM, NUCLEOTIDE, PROTEIN]));
    await use(net);
    await net.stop();
    expect(net.take(), 'requests that V-PRIV does not allow').toEqual([]);
  },
  proxy: async ({ net }, use) => use({ server: net.proxy.server }),
  context: async ({ context, net }, use) => {
    await net.watch(context);
    await use(context);
  },
});

const LEAK_WORKER = '/leak-worker.js';
const LEAK_SERVICE_WORKER = '/leak-service-worker.js';

/** Requests that a page could send with what the user gave it. Each names its kind in its address. */
const LEAKS: Readonly<Record<string, (marker: string) => unknown>> = {
  'fetch-body': (marker) => fetch('/leak-fetch-body', { method: 'POST', body: marker }),
  'fetch-query': (marker) => fetch(`/leak-fetch-query?q=${marker}`),
  'fetch-path': (marker) => fetch(`/leak-fetch-path/${marker}`),
  'fetch-header': (marker) => fetch('/leak-fetch-header', { headers: { 'X-Note': marker } }),
  'fetch-percent': (marker) => fetch(`/leak-fetch-percent/${[...marker].map((letter) => `%${letter.charCodeAt(0).toString(16)}`).join('')}`),
  'fetch-base64': (marker) => fetch(`/leak-fetch-base64/${btoa(`a${marker}`)}`),
  beacon: (marker) => navigator.sendBeacon('/leak-beacon', marker),
  image: (marker) => {
    new Image().src = `/leak-image.png?${marker}`;
  },
  'event-source': (marker) => {
    new EventSource(`/leak-event-source?${marker}`).onerror = (event) => (event.target as EventSource).close();
  },
  'web-socket': (marker) => {
    new WebSocket(`${location.origin.replace('http', 'ws')}/leak-web-socket?${marker}`);
  },
  worker: (marker) => {
    new Worker(`/leak-worker.js`).postMessage(marker);
  },
  window: (marker) => {
    window.open(`/leak-window?${marker}`);
  },
  'away-fetch': (marker) => fetch(`https://www.ebi.ac.uk/leak-away-fetch?${marker}`),
  'away-beacon': (marker) => navigator.sendBeacon('https://www.ebi.ac.uk/leak-away-beacon', marker),
  'away-image': (marker) => {
    new Image().src = `https://www.ebi.ac.uk/leak-away-image?${marker}`;
  },
};

test('control', async ({ page, net, browserName }) => {
  await navigate(page, '/');
  await expect(page.getByTestId('search-panel')).toBeVisible();
  expect(net.take()).toEqual([]);
  net.serveScript(LEAK_WORKER, `onmessage = ({ data }) => fetch('/leak-worker-fetch', { method: 'POST', body: data });`);
  net.serveScript(LEAK_SERVICE_WORKER, `oninstall = (event) => event.waitUntil(fetch('/leak-service-worker-fetch?${STEM}'));`);
  for (const [kind, leak] of Object.entries(LEAKS)) {
    await page.evaluate(`void (${leak.toString()})(${JSON.stringify(STEM)})`);
    await page.waitForTimeout(700);
    console.log(browserName, kind, net.sent.filter((s) => s.url.includes('leak')).map((s) => `${s.seenBy} ${s.method} ${s.url} [${s.body}]`).join(' | '));
    console.log(browserName, kind, net.take().join('\n   '));
    net.sent.length = 0; (net as any).checked = 0;
  }
});
