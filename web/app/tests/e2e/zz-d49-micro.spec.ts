// I-D49c reproduction only (ws, never committed): WebKit alone, no LOSAT. A page whose outer workers (as the Engine
// worker) make D49_N nested workers each (as the thread workers), let them run (JIT'd JS, a wasm loop, 1 ms sliced
// Atomics.wait, starting up, or idle) for 0-40 ms, then end them (D49_MODE=terminate: worker.terminate(), as
// ThreadHost.terminate; close: the worker closes itself from its event loop), over and over, with garbage on every
// thread so that every VM collects (GC takes WTF's global ThreadSuspendLocker). The page prints its rounds; a hang is
// caught by d49watch.py (its parent), not by this test.
import { createServer, type Server } from 'node:http';
import { test } from '@playwright/test';

test.setTimeout(3_600_000);
const MODE = process.env['D49_MODE'] ?? 'terminate';
const N = Number(process.env['D49_N'] ?? '16');
const OUTERS = Number(process.env['D49_OUTERS'] ?? '2');
const MINUTES = Number(process.env['D49_MICRO_MINUTES'] ?? '10');

const inner = `
const spin = new Uint8Array([0,97,115,109,1,0,0,0,1,6,1,96,1,127,1,127,3,2,1,0,7,8,1,4,115,112,105,110,0,0,
  10,25,1,23,1,1,127,3,64,32,1,65,1,106,33,1,32,1,32,0,73,13,0,11,32,1,11]);
let junk = [];
function churn() { junk.push(new Array(256).fill(junk.length)); if (junk.length > 2000) junk = []; }
onmessage = async (e) => {
  if (e.data === 'close') { close(); return; }
  const { sab, kind } = e.data;
  const flag = new Int32Array(sab);
  if (kind === 0) { let x = 0; for (;;) { for (let i = 0; i < 100000; i++) x = (x * 31 + i) | 0; churn(); if (${MODE === 'close' ? 'true' : 'false'}) await 0; } }
  if (kind === 1) { const { instance } = await WebAssembly.instantiate(spin); for (;;) { instance.exports.spin(2000000); churn(); } }
  if (kind === 2) { for (;;) { Atomics.wait(flag, 0, 0, 1); churn(); } }
  if (kind === 3) { const { instance } = await WebAssembly.instantiate(spin); instance.exports.spin(1000); postMessage('idle'); }
};`;
// In close mode the busy kinds must reach their event loop to read 'close': they run in slices there.
const innerClose = inner
  .replace('for (;;) { for (let i = 0; i < 100000; i++) x = (x * 31 + i) | 0; churn(); if (true) await 0; }',
    'const step = () => { for (let i = 0; i < 100000; i++) x = (x * 31 + i) | 0; churn(); setTimeout(step, 0); }; step(); return;')
  .replace('for (;;) { instance.exports.spin(2000000); churn(); }',
    'const step = () => { instance.exports.spin(2000000); churn(); setTimeout(step, 0); }; step(); return;')
  .replace('for (;;) { Atomics.wait(flag, 0, 0, 1); churn(); }',
    'const step = () => { Atomics.wait(flag, 0, 0, 1); churn(); setTimeout(step, 0); }; step(); return;');
const outer = `
let rounds = 0;
onmessage = async () => {
  const sab = new SharedArrayBuffer(16);
  let junk = [];
  for (;;) {
    const workers = [];
    for (let i = 0; i < ${N}; i++) {
      const w = new Worker('inner.js');
      w.postMessage({ sab, kind: (i + rounds) % 5 === 4 ? -1 : (i + rounds) % 4 });
      workers.push(w);
    }
    await new Promise((resolve) => setTimeout(resolve, Math.random() * 40));
    for (const w of workers) ${MODE === 'close' ? "w.postMessage('close')" : 'w.terminate()'};
    junk.push(new Array(4096).fill(rounds)); if (junk.length > 200) junk = [];
    rounds++;
    postMessage(rounds);
  }
};`;
const page = `<!doctype html><title>d49</title><script>
window.d49 = [];
const junk = [];
for (let o = 0; o < ${OUTERS}; o++) {
  const w = new Worker('outer.js');
  window.d49[o] = 0;
  w.onmessage = (e) => { window.d49[o] = e.data; };
  w.onerror = (e) => { window.d49err = String(e.message); };
  w.postMessage('go');
}
setInterval(() => { junk.push(new Array(8192).fill(1)); if (junk.length > 300) junk.length = 0; }, 5);
</script>`;

let server: Server;
let origin = '';
test.beforeAll(async () => {
  server = createServer((req, res) => {
    const body = req.url === '/outer.js' ? outer : req.url === '/inner.js' ? (MODE === 'close' ? innerClose : inner) : page;
    res.writeHead(200, {
      'content-type': req.url?.endsWith('.js') ? 'text/javascript' : 'text/html',
      'cross-origin-opener-policy': 'same-origin',
      'cross-origin-embedder-policy': 'require-corp',
      'cross-origin-resource-policy': 'same-origin',
      'cache-control': 'no-store',
    });
    res.end(body);
  });
  await new Promise<void>((resolve) => server.listen(0, '127.0.0.1', resolve));
  const address = server.address();
  origin = `http://127.0.0.1:${typeof address === 'object' && address ? address.port : 0}`;
});
test.afterAll(async () => {
  await new Promise((resolve) => server?.close(resolve));
});

test(`d49 micro: ${MODE} nested workers`, async ({ page: tab }) => {
  await tab.goto(origin);
  if (!(await tab.evaluate(() => crossOriginIsolated))) throw new Error('page not cross-origin isolated');
  const end = Date.now() + MINUTES * 60_000;
  let last = '';
  while (Date.now() < end) {
    await new Promise((resolve) => setTimeout(resolve, 10_000));
    const t0 = Date.now();
    const state = await tab.evaluate(() => JSON.stringify([(window as unknown as { d49: number[] }).d49, (window as unknown as { d49err?: string }).d49err]));
    console.log(`${new Date().toISOString()} rounds ${state} (answered in ${Date.now() - t0} ms)`);
    if (state === last) console.log('no progress in 10 s');
    last = state;
  }
});
