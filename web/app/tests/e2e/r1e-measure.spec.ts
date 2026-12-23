// WPUB-COLTITLE RS2D copy of RS2B (M1_THREADS for case 5; the drop wait 170 -> 400 s from fmt p2 on: the WSL dropper skips ticks, so a click after "none in 170 s" could meet a drop 2.6 s later). RS2B copy of RS2A's (M1_SYNC_DROP=1: the formatter's click waits for a WSL drop; M1_FRESH also gives the database's files as run files; sha256 of every download): RS2A copy of R1K's spec: also logs the store's requests (__m1req, an instrumented run-directory.ts readBase). M1 (measurement only, not committed): time and memory of blast_formatter on a search run's archive in
// the application (Tools > Format Archive, archive of this session, outfmt 0, -num_descriptions 0 -num_alignments 500),
// the page's responsiveness meanwhile, and a search queued behind it. Runs only with M1_CASE set:
//   s1  = q1.fa  x s16.fa (-subject, 500 subjects)      s10 = q10.fa x s16.fa (5,000 subjects)
//   d1  = q1.fa  x -db s16 (makeblastdb, no -parse_seqids)  d10 = q10.fa x -db s16
//   p1  = q1.fa  x -db s16p (makeblastdb -parse_seqids)     p10 = q10.fa x -db s16p
// M1_ROUNDS (default 3) timed outfmt 0 rounds, then one outfmt 6 round (M1_OUTFMT6=0 skips it), then with M1_PROBE=1 a
// responsiveness round (scroll and select in Descriptions, a search queued meanwhile). Records go to M1_OUT/<case>-<browser>.json.
import { mkdirSync, readdirSync, readFileSync, statSync, writeFileSync, copyFileSync } from 'node:fs';
import { join } from 'node:path';
import { createHash } from 'node:crypto';
import { spawn, spawnSync } from 'node:child_process';
// RS2B M1_SYNC_DROP=1: the formatter's click waits for the next WSL page-cache drop (wsl-cache-returner, drop_caches=3,
// about every 133-141 s; R1K2_REPORT), then evicts the db and the archive (R1J/evict.py), so that no periodic drop lands
// in a formatter of up to ~120 s and both arms start equally cold.
async function syncToDrop(files: string[]): Promise<{ drop: string; at: number }> {
  const line = await new Promise<string>((resolve) => {
    const child = spawn('bash', ['-c', "exec timeout 400 journalctl -k -f -n 0 -o short-unix"], { detached: true });
    let buf = '';
    const done = (v: string) => { try { process.kill(-child.pid!, 'SIGTERM'); } catch { /* gone */ } resolve(v); };
    child.stdout.on('data', (d: Buffer) => {
      buf += d.toString();
      for (const l of buf.split('\n')) if (/wsl-cache-retur.*drop_caches/.test(l)) return done(l.trim());
    });
    child.on('close', () => resolve('none in 400 s'));
  });
  spawnSync('python3', ['-I', '/home/kawato/losat-baselines/web-publish-20261220/coltitle/scratch/R1/R1J/evict.py', ...files]);
  return { drop: line, at: Date.now() };
}
let lastSha = '';
import { expect, type Page } from '@playwright/test';
import { test } from './support/test';
import { BUILD_HAS_ENGINE } from './support/browser';
import { checked, chooseRun, described, openParameters, openSearch, openToolTab, paste, pickRun, program, submit, waitStatus } from './support/search';

const T = '/home/kawato/losat-baselines/web-publish-20261220/coltitle';
const CASE = process.env['M1_CASE'] ?? '';
const OUT = process.env['M1_OUT'] ?? join(T, 'scratch/M1/out');
const ROUNDS = Number(process.env['M1_ROUNDS'] ?? '3');
const OUTFMT6 = process.env['M1_OUTFMT6'] !== '0';
const PROBE = process.env['M1_PROBE'] === '1';
const KEEP = process.env['M1_KEEP'] === '1';
// M1_FRESH=<archive path>: no search; a new page formats that archive file (Format Archive, archive file), so that the
// formatter's memory is not hidden by what the search left in the page.
const FRESH = process.env['M1_FRESH'];

test.skip(CASE === '', 'M1 measurement runs only with M1_CASE');
test.skip(!BUILD_HAS_ENGINE, 'needs the engine build');
test.setTimeout(Number(process.env['M1_TIMEOUT'] ?? '520000'));

// R1C: e1 = pq.fa x -db pdb (blastp; T/probe/e, NCBI makeblastdb); M1_SEARCH_ONLY=1 ends after the search.
const PROTEIN = CASE === 'e1';
const SEARCH_ONLY = process.env['M1_SEARCH_ONLY'] === '1';
const QUERY = PROTEIN ? join(T, 'probe/e/pq.fa') : join(T, 'probe', CASE.endsWith('10') ? 'q10.fa' : 'q1.fa');
const SUBJECT = join(T, 'probe/s16.fa');
// R1E: b10 (search only, M1_MTS) and g10 (search, then blast_formatter) = q10.fa x -db big (7 renamed copies of s16.fa, NCBI makeblastdb: .nsq 65.8 MiB, .nhr 27.6 MiB); M1_MTS sets -max_target_seqs.
const MTS = process.env['M1_MTS'];
const NA = process.env['M1_NA'] ?? '500';
const BIG = /^[bg]/.test(CASE);
const DB_DIR = BIG ? join(T, 'scratch/R1/R1E/db') : PROTEIN ? join(T, 'probe/e') : CASE.startsWith('d') ? join(T, 'scratch/M1/db') : CASE.startsWith('p') ? join(T, 'scratch/M1/dbp') : undefined;
const DB_NAME = BIG ? 'big' : PROTEIN ? 'pdb' : CASE.startsWith('d') ? 's16' : 's16p';

// ---- memory: RSS of the browser's processes (descendants of this worker), from /proc/<pid>/status VmRSS (what ps shows)
function parentMap(): Map<number, number[]> {
  const children = new Map<number, number[]>();
  for (const name of readdirSync('/proc')) {
    if (!/^\d+$/.test(name)) continue;
    try {
      const stat = readFileSync(`/proc/${name}/stat`, 'utf8');
      const ppid = Number(stat.slice(stat.lastIndexOf(')') + 2).split(' ')[1]);
      const list = children.get(ppid) ?? [];
      list.push(Number(name));
      children.set(ppid, list);
    } catch {
      /* gone */
    }
  }
  return children;
}
function descendants(root: number): number[] {
  const children = parentMap();
  const out: number[] = [];
  const stack = [...(children.get(root) ?? [])];
  while (stack.length > 0) {
    const pid = stack.pop()!;
    out.push(pid);
    stack.push(...(children.get(pid) ?? []));
  }
  return out;
}
function kindOf(pid: number): string {
  try {
    const cmd = readFileSync(`/proc/${pid}/cmdline`, 'utf8').split('\0');
    const joined = cmd.join(' ');
    const type = /--type=([\w-]+)/.exec(joined)?.[1];
    if (type !== undefined) return type;
    if (joined.includes('-contentproc')) return `content:${cmd[cmd.length - 2] ?? ''}`;
    if (joined.includes('WebKitWebProcess')) return 'webkit-web';
    if (joined.includes('WebKitNetworkProcess')) return 'webkit-network';
    if (joined.includes('WebKitGPUProcess')) return 'webkit-gpu';
    const exe = (cmd[0] ?? '').split('/').pop() ?? '';
    return `main:${exe}`;
  } catch {
    return 'gone';
  }
}
function rssKiB(pid: number): number {
  try {
    const m = /VmRSS:\s+(\d+)/.exec(readFileSync(`/proc/${pid}/status`, 'utf8'));
    return m ? Number(m[1]) : 0;
  } catch {
    return 0;
  }
}
interface MemRecord {
  readonly baselineTotalMiB: number;
  readonly peakTotalMiB: number;
  readonly baselineByKind: Record<string, number>;
  readonly peakByKind: Record<string, number>;
  readonly samples: number;
}
function sampler(): { stop: () => MemRecord } {
  let pids = descendants(process.pid);
  const kinds = new Map(pids.map((pid) => [pid, kindOf(pid)]));
  let peakTotal = 0;
  let baselineTotal = -1;
  const peakByKind: Record<string, number> = {};
  const baselineByKind: Record<string, number> = {};
  let samples = 0;
  let ticks = 0;
  const sample = () => {
    if (++ticks % 5 === 0) {
      pids = descendants(process.pid);
      for (const pid of pids) if (!kinds.has(pid)) kinds.set(pid, kindOf(pid));
    }
    let total = 0;
    const byKind: Record<string, number> = {};
    for (const pid of pids) {
      const kib = rssKiB(pid);
      total += kib;
      const kind = kinds.get(pid)!;
      // the largest single process of each kind
      byKind[kind] = Math.max(byKind[kind] ?? 0, kib);
    }
    samples++;
    if (baselineTotal < 0) {
      baselineTotal = total;
      Object.assign(baselineByKind, byKind);
    }
    peakTotal = Math.max(peakTotal, total);
    for (const [kind, kib] of Object.entries(byKind)) peakByKind[kind] = Math.max(peakByKind[kind] ?? 0, kib);
  };
  sample();
  const timer = setInterval(sample, 200);
  const mib = (record: Record<string, number>) => Object.fromEntries(Object.entries(record).map(([k, v]) => [k, Math.round(v / 1024)]));
  return {
    stop: () => {
      clearInterval(timer);
      sample();
      return {
        baselineTotalMiB: Math.round(baselineTotal / 1024),
        peakTotalMiB: Math.round(peakTotal / 1024),
        baselineByKind: mib(baselineByKind),
        peakByKind: mib(peakByKind),
        samples,
      };
    },
  };
}

// ---- page: run status times, clicks, long tasks, event timing, rAF gaps
const INIT = () => {
  const m: any = { status: {}, downs: [], longtasks: [], events: [], gaps: [], probe: undefined };
  (window as any).__m1 = m;
  const seen = (el: Element) => {
    const id = el.getAttribute?.('data-testid') ?? '';
    const match = /^run-(\d+)-option$/.exec(id);
    if (!match) return;
    const status = el.getAttribute('data-status');
    const record = (m.status[match[1]!] ??= {});
    if (status && record[status] === undefined) record[status] = performance.now();
  };
  new MutationObserver((list) => {
    for (const r of list) {
      if (r.type === 'attributes') seen(r.target as Element);
      else
        for (const n of r.addedNodes)
          if (n.nodeType === 1) {
            seen(n as Element);
            (n as Element).querySelectorAll?.('[data-testid^="run-"]').forEach(seen);
          }
    }
  }).observe(document, { subtree: true, childList: true, attributes: true, attributeFilter: ['data-status'] });
  document.addEventListener(
    'pointerdown',
    (e) => {
      const target = (e.target as Element)?.closest?.('[data-testid]');
      m.downs.push([target?.getAttribute('data-testid') ?? '', e.timeStamp]);
    },
    true,
  );
  try {
    new PerformanceObserver((l) => l.getEntries().forEach((e) => m.longtasks.push([e.startTime, e.duration]))).observe({ type: 'longtask', buffered: true });
  } catch {
    m.noLongtask = true;
  }
  try {
    new PerformanceObserver((l) =>
      l.getEntries().forEach((e: any) => m.events.push([e.name, e.startTime, e.duration, e.processingStart, e.processingEnd])),
    ).observe({ type: 'event', durationThreshold: 16, buffered: true } as any);
  } catch {
    m.noEventTiming = true;
  }
  let last = 0;
  const frame = () => {
    const now = performance.now();
    if (last !== 0 && now - last > 34) m.gaps.push([last, now - last]);
    last = now;
    requestAnimationFrame(frame);
  };
  requestAnimationFrame(frame);
};

interface PageRecords {
  status: Record<string, Record<string, number>>;
  downs: Array<[string, number]>;
  longtasks: Array<[number, number]>;
  events: Array<[string, number, number, number, number]>;
  gaps: Array<[number, number]>;
  noLongtask?: boolean;
  noEventTiming?: boolean;
}
const records = (page: Page): Promise<PageRecords> => page.evaluate(() => JSON.parse(JSON.stringify((window as any).__m1)));
const lastDown = (rec: PageRecords, testid: string): number => {
  const list = rec.downs.filter(([id]) => id === testid);
  return list[list.length - 1]![1];
};
const within = (rec: PageRecords, from: number, to: number) => {
  const tasks = rec.longtasks.filter(([start]) => start >= from && start <= to);
  const gaps = rec.gaps.filter(([start, gap]) => start + gap >= from && start <= to);
  return {
    longtaskMaxMs: tasks.length === 0 ? (rec.noLongtask ? null : 0) : Math.round(Math.max(...tasks.map(([, d]) => d))),
    longtaskCount: tasks.length,
    longtaskSumMs: Math.round(tasks.reduce((s, [, d]) => s + d, 0)),
    rafGapMaxMs: gaps.length === 0 ? 0 : Math.round(Math.max(...gaps.map(([, g]) => g))),
    rafGapsOver100: gaps.filter(([, g]) => g > 100).length,
  };
};

async function downloadSize(page: Page, click: () => Promise<void>, keepAs?: string): Promise<number> {
  const [download] = await Promise.all([page.waitForEvent('download', { timeout: 300_000 }), click()]);
  const path = await download.path();
  if (path === null) throw new Error('no download path');
  const size = statSync(path).size;
  lastSha = createHash('sha256').update(readFileSync(path)).digest('hex');
  if (keepAs !== undefined) copyFileSync(path, keepAs);
  await download.delete();
  return size;
}

test(`M1 blast_formatter on the run's archive: ${CASE}`, async ({ page, browserName }) => {
  mkdirSync(OUT, { recursive: true });
  const result: Record<string, unknown> = { case: CASE, browser: browserName, at: new Date().toISOString() };
  const save = () => writeFileSync(join(OUT, `${CASE}${FRESH === undefined ? '' : '-fresh'}-${browserName}.json`), JSON.stringify(result, null, 1));
  await page.addInitScript(INIT);
  // Count the Blob reads (FileReaderSync) of every worker: the engine reads a run's files in place (run-directory.ts).
  const patchReads = () => {
    const g = globalThis as any;
    const R = g.FileReaderSync;
    if (R === undefined || g.__m1reads !== undefined) return;
    g.__m1reads = { n: 0, bytes: 0, ms: 0, big: 0 };
    g.__m1log = [];
    g.__m1req = [];
    // Each slice remembers its file and offset, so that a read can be logged as (file, offset, bytes, ms).
    const slices = new WeakMap<Blob, { name: string; start: number }>();
    const origSlice = Blob.prototype.slice;
    Blob.prototype.slice = function (this: Blob, start?: number, end?: number, type?: string) {
      const out = origSlice.call(this, start, end, type);
      const parent = slices.get(this);
      const name = parent?.name ?? ((this as File).name ?? '?');
      const s0 = start ?? 0;
      slices.set(out, { name, start: (parent?.start ?? 0) + (s0 < 0 ? Math.max(0, this.size + s0) : s0) });
      return out;
    };
    const orig = R.prototype.readAsArrayBuffer;
    R.prototype.readAsArrayBuffer = function (blob: Blob) {
      const t = performance.now();
      const out = orig.call(this, blob);
      const st = g.__m1reads;
      const ms = performance.now() - t;
      st.n++;
      st.bytes += out.byteLength;
      st.ms += ms;
      if (out.byteLength >= 65536) st.big++;
      const at = slices.get(blob);
      g.__m1log.push([at?.name ?? ((blob as File).name ?? '?'), at?.start ?? 0, out.byteLength, Math.round(ms * 100) / 100]);
      return out;
    };
  };
  page.on('worker', (worker) => void worker.evaluate(patchReads).catch(() => undefined));
  await openSearch(page);
  if (FRESH === undefined) {
  await program(page, PROTEIN ? 'blastp' : 'blastn');
  await paste(page, 'query', readFileSync(QUERY, 'utf8'));
  const tInput = Date.now();
  if (DB_DIR === undefined) {
    await page.getByTestId('subject-files').setInputFiles(SUBJECT);
    const source = page.getByTestId('subject-source-0');
    await expect(source).toHaveAttribute('data-status', 'ready', { timeout: 300_000 });
    await expect(page.getByTestId('subject-source-0-check')).not.toHaveAttribute('data-check', 'pending', { timeout: 300_000 });
  } else {
    await page.getByTestId('subject-source-database').check();
    const files = readdirSync(DB_DIR)
      .filter((name) => name.startsWith(`${DB_NAME}.`))
      .map((name) => join(DB_DIR, name));
    await page.getByTestId('subject-db-files-input').setInputFiles(files);
    await expect(page.getByTestId('subject-db-selected')).toContainText(DB_NAME, { timeout: 120_000 });
  }
  result['inputReadyMs'] = Date.now() - tInput;
  if (MTS !== undefined) {
    await openParameters(page);
    await page.getByTestId('param-max_target_seqs').selectOption('other');
    await page.getByTestId('param-max_target_seqs-other').fill(MTS);
    result['mts'] = MTS;
  }
  // RS2D case 5: M1_THREADS sets the search's Threads (-num_threads); unset = Auto.
  if (process.env['M1_THREADS'] !== undefined) {
    await page.getByTestId('threads').selectOption(process.env['M1_THREADS']!);
    await expect(page.getByTestId('threads')).toHaveValue(process.env['M1_THREADS']!);
    result['threads'] = process.env['M1_THREADS'];
  }
  result['hardwareConcurrency'] = await page.evaluate(() => navigator.hardwareConcurrency);
  const searchMem = sampler();
  await submit(page);
  await waitStatus(page, 1, 'completed', 1_500_000);
  result['searchMemory'] = searchMem.stop();
  result['pageOrigin'] = await page.evaluate(() => performance.timeOrigin);
  {
    // R1D: the search's Blob reads (every worker still alive; counted since the worker started)
    const sr: unknown[] = [];
    for (const worker of page.workers()) {
      const st = await worker.evaluate(() => (globalThis as any).__m1reads).catch(() => undefined);
      if (st && st.n > 0) sr.push({ n: st.n, MiB: +(st.bytes / 2 ** 20).toFixed(1), ms: Math.round(st.ms), big: st.big });
      if (st && st.n > 0 && process.env['M1_READLOG'] === '1') {
        const log = await worker.evaluate(() => (globalThis as any).__m1log).catch(() => undefined);
        if (log) writeFileSync(join(OUT, `${CASE}-${browserName}-readlog-search-w${sr.length}.json`), JSON.stringify(log));
        const req = await worker.evaluate(() => (globalThis as any).__m1req).catch(() => undefined);
        if (req) writeFileSync(join(OUT, `${CASE}-${browserName}-reqlog-search-w${sr.length}.json`), JSON.stringify(req));
      }
    }
    result['searchReads'] = sr;
    {
      // R1I: the instrumented store's counters and events of every worker
      const r1i: unknown[] = [];
      for (const worker of page.workers()) {
        const x = await worker.evaluate(() => { const g = globalThis as any; return g.__r1i ? JSON.stringify({ ...g.__r1i, url: location.href, reads: g.__m1reads }) : undefined; }).catch(() => undefined);
        if (x) r1i.push(JSON.parse(x));
      }
      writeFileSync(join(OUT, `${CASE}-${browserName}-r1i.json`), JSON.stringify(r1i));
    }
    result['searchWorkersRead'] = sr.length;
    result['workers'] = page.workers().length;
  }
  {
    const rec = await records(page);
    const t0 = lastDown(rec, 'run-losat');
    const s = rec.status['1']!;
    result['clickPageMs'] = t0;
    result['search'] = { wallMs: Math.round(s['completed']! - t0), phases: Object.fromEntries(Object.entries(s).map(([k, v]) => [k, Math.round(v - t0)])) };
  }
  await chooseRun(page, 1);
  result['subjectsShown'] = (await page.getByTestId('subject-count').textContent())?.trim();
  // The run's archive (outfmt 11 as stored)
  await page.getByTestId('results-view-outputs').click();
  await page.getByTestId('output-format').selectOption('11');
  await expect(page.getByTestId('result-output')).toContainText('Blast4-archive', { timeout: 120_000 });
  result['archiveBytes'] = await downloadSize(page, () => page.getByTestId('export-output').click(), KEEP ? join(OUT, `${CASE}-${browserName}.asn`) : undefined);
  result['archiveSha256'] = lastSha;
  save();
  if (SEARCH_ONLY) return;

  }
  // Format Archive: the archive of this session, outfmt 0, -num_descriptions 0 -num_alignments 500
  await openToolTab(page, 'blast-formatter');
  await described(page, 'bf-panel', 'ready');
  if (FRESH === undefined) {
    await page.getByTestId('bf-source-session').check();
    await expect(page.getByTestId('bf-session-select')).toBeVisible();
    if (DB_DIR !== undefined) {
      // Format Archive's session archive does not carry the search's database (its run fails: "the database 's16' of
      // the BLAST archive cannot be opened here"); the user gives the database's files as the run's files.
      const files = readdirSync(DB_DIR)
        .filter((name) => name.startsWith(`${DB_NAME}.`))
        .map((name) => join(DB_DIR, name));
      await page.getByTestId('bf-run-files-input').setInputFiles(files);
      await expect(page.getByTestId('bf-run-files-list')).toContainText(`${DB_NAME}.nsq`, { timeout: 60_000 });
      result['dbAsRunFiles'] = files.length;
    }
  } else {
    result['fresh'] = FRESH;
    result['archiveBytes'] = statSync(FRESH).size;
    await page.getByTestId('bf-archive-file-input').setInputFiles(FRESH);
    await expect(page.getByTestId('bf-archive-chosen')).toBeVisible({ timeout: 60_000 });
    if (DB_DIR !== undefined) {
      const files = readdirSync(DB_DIR)
        .filter((name) => name.startsWith(`${DB_NAME}.`))
        .map((name) => join(DB_DIR, name));
      await page.getByTestId('bf-run-files-input').setInputFiles(files);
      await expect(page.getByTestId('bf-run-files-list')).toContainText(`${DB_NAME}.nsq`, { timeout: 60_000 });
      result['dbAsRunFiles'] = files.length;
    }
  }
  const setOutfmt = async (value: string) => {
    await page.getByTestId('bf-outfmt-select').selectOption(value);
  };
  await setOutfmt('0');
  const toggle = page.getByTestId('bf-options-toggle');
  if ((await toggle.getAttribute('aria-expanded')) !== 'true') await toggle.click();
  await page.getByTestId('bf-param-extra').fill(`-num_descriptions 0 -num_alignments ${NA}`);
  await checked(page, 'bf-panel', 'ok');
  result['formatterCommand'] = (await page.getByTestId('bf-argv-validation').textContent())?.trim();

  let run = FRESH === undefined ? 1 : 0;
  const rounds: unknown[] = [];
  result['rounds'] = rounds;
  const formatRound = async (label: string, opts: { keepStdout?: boolean; during?: (run: number) => Promise<unknown> } = {}) => {
    run += 1;
    for (const worker of page.workers()) await worker.evaluate(() => { const g = globalThis as any; const st = g.__m1reads; if (st) Object.assign(st, { n: 0, bytes: 0, ms: 0, big: 0 }); if (g.__m1log) g.__m1log = []; if (g.__m1req) g.__m1req = []; }).catch(() => undefined);
    const sync = process.env['M1_SYNC_DROP'] === '1' && FRESH !== undefined && DB_DIR !== undefined
      ? await syncToDrop([FRESH, ...readdirSync(DB_DIR).filter((name) => name.startsWith(`${DB_NAME}.`)).map((name) => join(DB_DIR, name))])
      : undefined;
    const mem = sampler();
    await page.getByTestId('bf-run-losat').click();
    const during = opts.during === undefined ? undefined : await opts.during(run);
    await waitStatus(page, run, 'completed', 1_200_000);
    const memory = mem.stop();
    {
      // RS2B: the instrumented store's counters (dist-*-i only) of the formatter's workers
      const r1i: unknown[] = [];
      for (const worker of page.workers()) {
        const x = await worker.evaluate(() => { const g = globalThis as any; return g.__r1i ? JSON.stringify({ ...g.__r1i, url: location.href }) : undefined; }).catch(() => undefined);
        if (x) r1i.push(JSON.parse(x));
      }
      if (r1i.length > 0) writeFileSync(join(OUT, `${CASE}-${browserName}-r1i-${label}.json`), JSON.stringify(r1i));
    }
    const reads: unknown[] = [];
    for (const worker of page.workers()) {
      const st = await worker.evaluate(() => (globalThis as any).__m1reads).catch(() => undefined);
      if (st && st.n > 0) reads.push({ n: st.n, MiB: +(st.bytes / 2 ** 20).toFixed(1), ms: Math.round(st.ms), big: st.big });
      if (st && st.n > 0 && process.env['M1_READLOG'] === '1') {
        const log = await worker.evaluate(() => (globalThis as any).__m1log).catch(() => undefined);
        if (log) writeFileSync(join(OUT, `${CASE}-${browserName}-readlog-${label}-w${reads.length}.json`), JSON.stringify(log));
        const req = await worker.evaluate(() => (globalThis as any).__m1req).catch(() => undefined);
        if (req) writeFileSync(join(OUT, `${CASE}-${browserName}-reqlog-${label}-w${reads.length}.json`), JSON.stringify(req));
      }
    }
    const rec = await records(page);
    const t0 = lastDown(rec, 'bf-run-losat');
    const s = rec.status[String(run)]!;
    const record: Record<string, unknown> = {
      label,
      run,
      wallMs: Math.round(s['completed']! - t0),
      phases: Object.fromEntries(Object.entries(s).map(([k, v]) => [k, Math.round(v - t0)])),
      page: within(rec, t0, s['completed']!),
      memory,
      reads,
      ...(during === undefined ? {} : { during }),
      ...(sync === undefined ? {} : { sync }),
    };
    if (opts.during === undefined) await expect(page.getByTestId('tool-run-view')).toHaveAttribute('data-run', String(run), { timeout: 60_000 });
    if (opts.keepStdout) {
      record['command'] = (await page.getByTestId('result-command').textContent())?.trim();
      const tab = page.getByTestId('tool-output-download');
      await expect(tab).toBeVisible({ timeout: 120_000 });
      record['downloadLabel'] = (await tab.textContent())?.trim();
      record['stdoutBytes'] = await downloadSize(page, () => tab.click(), KEEP ? join(OUT, `${CASE}-${browserName}-${label}.txt`) : undefined);
      record['stdoutSha256'] = lastSha;
    }
    rounds.push(record);
    save();
    await openToolTab(page, 'blast-formatter');
  };
  for (let r = 1; r <= ROUNDS; r++) await formatRound(`outfmt0-r${r}`, { keepStdout: r === 1 });
  if (OUTFMT6) {
    await setOutfmt('6');
    await checked(page, 'bf-panel', 'ok');
    await formatRound('outfmt6', { keepStdout: true });
    await setOutfmt('0');
    await checked(page, 'bf-panel', 'ok');
  }
  if (PROBE) {
    // In-page timing of one input: from the input event's timeStamp (`start`: pointerdown, wheel or change) to the frame
    // painted after `done` holds (rAF, then a task after it).
    const arm = (start: string, done: 'scrolled' | string) =>
      page.evaluate(
        ([startEvent, doneWhat]) => {
          const m = (window as any).__m1;
          m.probe = { t0: undefined, t1: undefined };
          const list = () => document.querySelector('[data-testid="subject-list"]');
          const firstRow = () => Math.max(...[...(list()?.querySelectorAll('[role="row"]') ?? [])].map((row) => Number(row.getAttribute('aria-rowindex'))));
          const before = firstRow();
          document.addEventListener(startEvent!, (e) => (m.probe.t0 ??= e.timeStamp), { capture: true, once: true });
          const holds = () => (doneWhat === 'scrolled' ? firstRow() !== before : document.querySelector(doneWhat!) !== null);
          const obs = new MutationObserver(() => {
            if (m.probe.t0 !== undefined && holds()) {
              obs.disconnect();
              requestAnimationFrame(() => setTimeout(() => (m.probe.t1 = performance.now()), 0));
            }
          });
          m.probe.obs = obs;
          m.probe.scrollTop = () => list()?.scrollTop;
          if (doneWhat === 'scrolled') obs.observe(list()!, { subtree: true, childList: true, attributes: true, attributeFilter: ['aria-rowindex'] });
          else obs.observe(document, { subtree: true, childList: true, attributes: true, attributeFilter: ['data-run', 'aria-selected'] });
        },
        [start, done] as const,
      );
    const measured = async (): Promise<number | null> => {
      try {
        await page.waitForFunction(() => (window as any).__m1.probe.t1 !== undefined, undefined, { timeout: 30_000 });
      } catch {
        await page.evaluate(() => (window as any).__m1.probe.obs?.disconnect());
        return null;
      }
      return page.evaluate(() => Math.round((window as any).__m1.probe.t1 - (window as any).__m1.probe.t0));
    };
    const statusOf = (n: number) => page.getByTestId(`run-${n}-option`).getAttribute('data-status');
    // Run 1's Descriptions, chosen in the run picker while the formatter runs.
    const showRun1 = async (out: Record<string, unknown>, formatter: number) => {
      // After the app has opened the formatter's run (Run LOSAT opens it), as a user would choose run 1 then.
      await expect(page.locator(`[data-testid="run-status"][data-run="${formatter}"], [data-testid="tool-run-view"][data-run="${formatter}"]`).first()).toBeVisible({ timeout: 30_000 });
      out['statusAtPick'] = await statusOf(formatter);
      await page.getByTestId('tab-results').click();
      const value = await page.getByTestId('run-1-option').getAttribute('value');
      await arm('change', '[data-testid="results-hits"][data-run="1"] [data-testid="subject-list"] [role="row"]');
      await page.getByTestId('results-run').selectOption(value!);
      out['pickRun1ToPaintMs'] = await measured();
      await page.getByTestId('results-view-hits').click();
    };
    for (const kind of ['scroll', 'select'] as const) {
      await formatRound(`probe-${kind}`, {
        during: async (formatter) => {
          const out: Record<string, unknown> = {};
          await showRun1(out, formatter);
          const times: Array<number | null> = [];
          const list = page.getByTestId('subject-list');
          for (let i = 0; i < 20 && (await statusOf(formatter)) !== 'completed'; i++) {
            if (kind === 'scroll') {
              await list.scrollIntoViewIfNeeded();
              const box = await list.boundingBox();
              if (box === null) break;
              await page.mouse.move(box.x + box.width / 2, box.y + Math.min(box.height / 2, 60));
              await arm('wheel', 'scrolled');
              const before = await list.evaluate((el) => el.scrollTop);
              await page.mouse.wheel(0, 300);
              const after = await list.evaluate((el) => el.scrollTop);
              ((out['scrollTops'] ??= []) as unknown[]).push([before, after]);
            } else {
              const row = page.locator('[data-testid="subject-list"] [role="row"][aria-selected="false"]').nth(1);
              const id = await row.getAttribute('data-testid', { timeout: 2_000 }).catch(() => null);
              if (id === null) break;
              await arm('pointerdown', `[data-testid="${id}"][aria-selected="true"]`);
              await page.getByTestId(id).click({ timeout: 5_000 });
            }
            const status = await statusOf(formatter);
            times.push(await measured());
            (out['statusAtInput'] ??= [] as unknown[]) && (out['statusAtInput'] as unknown[]).push(status);
          }
          out[`${kind}ToPaintMs`] = times;
          return out;
        },
      });
      save();
    }
    // A search queued meanwhile (the search form as it is: the same query and subject).
    await formatRound('probe-queue', {
      during: async (formatter) => {
        await expect(page.locator(`[data-testid="run-status"][data-run="${formatter}"], [data-testid="tool-run-view"][data-run="${formatter}"]`).first()).toBeVisible({ timeout: 30_000 });
        await page.getByTestId('tab-search').click();
        await expect(page.getByTestId('run-losat')).toBeVisible();
        const status = 'see records';
        await submit(page);
        const tab = await page.getByTestId('tab-results').getAttribute('aria-selected');
        if (tab !== 'true') await page.getByTestId('tab-results').click();
        return { formatterStatusAtQueue: status, queuedRun: formatter + 1, resultsShownAfterSubmit: tab };
      },
    });
    const queued = run + 1;
    await page.getByTestId('tab-results').click();
    await expect(page.getByTestId(`run-${queued}-option`)).toHaveAttribute('data-status', /^(preparing|running|finalizing|completed)$/, { timeout: 120_000 });
    const rec = await records(page);
    const t0 = lastDown(rec, 'run-losat');
    const s = rec.status[String(queued)]!;
    const fmt = rec.status[String(run)]!;
    const left = Math.min(...['preparing', 'running', 'finalizing', 'completed'].map((k) => s[k] ?? Infinity));
    result['queuedSearch'] = {
      waitedMs: Math.round(left - t0),
      formatterEndAfterQueueMs: Math.round(fmt['completed']! - t0),
      phases: Object.fromEntries(Object.entries(s).map(([k, v]) => [k, Math.round(v - t0)])),
    };
    save();
  }
  save();
});
