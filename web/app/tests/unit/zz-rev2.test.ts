import { appendFileSync } from 'node:fs';
const console = { log: (...x: unknown[]) => appendFileSync('/tmp/claude-1000/s/720809116088/scratchpad/REV-SMALL2/out.txt', x.join(' ') + '\n') };
import { describe, expect, it } from 'vitest';
import { UnavailableError, sha256Hex } from 'losat';
import type { ToolId } from '../../src/domain/tools';
import type { EnqueueAllResult } from '../../src/application/coordinator';
import { Availability, withRemedy, unavailableOf } from '../../src/application/availability';
import { SearchDraft } from '../../src/application/draft';
import { MaskingDraft } from '../../src/application/masking-draft';
import { ToolDraft } from '../../src/application/tool-draft';
import { MakeblastdbDraft } from '../../src/application/makeblastdb-draft';
import { DataService } from '../../src/infra/data/data-service';
import { MemoryBlockStore } from '../../src/infra/data/memory-block-store';
import { FakeEngine } from '../../src/infra/fake/fake-engine';
import { FakeAccessionFetcher } from '../../src/infra/fake/fake-fetcher';
import { FakeInputChecker, FakeScanner } from '../../src/infra/fake/fake-fasta';
import { NodeInflater } from './support/node-inflater';
import { until } from './support/wait';
const M = 'LOSAT could not download its engine file /engine/x.gzip (network error)';
const RELOAD = withRemedy(M);
const later = (ms: number) => new Promise<void>((r) => setTimeout(r, ms));
const file = (name: string) => new File(['>a\nACGT\n'], name);
function world() {
  const fake = new FakeEngine();
  const w = { down: false, dataDown: false, delay: 0, asks: 0, busy: false, busyWait: [] as Array<() => void>, queued: 0 };
  const guarded = async <T,>(answer: () => Promise<T>, own = false): Promise<T> => {
    w.asks++;
    if (w.delay > 0) await later(Math.random() * w.delay);
    if (w.down || own) throw new UnavailableError(M);
    return answer();
  };
  let token = 0;
  const svc = new DataService({ session: { store: new MemoryBlockStore(), cleanup: Promise.resolve({ state: 'done', removedSessions: 0 }) }, scanner: new FakeScanner(), inflater: new NodeInflater(), checker: new FakeInputChecker(), digest: sha256Hex, newToken: () => `t-${++token}` } as never);
  const index = svc.indexSource.bind(svc);
  svc.indexSource = ((...a: Parameters<typeof index>) => guarded(() => index(...a))) as never;
  const check = svc.checkInput.bind(svc);
  svc.checkInput = ((...a: Parameters<typeof check>) => guarded(() => check(...a))) as never;
  const queue = async (): Promise<EnqueueAllResult> => {
    if (w.delay > 0) await later(1);
    if (w.down) return { ok: false, reason: 'unavailable', message: RELOAD, problem: M };
    w.queued++;
    return { ok: true, runIds: ['r'] };
  };
  const toolDeps = (extra: object = {}) => ({
    engine: {
      describeTool: (tool: ToolId) => guarded(() => fake.describeTool(tool)),
      start: (argv: readonly string[]) => guarded(() => fake.start(argv)),
      validateTool: async (argv: readonly string[]) => {
        if (w.busy) await new Promise<void>((r) => w.busyWait.push(r));
        return guarded(() => fake.validateTool(argv));
      },
    },
    data: {
      inflateToSessionFile: (given: File) => guarded(async () => ({ name: given.name, size: given.size, file: given })),
      dropSessionFile: async () => undefined,
      getToolOutputFile: () => Promise.reject(new Error('no run here')),
    },
    enqueueToolAll: queue, isBusy: () => w.busy, debounceMs: 0, ...extra,
  });
  const s = new SearchDraft({
    engine: { describe: (p) => guarded(() => fake.describe(p)), start: (a) => guarded(() => fake.start(a)), validate: (a) => guarded(() => fake.validate(a)), prepare: () => undefined },
    data: svc, enqueueAll: queue, fetcher: new FakeAccessionFetcher(), now: () => 0, debounceMs: 0,
  });
  const a = new MaskingDraft(toolDeps() as never); const b = new ToolDraft(toolDeps() as never); const c = new MakeblastdbDraft(toolDeps() as never);
  const av = new Availability({ draft: s, tools: [b, a, c], dataWorkerEnded: new Promise<Error>(() => undefined) });
  return { w, s, a, b, c, av, fake };
}
const settles = async (p: Promise<unknown>, ms = 3000) => (await Promise.race([p.then(() => true), later(ms).then(() => false)])) as boolean;

describe('rev2', () => {
  it('A: with a job running, an edit while the check is unavailable', async () => {
    const { w, a, av } = world();
    a.ensureLoaded(); await later(10);
    w.down = true; a.setFastaPaste('>q\nACGT\n');
    await until(() => a.state.get().validation.state === 'unavailable');
    await a.submit();
    expect(a.state.get().message?.text).toBe(RELOAD);
    const said: unknown[] = [];
    av.state.subscribe((x) => said.push(x));
    w.busy = true; w.down = false; // the words' start answers (Data worker), the Engine worker runs a job
    void a.askAgain(); await later(20);
    console.log('A busy', JSON.stringify(a.state.get().validation), JSON.stringify(a.state.get().message), a.unavailable());
    w.down = true; w.busy = false; w.busyWait.splice(0).forEach((r) => r()); await later(20);
    console.log('A after', JSON.stringify(a.state.get().validation), JSON.stringify(a.state.get().message), a.unavailable(), JSON.stringify(said));
  });
  it('B: random; what the page says never leaves while LOSAT is down; every recheck settles; all ends once LOSAT works', async () => {
    const bad: string[] = [];
    for (let seed = 1; seed <= 250; seed++) {
      let x = seed * 104729; const rnd = (n: number) => { x = (x * 1103515245 + 12345) & 0x7fffffff; return (x >> 8) % n; };
      const { w, s, a, b, c, av } = world();
      const log: string[] = [];
      const phase = rnd(2); // 0: down from the start; 1: down after load
      if (phase === 0) w.down = true;
      a.ensureLoaded(); b.ensureLoaded(); c.ensureLoaded(); await s.idle(); await later(3);
      w.down = true; w.delay = rnd(3);
      s.setPaste('query', '>q\nACGT\n'); s.setPaste('subject', '>s\nACGT\n'); a.setFastaPaste('>q\nACGT\n');
      await s.idle(); await later(5 + w.delay * 3);
      const problem0 = av.state.get().problem;
      if (problem0 === undefined) { bad.push(`seed ${seed} no problem phase ${phase}`); continue; }
      let left = 0; const st = av.state.subscribe((v) => { if (v.problem === undefined) left++; });
      const rechecks: Promise<unknown>[] = []; const submits: Promise<unknown>[] = [];
      for (let k = 0; k < 14; k++) {
        const act = rnd(12); const f = rnd(4); const tool = [a, b, c][f % 3]!;
        log.push(`${act}/${f}`);
        if (act === 0) rechecks.push(av.recheck());
        else if (act === 1) submits.push(f === 3 ? s.submit() : tool.submit());
        else if (act === 2) tool.setFastaPaste(`>q${k}\nACGT\n`);
        else if (act === 3) (f % 2 ? a : b).addFastaFiles([file(`f${k}.fa.gz`)]);
        else if (act === 4) s.setPaste(f % 2 ? 'query' : 'subject', `>q${k}\nACGTA\n`);
        else if (act === 5) s.setProgram((['blastn', 'blastp', 'blastx', 'tblastn'] as const)[f]!);
        else if (act === 6) a.setTool(f % 2 ? 'segmasker' : 'dustmasker');
        else if (act === 7) tool.setExtra(f === 3 ? '-help' : f === 2 ? '' : '-parse_seqids');
        else if (act === 8) b.setStage(f % 2 ? 'mask' : 'mk_counts');
        else if (act === 9) s.setExtra(f % 2 ? '-help' : '');
        else if (act === 10) s.addFiles('query', [file(`s${k}.fa`)]);
        else { const e = a.state.get().fastaFiles[0]; if (e) a.removeFastaFile(e.key); }
        await later(rnd(4));
      }
      await later(15);
      st();
      if (left > 0) bad.push(`seed ${seed} alert left ${left} while down: ${log.join(' ')}`);
      if (!(await settles(Promise.all([...rechecks, ...submits, s.idle()])))) bad.push(`seed ${seed} recheck/submit does not settle: ${log.join(' ')}`);
      // up
      w.down = false; w.delay = 0;
      if (!(await settles(av.recheck()))) bad.push(`seed ${seed} last recheck hangs`);
      await s.idle(); await later(10); await s.idle(); await later(5);
      const u = [unavailableOf(s.state.get()), a.unavailable(), b.unavailable(), c.unavailable(), av.state.get().problem];
      const m = [s, a, b, c].map((d) => d.state.get().message?.text);
      if (u.some((v) => v !== undefined) || m.some((t) => t?.includes('Reload'))) bad.push(`seed ${seed} still says ${JSON.stringify(u)} ${JSON.stringify(m)} ${log.join(' ')}`);
      const unread = [...a.state.get().fastaFiles, ...b.state.get().fastaFiles].filter((e) => e.status === 'failed' && e.unavailable);
      if (unread.length > 0) bad.push(`seed ${seed} unread files after recovery ${log.join(' ')}`);
    }
    console.log('B bad', bad.length, '\n' + bad.slice(0, 15).join('\n'));
  }, 200000);
});
