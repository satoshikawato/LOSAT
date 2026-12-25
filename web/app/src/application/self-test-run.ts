// What the self-test runs (application/self-test.ts has its place in the page): each small example on many threads and on
// one, through the application's engine, and the SHA-256 of outfmt 0, 6 and 7 against the table of NCBI BLAST+'s outputs
// (domain/small-example-digests.ts). It loads when the self-test starts, with the records and the table.
//
// It has the engine to itself (Coordinator.withEngine) and is no run of the application: its inputs are sources of the Data
// worker that are dropped after each search, as a run's are, and its outputs stay in this module's memory, so that nothing
// of it is in the queue, the results or the storage.
import { failureName, OUTPUT_FORMATS, type InputRole, type OutputFormat, type ProgramId } from 'losat/domain';
import type { EngineGateway, EngineInput, RunOutputSink } from 'losat/ports';
import { NCBI_BLAST_VERSION, SMALL_EXAMPLE_DIGESTS } from '../domain/small-example-digests';
import { smallExampleSearches, type SmallExampleSearch } from '../domain/small-examples';
import type { DataGateway } from '../ports/data';
import { failureSentence } from './availability';
import type { Coordinator } from './coordinator';
import type { SelfTestCase, SelfTestOutcome, SelfTestRun, SelfTestState } from './self-test';
import type { Store } from './store';

export interface SelfTestParts {
  readonly coordinator: Pick<Coordinator, 'withEngine'>;
  readonly engine: Pick<EngineGateway, 'run' | 'cancel'>;
  readonly data: Pick<DataGateway, 'addSource' | 'indexSource' | 'buildRunInput' | 'dropSource'>;
  /** The threads of each example's searches, in order. */
  readonly threads: readonly number[];
  readonly digest: (bytes: Uint8Array) => Promise<string>;
  readonly newRunId: () => string;
  readonly now: () => number;
  /** Why this build cannot run it. */
  readonly unavailable?: string;
}

export const FAKE_ENGINE = 'This development build has no search engine, so the self-test cannot run.';

export const selfTestRun =
  (parts: SelfTestParts): SelfTestRun =>
  async (state, stop) => {
    if (parts.unavailable !== undefined) {
      state.set({ status: 'finished', cases: [], summary: parts.unavailable });
      return undefined;
    }
    return (await parts.coordinator.withEngine(stop, (onStart) => runCases(parts, state, stop.signal, onStart))) ? undefined : 'in-use';
  };

async function runCases(parts: SelfTestParts, state: Store<SelfTestState>, stop: AbortSignal, onStart: () => void): Promise<void> {
  const plan = smallExampleSearches().flatMap((search) => parts.threads.map((threads) => ({ search, threads })));
  let cases: readonly SelfTestCase[] = plan.map(({ search, threads }) => ({ program: search.program, threads, state: 'waiting' }));
  const change = (index: number, to: Partial<SelfTestCase>): void => {
    cases = cases.map((entry, at) => (at === index ? { ...entry, ...to } : entry));
    state.set({ status: 'running', cases });
  };
  for (const [index, { search, threads }] of plan.entries()) {
    const startedAt = parts.now();
    if (!stop.aborted) change(index, { state: 'running' });
    let ended: Partial<SelfTestCase>;
    try {
      ended = await runCase(parts, search, threads, stop, onStart);
    } catch (error) {
      // A stop that is no Cancel is the end of the Data worker, without which no search runs.
      ended = cancelled(stop) ? { state: 'cancelled' } : { outcome: { kind: 'failed', message: failureSentence(error) } };
    }
    change(index, ended.state === 'cancelled' ? ended : { ...ended, state: 'done', ms: parts.now() - startedAt });
  }
  state.set({ status: 'finished', cases, summary: summaryOf(cases) });
}

const cancelled = (stop: AbortSignal): boolean => stop.aborted && failureName(stop.reason) === 'AbortError';

/**
 * Runs one search and compares its outputs; rejects when it could not run, or with the reason of `stop` as soon as it comes.
 * `onStart`: the engine has started it.
 */
async function runCase(parts: SelfTestParts, search: SmallExampleSearch, threads: number, stop: AbortSignal, onStart: () => void): Promise<Partial<SelfTestCase>> {
  stop.throwIfAborted();
  const { engine, data } = parts;
  const { program } = search;
  let onStop!: () => void;
  const stopped = new Promise<never>((_, reject) => (onStop = () => reject(stop.reason as Error)));
  stop.addEventListener('abort', onStop);
  // Nothing waits for a part that no longer answers: a stop ends each wait.
  const unlessStopped = <T>(answer: Promise<T>): Promise<T> => Promise.race([answer, stopped]);
  const runId = parts.newRunId();
  const sources: Array<Promise<{ readonly sourceId: string }>> = [];
  const read = async (role: InputRole, file: SmallExampleSearch['query']): Promise<EngineInput> => {
    const source = data.addSource(new File([file.text], file.name, { type: 'text/plain' }));
    sources.push(source);
    const { sourceId } = await unlessStopped(source);
    const { revisionId } = await unlessStopped(data.indexSource(sourceId, { program, role, dataLoaders: true, parseDeflines: false, database: false }));
    const { bytes, sha256, records } = await unlessStopped(data.buildRunInput([revisionId]));
    return { bytes, sha256, records, revisionIds: [revisionId] };
  };
  try {
    const query = await read('query', search.query);
    const subject = await read('subject', search.subject);
    const outputs = new Map<number, Uint8Array[]>(OUTPUT_FORMATS.map((format) => [format, []]));
    // The gateway gives every message before the answer of `run`. An output that did not come whole has another SHA-256.
    const sink: RunOutputSink = {
      postMessage: (message) => {
        if (message.type === 'chunk') outputs.get(message.stream)?.push(message.bytes);
        else if (message.type === 'discard') outputs.set(message.stream, []);
      },
    };
    const { path, threads: used, engineBuild, fallbackReason } = await unlessStopped(
      engine.run({ runId, argv: search.argv, query, subject, requestedThreads: threads }, sink, (phase) => {
        if (phase === 'running') onStart();
      }),
    );
    const formats: Array<{ format: OutputFormat; expected: string; got: string }> = [];
    for (const format of OUTPUT_FORMATS) {
      const got = await unlessStopped(parts.digest(withNcbiVersion(program, format, joined(outputs.get(format)!))));
      const expected = SMALL_EXAMPLE_DIGESTS[program].sha256[format];
      if (got !== expected) formats.push({ format, expected, got });
    }
    return {
      outcome: formats.length === 0 ? { kind: 'same' } : { kind: 'different', formats },
      runtime: { path, threads: used, engineBuild, ...(fallbackReason === undefined ? {} : { fallbackReason }) },
    };
  } finally {
    stop.removeEventListener('abort', onStop);
    if (stop.aborted) engine.cancel(runId);
    // Also a source that comes after the stop.
    for (const source of sources) void source.then(({ sourceId }) => data.dropSource(sourceId)).catch(() => undefined);
  }
}

/**
 * An output with NCBI BLAST+'s version in its first line, as the outputs of the table have it. LOSAT states its own there:
 * `BLASTN (LOSAT 0.2.0)`, NCBI's `BLASTN 2.17.0+` (LOSAT/src/wording.rs), after `# ` in outfmt 7; outfmt 6 has no such
 * line. Every other byte stays, and so does an output whose first line is another.
 */
export function withNcbiVersion(program: ProgramId, format: OutputFormat, bytes: Uint8Array): Uint8Array {
  if (format === 6) return bytes;
  const name = `${format === 7 ? '# ' : ''}${program.toUpperCase()} `;
  const end = bytes.indexOf(0x0a);
  // A byte order mark is a difference too: without `ignoreBOM` the decoder drops it.
  const line = new TextDecoder('utf-8', { ignoreBOM: true }).decode(bytes.subarray(0, end));
  if (end < 0 || !line.startsWith(name) || !/^\(LOSAT [^()]+\)$/.test(line.slice(name.length))) return bytes;
  return joined([new TextEncoder().encode(`${name}${NCBI_BLAST_VERSION}+`), bytes.subarray(end)]);
}

function joined(chunks: readonly Uint8Array[]): Uint8Array {
  const all = new Uint8Array(chunks.reduce((length, chunk) => length + chunk.length, 0));
  let at = 0;
  for (const chunk of chunks) {
    all.set(chunk, at);
    at += chunk.length;
  }
  return all;
}

const NCBI_BLAST = `NCBI BLAST+ ${NCBI_BLAST_VERSION}`;

/** How the self-test ended, in words: what the searches gave, and why those for many threads ran on one, if they did. */
function summaryOf(cases: readonly SelfTestCase[]): string {
  const count = (kind: SelfTestOutcome['kind']) => cases.filter((entry) => entry.outcome?.kind === kind).length;
  const [same, different, failed] = [count('same'), count('different'), count('failed')];
  const ended = same + different + failed;
  const sentences = ended < cases.length ? [`The self-test was cancelled after ${ended} of ${searches(cases.length)}.`] : [];
  if (ended > 0) {
    const counts = [
      same === ended && ended > 1 ? `All ${searches(ended)} gave the outputs of ${NCBI_BLAST}` : `${same} of ${searches(ended)} gave the outputs of ${NCBI_BLAST}`,
      ...(different === 0 ? [] : [`${different} gave other outputs`]),
      ...(failed === 0 ? [] : [`${failed} failed`]),
    ];
    sentences.push(`${counts.join('; ')}.`);
  }
  const serial = cases.find((entry) => entry.runtime?.fallbackReason !== undefined);
  if (serial !== undefined) sentences.push(`Searches for ${serial.threads} threads ran on 1, because ${serial.runtime!.fallbackReason!.replace(/\.$/, '')}.`);
  return sentences.join(' ');
}

const searches = (count: number): string => (count === 1 ? '1 search' : `${count} searches`);
