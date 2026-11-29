// The workers that the harness page starts, and the last messages between the page and each (line WQA's D38). A search
// that stalls stops in one of the page's workers or between them: the Data worker (`start`/`validate` on its serial
// reactor, the inputs' import, the SHA-256 of a run input, `openRun`), the Engine worker (a new one when the runtime is
// renewed, its `run`, its phases) and the messages between them. The run's own steps (engine.ts, SearchProgress) cannot
// tell those apart; this record can: a Data worker call with no answer, an Engine worker that was sent `run` or `init`
// and has said nothing since. It only observes: each message passes as it was sent.

interface TracedWorker {
  readonly name: string;
  /** The how-manyth worker of that name in this page. */
  readonly number: number;
  readonly created: number;
  terminated?: number;
  sent?: { readonly kind: string; readonly at: number };
  received?: { readonly kind: string; readonly at: number };
  /** The calls of the Data worker's RPC (infra/data-worker/rpc.ts) that have no answer yet, by request ID. */
  readonly pending: Map<number, { readonly method: string; readonly at: number }>;
  error?: { readonly message: string; readonly at: number };
}

const traced: TracedWorker[] = [];

/** What a message is: an Engine worker command or event's `type`, an RPC request's `method`, or an RPC answer. */
function kindOf(message: unknown): string {
  if (typeof message !== 'object' || message === null) return typeof message;
  const { type, method, id, ok } = message as { type?: unknown; method?: unknown; id?: unknown; ok?: unknown };
  if (typeof type === 'string') return type;
  if (typeof method === 'string') return method;
  if (typeof id === 'number' && typeof ok === 'boolean') return ok ? 'answer' : 'error';
  return 'message';
}

const Native = globalThis.Worker;
if (Native !== undefined) {
  class Traced extends Native {
    private readonly traced: TracedWorker;

    constructor(url: string | URL, options?: WorkerOptions) {
      super(url, options);
      const name = options?.name ?? String(url);
      const entry: TracedWorker = {
        name,
        number: traced.filter((worker) => worker.name === name).length + 1,
        created: performance.now(),
        pending: new Map(),
      };
      this.traced = entry;
      traced.push(entry);
      this.addEventListener('message', (event: MessageEvent<unknown>) => {
        const { data } = event;
        entry.received = { kind: kindOf(data), at: performance.now() };
        const id = (data as { id?: unknown } | null)?.id;
        if (typeof id === 'number' && typeof (data as { ok?: unknown }).ok === 'boolean') entry.pending.delete(id);
      });
      this.addEventListener('error', (event: ErrorEvent) => {
        entry.error = { message: event.message || 'an error event', at: performance.now() };
      });
    }

    override postMessage(message: unknown, transfer?: Transferable[] | StructuredSerializeOptions): void {
      const at = performance.now();
      this.traced.sent = { kind: kindOf(message), at };
      const { id, method } = (message ?? {}) as { id?: unknown; method?: unknown };
      if (typeof id === 'number' && typeof method === 'string') this.traced.pending.set(id, { method, at });
      super.postMessage(message, transfer as Transferable[]);
    }

    override terminate(): void {
      this.traced.terminated ??= performance.now();
      super.terminate();
    }
  }
  globalThis.Worker = Traced;
}

/**
 * The page's workers that run now or that started or ended after `since` (performance.now()), one line each: when it
 * started and ended, the last message each way, and the Data worker calls with no answer, in seconds before now.
 */
export function describeWorkers(since: number): string[] {
  const now = performance.now();
  const ago = (at: number) => `${((now - at) / 1000).toFixed(1)} s ago`;
  const shown = traced.filter((worker) => worker.terminated === undefined || worker.terminated >= since || worker.created >= since);
  const lines = shown.map((worker) => {
    const parts = [`${worker.name} #${worker.number}: started ${ago(worker.created)}`];
    if (worker.terminated !== undefined) parts.push(`ended ${ago(worker.terminated)}`);
    parts.push(worker.sent === undefined ? 'sent nothing' : `last sent ${worker.sent.kind} ${ago(worker.sent.at)}`);
    parts.push(worker.received === undefined ? 'received nothing' : `last received ${worker.received.kind} ${ago(worker.received.at)}`);
    const pending = [...worker.pending.values()].map(({ method, at }) => `${method} (sent ${ago(at)})`);
    if (pending.length > 0) parts.push(`no answer yet to ${pending.join(', ')}`);
    if (worker.error !== undefined) parts.push(`error "${worker.error.message}" ${ago(worker.error.at)}`);
    return parts.join('; ');
  });
  const older = traced.length - shown.length;
  return older === 0 ? lines : [...lines, `(${older} older workers had ended)`];
}
