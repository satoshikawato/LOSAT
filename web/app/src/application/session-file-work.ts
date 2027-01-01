// What "Save session" and "Open session…" do (application/session-file.ts, which loads this module when one of them starts).
import { failureText } from 'losat/domain';
import { SESSION_MIME, sessionBytes, sessionFileName, storedBytesOf, writeSession, type PlacedBlock, type SessionApp } from '../domain/saved-session';
import { openSession, textBytesToRead } from '../domain/saved-session-open';
import { loadedResult, loadedRuns, notInFile, savedSession, sessionToSave, type SavedRun } from '../domain/saved-session-runs';
import type { SessionParts } from '../domain/saved-session-parts';
import { formatBytes } from '../domain/units';
import { untilAborted } from '../domain/until-aborted';
import type { Compression } from '../ports/compression';
import type { DataGateway } from '../ports/data';
import type { Downloader } from '../ports/download';
import type { Coordinator, OpenedRun } from './coordinator';
import { isToolRun } from './run-kept';
import { noneSavedMessage, openedMessage, runsText, savedMessage, type NotSaved } from './session-file-words';
import type { SessionFileWork, SessionMessage, SessionProgress } from './session-file';

export interface SessionFileDeps {
  readonly coordinator: Pick<Coordinator, 'state' | 'savedRun' | 'addOpened'>;
  readonly data: Pick<DataGateway, 'readSavedStream' | 'openSavedRuns' | 'appendSavedRun' | 'takeSavedRuns' | 'discardSavedRuns' | 'deleteRun' | 'indexInput'>;
  readonly compression: Compression;
  readonly downloader: Pick<Downloader, 'open'>;
  readonly app: SessionApp;
  readonly now: () => number;
  readonly newId: () => string;
  /** Shows a run in the results. */
  readonly show: (runId: string) => void;
}

export const sessionFileWork = (deps: SessionFileDeps): SessionFileWork => ({
  save: (progress, signal) => save(deps, progress, signal),
  open: (file, progress, signal) => open(deps, file, progress, signal),
});

/**
 * The one place that ends a wait for Cancel: `port`, whose every call ends for its caller once `signal` is aborted, also one that
 * the Data worker or a file never answers. `last` settles when the last call that was sent has ended (one is sent at a time).
 */
function cancellable<T extends object>(port: T, signal: AbortSignal): { readonly calls: T; readonly last: () => Promise<unknown> } {
  let last: Promise<unknown> = Promise.resolve();
  const calls = new Proxy(port, {
    get: (target, name) => {
      const member: unknown = Reflect.get(target, name);
      if (typeof member !== 'function') return member;
      return async (...args: unknown[]): Promise<unknown> => {
        signal.throwIfAborted();
        const call = Promise.resolve(Reflect.apply(member, target, args) as unknown);
        last = call.catch(() => undefined);
        return untilAborted(call, signal);
      };
    },
  });
  return { calls, last: () => last };
}

async function save(deps: SessionFileDeps, progress: SessionProgress, signal: AbortSignal): Promise<SessionMessage> {
  const { compression, downloader, app, now } = deps;
  const { calls: coordinator } = cancellable(deps.coordinator, signal);
  const { calls: data } = cancellable(deps.data, signal);
  const options = { app, savedAt: now(), sequences: true };
  const runs: SavedRun[] = [];
  const refused: NotSaved['refused'][number][] = [];
  const without: NotSaved['without'][number][] = [];
  for (const view of coordinator.state.get().runs) {
    const { number } = view.snapshot;
    if (isToolRun(view)) without.push('tool');
    else if (view.status !== 'completed' || view.result === undefined) without.push(view.status === 'cancelled' || view.status === 'failed' ? view.status : 'unfinished');
    else {
      try {
        const run = await coordinator.savedRun({ ...view, result: view.result });
        // What cannot be written of one run is found here, before the manifest of all is made.
        savedSession([run], options);
        runs.push(run);
      } catch (error) {
        signal.throwIfAborted();
        refused.push({ number, problem: failureText(error).message });
      }
    }
  }
  // The outputs are read twice: `sessionToSave` asks of each what opening will ask, and then they are written.
  let size = sessionBytes(savedSession(runs, options).manifest);
  let of = size + runs.reduce((sum, run) => sum + storedBytesOf(run), 0);
  let done = 0;
  const read = async (runId: string, { block }: PlacedBlock, start: number, end: number): Promise<Uint8Array> => {
    if (block.kind !== 'stream') throw new Error('only the outputs of a run are in the Data worker');
    const bytes = await data.readSavedStream(runId, block.stream, start, end);
    progress((done += bytes.length), of, size);
    return bytes;
  };
  const { session, leftOut } = await sessionToSave(runs, options, (run, block, start, end) => read(run.snapshot.runId, block, start, end));
  refused.push(...leftOut);
  if (session === undefined) return noneSavedMessage({ refused, without });
  const { manifest } = session;
  size = sessionBytes(manifest);
  of = done + size;
  const snapshots = new Map(runs.map(({ snapshot }) => [snapshot.number, snapshot]));
  const name = sessionFileName(options.savedAt);
  const file = downloader.open(name, SESSION_MIME);
  let written = 0;
  try {
    const blocks = writeSession(manifest, async (placed, start, end) => {
      if (placed.block.kind === 'stream') return read(snapshots.get(manifest.runs[placed.block.run - 1]!.number)!.runId, placed, start, end);
      signal.throwIfAborted();
      progress((done += end - start), of, size);
      return session.read(placed, start, end);
    });
    for await (const piece of compression.gzip(blocks)) {
      signal.throwIfAborted();
      await file.write(piece);
      written += piece.length;
    }
    signal.throwIfAborted();
    await file.close();
  } catch (error) {
    file.abort();
    throw error;
  }
  const lacks = manifest.runs.flatMap((run) => notInFile(manifest, run, { snapshot: snapshots.get(run.number)! }).map((item) => ({ number: run.number, item })));
  return savedMessage(`Saved ${name} (${formatBytes(written)}) with ${runsText(manifest.runs.map(({ number }) => number))}.`, { refused, without }, lacks);
}

async function open(deps: SessionFileDeps, file: File, progress: SessionProgress, signal: AbortSignal): Promise<SessionMessage> {
  const { compression, newId, show } = deps;
  const { calls: coordinator } = cancellable(deps.coordinator, signal);
  const { calls: data, last } = cancellable(deps.data, signal);
  let runIds: readonly string[] = [];
  let parts: SessionParts;
  let opened: readonly OpenedRun[];
  let size = 0;
  /** The bytes of the blocks, those of the texts, which are read after them, and one: the page has the runs. */
  let of = 0;
  let done = 0;
  try {
    parts = await openSession(compression.gunzip(file, signal), {
      begin: async (manifest) => {
        size = sessionBytes(manifest);
        of = size + textBytesToRead(manifest) + 1;
        runIds = manifest.runs.map(newId);
        await data.openSavedRuns(manifest.runs.map(({ blocks }, k) => ({ runId: runIds[k]!, blocks })));
      },
      store: (run, stream, bytes) => data.appendSavedRun(runIds[run - 1]!, stream, bytes.slice()),
      scan: (reader, text) => data.indexInput(reader, new Blob([text])),
      did: (bytes) => progress((done += bytes), of, size),
    });
    await data.takeSavedRuns(runIds);
    // The session has the runs once this function has run: a Cancel comes before it, or has nothing left to end.
    const make = (taken: ReadonlySet<number>) => {
      signal.throwIfAborted();
      return loadedRuns(parts, runIds, newId, taken).map((run) => ({ ...run, result: loadedResult(run) }));
    };
    opened = await coordinator.addOpened(make, { name: file.name, savedAt: parts.manifest.savedAt });
  } catch (error) {
    // At once, and again for what a call that was still on its way began or committed. The page says why the file was not
    // opened, not that a removal failed; what is left to remove is removed all the same.
    const drop = async (): Promise<void> => {
      await deps.data.discardSavedRuns(runIds).catch(() => undefined);
      await last();
      for (const runId of runIds) await deps.data.deleteRun(runId).catch(() => undefined);
    };
    // Behind the screen after a Cancel, which waits for nothing.
    await untilAborted(drop(), signal).catch(() => undefined);
    throw error;
  }
  show(opened.at(-1)!.snapshot.runId);
  const { manifest } = parts;
  const here = opened.map(({ snapshot }) => snapshot.number);
  return openedMessage(
    file.name,
    manifest.runs.map(({ number }, k) => [number, here[k]!] as const),
    manifest.runs.flatMap((run, k) => notInFile(manifest, run, { parts }).map((item) => ({ number: here[k]!, item }))),
  );
}
