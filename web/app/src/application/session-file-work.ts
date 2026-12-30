// What "Save session" and "Open session…" do (application/session-file.ts, which loads this module when one of them starts).
import { failureText } from 'losat/domain';
import { isTerminal } from '../domain/run';
import { SESSION_MIME, SessionFileError, sessionBytes, sessionFileName, writeSession, type PlacedBlock, type SessionApp } from '../domain/saved-session';
import { openSession } from '../domain/saved-session-open';
import { loadedResult, loadedRuns, notInFile, savedSession, sessionToSave, type NotInFile, type SavedRun } from '../domain/saved-session-runs';
import { toolRunTitle } from '../domain/tools';
import { formatBytes } from '../domain/units';
import type { Compression } from '../ports/compression';
import type { DataGateway } from '../ports/data';
import type { Downloader } from '../ports/download';
import type { Coordinator } from './coordinator';
import { isToolRun } from './run-kept';
import { named } from './search-settings';
import { untilAborted } from './until-aborted';
import type { SessionFileWork, SessionMessage, SessionProgress } from './session-file';

export interface SessionFileDeps {
  readonly coordinator: Pick<Coordinator, 'state' | 'savedRun' | 'addOpened'>;
  readonly data: Pick<DataGateway, 'readSavedStream' | 'openSavedRuns' | 'appendSavedRun' | 'takeSavedRuns' | 'discardSavedRuns' | 'indexInput'>;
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

async function save({ coordinator, data, compression, downloader, app, now }: SessionFileDeps, progress: SessionProgress, signal: AbortSignal): Promise<SessionMessage> {
  const runs: SavedRun[] = [];
  const without: string[] = [];
  for (const view of coordinator.state.get().runs) {
    signal.throwIfAborted();
    const { number } = view.snapshot;
    if (isToolRun(view)) without.push(`Run ${number}: ${toolRunTitle(view.snapshot.tool, view.snapshot.stage)}`);
    else if (view.status !== 'completed' || view.result === undefined) without.push(`Run ${number}: ${isTerminal(view.status) ? view.status : 'not finished'}`);
    else {
      try {
        runs.push(await coordinator.savedRun({ ...view, result: view.result }));
      } catch (error) {
        without.push(`Run ${number} cannot be saved in a session file: ${failureText(error).message}`);
      }
    }
  }
  const options = { app, savedAt: now(), sequences: true };
  // The outputs are read twice: `sessionToSave` asks of each what opening will ask, and then they are written.
  let size = sessionBytes(savedSession(runs, options).manifest);
  let of = size + runs.reduce((sum, { blocks }) => sum + Object.values(blocks).reduce((all, length) => all + length, 0), 0);
  let done = 0;
  const read = async (runId: string, { block }: PlacedBlock, start: number, end: number): Promise<Uint8Array> => {
    signal.throwIfAborted();
    if (block.kind !== 'stream') throw new Error('only the outputs of a run are in the Data worker');
    const bytes = await data.readSavedStream(runId, block.stream, start, end);
    progress((done += bytes.length), of, size);
    return bytes;
  };
  const { session, leftOut } = await sessionToSave(runs, options, (run, block, start, end) => read(run.snapshot.runId, block, start, end));
  without.push(...leftOut.map(({ message }) => message));
  if (session === undefined) return said('The session was not saved: no run of it can be in a session file.', without, 'error');
  const { manifest } = session;
  size = sessionBytes(manifest);
  of = done + size;
  const idOf = new Map(runs.map(({ snapshot }) => [snapshot.number, snapshot.runId]));
  const name = sessionFileName(options.savedAt);
  const file = downloader.open(name, SESSION_MIME);
  let written = 0;
  try {
    const blocks = writeSession(manifest, async (placed, start, end) => {
      if (placed.block.kind === 'stream') return read(idOf.get(manifest.runs[placed.block.run - 1]!.number)!, placed, start, end);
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
  without.push(...manifest.runs.flatMap((run) => notInFile(manifest, run).map((item) => notInFileText(run.number, item))));
  return said(`Saved ${name} (${formatBytes(written)}) with ${runsText(manifest.runs.map(({ number }) => number))}.`, without);
}

async function open(
  { coordinator, data, compression, newId, show }: SessionFileDeps,
  file: File,
  progress: SessionProgress,
  signal: AbortSignal,
): Promise<SessionMessage> {
  let runIds: readonly string[] = [];
  let size = 0;
  let done = 0;
  async function* pieces(): AsyncGenerator<Uint8Array, void, void> {
    for await (const piece of compression.gunzip(file)) {
      signal.throwIfAborted();
      done += piece.length;
      if (size > 0) progress(done, size, size);
      yield piece;
    }
  }
  try {
    const parts = await openSession(pieces(), {
      begin: async (manifest) => {
        if (manifest.inputs.some(({ held }) => !held)) throw new SessionFileError('It was saved without its sequences, and this LOSAT Web opens only a file that has them.');
        const ids = manifest.runs.map(newId);
        await data.openSavedRuns(manifest.runs.map(({ blocks }, k) => ({ runId: ids[k]!, blocks })));
        runIds = ids;
        size = sessionBytes(manifest);
      },
      store: (run, stream, bytes) => {
        // One piece of a small file has the outputs of many runs.
        signal.throwIfAborted();
        return data.appendSavedRun(runIds[run - 1]!, stream, bytes.slice());
      },
      scan: (reader, text) => untilAborted(data.indexInput(reader, new Blob([text])), signal),
    });
    signal.throwIfAborted();
    await data.takeSavedRuns(runIds);
    const { manifest } = parts;
    const from = { name: file.name, savedAt: manifest.savedAt };
    const opened = await coordinator.addOpened((taken) => loadedRuns(parts, runIds, newId, taken).map((run) => ({ ...run, result: loadedResult(run) })), from);
    show(opened.at(-1)!.snapshot.runId);
    const before = manifest.runs.map(({ number }) => number);
    const now = opened.map(({ snapshot }) => snapshot.number);
    const renumbered = now.some((number, k) => number !== before[k]) ? ` (${runsText(before)} in the file)` : '';
    return said(
      `Opened ${runsText(now)} from ${file.name}${renumbered}.`,
      manifest.runs.flatMap((run, k) => notInFile(manifest, run).map((item) => notInFileText(now[k]!, item))),
    );
  } catch (error) {
    // It leaves alone the runs that were taken.
    await data.discardSavedRuns(runIds).catch(() => undefined);
    throw error;
  }
}

const said = (text: string, without: readonly string[], kind: SessionMessage['kind'] = without.length === 0 ? 'info' : 'partial'): SessionMessage => ({ kind, text, without: named(without) });

/** "Run 2", "Runs 1 and 2", "Runs 1 to 3, 5 and 7". */
export function runsText(numbers: readonly number[]): string {
  const ranges: [number, number][] = [];
  for (const number of numbers.toSorted((a, b) => a - b)) {
    const last = ranges.at(-1);
    if (last !== undefined && number === last[1] + 1) last[1] = number;
    else ranges.push([number, number]);
  }
  const items = ranges.flatMap(([from, to]) => (to - from > 1 ? [`${from} to ${to}`] : from === to ? [`${from}`] : [`${from}`, `${to}`]));
  return `Run${numbers.length === 1 ? '' : 's'} ${items.length === 1 ? items[0] : `${items.slice(0, -1).join(', ')} and ${items.at(-1)}`}`;
}

/** What the file does not have of run `number`, and what cannot be had without it. */
export function notInFileText(number: number, item: NotInFile): string {
  switch (item.what) {
    case 'sequences':
      return `the sequences of the ${item.role} ${item.name} of Run ${number}`;
    case 'database':
      return `the database ${item.name} of Run ${number}, which other output formats and the letters of its sequences need`;
    case 'conffile':
      return `the -conffile ${item.name} of Run ${number}`;
    case 'made-outputs':
      return item.count === 1 ? `1 output that blast_formatter made of Run ${number}` : `${item.count} outputs that blast_formatter made of Run ${number}`;
  }
}
