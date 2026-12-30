// Example sets (line WF-2, docs/web/fetch_design.md §9): "Example" puts a mode's query in the
// query box and its public subject set in the subject list. The small example's set is part of the
// site: a module that loads when the user asks. Another set comes from the copy saved in
// this browser when there is one (no request: it works offline), else it is downloaded, only
// now that the user asked, from the host that the in-place sentence names, and saved for the
// next time. One set loads at a time; another click, Cancel, a mode without the set, or a
// failure ends the load, and a failure names the site and leaves the draft as it was. Delete
// removes the saved copy and the subject sources made from it, in this tab and in the others.
// "Save to folder…" (or "Download") writes the saved copy outside the browser's storage (line
// WF-3); LOSAT does not read it back by itself: "Open FASTA files…" opens it. While a part of LOSAT
// could not be loaded or stopped, a set is not loaded: the line says what the page says (line WQA's
// sweep, D1; its review, M2, 2026-11-19).
import { isUnavailable } from 'losat/ports';
import { failureText } from 'losat/domain';
import {
  EXAMPLE_BYTE_LIMIT,
  EXAMPLE_SETS,
  exampleById,
  exampleHost,
  exampleQuery,
  examplesFor,
  type BundledExample,
  type BundledId,
  type DownloadExample,
  type DownloadId,
  type ExampleId,
  type ExampleSet,
} from '../domain/examples';
import { refusedSentence, unreachableSentence } from '../domain/download-sentences';
import { withUnit } from '../domain/units';
import type {
  DownloadResult,
  ExampleCopy,
  ExampleDeletions,
  ExampleStore,
  FileDownloader,
  SavedExample,
} from '../ports/example';
import type { FileSaver } from '../ports/download';
import { withRemedy, type Availability } from './availability';
import type { DraftState, SearchDraft } from './draft';
import { Store } from './store';

export type ExampleLoad =
  /**
   * Asking LOSAT again whether it can be used (Availability.recheck), before any request, and then, for a set that is
   * part of the site, loading its module: the row shows the load busy, with Cancel.
   */
  | { readonly state: 'asking' }
  /** Looking for the saved copy. */
  | { readonly state: 'reading' }
  | { readonly state: 'downloading'; readonly bytes: number; readonly total?: number }
  /** The set is downloaded, and the engine's decoders inflate it (DownloadProgress.inflating). */
  | { readonly state: 'inflating' }
  | { readonly state: 'saving' }
  /**
   * With `unavailable`, refused as a part of LOSAT could not be loaded or stopped (an UnavailableError, with the remedy):
   * it goes once LOSAT works (Availability). With `again`, the site's own file of the set could not be loaded, and `again`
   * names the button to press again (failedSentence).
   */
  | { readonly state: 'failed'; readonly message: string; readonly unavailable?: true; readonly again?: string };

/**
 * What the line says of a load that failed. For a file of the site it gives the remedy: the button pressed again is enough
 * after a break in the network, and only a reload helps once a new release of the site took the file away, which loses the
 * results that runs hold now (`resultsHeld`).
 */
export function failedSentence({ message, again }: Extract<ExampleLoad, { state: 'failed' }>, resultsHeld: boolean): string {
  return again === undefined ? message : withRemedy(message, resultsHeld, `Press ${again} again.`);
}

export interface ExamplesState {
  /** The saved copy of each set that was looked up; null when there is none. Only a set that is downloaded has one. */
  readonly saved: Readonly<Partial<Record<DownloadId, ExampleCopy | null>>>;
  /** The set being loaded, or the one whose load failed. */
  readonly load?: { readonly id: ExampleId; readonly progress: ExampleLoad };
  /**
   * A word on a set: why the set loaded last was not kept for the next time (it is used in this
   * tab only), or where its copy was saved.
   */
  readonly note?: { readonly id: DownloadId; readonly text: string };
  /** The set whose saved copy is being written into a folder or downloaded. */
  readonly copying?: DownloadId;
  /** The set put into the inputs last, and how many sets were put there (the screen tells each; WA2-AX-03). */
  readonly loaded?: { readonly id: ExampleId; readonly count: number };
  /**
   * The sets whose copy a Delete is removing: this tab's, from the press until the store has answered; another tab's,
   * from the moment it holds the copy until the copy has been read again after it. The copy in `saved` is the one before
   * the Delete, so the line neither opens nor offers it meanwhile (review r3 L2 of #2023; for another tab's Delete,
   * WUX-WMF-XTAB, review 4 (a) of #2023).
   */
  readonly deleting: Readonly<Partial<Record<DownloadId, true>>>;
}

export interface ExamplesDeps {
  /** The FASTA of the sets that are part of the site (domain/small-examples.ts); rejects when their module could not be loaded. */
  readonly bundled: () => Promise<Readonly<Record<BundledId, string>>>;
  readonly downloader: FileDownloader;
  readonly store: ExampleStore;
  readonly draft: Pick<SearchDraft, 'useExample' | 'dropExample' | 'started'> & { readonly state: Pick<Store<DraftState>, 'get'> };
  /** Deletions between tabs; without it, a tab hears only its own. */
  readonly deletions?: ExampleDeletions;
  /** Where a saved copy can be written; without it, "Save to folder…" and "Download" are not offered. */
  readonly saver?: FileSaver;
  /**
   * Whether LOSAT works: what of it could not be loaded or stopped, once the search form asked the engine again
   * (recheck); without it, LOSAT is taken to work.
   */
  readonly availability?: Pick<Availability, 'state' | 'recheck'>;
}

/** What the end of a Delete tells: why it failed (`note`), or nothing. */
type Told = Pick<ExamplesState, 'note'>;

/** What a load says of itself, on the row of its set. */
interface LoadReport {
  readonly progress: (next: ExampleLoad) => void;
  /** With `again`, the button to press again (ExampleLoad). */
  readonly fail: (message: string, again?: string) => void;
  /** Not the set's fault: what the page says, with the remedy, until LOSAT works again (the constructor). */
  readonly refuse: (problem: string) => void;
}

export class ExampleLoader {
  readonly state = new Store<ExamplesState>({ saved: {}, deleting: {} });
  private running: AbortController | undefined;
  private readonly pending = new Set<Promise<unknown>>();
  /**
   * Deletions in progress, this tab's and another tab's (until settled); a load of the same set waits for them. Each
   * resolves to what its end tells: the word of this tab's Delete, also when a later one heard from another tab ends the
   * mark instead (remoteDelete).
   */
  private readonly deleting = new Map<DownloadId, Promise<Told>>();

  constructor(private readonly deps: ExamplesDeps) {
    deps.deletions?.subscribe(({ kind, id }) => {
      const set = EXAMPLE_SETS.find((candidate) => candidate.id === id);
      if (set?.kind !== 'download') return;
      if (kind === 'deleting') {
        this.remoteDelete(set);
        return;
      }
      this.deps.draft.dropExample(set.id);
      this.setSaved(set.id, null);
    });
    // A load refused as a part of LOSAT could not be loaded said "Reload the page" also once LOSAT worked again (the
    // fifth review of line WQA's D1 and D2, L2, 2026-11-19).
    deps.availability?.state.subscribe(({ problem }) => {
      const { load } = this.state.get();
      if (problem === undefined && load?.progress.state === 'failed' && load.progress.unavailable === true) this.update({ load: undefined });
    });
  }

  /**
   * Follows the mode: ends the load of a set that the mode has no button for (running or
   * failed), and looks up the saved copies of the mode's sets that were not looked up yet
   * (storage only, no request).
   */
  refresh(): void {
    const sets = examplesFor(this.deps.draft.state.get().program);
    const load = this.state.get().load;
    if (load !== undefined && !sets.some((set) => set.id === load.id)) this.cancel();
    for (const set of sets) {
      if (set.kind !== 'download' || this.state.get().saved[set.id] !== undefined) continue;
      // A look-up that ends while a Delete removes the copy says nothing: the end of the Delete tells what stays.
      const found = (copy: ExampleCopy | null) => {
        if (this.state.get().deleting[set.id] !== true) this.setSaved(set.id, copy);
      };
      this.track(
        this.deps.store.readExample(set.id, set.url).then(
          (saved) => found(saved?.copy ?? null),
          () => found(null),
        ),
      );
    }
  }

  /** Loads a set into the draft for the current mode. */
  load(id: ExampleId): void {
    this.cancel();
    const controller = new AbortController();
    this.running = controller;
    this.track(this.loadSet(exampleById(id), controller.signal));
  }

  /** Stops the running load; the draft stays as it was. */
  cancel(): void {
    this.running?.abort();
    this.running = undefined;
    const { load } = this.state.get();
    if (load !== undefined) this.update({ load: undefined });
  }

  /** Removes the saved copy of a set, and the subject sources made from it, here and in the other tabs. */
  async delete(id: DownloadId): Promise<void> {
    if (this.state.get().load?.id === id) this.cancel();
    this.deps.draft.dropExample(id);
    const deletion = this.deleteCopy(id);
    this.deleting.set(id, deletion);
    // The press marks the set and takes away its note (an earlier Delete that failed, a save to a folder) in one change,
    // so that "Deleting the saved copy…" never stands beside it; this Delete tells its own.
    this.update({ deleting: this.deletingWith(id, true), ...(this.state.get().note?.id === id ? { note: undefined } : {}) });
    let told: Told = {};
    try {
      told = await deletion;
    } finally {
      // A Delete pressed again waits for this one: the set stays marked until the last has ended, which alone tells why it
      // failed, in the change that ends the mark, so that "Deleting the saved copy…" never stands beside it. An earlier
      // Delete's word goes unsaid: the later one tells its own (review r4 nit 1 of #2023). Another tab's hold heard
      // meanwhile ends the mark after it instead, and gets this word (remoteDelete).
      if (this.deleting.get(id) === deletion) {
        this.deleting.delete(id);
        this.update({ ...told, deleting: this.deletingWith(id, false) });
      }
    }
  }

  /**
   * Another tab's Delete holds the copy of the set and removes it: this tab does what its own press does (ends the load of
   * the set, drops the set's sources from the draft, takes away its note and marks it), and the mark ends, with the copy
   * read again, once that removal has ended (it removed the copy or failed, or that tab closed). A load, save to a folder
   * or Delete of the set waits for it, as for this tab's Delete.
   *
   * Each hold heard marks the set again, also while an earlier mark reads the copy back or this tab's Delete ends: the
   * mark ends after the last hold heard, never with a copy read before it (review 1 L1 of #2197). What the set waited for
   * before ends first; the word of this tab's Delete (why it failed) is told at the end while the copy that it could not
   * remove stays, and goes unsaid once a later Delete removed it.
   */
  private remoteDelete({ id, url }: DownloadExample): void {
    const deletions = this.deps.deletions;
    if (deletions === undefined) return;
    if (this.state.get().load?.id === id) this.cancel();
    this.deps.draft.dropExample(id);
    const before = this.deleting.get(id);
    const settle: Promise<Told> = Promise.resolve(before?.catch(() => undefined)).then(async (earlier) => {
      const told = earlier ?? {};
      // Asked once what came before has ended, so it is granted after the hold heard and after this tab's Delete.
      await deletions.settled(id);
      const copy = (await this.deps.store.readExample(id, url).catch(() => undefined))?.copy ?? null;
      // A later hold heard, or a Delete of this tab pressed meanwhile, ends the mark itself and gets the word.
      if (this.deleting.get(id) !== settle) return told;
      this.deleting.delete(id);
      this.update({ ...(copy === null ? {} : told), saved: { ...this.state.get().saved, [id]: copy }, deleting: this.deletingWith(id, false) });
      return {};
    });
    this.deleting.set(id, settle);
    this.update({ deleting: this.deletingWith(id, true), ...(this.state.get().note?.id === id ? { note: undefined } : {}) });
    this.track(settle);
  }

  /** The sets that the Deletes remove (this tab's and another tab's), with `id` marked or not. */
  private deletingWith(id: DownloadId, on: boolean): ExamplesState['deleting'] {
    const deleting = { ...this.state.get().deleting };
    if (on) deleting[id] = true;
    else delete deleting[id];
    return deleting;
  }

  /** Waits until no Delete of the set runs, this tab's or another tab's, also one heard while it waits. */
  private async afterDeletes(id: DownloadId): Promise<void> {
    for (let deletion = this.deleting.get(id); deletion !== undefined; deletion = this.deleting.get(id)) await deletion;
  }

  /** Removes the copy; returns why it stays, if the store failed (delete tells it). */
  private async deleteCopy(id: DownloadId): Promise<Told> {
    // The Delete or mark before this one (a later one waits for this one in turn).
    await this.deleting.get(id);
    try {
      // The other tabs are told once the store holds the copy, so that they wait for this removal (remoteDelete).
      const deletions = this.deps.deletions;
      await this.deps.store.deleteExample(id, deletions === undefined ? undefined : () => deletions.deleting(id));
    } catch (error) {
      return { note: { id, text: `The saved copy could not be removed: ${failureText(error).message}` } };
    }
    this.deps.deletions?.announce(id);
    this.setSaved(id, null);
    if (this.state.get().note?.id === id) this.update({ note: undefined });
    return {};
  }

  /** How a saved copy leaves the browser's storage: a folder that the user picks, the browser's download, or not at all. */
  get copyTo(): 'folder' | 'download' | undefined {
    const saver = this.deps.saver;
    return saver === undefined ? undefined : saver.folders ? 'folder' : 'download';
  }

  /**
   * Writes the saved copy of a set into a folder that the user picks (Chromium, Edge), or
   * downloads it (other browsers), as the file that the subject source names. Nothing is sent:
   * the file comes from this browser.
   */
  saveCopy(id: DownloadId): void {
    const saver = this.deps.saver;
    if (saver === undefined || this.state.get().copying !== undefined) return;
    const set = exampleById(id);
    this.update({ copying: id, ...(this.state.get().note?.id === id ? { note: undefined } : {}) });
    const work = async () => {
      try {
        if (saver.folders) {
          const folder = await saver.saveToFolder(set.fileName, () => this.copyOf(set));
          if (folder !== undefined) this.update({ note: { id, text: `Saved ${set.fileName} in ${folder}.` } });
        } else {
          saver.download(set.fileName, await this.copyOf(set));
        }
      } catch (error) {
        this.update({ note: { id, text: `Not saved: ${failureText(error).message}` } });
      } finally {
        this.update({ copying: undefined });
      }
    };
    this.track(work());
  }

  private async copyOf(set: DownloadExample): Promise<File> {
    // A copy being deleted is gone first.
    await this.afterDeletes(set.id);
    const kept = await this.deps.store.readExample(set.id, set.url);
    if (kept === undefined) {
      this.setSaved(set.id, null);
      throw new Error('the copy in this browser is gone');
    }
    return kept.file;
  }

  /** Resolves when no load or look-up is running (tests). */
  async idle(): Promise<void> {
    while (this.pending.size > 0) await Promise.allSettled([...this.pending]);
  }

  private async loadSet(set: ExampleSet, signal: AbortSignal): Promise<void> {
    const report = this.reporter(set.id, signal);
    this.update({ note: undefined });
    // While a part of LOSAT could not be loaded or stopped, the load fails with what the page says, before any
    // download: the set was downloaded whole (8 to 37 MB), and then the file was blamed, as the engine's decoders that
    // inflate it, or the Data worker that keeps it, were what could not be used. The load is busy from the press: while
    // LOSAT was asked again, it had no state, so the row showed no Cancel, and a mode change or a Delete did not end it:
    // the set then downloaded and was saved for a mode the user had left (the fourth review of D1 and D2, M1).
    report.progress({ state: 'asking' });
    await this.deps.availability?.recheck();
    if (signal.aborted) return;
    // As it is now: what the page says may have changed since the answer.
    const problem = this.deps.availability?.state.get().problem;
    if (problem !== undefined) {
      report.refuse(problem);
      return;
    }
    // A mode that has no button for the set gets none of it.
    if (!set.programs.includes(this.deps.draft.state.get().program)) {
      this.cancel();
      return;
    }
    if (set.kind === 'bundled') await this.loadBundled(set, signal, report);
    else await this.loadDownload(set, signal, report);
  }

  /** How a load says where it is, until it ends (`signal`). */
  private reporter(id: ExampleId, signal: AbortSignal): LoadReport {
    const progress = (next: ExampleLoad) => {
      if (!signal.aborted) this.update({ load: { id, progress: next } });
    };
    return {
      progress,
      fail: (message, again) => progress({ state: 'failed', message, ...(again === undefined ? {} : { again }) }),
      refuse: (problem) => progress({ state: 'failed', message: withRemedy(problem), unavailable: true }),
    };
  }

  /** Loads a set that is part of the site: no request to another site, and nothing kept in this browser's storage. */
  private async loadBundled(set: BundledExample, signal: AbortSignal, { fail }: LoadReport): Promise<void> {
    let records: Readonly<Record<BundledId, string>>;
    try {
      records = await this.deps.bundled();
    } catch {
      fail('The small example could not be loaded', set.label);
      return;
    }
    if (!signal.aborted) await this.finish(set, records[set.id], signal);
  }

  /** Loads a set from the copy saved in this browser, or downloads and saves it. */
  private async loadDownload(set: DownloadExample, signal: AbortSignal, { progress, fail, refuse }: LoadReport): Promise<void> {
    progress({ state: 'reading' });
    // A copy being deleted is gone first, so that the draft never gets a file that is about to go.
    await this.afterDeletes(set.id);
    let unavailable: Error | undefined;
    const kept = await this.deps.store.readExample(set.id, set.url).catch((error: unknown) => {
      if (isUnavailable(error)) unavailable = error;
      return undefined;
    });
    if (signal.aborted) return;
    if (unavailable !== undefined) {
      refuse(unavailable.message);
      return;
    }
    if (kept !== undefined) {
      this.setSaved(set.id, kept.copy);
      await this.finish(set, kept.file, signal);
      return;
    }
    progress({ state: 'downloading', bytes: 0 });
    let result: DownloadResult;
    try {
      result = await this.deps.downloader.download(
        { url: set.url, maxBytes: EXAMPLE_BYTE_LIMIT, fileName: set.fileName },
        ({ bytes, total, inflating }) =>
          progress(inflating === true ? { state: 'inflating' } : { state: 'downloading', bytes, ...(total === undefined ? {} : { total }) }),
        signal,
      );
    } catch (error) {
      if (!signal.aborted) fail(`The example could not be downloaded from ${exampleHost(set)}: ${failureText(error).message}`);
      return;
    }
    if (signal.aborted) return;
    // A set refused at its inflation kept "Reload the page" once LOSAT worked again (the sixth review, L1).
    if (!result.ok) {
      if (result.reason === 'unavailable') refuse(result.detail);
      else fail(downloadProblem(result, set));
      return;
    }
    const { data, downloadedBytes, version } = result;
    // An answer that is not the file (an empty or HTML page) is not kept as the set.
    const head = (await data.slice(0, 256).text()).trimStart();
    if (signal.aborted) return;
    if (!head.startsWith('>')) {
      fail(`The file from ${exampleHost(set)} is not FASTA.`);
      return;
    }
    progress({ state: 'saving' });
    let saved: SavedExample | undefined;
    let note: string | undefined;
    try {
      saved = await this.deps.store.saveExample(
        { id: set.id, url: set.url, downloadedBytes, ...(version === undefined ? {} : { version }) },
        data,
      );
    } catch (error) {
      note = `Not kept for the next time: ${failureText(error).message}`;
    }
    // The copy is kept although the load was cancelled meanwhile: the line says so.
    if (saved !== undefined) this.setSaved(set.id, saved.copy);
    if (signal.aborted) return;
    if (saved === undefined) {
      this.setSaved(set.id, null);
      await this.finish(set, data, signal);
      if (note !== undefined && !signal.aborted) this.update({ note: { id: set.id, text: note } });
    } else {
      await this.finish(set, saved.file, signal);
    }
  }

  /**
   * Puts the set into the draft with the query of the mode chosen now, if the mode has the set. A search that is being started
   * takes the form as it was at the press of Run LOSAT, so the set waits for it; a Cancel meanwhile (`signal`) leaves the form.
   */
  private async finish(set: ExampleSet, data: Blob | string, signal: AbortSignal): Promise<void> {
    await this.deps.draft.started();
    if (signal.aborted) return;
    this.running = undefined;
    const program = this.deps.draft.state.get().program;
    let loaded = this.state.get().loaded;
    if (set.programs.includes(program)) {
      this.deps.draft.useExample(set.id, exampleQuery(set, program), new File([data], set.fileName, { type: 'text/plain' }));
      loaded = { id: set.id, count: (loaded?.count ?? 0) + 1 };
    }
    this.update({ load: undefined, ...(loaded === undefined ? {} : { loaded }) });
  }

  private setSaved(id: DownloadId, copy: ExampleCopy | null): void {
    this.update({ saved: { ...this.state.get().saved, [id]: copy } });
  }

  private track(work: Promise<unknown>): void {
    this.pending.add(work);
    void work.finally(() => this.pending.delete(work));
  }

  /** Changes the state; a key given as undefined is removed. */
  private update(change: { readonly [K in keyof ExamplesState]?: ExamplesState[K] | undefined }): void {
    const next = { ...this.state.get(), ...change };
    for (const key of Object.keys(change) as Array<keyof ExamplesState>) {
      if (change[key] === undefined) delete next[key];
    }
    this.state.set(next as ExamplesState);
  }
}

/** Why a download brought no set, for the Example line (a part of LOSAT that is unavailable is refused as the page says it). */
function downloadProblem(result: Exclude<DownloadResult, { ok: true } | { reason: 'unavailable' }>, set: DownloadExample): string {
  const host = exampleHost(set);
  switch (result.reason) {
    case 'unreachable':
      return unreachableSentence(host, result.detail);
    case 'refused':
      return refusedSentence(host, result.status);
    case 'corrupt':
      return `The file from ${host} could not be decompressed (${result.detail}).`;
    case 'too-large':
      return `The file from ${host} is larger than ${withUnit(EXAMPLE_BYTE_LIMIT / (1024 * 1024), 'MiB')} decompressed.`;
  }
}

