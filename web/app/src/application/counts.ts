// The WindowMasker counts of the taxonomy IDs (line WW2, docs/web/fetch_design.md §10): the line
// under the taxonomy ID box. "Download" asks ftp.ncbi.nlm.nih.gov for the file of the ID, only now
// that the user asked, and the Data worker keeps it as it arrives; "Continue" asks for the rest of a
// download that stopped; "Delete" removes it. A saved file is handed to the draft, which the search
// reads it from (SearchDraft.setCounts); a look-up of the saved copies sends no request. One file
// downloads at a time: another click, Cancel, or a failure ends it, and a failure names the site and
// leaves what was saved. A tab that keeps nothing across sessions holds the file it downloaded
// in this tab only.
import { failureName, failureText } from 'losat/domain';
import { COUNTS_HOST, countsEntryOf, countsUrl, type CountsMadeMeta, type CountsOrigin } from '../domain/counts';
import { refusedSentence, unreachableSentence } from '../domain/download-sentences';
import { Sha256 } from '../domain/sha256';
import {
  beginWriting,
  COUNTS_BUSY,
  COUNTS_EXISTS,
  COUNTS_IN_USE,
  type CountsChanges,
  type CountsCopy,
  type CountsDownloader,
  type CountsResult,
  type CountsStore,
  type SavedCounts,
  type SavedCountsEntry,
} from '../ports/counts';
import type { SearchDraft } from './draft';
import { Store } from './store';

/** Slice size when streaming a made counts file from its run directory to OPFS (never hold a large file in memory). */
const SAVE_PART_BYTES = 8 * 1024 * 1024;

export type CountsLoad =
  /** Looking for the saved copy. */
  | { readonly state: 'reading' }
  | { readonly state: 'downloading'; readonly bytes: number; readonly total?: number }
  | { readonly state: 'failed'; readonly message: string };

/**
 * Whether the list of saved copies (`CountsState.list`, the WindowMasker tab's -ustat and -in pickers) is known. Set by
 * the list's reads alone (reloadList); an earlier read that ends after a later one began changes nothing.
 */
export type CountsListRead =
  /**
   * No read has given the list yet (the tab has not read it, or reads it now), or a read runs after one that failed: the
   * list holds no copy of the browser's storage. A read while the list is known keeps it known until it ends.
   */
  | { readonly state: 'reading' }
  /** The list is the one that the last read gave. */
  | { readonly state: 'ready' }
  /** The last read failed: the list holds only the files that this tab keeps itself, and `message` says why. */
  | { readonly state: 'failed'; readonly message: string };

const LIST_READING: CountsListRead = { state: 'reading' };
const LIST_READY: CountsListRead = { state: 'ready' };

export type SaveCountsResult =
  | { readonly ok: true; readonly copy: CountsCopy; readonly kept: boolean }
  | { readonly ok: false; readonly reason: 'exists'; readonly existing: CountsCopy }
  | { readonly ok: false; readonly reason: 'busy'; readonly message: string }
  | { readonly ok: false; readonly reason: 'in-use'; readonly message: string }
  | { readonly ok: false; readonly reason: 'failed'; readonly message: string };

export interface CountsState {
  /** The saved copy of each taxonomy ID that was looked up (partial or complete); null when there is none. */
  readonly saved: Readonly<Record<string, CountsCopy | null>>;
  /**
   * The download in progress, or the one that failed. `stopped`: Cancel (or another ID, or Delete) stopped it while
   * it still writes what came; its progress stays, without Cancel, until it has read that part back.
   */
  readonly load?: { readonly taxid: number; readonly progress: CountsLoad; readonly stopped?: true };
  /** Browser-made counts saves currently being written by this tab, keyed by taxonomy ID. */
  readonly saving: Readonly<Record<string, { readonly run: number }>>;
  /** The taxonomy IDs whose file this tab holds and the browser does not keep (no OPFS or no Web Locks). */
  readonly inTab: Readonly<Record<string, true>>;
  /** A word on a taxonomy ID's copy: why it could not be removed. */
  readonly note?: { readonly taxid: number; readonly text: string };
  /** Why the last Delete of a taxonomy ID's copy was refused (a run reads it, or another writer holds it); it stays. */
  readonly refusal?: { readonly taxid: number; readonly text: string };
  /**
   * The taxonomy IDs whose copy a Delete is removing: this tab's, from the press until the store has answered; another
   * tab's, from the moment it holds the copy until the copy has been read again after it. The copy in `saved` is the one
   * before the Delete, so the line neither opens nor offers it meanwhile (review r3 L2 of #2023; for another tab's
   * Delete, WUX-WMF-XTAB, review 4 (a) of #2023).
   */
  readonly deleting: Readonly<Record<string, true>>;
  /** Complete saved copies available in this browser, ordered by taxonomy ID. */
  readonly list: readonly SavedCountsEntry[];
  /** Whether `list` is known (WUX-WMF-USTAT): the pickers say that it is still read, or why it could not be. */
  readonly listRead: CountsListRead;
}

export interface CountsDeps {
  readonly downloader: CountsDownloader;
  readonly store: CountsStore;
  readonly draft: Pick<SearchDraft, 'setCounts'>;
  /** Changes between tabs (save, replace, delete); without it, a tab hears only its own. */
  readonly changes?: CountsChanges;
}

/** Gives the bytes of a made copy to `part` in parts of SAVE_PART_BYTES. */
async function partsOf(file: File, part: (bytes: Uint8Array<ArrayBuffer>) => Promise<void>): Promise<void> {
  for (let offset = 0; offset < file.size; offset += SAVE_PART_BYTES) {
    await part(new Uint8Array(await file.slice(offset, Math.min(file.size, offset + SAVE_PART_BYTES)).arrayBuffer()));
  }
}

/** The SHA-256 of a made copy that this tab holds (the store takes that of a copy it keeps, as it writes it). */
async function sha256Of(file: File): Promise<string> {
  const hash = new Sha256();
  await partsOf(file, async (bytes) => void hash.update(bytes));
  return hash.digest();
}

/** The origin that a run records for a copy. */
export function originOf(copy: CountsCopy): CountsOrigin {
  const digest = copy.sha256 === undefined ? {} : { sha256: copy.sha256 };
  if (copy.made !== undefined) return { kind: 'made', taxid: copy.taxid, made: copy.made, ...digest };
  return { kind: 'downloaded', taxid: copy.taxid, url: copy.url, lastModified: copy.lastModified, ...digest };
}

/** Identity of a browser-made counts copy saved from a tool run output tab. */
export interface SavedTabCopy {
  readonly taxid: number;
  readonly run: number;
  readonly madeAt: number;
  readonly size: number;
}

/** Captures the identity of a saved browser-made counts copy for `ToolRunView`. */
export function savedTabCopyOf(copy: CountsCopy): SavedTabCopy | undefined {
  if (copy.made === undefined) return undefined;
  return { taxid: copy.taxid, run: copy.made.run, madeAt: copy.made.madeAt, size: copy.size };
}

/**
 * Returns `saved.taxid` only while `stored` is still that exact saved copy (same taxonomy ID,
 * `made.run`, `madeAt`, and `size`). Returns `undefined` when another run or an NCBI download
 * replaced the copy or it was deleted, so "Use in BLASTN" uses the run's own file instead.
 */
export function activeSavedCountsTaxid(
  saved: SavedTabCopy | undefined,
  stored: CountsCopy | null | undefined,
): number | undefined {
  if (saved === undefined || stored == null || !stored.complete || stored.made === undefined) return undefined;
  if (
    stored.taxid !== saved.taxid ||
    stored.made.run !== saved.run ||
    stored.made.madeAt !== saved.madeAt ||
    stored.size !== saved.size
  ) {
    return undefined;
  }
  return saved.taxid;
}

/** A downloaded copy counts only if its URL matches this release's NCBI URL; made copies always count. */
function accepted(saved: SavedCounts | undefined, taxid: number): SavedCounts | undefined {
  if (saved === undefined) return undefined;
  if (saved.origin === 'made') return saved;
  return saved.copy.url === countsUrl(taxid) ? saved : undefined;
}

/** What the end of a Delete tells: why it was refused (`refusal`) or failed (`note`), or nothing. */
type Told = Pick<CountsState, 'refusal' | 'note'>;

type ActiveWrite =
  | { readonly kind: 'save'; readonly op: object }
  | { readonly kind: 'download'; readonly op: AbortController; readonly done: Promise<void> };

export class CountsLoader {
  readonly state = new Store<CountsState>({ saved: {}, saving: {}, inTab: {}, deleting: {}, list: [], listRead: LIST_READING });
  private running: AbortController | undefined;
  private readonly pending = new Set<Promise<unknown>>();
  /**
   * Deletions in progress, this tab's and another tab's (until settled); a download or save of the same ID waits for
   * them. Each resolves to what its end tells: the word of this tab's Delete, also when a later one heard from another
   * tab ends the mark instead (onRemoteDeleting).
   */
  private readonly deleting = new Map<number, Promise<Told>>();
  /** Active writes in this tab, keyed by taxonomy ID: 'save' from writeMade begin to end, 'download' from load start to end. */
  private readonly writing = new Map<number, ActiveWrite>();
  /**
   * The latest download of each taxonomy ID until it has ended: one that was stopped lets go of `writing` before it reads back
   * what it saved, and `savedPart` waits for that read.
   */
  private readonly downloads = new Map<number, { readonly op: AbortController; readonly done: Promise<void> }>();
  /** The files that this tab holds and the browser does not keep. */
  private readonly local = new Map<number, { readonly copy: CountsCopy; readonly file: File }>();
  /**
   * The number of the latest read of the list (reloadList): an earlier read that ends later is dropped. Not the state's
   * `listRead`, which says whether the list is known.
   */
  private listReads = 0;
  /** The number of the latest read or state update per taxonomy ID: an earlier read that ends later is dropped. */
  private readonly taxidRead = new Map<number, number>();
  /**
   * The line that a download shows (its progress, or its failure), until it ends. `held`: a read-back is still to come
   * after a stop (the download sent its request, or it waits for a stopped download that has one to come), so a stop
   * keeps the line and the end of the download takes it away.
   */
  private shown: { readonly op: AbortController; readonly load: NonNullable<CountsState['load']>; readonly held: boolean } | undefined;
  /**
   * The downloads whose last line was held: one stopped there still has a read-back to come. A stopped download shows
   * no line any more, so its entry is final. Stopped in its request, it reads back what it saved; in its wait, it is in
   * the set only when the download it waits for is, and it ends after that one; in its look-up before the request
   * (even after a held wait), it reads nothing back and is not in the set.
   */
  private readonly heldOps = new WeakSet<AbortController>();

  constructor(private readonly deps: CountsDeps) {
    deps.changes?.subscribe(({ kind, taxid }) => (kind === 'deleting' ? this.onRemoteDeleting(taxid) : this.onRemoteChange(taxid)));
  }

  /** Looks for the saved copy of a taxonomy ID, unless it was looked up (storage only, no request). */
  refresh(taxid: number): void {
    if (this.state.get().saved[taxid] !== undefined) return;
    this.track(this.reread(taxid));
  }

  /** Refreshes the list of complete copies saved in this browser (storage only, no request). */
  refreshList(): void {
    this.track(this.reloadList());
  }

  /** Reads the kept complete file for a taxonomy ID (storage or this tab only, no request). */
  async readSavedFile(taxid: number): Promise<SavedCounts | undefined> {
    await this.afterDeletes(taxid);
    const kept = this.local.get(taxid);
    if (kept !== undefined) {
      return { copy: kept.copy, origin: kept.copy.made === undefined ? 'downloaded' : 'made', file: kept.file };
    }
    const saved = accepted(await this.deps.store.readCounts(taxid).catch(() => undefined), taxid);
    return saved?.file === undefined ? undefined : saved;
  }

  /**
   * Saves a WindowMasker counts file made in this browser for `taxid`, streaming it in 8 MiB parts.
   * When `replace` is not true and a copy already exists for `taxid`, returns `{ ok: false, reason: 'exists' }`
   * without touching the stored copy.
   */
  saveMade(
    taxid: number,
    file: File,
    made: CountsMadeMeta,
    options: { readonly replace?: boolean } = {},
  ): Promise<SaveCountsResult> {
    const work = this.writeMade(taxid, file, made, options.replace === true);
    this.track(work);
    return work;
  }

  /** Downloads the counts of a taxonomy ID, or continues the download that stopped. */
  download(taxid: number): void {
    const active = this.writing.get(taxid);
    // This tab's save, or its download that goes on, is refused in place; a download that was
    // stopped (Cancel, another ID) is waited for below.
    const stopped = active?.kind === 'download' && active.op.signal.aborted;
    if (active !== undefined && !stopped) {
      this.update({
        load: {
          taxid,
          progress: {
            state: 'failed',
            message: busySentence(taxid, 'download', active.kind === 'save' ? 'this-save' : 'this-download'),
          },
        },
      });
      return;
    }
    this.cancel();
    const controller = new AbortController();
    this.running = controller;
    // A download of the ID that was stopped (Cancel, another ID) still lets go of it: start after it. The wait is held
    // only when that download was stopped on a held line, so that it has a read-back to come; one stopped in its
    // look-up before the request reads nothing back, even when it waited on a held line before.
    const before = active?.kind === 'download' ? active : undefined;
    if (before !== undefined) this.show(taxid, controller, { state: 'reading' }, this.heldOps.has(before.op));
    const done: Promise<void> = (async () => {
      try {
        if (before !== undefined) await before.done.catch(() => undefined);
        if (controller.signal.aborted) {
          this.releaseWriting(taxid, controller);
          return;
        }
        await this.load(taxid, controller);
      } finally {
        this.ended(controller);
      }
    })();
    this.writing.set(taxid, { kind: 'download', op: controller, done });
    this.downloads.set(taxid, { op: controller, done });
    const over = () => {
      if (this.downloads.get(taxid)?.op === controller) this.downloads.delete(taxid);
    };
    void done.then(over, over);
    this.track(done);
  }

  /**
   * Stops the running download; what was saved stays. A download that sent its request (or waits for a
   * stopped one that did) keeps its progress, without Cancel, until it has read back what it saved (`ended`), so
   * that the line goes from the progress to the saved part and Continue in one change, and never shows
   * the line of before ("Downloads …") for a moment. Any other line (the look-up before the request, a
   * failure, a line no download shows any more) goes at once.
   */
  cancel(): void {
    this.running?.abort();
    this.running = undefined;
    const load = this.state.get().load;
    if (load === undefined) return;
    const shown = this.shown;
    if (shown === undefined || !shown.held || load !== shown.load) {
      this.update({ load: undefined });
      return;
    }
    if (load.stopped) return;
    const stopped = { ...load, stopped: true as const };
    this.shown = { ...shown, load: stopped };
    this.update({ load: stopped });
  }

  /** The taxonomy ID whose counts are on their way, from the press of "Download" or "Continue" until they are saved, or it stops. */
  downloading(): number | undefined {
    const { load } = this.state.get();
    return load === undefined || load.stopped === true || load.progress.state === 'failed' ? undefined : load.taxid;
  }

  /**
   * Whether a part of a taxonomy ID's file is saved, for "Continue": known once a download of it that was stopped has read it
   * back, also when another ID's download shows its line by then.
   */
  async savedPart(taxid: number): Promise<boolean> {
    const download = this.downloads.get(taxid);
    if (download?.op.signal.aborted === true) await download.done.catch(() => undefined);
    const copy = this.state.get().saved[taxid];
    return copy !== undefined && copy !== null && !copy.complete && copy.savedBytes > 0;
  }

  /** Removes the saved copy of a taxonomy ID, here and in the other tabs. */
  async delete(taxid: number): Promise<void> {
    if (this.state.get().load?.taxid === taxid) this.cancel();
    const deletion = this.deleteCopy(taxid);
    this.deleting.set(taxid, deletion);
    // The press marks the ID and takes away what the line said of an earlier Delete of it (why it was refused, or that it
    // failed) in one change, so that "Deleting the saved counts…" never stands beside it; this Delete tells its own.
    const { refusal, note } = this.state.get();
    this.update({
      deleting: this.deletingWith(taxid, true),
      ...(refusal?.taxid === taxid ? { refusal: undefined } : {}),
      ...(note?.taxid === taxid ? { note: undefined } : {}),
    });
    let told: Told = {};
    try {
      told = await deletion;
    } finally {
      // A Delete pressed again waits for this one: the ID stays marked until the last has ended, which alone tells why it
      // was refused, in the change that ends the mark, so that "Deleting the saved counts…" never stands beside it. An
      // earlier Delete's word goes unsaid: the later one tells its own (review r4 nit 1 of #2023). Another tab's hold
      // heard meanwhile ends the mark after it instead, and gets this word (onRemoteDeleting).
      if (this.deleting.get(taxid) === deletion) {
        this.deleting.delete(taxid);
        this.update({ ...told, deleting: this.deletingWith(taxid, false) });
      }
    }
  }

  /** Resolves when no download, save or look-up is running (tests). */
  async idle(): Promise<void> {
    while (this.pending.size > 0) await Promise.allSettled([...this.pending]);
  }

  private async writeMade(taxid: number, file: File, made: CountsMadeMeta, replace: boolean): Promise<SaveCountsResult> {
    // Plain structured-cloneable copy so reactive UI wrappers never reach Worker.postMessage.
    const plainMade: CountsMadeMeta = {
      run: made.run,
      argv: [...made.argv],
      inputs: made.inputs.map((entry) => ({ name: entry.name, size: entry.size })),
      engineBuild: made.engineBuild,
      madeAt: made.madeAt,
    };
    await this.afterDeletes(taxid);
    const active = this.writing.get(taxid);
    if (active !== undefined) {
      return {
        ok: false,
        reason: 'busy',
        message: busySentence(taxid, 'save', active.kind === 'save' ? 'this-save' : 'this-download'),
      };
    }
    const local = this.local.get(taxid);
    if (local !== undefined && !replace) {
      return { ok: false, reason: 'exists', existing: local.copy };
    }
    const begin = (allowReplace: boolean) =>
      beginWriting(this.deps.store, taxid, { made: plainMade, size: file.size, from: 0, replace: allowReplace });

    let token: string | undefined;
    // Whether a copy of before is overwritten: a failure after the start then says that it is gone.
    let replacing = replace;
    try {
      token = await begin(replace);
    } catch (error) {
      if (failureName(error) === COUNTS_EXISTS) {
        const existing = accepted(await this.deps.store.readCounts(taxid).catch(() => undefined), taxid);
        if (existing !== undefined) {
          return { ok: false, reason: 'exists', existing: existing.copy };
        }
        // A download from an older/other URL does not count as a saved copy for this release: overwrite it.
        try {
          token = await begin(true);
          replacing = true;
        } catch (retryError) {
          return this.refusedBegin(retryError, taxid, true);
        }
      } else {
        return this.refusedBegin(error, taxid, replace);
      }
    }

    if (token === undefined) {
      const copy: CountsCopy = {
        taxid,
        url: '',
        lastModified: '',
        size: file.size,
        savedBytes: file.size,
        complete: true,
        savedAt: plainMade.madeAt,
        made: plainMade,
        sha256: await sha256Of(file),
      };
      this.local.set(taxid, { copy, file });
      this.holdInTab(taxid, true);
      this.deps.draft.setCounts(taxid, { file, origin: originOf(copy) });
      this.setSaved(taxid, copy);
      this.clearMessages(taxid);
      await this.reloadList();
      return { ok: true, copy, kept: false };
    }

    const op = {};
    this.writing.set(taxid, { kind: 'save', op });
    this.setSaving(taxid, plainMade.run);
    this.clearMessages(taxid);
    const clearSave = () => {
      // Only this save's own entry: a later save of the same ID keeps its state.
      if (this.writing.get(taxid)?.op !== op) return;
      this.writing.delete(taxid);
      this.setSaving(taxid, undefined);
    };

    try {
      if (replacing) {
        // The copy of before is gone (meta incomplete, data truncated): drop it here and tell the other tabs.
        this.deps.draft.setCounts(taxid, undefined);
        this.setSaved(taxid, null);
        this.deps.changes?.announce(taxid);
        await this.reloadList();
      }
      await partsOf(file, (part) => this.deps.store.appendCounts(token, part));
      const saved = await this.deps.store.finishCounts(token);
      if (saved.file === undefined) throw new Error('the saved file cannot be read');
      this.holdInTab(taxid, false);
      this.deps.draft.setCounts(taxid, { file: saved.file, origin: originOf(saved.copy) });
      this.nextTaxidRead(taxid);
      const saving = { ...this.state.get().saving };
      delete saving[taxid];
      this.releaseWriting(taxid, op);
      this.update({
        saved: { ...this.state.get().saved, [taxid]: saved.copy },
        saving,
        ...(this.state.get().note?.taxid === taxid ? { note: undefined } : {}),
        ...(this.state.get().load?.taxid === taxid ? { load: undefined } : {}),
      });
      this.deps.changes?.announce(taxid);
      await this.reloadList();
      return { ok: true, copy: saved.copy, kept: true };
    } catch (error) {
      await this.deps.store.closeCounts(token).catch(() => undefined);
      await this.reread(taxid);
      clearSave();
      this.clearMessages(taxid, { note: false, refusal: false });
      this.deps.changes?.announce(taxid);
      await this.reloadList();
      return { ok: false, reason: 'failed', message: `${failureText(error).message}${replacing ? goneSentence(taxid) : ''}` };
    } finally {
      clearSave();
    }
  }

  /**
   * A save whose start failed (`replace`: what the start was given). For a reason that is not one of the store's own refusals
   * the start may have been made and its answer lost on the way (beginWriting): where it overwrote the copy of before, the
   * page and the other tabs drop that, and the reason says so.
   */
  private async refusedBegin(error: unknown, taxid: number, replace: boolean): Promise<Extract<SaveCountsResult, { ok: false }>> {
    const refused = refusedSave(error, taxid, this.writerOf(taxid));
    // Only a Replace overwrites a copy, and never one that this tab holds itself.
    if (refused.reason !== 'failed' || !replace || this.local.has(taxid)) return refused;
    try {
      // A copy that was begun again and closed is none.
      if ((await this.deps.store.readCounts(taxid)) !== undefined) return refused;
    } catch {
      // What is kept cannot be read: nothing is said of it.
      return refused;
    }
    await this.reread(taxid);
    this.deps.changes?.announce(taxid);
    await this.reloadList();
    return { ...refused, message: `${refused.message}${goneSentence(taxid)}` };
  }

  /** Waits until no Delete of the ID runs, this tab's or another tab's, also one heard while it waits. */
  private async afterDeletes(taxid: number): Promise<void> {
    for (let deletion = this.deleting.get(taxid); deletion !== undefined; deletion = this.deleting.get(taxid)) await deletion;
  }

  /** Removes the copy; returns why it stays, if the store refused (delete tells it). */
  private async deleteCopy(taxid: number): Promise<Told> {
    // The Delete or mark before this one (a later one waits for this one in turn).
    await this.deleting.get(taxid);
    // The file goes from the draft first, so that no search is queued with a file about to go. The read-back after a
    // refusal or a failure shows the copy only if no later read or mark of the ID started meanwhile: another tab's hold
    // heard while this Delete ends (its removal waited for this one) keeps the file out of the draft until that one ends
    // (onRemoteDeleting; review 1 L1 of #2197).
    const read = this.nextTaxidRead(taxid);
    this.deps.draft.setCounts(taxid, undefined);
    this.holdInTab(taxid, false);
    try {
      // The other tabs are told once the store holds the copy, so that they wait for this removal (onRemoteDeleting).
      const changes = this.deps.changes;
      await this.deps.store.deleteCounts(taxid, changes === undefined ? undefined : () => changes.deleting(taxid));
    } catch (error) {
      // Refused in place (a queued or running run reads the copy, or another writer holds it): the copy stays.
      const refusal = inUseOrBusy(error, taxid, this.writerOf(taxid));
      // Not reread: it waits for the deletions of the ID, and this is one of them.
      await this.readBack(taxid, read);
      await this.reloadList();
      return refusal !== undefined
        ? { refusal: { taxid, text: refusal } }
        : { note: { taxid, text: `The saved counts could not be removed: ${failureText(error).message}` } };
    }
    this.deps.changes?.announce(taxid);
    this.setSaved(taxid, null);
    if (this.state.get().note?.taxid === taxid) this.update({ note: undefined });
    await this.reloadList();
    return {};
  }

  /** Another tab saved, replaced or deleted the counts for `taxid`: drop any stale handle and read again. */
  private onRemoteChange(taxid: number): void {
    this.deps.draft.setCounts(taxid, undefined);
    this.holdInTab(taxid, false);
    this.track(this.reread(taxid));
    this.track(this.reloadList());
  }

  /**
   * Another tab's Delete holds the copy of `taxid` and removes it: this tab does what its own press does (ends the download
   * of the ID, drops the file from the draft and from this tab, takes away why an earlier Delete was refused or failed,
   * and marks the ID), and the mark ends, in the change that shows the copy read again, once that removal has ended (it
   * removed the copy or failed, or that tab closed). A download, save, read or Delete of the ID waits for it, as for this
   * tab's Delete.
   *
   * Each hold heard marks the ID again, also while an earlier mark reads the copy back or this tab's Delete ends (its
   * read-back after a refusal or a failure): the mark ends after the last hold heard, never with a copy read before it
   * (review 1 L1 of #2197). What the ID waited for before ends first; the word of this tab's Delete (why it was refused
   * or failed) is told at the end while the copy that it could not remove stays, and goes unsaid once a later Delete
   * removed it.
   */
  private onRemoteDeleting(taxid: number): void {
    const changes = this.deps.changes;
    if (changes === undefined) return;
    if (this.state.get().load?.taxid === taxid) this.cancel();
    this.nextTaxidRead(taxid);
    this.deps.draft.setCounts(taxid, undefined);
    this.holdInTab(taxid, false);
    // Not readBack nor reread: readBack ends the reads of the ID that started meanwhile (a change heard during the mark
    // waits for it, then reads), or is ended by them and the mark would end with the copy of before; reread waits for the
    // deletions of the ID, and this is one of them.
    const before = this.deleting.get(taxid);
    const settle: Promise<Told> = Promise.resolve(before?.catch(() => undefined)).then(async (earlier) => {
      const told = earlier ?? {};
      // Asked once what came before has ended, so it is granted after the hold heard and after this tab's Delete.
      await changes.settled(taxid);
      const saved = accepted(await this.deps.store.readCounts(taxid).catch(() => undefined), taxid);
      await this.reloadList();
      // A later hold heard, or a Delete of this tab pressed meanwhile, ends the mark itself and gets the word.
      if (this.deleting.get(taxid) !== settle) return told;
      this.deleting.delete(taxid);
      this.showSaved(taxid, saved, { ...(saved === undefined ? {} : told), deleting: this.deletingWith(taxid, false) });
      return {};
    });
    this.deleting.set(taxid, settle);
    const { refusal, note } = this.state.get();
    this.update({
      deleting: this.deletingWith(taxid, true),
      ...(refusal?.taxid === taxid ? { refusal: undefined } : {}),
      ...(note?.taxid === taxid ? { note: undefined } : {}),
    });
    this.track(settle);
  }

  /** Reads the copy from the storage, after a deletion of the ID, and tells the draft whether a whole copy is present. */
  private async reread(taxid: number): Promise<void> {
    const read = this.nextTaxidRead(taxid);
    await this.afterDeletes(taxid);
    if (read !== this.taxidRead.get(taxid)) return;
    await this.readBack(taxid, read);
  }

  /** Reads the copy from the storage and tells the draft whether a whole copy is present. */
  private async readBack(taxid: number, read = this.nextTaxidRead(taxid)): Promise<void> {
    const kept = this.local.get(taxid);
    if (kept !== undefined) {
      this.deps.draft.setCounts(taxid, { file: kept.file, origin: originOf(kept.copy) });
      this.setSaved(taxid, kept.copy);
      return;
    }
    const saved = accepted(await this.deps.store.readCounts(taxid).catch(() => undefined), taxid);
    // A later read or update started for this ID while this one ran: its state is the newer one.
    if (read !== this.taxidRead.get(taxid)) return;
    this.nextTaxidRead(taxid);
    this.showSaved(taxid, saved);
  }

  /**
   * Tells the draft whether a whole copy of `taxid` is present, and shows the copy read (with `change`, in one change).
   * It ends no read of the ID: readBack ends those before it, and the end of another tab's Delete lets the reads that
   * wait for it go on (a change heard meanwhile).
   */
  private showSaved(taxid: number, saved: SavedCounts | undefined, change: Told & { readonly deleting?: CountsState['deleting'] } = {}): void {
    this.deps.draft.setCounts(taxid, saved?.file === undefined ? undefined : { file: saved.file, origin: originOf(saved.copy) });
    this.update({ saved: { ...this.state.get().saved, [taxid]: saved?.copy ?? null }, ...change });
  }

  /** The one producer of `list` and `listRead`. */
  private async reloadList(): Promise<void> {
    const read = ++this.listReads;
    // A list that is not known (none read yet, or the last read failed) is being read from here on.
    if (this.state.get().listRead.state === 'failed') this.update({ listRead: LIST_READING });
    let persisted: readonly SavedCountsEntry[] = [];
    let failure: string | undefined;
    try {
      persisted = await this.deps.store.listCounts();
    } catch (error) {
      failure = failureText(error).message;
    }
    // A later read started while this one ran: its list is the newer one.
    if (read !== this.listReads) return;
    const byTaxid = new Map<number, SavedCountsEntry>();
    for (const entry of persisted) {
      if (entry.origin === 'made' || entry.copy.url === countsUrl(entry.taxid)) {
        byTaxid.set(entry.taxid, entry);
      }
    }
    for (const [taxid, { copy }] of this.local) {
      if (copy.complete && !byTaxid.has(taxid)) byTaxid.set(taxid, countsEntryOf(copy));
    }
    const list = [...byTaxid.values()].sort((a, b) => a.taxid - b.taxid);
    this.update({
      list,
      listRead: failure === undefined ? LIST_READY : { state: 'failed', message: `The saved counts could not be read: ${failure}` },
    });
  }

  private async load(taxid: number, controller: AbortController): Promise<void> {
    const releaseWriting = () => this.releaseWriting(taxid, controller);
    try {
      const { signal } = controller;
      const url = countsUrl(taxid);
      // Only the request has a read-back to come after a stop: the look-up before it and a failure go at once on Cancel.
      const progress = (next: CountsLoad) => this.show(taxid, controller, next, next.state === 'downloading');
      // A download that ended without the whole file: what it saved is read back before the failure is
      // shown, so that the line goes from the progress to the failure with the saved part and Continue
      // in one change, and never shows the failure beside the line of before ("Downloads …"). A stop
      // (Cancel, or another download) shows no failure: what came stays, and the end of the download
      // (`ended`) takes the progress away after this read.
      const stopped = async (failure: string): Promise<void> => {
        await this.reread(taxid);
        progress({ state: 'failed', message: failure });
      };
      this.update({ note: undefined, ...(this.state.get().refusal?.taxid === taxid ? { refusal: undefined } : {}) });
      progress({ state: 'reading' });
      // A copy being deleted is gone first.
      await this.afterDeletes(taxid);
      const saved = this.local.has(taxid)
        ? undefined
        : accepted(await this.deps.store.readCounts(taxid).catch(() => undefined), taxid);
      if (signal.aborted) return;
      const resume =
        saved !== undefined && saved.origin === 'downloaded' && !saved.copy.complete && saved.copy.savedBytes > 0
          ? saved.copy
          : undefined;
      if (saved?.file !== undefined || this.local.has(taxid)) {
        releaseWriting();
        this.finish(taxid, saved?.copy ?? this.local.get(taxid)!.copy, saved?.file ?? this.local.get(taxid)!.file, controller, false);
        return;
      }
      progress({ state: 'downloading', bytes: resume?.savedBytes ?? 0, ...(resume === undefined ? {} : { total: resume.size }) });
      let result: CountsResult;
      try {
        result = await this.deps.downloader.download(
          { taxid, url, ...(resume === undefined ? {} : { resume }) },
          ({ bytes, total }) => progress({ state: 'downloading', bytes, ...(total === undefined ? {} : { total }) }),
          signal,
        );
      } catch (error) {
        releaseWriting();
        // A failure names the site.
        await stopped(`The counts could not be downloaded from ${COUNTS_HOST}: ${failureText(error).message}`);
        return;
      }
      releaseWriting();
      if (!result.ok) {
        await stopped(problem(result, taxid));
        return;
      }
      if (!result.kept) {
        this.local.set(taxid, { copy: result.copy, file: result.file });
        this.holdInTab(taxid, true);
      }
      this.finish(taxid, result.copy, result.file, controller, result.kept);
    } finally {
      releaseWriting();
    }
  }

  /** Shows the progress or the failure of a download, unless it was stopped; `held` as in `shown`. */
  private show(taxid: number, op: AbortController, progress: CountsLoad, held: boolean): void {
    if (op.signal.aborted) return;
    const load = { taxid, progress };
    this.shown = { op, load, held };
    if (held) this.heldOps.add(op);
    else this.heldOps.delete(op);
    this.update({ load });
  }

  /**
   * A download ended. One that was stopped (Cancel, another ID, Delete) takes its progress away now,
   * after it read back what it saved, unless the line shows something else since.
   */
  private ended(op: AbortController): void {
    const shown = this.shown;
    if (shown?.op !== op) return;
    this.shown = undefined;
    if (op.signal.aborted && this.state.get().load === shown.load) this.update({ load: undefined });
  }

  /** The file is whole: the draft reads it from here on. */
  private finish(taxid: number, copy: CountsCopy, file: File, controller: AbortController, announce: boolean): void {
    const current = this.running === controller;
    if (current) this.running = undefined;
    this.deps.draft.setCounts(taxid, { file, origin: originOf(copy) });
    this.setSaved(taxid, copy);
    if (current && this.state.get().load?.taxid === taxid) this.update({ load: undefined });
    if (announce) this.deps.changes?.announce(taxid);
    this.track(this.reloadList());
  }

  /** Tells whether this tab holds the file of a taxonomy ID that the browser does not keep. */
  private holdInTab(taxid: number, held: boolean): void {
    if (!held) this.local.delete(taxid);
    const inTab = { ...this.state.get().inTab };
    if (held) inTab[taxid] = true;
    else delete inTab[taxid];
    this.update({ inTab });
  }

  private nextTaxidRead(taxid: number): number {
    const read = (this.taxidRead.get(taxid) ?? 0) + 1;
    this.taxidRead.set(taxid, read);
    return read;
  }

  private releaseWriting(taxid: number, op: object): void {
    if (this.writing.get(taxid)?.op === op) this.writing.delete(taxid);
  }

  private writerOf(taxid: number): BusyWriter {
    const active = this.writing.get(taxid)?.kind;
    if (active === 'save') return 'this-save';
    if (active === 'download') return 'this-download';
    return 'other-tab';
  }

  /** The IDs that the Deletes remove (this tab's and another tab's), with `taxid` marked or not. */
  private deletingWith(taxid: number, on: boolean): CountsState['deleting'] {
    const deleting = { ...this.state.get().deleting };
    if (on) deleting[taxid] = true;
    else delete deleting[taxid];
    return deleting;
  }

  private setSaving(taxid: number, run: number | undefined): void {
    const saving = { ...this.state.get().saving };
    if (run === undefined) delete saving[taxid];
    else saving[taxid] = { run };
    this.update({ saving });
  }

  private clearMessages(taxid: number, which: { readonly note?: boolean; readonly refusal?: boolean } = {}): void {
    const state = this.state.get();
    const change: { load?: undefined; note?: undefined; refusal?: undefined } = {};
    if (state.load?.taxid === taxid) change.load = undefined;
    if (which.note !== false && state.note?.taxid === taxid) change.note = undefined;
    if (which.refusal !== false && state.refusal?.taxid === taxid) change.refusal = undefined;
    if (Object.keys(change).length > 0) this.update(change);
  }

  private setSaved(taxid: number, copy: CountsCopy | null): void {
    this.nextTaxidRead(taxid);
    this.update({ saved: { ...this.state.get().saved, [taxid]: copy } });
  }

  private track(work: Promise<unknown>): void {
    this.pending.add(work);
    void work.finally(() => this.pending.delete(work));
  }

  /** Changes the state; a key given as undefined is removed. */
  private update(change: { readonly [K in keyof CountsState]?: CountsState[K] | undefined }): void {
    const next = { ...this.state.get(), ...change };
    for (const key of Object.keys(change) as Array<keyof CountsState>) {
      if (change[key] === undefined) delete next[key];
    }
    this.state.set(next as CountsState);
  }
}

/** Why a download brought no counts, for the line. */
function problem(result: Exclude<CountsResult, { ok: true }>, taxid: number): string {
  switch (result.reason) {
    case 'unreachable':
      return unreachableSentence(COUNTS_HOST, result.detail);
    case 'refused':
      return result.status === 404 ? `${COUNTS_HOST} has no WindowMasker counts for ${taxid}.` : refusedSentence(COUNTS_HOST, result.status);
    case 'busy':
      return busySentence(taxid, 'download', 'other-tab');
    case 'in-use':
      return inUseSentence(taxid, 'download');
    case 'changed':
      return `Another tab changed the saved counts for ${taxid}: press Continue again.`;
    case 'not-kept':
      return `Not kept: ${result.detail}`;
  }
}

type RefusalAction = 'delete' | 'replace' | 'save' | 'download';
type BusyAction = 'download' | 'save' | 'delete';
type BusyWriter = 'this-save' | 'this-download' | 'other-tab';

function refusalSentence(action: RefusalAction, what: string): string {
  switch (action) {
    case 'delete':
      return `Not removed: ${what} Press Delete again when it has ended.`;
    case 'replace':
      return `Not replaced: ${what} Save again when it has ended.`;
    case 'save':
      return `Not saved: ${what} Save again when it has ended.`;
    case 'download':
      return `Not downloaded: ${what} Download again when it has ended.`;
  }
}

function busySentence(taxid: number, action: BusyAction, writer: BusyWriter): string {
  const what =
    writer === 'this-save'
      ? `this tab is saving the counts for ${taxid}.`
      : writer === 'this-download'
        ? `this tab is downloading the counts for ${taxid}.`
        : `another tab is saving or downloading the counts for ${taxid}.`;
  return refusalSentence(action, what);
}

type CountsAction = 'delete' | 'replace' | 'download';

function inUseSentence(taxid: number, action: CountsAction): string {
  return refusalSentence(action, `a run that reads the counts for ${taxid} was queued or running.`);
}

/** The sentence of a refusal in place (the ID's lock is held), or undefined for another error. */
function inUseOrBusy(error: unknown, taxid: number, writer: BusyWriter): string | undefined {
  const name = failureName(error);
  if (name === COUNTS_IN_USE) return inUseSentence(taxid, 'delete');
  if (name === COUNTS_BUSY) return busySentence(taxid, 'delete', writer);
  return undefined;
}

/** Said after the reason of a save that failed once the copy of before was overwritten. */
function goneSentence(taxid: number): string {
  return ` The counts saved before for ${taxid} are no longer kept.`;
}

/** A save that could not start: refused in place (the ID's lock is held), or failed. */
function refusedSave(error: unknown, taxid: number, writer: BusyWriter): Extract<SaveCountsResult, { ok: false }> {
  const name = failureName(error);
  if (name === COUNTS_IN_USE) return { ok: false, reason: 'in-use', message: inUseSentence(taxid, 'replace') };
  if (name === COUNTS_BUSY) return { ok: false, reason: 'busy', message: busySentence(taxid, 'save', writer) };
  return { ok: false, reason: 'failed', message: failureText(error).message };
}

