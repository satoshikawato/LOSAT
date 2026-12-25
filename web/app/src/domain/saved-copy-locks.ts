// The Web Locks of the copies that the site saves in the browser and every tab shares: an Example set's copy
// (domain/examples.ts exampleLockName) and the WindowMasker counts of a taxonomy ID (domain/counts.ts countsLockName).

/**
 * The Web Lock that a Delete of a saved copy holds, exclusive, beside the copy's own lock `copyLock`, from the moment it
 * holds the copy to the removal's end (infra/data/opfs-files.ts removeHeld). The other tabs wait for it (the ports'
 * `settled`): their wait is granted after the removal, and holds this lock alone, never the copy's own, whose holders the
 * stores' checks read (for the counts, a hold in shared mode is a run that reads the copy; review 1 L2 of #2197,
 * WUX-WMF-XTAB). One rule for both stores.
 */
export function removalLockName(copyLock: string): string {
  return `${copyLock}:removal`;
}
