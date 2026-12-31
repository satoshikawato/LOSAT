// Saving a file happens only on an explicit user action (design document §3.3).

/** Where a file is written, block by block, in order. */
export interface ExportSink {
  /** Appends a block. The caller may reuse `bytes` once the promise settles. */
  write(bytes: Uint8Array): Promise<void>;
  /** Ends the file and hands it to the browser's download. */
  close(): Promise<void>;
  /** Drops what was written: nothing is saved. Safe after a failure, after `close`, and more than once. */
  abort(): void;
}

export interface Downloader {
  /**
   * Starts a file that is written in blocks (design §12.1: application/export-writer.ts), so that what makes it never
   * holds it whole; nothing is saved before `close`.
   */
  open(fileName: string, mimeType: string): ExportSink;
  save(fileName: string, bytes: Uint8Array, mimeType: string): void;
  /** Saves an OPFS-backed Blob/File directly without reading it into JS heap memory. */
  saveBlob?(fileName: string, blob: Blob): void;
}

/**
 * Saving a file that this browser keeps (the saved copy of an Example set, line WF-3), on an
 * explicit user action: into a folder that the user picks where the browser can (the File
 * System Access API: Chromium, Edge), else as the browser's download. Nothing is sent.
 */
export interface FileSaver {
  /** Whether the browser writes into a folder that the user picks ("Save to folder…"). */
  readonly folders: boolean;
  /**
   * Asks for a folder, then writes the file there as `fileName`, replacing a file of that name.
   * `file` is called once the folder is picked (the picker opens on the user's click). Resolves
   * the folder's name, or undefined when the user closed the picker.
   */
  saveToFolder(fileName: string, file: () => Promise<Blob>): Promise<string | undefined>;
  /** The browser's download of the file. */
  download(fileName: string, file: Blob): void;
}
