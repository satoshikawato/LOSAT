// Browser implementations of small platform services used by the composition root.
import { failureName, isInstanceOf } from 'losat/domain';
import type { Downloader, ExportSink, FileSaver } from '../../ports/download';

/** The blocks of a file are joined into one Blob after this many bytes. */
const BLOB_JOIN_BYTES = 16 * 1024 * 1024;

/**
 * Copies each block into a Blob of its own as it comes, so that the browser holds it in its Blob storage (which can page
 * large Blobs out of memory) and the script's heap keeps no copy. The file is never assembled as one buffer.
 */
class BlobSink implements ExportSink {
  private parts: Blob[] = [];
  private unjoined = 0;
  private open = true;

  constructor(
    private readonly fileName: string,
    private readonly mimeType: string,
  ) {}

  async write(bytes: Uint8Array): Promise<void> {
    this.checkOpen();
    this.parts.push(new Blob([bytes as BlobPart]));
    this.unjoined += bytes.length;
    if (this.unjoined >= BLOB_JOIN_BYTES) {
      this.parts = [new Blob(this.parts)];
      this.unjoined = 0;
    }
    // Lets the page draw between the blocks of a long file (a block is about 1 MiB, so the timer's delay is small beside it).
    await new Promise((resolve) => setTimeout(resolve, 0));
  }

  async close(): Promise<void> {
    this.checkOpen();
    const blob = new Blob(this.parts, { type: this.mimeType });
    this.abort();
    downloadBlob(this.fileName, blob);
  }

  abort(): void {
    this.open = false;
    this.parts = [];
  }

  private checkOpen(): void {
    if (!this.open) throw new Error(`the file ${this.fileName} is no longer open`);
  }
}

export const browserDownloader: Downloader = {
  open: (fileName, mimeType) => new BlobSink(fileName, mimeType),
  save(fileName, bytes, mimeType) {
    downloadBlob(fileName, new Blob([bytes as BlobPart], { type: mimeType }));
  },
  saveBlob(fileName, blob) {
    downloadBlob(fileName, blob);
  },
};

/** The File System Access API's folder picker, which only Chromium and Edge have (not on Android). */
type PickFolder = (options: { readonly id?: string; readonly mode?: 'read' | 'readwrite' }) => Promise<FileSystemDirectoryHandle>;

function folderPicker(): PickFolder | undefined {
  const pick = (globalThis as { showDirectoryPicker?: PickFolder }).showDirectoryPicker;
  return typeof pick === 'function' ? pick : undefined;
}

export const browserFileSaver: FileSaver = {
  get folders() {
    return folderPicker() !== undefined;
  },
  async saveToFolder(fileName, file) {
    const pick = folderPicker();
    if (pick === undefined) throw new Error('this browser cannot write into a folder');
    let folder: FileSystemDirectoryHandle;
    try {
      // The id makes the picker open at the folder chosen last time.
      folder = await pick.call(globalThis, { id: 'losat-examples', mode: 'readwrite' });
    } catch (error) {
      if (isInstanceOf(error, DOMException) && failureName(error) === 'AbortError') return undefined;
      throw error;
    }
    const data = await file();
    const existed = await folder.getFileHandle(fileName).then(
      () => true,
      () => false,
    );
    const handle = await folder.getFileHandle(fileName, { create: true });
    try {
      // The writable replaces the file when it closes; a failed copy aborts it and leaves an old file as it was.
      await data.stream().pipeTo(await handle.createWritable());
    } catch (error) {
      // A file created for the copy would stay empty: remove it.
      if (!existed) await folder.removeEntry(fileName).catch(() => undefined);
      throw error;
    }
    return folder.name;
  },
  download: downloadBlob,
};

function downloadBlob(fileName: string, blob: Blob): void {
  const url = URL.createObjectURL(blob);
  const link = document.createElement('a');
  link.href = url;
  link.download = fileName;
  link.click();
  // Revoking immediately can cancel the download in some browsers.
  setTimeout(() => URL.revokeObjectURL(url), 60_000);
}
