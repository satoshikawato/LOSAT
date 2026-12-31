/**
 * A chosen file as Firefox gives it: `size` stays that of the choice, the whole file (`arrayBuffer`, `stream`) is read as it is
 * on the disk now, and a part is cut at the size of the choice. `refuse` makes its reads fail, as Chromium and WebKit do for a
 * changed file. `hold` keeps the reading of the whole file (`stream`) waiting; `streams` counts those readings, and `stopped`
 * those that were ended before the end of the file. The next `busy` of them fail, as on a busy disk, while its parts are still read.
 * On a disk that is `dead` (a share that does not answer) no read that is begun ends.
 */
export class DiskFile extends File {
  now: string | Uint8Array;
  refuse = false;
  dead = false;
  hold: Promise<void> | undefined;
  busy = 0;
  streams = 0;
  stopped = 0;
  constructor(content: string | Uint8Array, name: string) {
    super([content as BlobPart], name, { lastModified: 1 });
    this.now = content;
  }
  private read(start: number, end: number | undefined): Promise<ArrayBuffer> {
    if (this.dead) return new Promise(() => undefined);
    if (this.refuse) return Promise.reject(new DOMException('The object can not be found here.', 'NotFoundError'));
    return Promise.resolve(new Uint8Array(typeof this.now === 'string' ? new TextEncoder().encode(this.now) : this.now).slice(start, end).buffer);
  }
  override arrayBuffer(): Promise<ArrayBuffer> {
    return this.read(0, undefined);
  }
  /** Gives 7 bytes each time it is asked for more: few blocks end where one of its parts does. */
  override stream(): ReadableStream<Uint8Array<ArrayBuffer>> {
    let at = 0;
    this.streams += 1;
    if (this.busy > 0) {
      this.busy -= 1;
      return new ReadableStream({ pull: () => Promise.reject(new DOMException('busy', 'NotReadableError')) });
    }
    return new ReadableStream({
      cancel: () => void (this.stopped += 1),
      pull: async (controller) => {
        await this.hold;
        const bytes = new Uint8Array(await this.read(0, undefined));
        if (at < bytes.length) controller.enqueue(bytes.slice(at, (at += 7)));
        else controller.close();
      },
    });
  }
  override slice(start = 0, end = this.size): Blob {
    const bytes = new Uint8Array(typeof this.now === 'string' ? new TextEncoder().encode(this.now) : this.now);
    const part = new Blob([bytes.slice(start, Math.min(end, this.size))]);
    part.arrayBuffer = () => this.read(start, Math.min(end, this.size));
    return part;
  }
}
