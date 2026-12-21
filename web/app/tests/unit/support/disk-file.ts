const encoder = new TextEncoder();

/**
 * A chosen file as Firefox gives it: `size` stays that of the choice, the whole file (`arrayBuffer`, `stream`) is read as it is
 * on the disk now, and a part is cut at the size of the choice. `refuse` makes its reads fail: all of them, as Chromium and
 * WebKit do for a changed file, or only those of the whole file, as Chromium does for one over 2 GiB.
 */
export class DiskFile extends File {
  now: string | Uint8Array;
  refuse: 'no' | 'all' | 'whole' = 'no';
  constructor(content: string | Uint8Array, name: string) {
    super([content as BlobPart], name, { lastModified: 1 });
    this.now = content;
  }
  private current(): Uint8Array<ArrayBuffer> {
    return new Uint8Array(typeof this.now === 'string' ? encoder.encode(this.now) : this.now);
  }
  private read(start: number, end: number | undefined, refused: boolean): Promise<ArrayBuffer> {
    if (refused) return Promise.reject(new DOMException('The object can not be found here.', 'NotFoundError'));
    return Promise.resolve(this.current().slice(start, end).buffer);
  }
  override arrayBuffer(): Promise<ArrayBuffer> {
    return this.read(0, undefined, this.refuse !== 'no');
  }
  override stream(): ReadableStream<Uint8Array<ArrayBuffer>> {
    // Chunks of 7 bytes: none ends where a block does.
    return new ReadableStream({
      start: (controller) => {
        if (this.refuse === 'all') return controller.error(new TypeError('network error'));
        const bytes = this.current();
        for (let from = 0; from < bytes.length; from += 7) controller.enqueue(bytes.slice(from, from + 7));
        controller.close();
      },
    });
  }
  override slice(start = 0, end = this.size): Blob {
    const part = new Blob();
    part.arrayBuffer = () => this.read(start, Math.min(end, this.size), this.refuse === 'all');
    return part;
  }
}
