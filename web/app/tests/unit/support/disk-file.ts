const encoder = new TextEncoder();

/**
 * A chosen file as Firefox gives it: `size` stays that of the choice, the whole file (`arrayBuffer`, `stream`) is read as it is
 * on the disk now, and a part is cut at the size of the choice. `refuse` makes its reads fail: all of them, as Chromium and
 * WebKit do for a changed file, or only those of the whole file, as Chromium does for one over 2 GiB.
 */
export class DiskFile extends File {
  now: string | Uint8Array;
  refuse: 'no' | 'all' | 'whole' = 'no';
  readonly buffers = { given: 0, none: 0 };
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
    return this.streamOf(0, undefined, this.refuse === 'all');
  }
  override slice(start = 0, end = this.size): Blob {
    const part = new Blob();
    part.arrayBuffer = () => this.read(start, Math.min(end, this.size), this.refuse === 'all');
    part.stream = () => this.streamOf(start, Math.min(end, this.size), this.refuse === 'all');
    return part;
  }
  /**
   * A stream of bytes, as browsers give of a file, that gives 7 bytes each time it is asked for more (none ends where a block
   * does). `buffers` counts the reads that the stream had a buffer for (a reader of bytes, `byobRequest`) and those it had none for.
   */
  private streamOf(start: number, end: number | undefined, refused: boolean): ReadableStream<Uint8Array<ArrayBuffer>> {
    let at = start;
    let bytes: Uint8Array<ArrayBuffer>;
    return new ReadableStream({
      type: 'bytes',
      start: (controller) => {
        if (refused) return controller.error(new TypeError('network error'));
        bytes = this.current().slice(0, end);
      },
      pull: (controller) => {
        const request = controller.byobRequest;
        this.buffers[request === null ? 'none' : 'given']++;
        if (at >= bytes.length) {
          controller.close();
          request?.respond(0);
          return;
        }
        controller.enqueue(bytes.slice(at, (at += 7)));
      },
    });
  }
}
