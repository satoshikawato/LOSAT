const encoder = new TextEncoder();

/**
 * A chosen file as Firefox gives it: `size` stays that of the choice, the whole file is read as it is on the disk now, and a
 * part is cut at the size of the choice. `refuse` makes its reads fail, as Chromium and WebKit do for a changed file. On a disk
 * that is `dead` (a share that does not answer) no read that is begun ends. `reads` counts the reads that were begun.
 */
export class DiskFile extends File {
  now: string;
  refuse = false;
  dead = false;
  reads = 0;
  constructor(text: string, name: string) {
    super([text], name, { lastModified: 1 });
    this.now = text;
  }
  private read(start: number, end: number | undefined): Promise<ArrayBuffer> {
    this.reads += 1;
    if (this.dead) return new Promise(() => undefined);
    if (this.refuse) return Promise.reject(new DOMException('The object can not be found here.', 'NotFoundError'));
    return Promise.resolve(encoder.encode(this.now).slice(start, end).buffer);
  }
  override arrayBuffer(): Promise<ArrayBuffer> {
    return this.read(0, undefined);
  }
  override slice(start = 0, end = this.size): Blob {
    const part = new Blob([encoder.encode(this.now).slice(start, Math.min(end, this.size))]);
    part.arrayBuffer = () => this.read(start, Math.min(end, this.size));
    return part;
  }
}
