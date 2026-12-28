// The writer of the exports (application/export-writer.ts) and the browser's file written in blocks
// (infra/browser/platform.ts, `Downloader.open`).
import { afterEach, describe, expect, it, vi } from 'vitest';
import { ExportWriter, writeFile } from '../../src/application/export-writer';
import { browserDownloader } from '../../src/infra/browser/platform';
import type { ExportSink } from '../../src/ports/download';
import { memoryDownloader, type SavedFile } from './support/memory-downloader';

const encoder = new TextEncoder();
const decoder = new TextDecoder();

function recordingSink(): { sink: ExportSink; blocks: string[] } {
  const blocks: string[] = [];
  return {
    blocks,
    sink: {
      write: async (bytes) => {
        blocks.push(decoder.decode(bytes));
      },
      close: async () => undefined,
      abort: () => undefined,
    },
  };
}

describe('ExportWriter (design §12.1)', () => {
  it('writes text in blocks of about blockBytes, in order', async () => {
    const { sink, blocks } = recordingSink();
    const writer = new ExportWriter(sink, 10);
    for (let i = 0; i < 7; i++) await writer.text(`row ${i}\n`);
    await writer.flush();
    expect(blocks).toEqual(['row 0\nrow 1\n', 'row 2\nrow 3\n', 'row 4\nrow 5\n', 'row 6\n']);
    expect(writer.written).toBe(42);
  });

  it('writes text longer than its block whole, without cutting a character', async () => {
    const { sink, blocks } = recordingSink();
    const writer = new ExportWriter(sink, 4);
    const text = 'aé漢🧬'.repeat(9);
    await writer.text(text);
    await writer.flush();
    expect(blocks.join('')).toBe(text);
    expect(blocks.every((block) => encoder.encode(block).length <= 16)).toBe(true);
    expect(writer.written).toBe(encoder.encode(text).length);
  });

  it('gathers small bytes into blocks with the text around them, and writes a block or more of bytes as it is', async () => {
    const { sink, blocks } = recordingSink();
    const writer = new ExportWriter(sink, 6);
    await writer.text('a');
    await writer.bytes(encoder.encode('bc'));
    await writer.bytes(new Uint8Array());
    await writer.text('d');
    await writer.bytes(encoder.encode('123456789'));
    await writer.bytes(encoder.encode('vwxyz'));
    await writer.bytes(encoder.encode('VWXYZ'));
    await writer.text('e');
    await writer.flush();
    expect(blocks).toEqual(['abcd', '123456789', 'vwxyzVWXYZ', 'e']);
    expect(writer.written).toBe(24);
  });
});

describe('writeFile', () => {
  it('saves the file once it is written', async () => {
    const saved: SavedFile[] = [];
    const bytes = await writeFile(memoryDownloader((file) => saved.push(file)), 'x.txt', 'text/plain', async (writer) => {
      await writer.text('hello\n');
      expect(saved).toEqual([]);
    });
    expect(bytes).toBe(6);
    expect(saved.map((file) => [file.name, file.mime, decoder.decode(file.bytes)])).toEqual([['x.txt', 'text/plain', 'hello\n']]);
  });

  it('saves nothing when writing fails, and throws the error again', async () => {
    const saved: SavedFile[] = [];
    const failure = writeFile(memoryDownloader((file) => saved.push(file)), 'x.txt', 'text/plain', async (writer) => {
      await writer.text('partial');
      await writer.flush();
      throw new Error('read failed');
    });
    await expect(failure).rejects.toThrow('read failed');
    expect(saved).toEqual([]);
  });
});

describe('the file of the browser (`Downloader.open`)', () => {
  afterEach(() => {
    vi.unstubAllGlobals();
    vi.restoreAllMocks();
    vi.useRealTimers();
  });

  /** The files that the page hands to the browser: the name and the Blob of each link that it presses. */
  function downloads(): Array<{ readonly name: string; readonly blob: Blob }> {
    const files: Array<{ readonly name: string; readonly blob: Blob }> = [];
    const blobs = new Map<string, Blob>();
    vi.spyOn(URL, 'createObjectURL').mockImplementation((blob) => {
      blobs.set(`blob:${blobs.size}`, blob as Blob);
      return `blob:${blobs.size - 1}`;
    });
    vi.spyOn(URL, 'revokeObjectURL').mockImplementation(() => undefined);
    vi.stubGlobal('document', {
      createElement: () => {
        const link = { href: '', download: '', click: () => files.push({ name: link.download, blob: blobs.get(link.href)! }) };
        return link;
      },
    });
    return files;
  }

  it('hands the blocks to the browser as one file when it is closed, and takes none after', async () => {
    const files = downloads();
    const sink = browserDownloader.open('a.fa', 'text/plain');
    const block = encoder.encode('>a\nAC');
    await sink.write(block);
    // The caller may use its block again once the write has settled.
    block.fill(0x58);
    await sink.write(encoder.encode('GT\n'));
    expect(files).toEqual([]);
    await sink.close();
    expect(files.map((file) => [file.name, file.blob.type])).toEqual([['a.fa', 'text/plain']]);
    expect(await files[0]!.blob.text()).toBe('>a\nACGT\n');
    await expect(sink.write(block)).rejects.toThrow('the file a.fa is no longer open');
    await expect(sink.close()).rejects.toThrow('no longer open');
    sink.abort();
    expect(files).toHaveLength(1);
  });

  it('joins the blocks of a large file as they come, with the same bytes', async () => {
    const files = downloads();
    const sink = browserDownloader.open('large.fa', 'text/plain');
    const block = new Uint8Array(5 * 1024 * 1024);
    for (let i = 0; i < 8; i++) await sink.write(block.fill(65 + i));
    await sink.close();
    const bytes = new Uint8Array(await files[0]!.blob.arrayBuffer());
    expect(bytes.length).toBe(8 * block.length);
    for (let i = 0; i < 8; i++) expect([bytes[i * block.length], bytes[(i + 1) * block.length - 1]]).toEqual([65 + i, 65 + i]);
  });

  it('saves nothing of a file that is aborted', async () => {
    const files = downloads();
    const sink = browserDownloader.open('b.fa', 'text/plain');
    await sink.write(encoder.encode('x'));
    sink.abort();
    sink.abort();
    await expect(sink.close()).rejects.toThrow('no longer open');
    expect(files).toEqual([]);
  });
});
