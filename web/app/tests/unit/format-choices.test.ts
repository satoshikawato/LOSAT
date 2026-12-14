// The formats of a run that the Outputs and "Download All" offer (src/application/format-choices.ts; WUX-3 design §5.4):
// for a completed search, every format of its program by BLAST+'s names, the run's own value first in the Outputs and in
// its place (or last, with words) in "Download All"; for a failed run, the outputs that it kept.
import { describe, expect, it } from 'vitest';
import { CUSTOM_OUTPUT, type ProgramId } from 'losat/domain';
import type { RunView } from '../../src/application/coordinator';
import { downloadFormats, formatChoices } from '../../src/application/format-choices';
import { customOutfmt, FORMATTER_FORMATS } from '../../src/domain/output-format';
import type { ArchiveLoss, FailedOutput } from '../../src/ports/data';

/**
 * A run of `program` with `-outfmt outfmt`; its outputs have bytes, and so has its archive (stream 13, `archiveBytes`: 8)
 * unless it is lost (`archiveLost`) or `archiveBytes` says otherwise (`null`: the run opened none).
 */
function view(
  options: { program?: ProgramId; outfmt?: string; status?: RunView['status']; failed?: readonly FailedOutput[]; archiveLost?: ArchiveLoss; archiveBytes?: number | null } = {},
): RunView {
  const input = { name: 'x.fa', bytes: new Uint8Array(), sha256: '0', revisionIds: [], records: [{ id: 'q', length: 4 }] };
  const program = options.program ?? 'blastn';
  const argv = [program, '-query', 'q.fa', '-subject', 's.fa', ...(options.outfmt === undefined ? [] : ['-outfmt', options.outfmt])];
  const archiveBytes = options.archiveLost === undefined ? (options.archiveBytes === undefined ? 8 : options.archiveBytes) : null;
  return {
    snapshot: { runId: 'r1', number: 1, program, argv, query: input, subject: input, requestedThreads: 1, queuedAt: 0 },
    status: options.status ?? 'completed',
    record: { runtimePath: 'serial', threads: 1, messages: 'diagnostics' },
    result: {
      runId: 'r1',
      byteLengths: { 0: 1, 6: 1, 7: 1, ...(customOutfmt(argv) === undefined ? {} : { [CUSTOM_OUTPUT]: 1 }) },
      hitCount: 0,
      failed: options.failed ?? [],
      ...(options.archiveLost === undefined ? {} : { archiveLost: options.archiveLost }),
      ...(archiveBytes === null ? {} : { archiveByteLength: archiveBytes }),
    },
  };
}

const keys = (choices: readonly { readonly key: string }[]) => choices.map((choice) => choice.key);
const ALL = FORMATTER_FORMATS.map(String);

describe('formatChoices', () => {
  it("offers every format of the program, the run's own value first (0 where the argv gives none)", () => {
    const choices = formatChoices(view());
    expect(keys(choices)).toEqual(['0', ...ALL.filter((key) => key !== '0')]);
    expect(choices[0]).toEqual({ key: '0', value: '0', label: '0 — Pairwise', own: true });
    expect(choices.filter((choice) => choice.own)).toHaveLength(1);
    expect(keys(formatChoices(view({ outfmt: '7' })))[0]).toBe('7');
    // SAM (17) is BLASTN's alone; 13 and 14 are not made until W1.
    expect(keys(formatChoices(view({ program: 'blastp' })))).not.toContain('17');
    expect(keys(formatChoices(view()))).not.toContain('13');
    expect(keys(formatChoices(view()))).not.toContain('14');
  });

  it("puts the run's own custom value first as `own`, in place of the number that it is", () => {
    const five = formatChoices(view({ outfmt: '5' }));
    expect(five[0]).toEqual({ key: 'own', value: '5', label: '5 — BLAST XML', own: true });
    expect(keys(five).filter((key) => key === '5')).toEqual([]);
    expect(five).toHaveLength(ALL.length);
    // Words make another value: the number alone is still offered.
    const words = formatChoices(view({ outfmt: '6 qseqid sseqid' }));
    expect(words[0]).toEqual({ key: 'own', value: '6 qseqid sseqid', label: '6 qseqid sseqid — Tabular', own: true });
    expect(keys(words)).toContain('6');
    expect(words).toHaveLength(ALL.length + 1);
    // Words that the engine does not read leave the number alone (`outfmtWords`, PR #2072 review round 3): offered once.
    for (const outfmt of ['5 qseqid', '6 qseqid\tsseqid']) {
      const alone = formatChoices(view({ outfmt }));
      expect(alone[0], outfmt).toMatchObject({ key: 'own', value: outfmt, own: true });
      expect(alone, outfmt).toHaveLength(ALL.length);
    }
    // D-41-2: once the engine's columns are read, words that name none leave the number alone too: offered once, in the
    // Outputs and in "Download All"; until then, as written.
    const columns: ReadonlySet<string> = new Set(['qseqid', 'sseqid']);
    for (const outfmt of ['6 foo', '10 foo']) {
      expect(formatChoices(view({ outfmt }), columns), outfmt).toHaveLength(ALL.length);
      expect(downloadFormats(view({ outfmt }), columns), outfmt).toHaveLength(ALL.length);
      expect(formatChoices(view({ outfmt })), outfmt).toHaveLength(ALL.length + 1);
    }
    // The run's own 11 is its archive, offered as its own value.
    expect(formatChoices(view({ outfmt: '11' }))[0]).toMatchObject({ key: 'own', value: '11' });
  });

  it('offers the formats of a run whose archive is lost too (they say why they cannot be made)', () => {
    expect(keys(formatChoices(view({ archiveLost: { reason: 'storage-full' } })))).toEqual(keys(formatChoices(view())));
  });

  it('offers a run whose archive has no bytes only the outputs that it kept: nothing is made without an archive (D-33-1)', () => {
    // An engine that writes no archive (stream 13 before line WUX's WUX-3 W1) leaves an archive of no bytes, or none.
    expect(keys(formatChoices(view({ archiveBytes: 0 })))).toEqual(['0', '6', '7']);
    expect(keys(formatChoices(view({ archiveBytes: null })))).toEqual(['0', '6', '7']);
    expect(keys(formatChoices(view({ outfmt: '5', archiveBytes: 0 })))).toEqual(['own', '0', '6', '7']);
    expect(keys(downloadFormats(view({ archiveBytes: 0 })))).toEqual(['0', '6', '7']);
  });

  it('offers a failed run the outputs that it kept, its own value first', () => {
    expect(keys(formatChoices(view({ status: 'failed', failed: [{ output: 6, error: 'run' }] })))).toEqual(['0', '7']);
    expect(keys(formatChoices(view({ status: 'failed', outfmt: '7' })))).toEqual(['7', '0', '6']);
    expect(formatChoices(view({ status: 'failed', outfmt: '6 qseqid' }))[0]).toMatchObject({ key: 'own', value: '6 qseqid', own: true });
  });
});

describe('downloadFormats', () => {
  it('lists the formats by number, an own number in its place and an own value with words last', () => {
    expect(keys(downloadFormats(view({ outfmt: '7' })))).toEqual(ALL);
    expect(downloadFormats(view({ outfmt: '5' })).map((choice) => choice.value)).toEqual(ALL);
    expect(downloadFormats(view({ outfmt: '5' })).find((choice) => choice.value === '5')!.key).toBe('own');
    const words = downloadFormats(view({ outfmt: '17 SQ' }));
    expect(keys(words)).toEqual([...ALL, 'own']);
    expect(words.at(-1)).toMatchObject({ value: '17 SQ', label: '17 SQ — Sequence Alignment/Map (SAM)' });
  });
});
