// The records of scan_end, register and register_inputs as columns (ABI v2 §5 stream 16, §9; version 23; line WPUB-DB-READ,
// item WPUB-DBREAD-COLS, 2026-12-22): what the host takes from the frames, and the answers whose columns do not match their JSON,
// which it refuses rather than misreading.
import { afterEach, describe, expect, it, vi } from 'vitest';
import { recordAt, recordColumns, recordId, recordIds, recordIdsText, recordKeyList, recordKeys, recordMismatch, type IndexedRecord } from '../src/domain/dataset.ts';
import { EngineAllocationError, EngineAnswerError, EngineCallError, float64Values, ReactorAbi, type AbiExports } from '../src/infra/reactor/abi.ts';
import { ReactorInputChecker } from '../src/infra/reactor/checker.ts';
import { answer, frame, idsFrame, keyFrames, numbersFrame, scanFrames, send, type Sent } from './support/record-frames.ts';

/** An engine whose next calls send `calls[0]`, `calls[1]`, … and return their status (a failed call: -1, with an error). */
function engine(calls: ReadonlyArray<{ readonly sent: Sent; readonly status?: number }>) {
  const memory = new WebAssembly.Memory({ initial: 40 });
  const released: number[] = [];
  const message = new TextEncoder().encode('LOSAT query error');
  new Uint8Array(memory.buffer).set(message, 100);
  const ref: { abi?: ReactorAbi } = {};
  let next = 0;
  const says = () => {
    const call = calls[next++]!;
    send(memory, 200_000, ref.abi!.emit, call.sent);
    return call.status ?? 7;
  };
  const exports = {
    memory,
    losat_web2_alloc: () => 1024,
    losat_web2_dealloc: () => 0,
    losat_web2_last_error_ptr: () => 100,
    losat_web2_last_error_len: () => message.length,
    losat_web2_describe: says,
    losat_web2_register: says,
    losat_web2_register_inputs: says,
    losat_web2_release: (handle: number) => (released.push(handle), 0),
    losat_web2_scan_begin: () => 3,
    losat_web2_scan_end: says,
  };
  ref.abi = new ReactorAbi(exports as unknown as AbiExports);
  return { abi: ref.abi, released };
}

const bytes = new Uint8Array(1);
const register = (abi: ReactorAbi) => abi.register('blastn', 1, true, false, bytes);
const registerInputs = (abi: ReactorAbi) => abi.registerInputs(['blastn', '-parse_deflines'], bytes, bytes);
const scanOf = (sent: Sent) => engine([{ sent }]).abi.scanEnd(3);
const thrown = (body: () => unknown): unknown => {
  try {
    body();
  } catch (error) {
    return error;
  }
  throw new Error('it did not throw');
};

/** Records of a scan: IDs of every kind the engine writes, offsets past 2^32, and letters of bytes outside 0x21-0x7E. */
const RECORDS: readonly IndexedRecord[] = [
  { index: 0, id: '', header_offset: 0, sequence_offset: 0, end_offset: 9, length: 7, residue_counts: { '0x00': 1, '*': 2, A: 3, '0xff': 1 } },
  { index: 1, id: '\uFEFFa\r\u0000b', header_offset: 9, sequence_offset: 20, end_offset: 4_294_967_300, length: 0, residue_counts: {} },
  { index: 2, id: 'é\uFFFD日本', header_offset: 4_294_967_300, sequence_offset: 4_294_967_310, end_offset: 2 ** 53 - 1, length: 5, residue_counts: { C: 4, N: 1 } },
];

describe('the record columns of an answer', () => {
  it('give the records as the engine wrote them, and as the objects they came from', () => {
    const { records, reader_error } = scanOf(answer('{"record_count":3}', scanFrames(RECORDS)));
    expect(reader_error).toBeUndefined();
    expect(records.count).toBe(3);
    expect(Array.from({ length: 3 }, (_, i) => recordId(records, i))).toEqual(['', '\uFEFFa\r\u0000b', 'é\uFFFD日本']);
    expect([...records.endOffsets]).toEqual([9, 4_294_967_300, 2 ** 53 - 1]);
    expect([...records.countEnds]).toEqual([4, 4, 6]);
    expect([...records.countLetters]).toEqual([0x00, 0x2a, 0x41, 0xff, 0x43, 0x4e]);
    expect(Array.from({ length: 3 }, (_, i) => recordAt(records, i))).toEqual(RECORDS);
    expect(recordColumns(RECORDS)).toEqual(records);
  });

  it('join the frames of a field, an ID at the start of each kept as it is', () => {
    const frames = [
      // The second frame starts with U+FEFF, which a decoder that drops a byte-order mark would lose.
      idsFrame(0, ['']),
      idsFrame(0, ['\uFEFFa\r\u0000b']),
      idsFrame(0, ['é\uFFFD日本']),
      ...[1, 2, 3, 4, 5].flatMap((field) => {
        const column = recordColumns(RECORDS);
        const values = [column.lengths, column.headerOffsets, column.sequenceOffsets, column.endOffsets, column.countEnds][field - 1]!;
        return [numbersFrame(field, values.subarray(0, 1)), numbersFrame(field, values.subarray(1))];
      }),
      frame(6, new Uint8Array([0x00, 0x2a])),
      frame(6, new Uint8Array([0x41, 0xff, 0x43, 0x4e])),
      numbersFrame(7, [1, 2, 3]),
      numbersFrame(7, [1, 4, 1]),
    ];
    const { records } = scanOf(answer('{"record_count":3}', frames));
    expect(Array.from({ length: 3 }, (_, i) => recordAt(records, i))).toEqual(RECORDS);
  });

  it('of 0 records have no frames, and the reader error comes as the JSON gives it', () => {
    const stop = { offset: 0, defline: false, message: 'FASTA input: Near line 1' };
    const { records, reader_error } = scanOf(answer(JSON.stringify({ record_count: 0, reader_error: stop })));
    expect(records).toEqual(recordColumns([]));
    expect(reader_error).toEqual(stop);
    expect(register(engine([{ sent: answer('{"handle":7,"record_count":0}') }]).abi)).toEqual({ handle: 7, records: recordKeys([]) });
  });

  it('of register give the IDs and the lengths, and the reader error', () => {
    const records = [
      { id: 'q1', length: 4 },
      { id: '', length: 0 },
    ];
    const { abi } = engine([{ sent: answer('{"handle":5,"record_count":2,"reader_error":"LOSAT query error: x"}', keyFrames(records)) }]);
    expect(register(abi)).toEqual({ handle: 7, records: recordKeys(records), readerError: 'LOSAT query error: x' });
  });

  it('of register_inputs give the query (fields 0-15) and the subject (16-31), each with its shown IDs', () => {
    const query = [{ id: 'gb|A1|', length: 3 }];
    const subject = [
      { id: 's1', length: 5 },
      { id: 's2', length: 6 },
    ];
    const json = '{"query":{"handle":1,"record_count":1},"subject":{"handle":2,"record_count":2}}';
    const { abi } = engine([{ sent: answer(json, [...keyFrames(subject, 1, ['S1.1', 'S2.1']), ...keyFrames(query, 0, ['A1'])]) }]);
    expect(registerInputs(abi)).toEqual({
      query: { handle: 1, records: recordKeys(query) },
      subject: { handle: 2, records: recordKeys(subject) },
      shownIds: { query: recordIds(['A1']), subject: recordIds(['S1.1', 'S2.1']) },
    });
    const none = engine([{ sent: answer('{"query":{"handle":1,"record_count":1},"subject":null}', keyFrames(query, 0, ['A1'])) }]).abi;
    expect(registerInputs(none)).toEqual({ query: { handle: 1, records: recordKeys(query) }, subject: undefined, shownIds: { query: recordIds(['A1']), subject: recordIds([]) } });
  });

  it('name a record past the reader error by its ID, and refuse a record without a shown ID before it', () => {
    const query = [
      { id: 'a', length: 3 },
      { id: 'b', length: 3 },
    ];
    const stopped = '{"query":{"handle":1,"record_count":2,"reader_error":"LOSAT query error: x"},"subject":null}';
    const shown = (ids: string[]) => registerInputs(engine([{ sent: answer(stopped, keyFrames(query, 0, ids)) }]).abi).shownIds.query;
    expect(shown(['A'])).toEqual(recordIds(['A', 'b']));
    // The shown IDs' bytes are longer or shorter than the records' own.
    expect(shown(['AB000001.1'])).toEqual(recordIds(['AB000001.1', 'b']));
    expect(shown([''])).toEqual(recordIds(['', 'b']));
    expect(shown([])).toEqual(recordIds(['a', 'b']));
    const { abi, released } = engine([{ sent: answer('{"query":{"handle":1,"record_count":2},"subject":null}', keyFrames(query, 0, ['A'])) }]);
    expect(thrown(() => registerInputs(abi))).toMatchObject({ name: 'EngineAnswerError', message: "the engine's answer has no shown ID of record 2" });
    expect(released).toEqual([1]);
    const more = engine([{ sent: answer('{"query":{"handle":1,"record_count":2},"subject":null}', keyFrames(query, 0, ['A', 'B', 'C'])) }]);
    expect(thrown(() => registerInputs(more.abi))).toBeInstanceOf(EngineAnswerError);
  });
});

describe('an answer whose columns do not match its JSON', () => {
  const scan = scanFrames(RECORDS);
  /** The frames of the scan with frame `at` (in scanFrames' order) replaced by `by`, or left out. */
  const without = (at: number, by?: Uint8Array) => scan.flatMap((sent, i) => (i === at ? (by === undefined ? [] : [by]) : [sent]));
  const column = recordColumns(RECORDS);

  it.each([
    ['an ID less', without(0, idsFrame(0, ['', '\uFEFFa\r\u0000b']))],
    ['an ID more', without(0, idsFrame(0, [...recordKeyList(column).map((record) => record.id), 'x']))],
    ['a length less', without(1, numbersFrame(1, column.lengths.subarray(1)))],
    ['a header offset more', without(2, numbersFrame(2, [...column.headerOffsets, 0]))],
    ['no sequence offsets', without(3)],
    ['an end offset less', without(4, numbersFrame(4, column.endOffsets.subarray(1)))],
    ['a count end less', without(5, numbersFrame(5, column.countEnds.subarray(1)))],
    ['a letter more', without(6, frame(6, new Uint8Array([...column.countLetters, 0x41])))],
    ['a count less', without(7, numbersFrame(7, column.countValues.subarray(1)))],
    ['count ends that go down', without(5, numbersFrame(5, [4, 3, 6]))],
    ['a count end that is no integer', without(5, numbersFrame(5, [4, 4.5, 6]))],
    ['a frame of IDs without its last LF', without(0, frame(0, new TextEncoder().encode('\n\uFEFFa\r\u0000b\né\uFFFD日本')))],
    ['a frame of numbers of no whole values', without(1, frame(1, new Uint8Array(28)))],
    ['a frame without its field', [...scan, new Uint8Array(3)]],
    ['a field of the subject', [...scan, idsFrame(16, ['s'])]],
    ['a field of shown IDs', [...scan, idsFrame(8, ['', 'a', 'b'])]],
  ])('is refused: %s', (_, frames) => {
    const error = thrown(() => scanOf(answer('{"record_count":3}', frames)));
    expect(error).toMatchObject({ name: 'EngineAnswerError', message: expect.stringMatching(/^the engine's answer /) });
    // A fault of the engine's answer, not the engine's verdict on the input (review round 1 finding 4).
    expect(error).not.toBeInstanceOf(EngineCallError);
  });

  it('is refused for a number of records that is no count', () => {
    for (const json of ['{}', '{"record_count":-1}', '{"record_count":1.5}', 'null']) {
      expect(thrown(() => scanOf(answer(json)))).toBeInstanceOf(EngineAnswerError);
    }
  });

  it('of register is refused, and its handle given back', () => {
    for (const frames of [keyFrames([{ id: 'a', length: 1 }]), [...keyFrames([{ id: 'a', length: 1 }, { id: 'b', length: 2 }]), idsFrame(8, ['A'])]]) {
      const { abi, released } = engine([{ sent: answer('{"handle":7,"record_count":2}', frames) }]);
      expect(thrown(() => register(abi))).toBeInstanceOf(EngineAnswerError);
      expect(released).toEqual([7]);
    }
  });

  it('of register_inputs is refused for frames of a subject that it does not have', () => {
    const json = '{"query":{"handle":1,"record_count":1},"subject":null}';
    const { abi, released } = engine([{ sent: answer(json, [...keyFrames([{ id: 'a', length: 1 }], 0, ['A']), idsFrame(16, ['s'])]) }]);
    expect(thrown(() => registerInputs(abi))).toBeInstanceOf(EngineAnswerError);
    expect(released).toEqual([1]);
    expect(thrown(() => registerInputs(engine([{ sent: answer('{"query":null}') }]).abi))).toBeInstanceOf(EngineAnswerError);
  });
});

describe('the input check', () => {
  const reader = { program: 'blastn', role: 'subject', dataLoaders: true, parseDeflines: false } as const;
  const check = (abi: ReactorAbi) => new ReactorInputChecker(async () => abi).check(reader, bytes);

  // Review round 1 finding 4: an answer whose columns do not match its JSON is LOSAT's failure, as an answer that was no JSON
  // was before version 23; the card must not show it as a refusal of the user's input.
  it('fails on an answer whose columns do not match its JSON, and gives the handle back', async () => {
    const { abi, released } = engine([{ sent: answer('{"handle":7,"record_count":2}', keyFrames([{ id: 'a', length: 1 }])) }]);
    const error = await check(abi).then(
      (verdict) => verdict,
      (failure: unknown) => failure,
    );
    expect(error).toMatchObject({ name: 'EngineAnswerError', message: "the engine's answer has 1 IDs of field 0 for 2 records" });
    expect(released).toEqual([7]);
  });

  it('refuses the input where the engine sent no response, as before version 23', async () => {
    const { abi, released } = engine([{ sent: [] }]);
    expect(await check(abi)).toEqual({ ok: false, message: 'the engine sent no response' });
    expect(released).toEqual([7]);
  });
});

afterEach(() => vi.restoreAllMocks());

describe('the frames of a call', () => {
  it('that failed do not reach the answer of the next', () => {
    const { abi } = engine([
      { sent: [...answer('{"record_count":3}', scanFrames(RECORDS))], status: -1 },
      { sent: answer('{"record_count":0}') },
    ]);
    expect(thrown(() => abi.scanEnd(3))).toMatchObject({ name: 'EngineCallError', message: 'LOSAT query error' });
    expect(abi.scanEnd(3).records.count).toBe(0);
  });

  it('that a call does not read do not reach the answer of the next', () => {
    const { abi } = engine([{ sent: answer('{"program":"blastn"}', keyFrames([{ id: 'a', length: 1 }])) }, { sent: answer('{"handle":7,"record_count":0}') }]);
    expect(abi.describe('blastn')).toEqual({ program: 'blastn' });
    expect(register(abi)).toEqual({ handle: 7, records: recordKeys([]) });
  });

  it('copied as they come: a copy that fails makes the answer EngineAllocationError, and the next answer is whole', () => {
    const { abi } = engine([{ sent: answer('{"record_count":3}', scanFrames(RECORDS)) }, { sent: answer('{"record_count":3}', scanFrames(RECORDS)) }]);
    const slice = Uint8Array.prototype.slice;
    let copies = 0;
    vi.spyOn(Uint8Array.prototype, 'slice').mockImplementation(function (this: Uint8Array, start?: number, end?: number) {
      if (++copies === 3) throw new RangeError('Array buffer allocation failed');
      return slice.call(this, start, end);
    });
    const error = thrown(() => abi.scanEnd(3));
    vi.restoreAllMocks();
    expect(copies).toBeGreaterThan(3);
    expect(error).toBeInstanceOf(EngineAllocationError);
    expect(abi.stoppedBy).toBeUndefined();
    const { records } = abi.scanEnd(3);
    expect(Array.from({ length: 3 }, (_, i) => recordAt(records, i))).toEqual(RECORDS);
  });
});

describe('float64Values', () => {
  it('reads little-endian values on any host, aligned or not', () => {
    const values = [0, 1, 4_294_967_296, 2 ** 53 - 1];
    const encoded = numbersFrame(0, values);
    expect([...float64Values(encoded.slice(4))]).toEqual(values);
    expect([...float64Values(encoded.slice(4), false)]).toEqual(values);
    expect([...float64Values(encoded.subarray(4))]).toEqual(values);
  });
});

describe('recordColumns', () => {
  it('refuses a key of no byte, or of a byte in two forms, and a record out of its place', () => {
    const record = RECORDS[2]!;
    for (const key of ['AC', '0x41', '0X00', '0x0', ' ', 'é']) {
      expect(() => recordColumns([{ ...record, index: 0, residue_counts: { [key]: 1 } }])).toThrow('names no byte');
    }
    expect(() => recordColumns([record])).toThrow('has the index 2');
  });
});

describe('the IDs as bytes', () => {
  // Before this form the host decoded each frame of IDs as one text and split it at LF. Bytes that are no UTF-8 (which the engine
  // does not write) are here too: an ID ends at LF, which no UTF-8 sequence holds, so each ID decodes alone as it did in the text.
  const raw = [
    [0xef, 0xbb, 0xbf, 0x61, 0x0a],
    [0x0a],
    [0xe6, 0x97, 0x0a],
    [0xff, 0x62, 0xc3, 0x0a],
    [0x00, 0x0d, 0xef, 0xbb, 0xbf, 0xf0, 0x9f, 0x98, 0x80, 0x0a],
    [0xc3, 0xa9, 0x0a],
  ];
  const oldIds = (frames: readonly number[][]) =>
    frames.flatMap((bytes) => new TextDecoder('utf-8', { ignoreBOM: true }).decode(new Uint8Array(bytes)).split('\n').slice(0, -1));

  it.each([
    ['one frame', [raw.flat()]],
    ['a frame for each ID', raw],
    ['frames of two IDs', [[...raw[0]!, ...raw[1]!], [...raw[2]!, ...raw[3]!], [...raw[4]!, ...raw[5]!]]],
  ])('decode to the IDs that the text gave, in %s', (_, frames) => {
    const sent = [...frames.map((bytes) => frame(0, new Uint8Array(bytes))), numbersFrame(1, raw.map(() => 1))];
    const { abi } = engine([{ sent: answer(`{"handle":5,"record_count":${raw.length}}`, sent) }]);
    const { records } = register(abi);
    expect(Array.from({ length: records.count }, (_, i) => recordId(records, i))).toEqual(oldIds(frames));
    expect(recordKeyList(records).map((record) => record.id)).toEqual(oldIds(frames));
  });

  it('decode together, from any record to any other, to their IDs each followed by LF (recordIdsText)', () => {
    let at = -1;
    const keys = { idBytes: new Uint8Array(raw.flat()), idEnds: Float64Array.from(raw, (id) => (at += id.length)) };
    for (let start = 0; start <= raw.length; start++) {
      for (let end = start; end <= raw.length; end++) {
        const each = Array.from({ length: end - start }, (_, k) => `${recordId(keys, start + k)}\n`).join('');
        expect(recordIdsText(keys, start, end)).toBe(each);
      }
    }
    expect(recordIdsText(keys, 0, 1)).toBe('\uFEFFa\n');
  });

  it('come back from recordKeys as they went in, and an ID with LF is refused', () => {
    const keys = [{ id: '\uFEFFa', length: 1 }, { id: '', length: 0 }, { id: 'é日本\u0000', length: 2 ** 53 - 1 }];
    expect(recordKeyList(recordKeys(keys))).toEqual(keys);
    expect([...recordKeys(keys).idEnds]).toEqual([4, 5, 15]);
    expect(() => recordKeys([{ id: 'a\nb', length: 1 }])).toThrow('holds LF');
  });
});

describe('recordMismatch', () => {
  const keys = (...ids: Array<[string, number]>) => recordKeys(ids.map(([id, length]) => ({ id, length })));
  /** IDs from raw bytes (each followed by LF), each of length 1. */
  const rawKeys = (...ids: number[][]) => {
    const idBytes = new Uint8Array(ids.flatMap((id) => [...id, 0x0a]));
    let at = -1;
    const idEnds = Float64Array.from(ids, (id) => (at += id.length + 1));
    return { count: ids.length, idBytes, idEnds, lengths: new Float64Array(ids.length).fill(1) };
  };

  it('names the first record whose ID or length differs, or the number of records', () => {
    expect(recordMismatch(keys(['a', 1], ['b', 2]), keys(['a', 1], ['b', 2]))).toBeUndefined();
    expect(recordMismatch(keys(['a', 1], ['b', 2]), keys(['a', 1], ['c', 2]))).toBe(
      'record 2 is "b" (length 2) in the record table, but the engine read "c" (length 2)',
    );
    expect(recordMismatch(keys(['a', 1]), keys(['a', 3]))).toBe('record 1 is "a" (length 1) in the record table, but the engine read "a" (length 3)');
    expect(recordMismatch(keys(['a', 1]), keys(['a', 1], ['b', 1]))).toBe('the record table has 1 records, but the engine read 2');
  });

  it('compares the IDs as text, as before: bytes that decode to the same text are the same ID', () => {
    expect(recordMismatch(rawKeys([0xff]), rawKeys([0xfe]))).toBeUndefined();
    expect(recordMismatch(rawKeys([0x61, 0xff]), rawKeys([0x61]))).toBe('record 1 is "a\uFFFD" (length 1) in the record table, but the engine read "a" (length 1)');
  });
});
