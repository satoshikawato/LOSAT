// Shared-buffer signalling between the main thread, thread workers, and the memory keeper
// (web/packages/losat/src/infra/engine-worker/signals.ts).
import { beforeEach, describe, expect, it } from 'vitest';
import {
  EngineSignals,
  FAULT_TEXT_BYTES,
  SIGNAL_BYTES,
} from '../../../packages/losat/src/infra/engine-worker/signals';

describe('EngineSignals', () => {
  let buffer: SharedArrayBuffer;
  let gateway: EngineSignals;

  beforeEach(() => {
    buffer = new SharedArrayBuffer(SIGNAL_BYTES);
    gateway = new EngineSignals(buffer);
  });

  it('resolves asked() with true for the latest host and false for a replaced host', async () => {
    const staleHost = gateway.nextHost();
    const latestHost = gateway.nextHost();

    const staleKeeper = new EngineSignals(buffer);
    const latestKeeper = new EngineSignals(buffer);
    const staleAsked = staleKeeper.asked(staleHost);
    const latestAsked = latestKeeper.asked(latestHost);

    const growDone = gateway.grow();
    expect(await staleAsked).toBe(false);
    expect(await latestAsked).toBe(true);
    latestKeeper.grown(latestHost);
    expect(await growDone).toBe(true);
    gateway.close();
  });

  it('answers grow() when the keeper starts after grow() was requested', async () => {
    const host = gateway.nextHost();
    const growDone = gateway.grow();

    // Keeper attaches after GROW is already 1.
    const lateKeeper = new EngineSignals(buffer);
    expect(await lateKeeper.asked(host)).toBe(true);
    lateKeeper.grown(host);
    expect(await growDone).toBe(true);
    gateway.close();
  });

  it('keeps the first thread fault and cuts an over-long message on a UTF-8 boundary', async () => {
    const worker1 = new EngineSignals(buffer);
    const worker2 = new EngineSignals(buffer);

    // 3-byte UTF-8 characters ('あ' = 0xe3 0x81 0x82) padded past FAULT_TEXT_BYTES.
    const prefix = 'x'.repeat(FAULT_TEXT_BYTES - 2);
    const overlong = `${prefix}あいう`;
    const nextFault = gateway.nextFault();

    worker1.fault({ type: 'fault', tid: 7, message: overlong });
    worker2.fault({ type: 'fault', tid: 8, message: 'second fault is ignored' });

    const fault = await nextFault;
    expect(fault).toBeDefined();
    expect(fault!.tid).toBe(7);
    expect(fault!.message).toBe(prefix);
    expect(new TextEncoder().encode(fault!.message).length).toBeLessThanOrEqual(FAULT_TEXT_BYTES);
    expect(fault!.message).not.toContain('\uFFFD');
    gateway.close();
  });

  it('ends pending nextFault() with undefined and grow() with false on close()', async () => {
    gateway.nextHost();

    const faultWait = gateway.nextFault();
    const growWait = gateway.grow();
    gateway.close();

    expect(await faultWait).toBeUndefined();
    expect(await growWait).toBe(false);
  });
});
