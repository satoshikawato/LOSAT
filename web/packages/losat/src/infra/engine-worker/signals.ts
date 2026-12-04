// What the thread workers and the keeper of the shared memory tell the main thread (the Gateway), and what the Gateway asks
// the keeper, on the generation's shared buffer (EngineInit.use, after the use count of instance-use.ts). A thread worker
// reports a thread that stopped (a trap), and the Gateway has the keeper grow the memory before it ends a runtime in use
// (gateway.ts, retire). Both must work while the Engine worker runs a search, whose call into the engine is synchronous: the
// Engine worker takes no message then, and the thread workers and the keeper are its workers, whose own `postMessage`
// reaches it alone. The Gateway waits on the buffer with `Atomics.waitAsync`, the keeper too, and nothing is posted.
//
// They were links: MessageChannels whose ports the Engine worker gave to the main thread and to each thread worker and the
// keeper, which said hello on them before they were ready. LOSAT Web moves no MessagePort between its threads:
// a moved port leaves in the sender a neutered port with the receiver's identifier, and
// when the sender's collector freed it while the receiver dropped its last reference to the live one, WebKit's
// MessagePort destructor waited for good on its own lock of all ports, and the page stopped answering ("preparing"; about
// once in 1,000 switches between a threaded and a serial search in CI, after each of which the Engine worker ended 32
// thread workers and the keeper with their ports). web/app/tests/unit/message-ports.test.ts keeps them out.
//
// The words after the use count (Int32, in order): HOST, the number of the generation's latest ThreadHost; GROW, 1 once
// the Gateway asked the keeper to grow the memory (a generation is asked once: it ends on the answer); GROWN, the number of
// the host whose keeper grew it; FAULT, the state of the fault (none, being written, written); then the fault's thread ID
// and the byte length of its message, and the message (UTF-8). The first thread that stops writes its fault: the Gateway
// ends the runtime on it, and the later ones change nothing.
import type { ThreadFault } from './protocol.js';

const HOST = 1;
const GROW = 2;
const GROWN = 3;
const FAULT = 4;
const FAULT_TID = 5;
const FAULT_LENGTH = 6;
const FAULT_TEXT = 7 * 4;

const FAULT_NONE = 0;
const FAULT_WRITING = 1;
const FAULT_WRITTEN = 2;

/** The bytes of a generation's shared buffer: the use count, the words above, and room for a fault's message. */
export const SIGNAL_BYTES = 64 * 1024;

/** The longest message of a fault, in UTF-8 bytes: a longer one keeps its first characters that fit. */
export const FAULT_TEXT_BYTES = SIGNAL_BYTES - FAULT_TEXT;

export class EngineSignals {
  private readonly words: Int32Array;
  private closed = false;

  /** `buffer`: the generation's shared buffer (SIGNAL_BYTES), the same on every side. */
  constructor(readonly buffer: SharedArrayBuffer) {
    this.words = new Int32Array(buffer, 0, FAULT_TEXT / 4);
  }

  /** The Engine worker, as it makes a ThreadHost: the host's number, which its keeper answers with (keep). */
  nextHost(): number {
    return Atomics.add(this.words, HOST, 1) + 1;
  }

  /**
   * The keeper of host `host`: resolves once the Gateway asks to grow the memory (also if it asked before this keeper
   * started), with whether `host` is still the latest host. A keeper of an earlier host, which its ThreadHost has ended,
   * grows nothing and answers nothing: the memory to grow is the latest host's.
   */
  async asked(host: number): Promise<boolean> {
    while (Atomics.load(this.words, GROW) === 0) await Atomics.waitAsync(this.words, GROW, 0).value;
    return Atomics.load(this.words, HOST) === host;
  }

  /** The keeper of host `host`, once it grew the memory (or failed to): the Gateway's grow() resolves. */
  grown(host: number): void {
    Atomics.store(this.words, GROWN, host);
    Atomics.notify(this.words, GROWN);
  }

  /**
   * A thread worker whose thread stopped, or the ThreadHost for a thread that did not start: writes the fault unless
   * another was written first. Never throws (line WQA, D49b). The message is encoded and cut before the fault is
   * claimed (one that cannot be encoded gives fixed words, `faultText`), and a claimed fault is always marked written,
   * also when a store throws (then with what was stored), so that nextFault ends and reports the first thread that
   * stopped: a claim left "being written" made the Gateway wait for good and kept a later thread's fault out, and a
   * fault that threw before its claim left the Gateway waiting unless another thread stopped.
   */
  fault(fault: ThreadFault): void {
    const bytes = faultText(fault);
    let length = Math.min(bytes.length, FAULT_TEXT_BYTES);
    // Not in the middle of a character: a byte 10xxxxxx continues one.
    if (length < bytes.length) while (length > 0 && (bytes[length]! & 0xc0) === 0x80) length--;
    if (Atomics.compareExchange(this.words, FAULT, FAULT_NONE, FAULT_WRITING) !== FAULT_NONE) return;
    try {
      new Uint8Array(this.buffer, FAULT_TEXT, length).set(bytes.subarray(0, length));
      Atomics.store(this.words, FAULT_TID, fault.tid);
      Atomics.store(this.words, FAULT_LENGTH, length);
    } catch {
      // Written with what was stored.
    } finally {
      Atomics.store(this.words, FAULT, FAULT_WRITTEN);
      Atomics.notify(this.words, FAULT);
    }
  }

  /** The Gateway: the first fault of a thread of the generation, or undefined once the generation has ended (close). */
  async nextFault(): Promise<ThreadFault | undefined> {
    for (;;) {
      if (this.closed) return undefined;
      const state = Atomics.load(this.words, FAULT);
      if (state === FAULT_WRITTEN) break;
      await Atomics.waitAsync(this.words, FAULT, state).value;
    }
    const length = Atomics.load(this.words, FAULT_LENGTH);
    // A copy: TextDecoder does not read a view of a SharedArrayBuffer in every browser.
    const message = new TextDecoder().decode(new Uint8Array(this.buffer, FAULT_TEXT, length).slice());
    return { type: 'fault', tid: Atomics.load(this.words, FAULT_TID), message };
  }

  /** The Gateway: asks the keeper to grow the memory, and resolves on its answer (true), or once the generation has ended (false). */
  async grow(): Promise<boolean> {
    Atomics.store(this.words, GROW, 1);
    Atomics.notify(this.words, GROW);
    for (;;) {
      if (this.closed) return false;
      if (Atomics.load(this.words, GROWN) !== 0) return true;
      await Atomics.waitAsync(this.words, GROWN, 0).value;
    }
  }

  /** The Gateway, as the generation ends: its waits end (nextFault, grow). */
  close(): void {
    this.closed = true;
    Atomics.notify(this.words, FAULT);
    Atomics.notify(this.words, GROWN);
  }
}

/**
 * The UTF-8 bytes of the fault's message (EngineSignals.fault). Never throws. A string always encodes (a lone surrogate
 * becomes U+FFFD); a failed allocation or a message that is not a string gives fixed words, in the words of the
 * ThreadHost's fault, so the fault is claimed all the same.
 */
function faultText(fault: ThreadFault): Uint8Array {
  try {
    return new TextEncoder().encode(fault.message);
  } catch {
    // The fixed words below.
  }
  try {
    return new TextEncoder().encode(`The engine stopped: thread ${String(fault.tid)}`);
  } catch {
    return new Uint8Array(0);
  }
}
