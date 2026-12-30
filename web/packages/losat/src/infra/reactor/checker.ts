// The check of an input (ports/input-check.ts), on the thread that calls it: that of a check's worker in LOSAT Web
// (check-worker.ts, worker-checker.ts). It is `register` of the program on
// the serial reactor (docs/web/abi_v2.md §4). The engine's refusal (an
// export that returned -1) is the verdict with the engine's message; an input that does not
// fit in the instance's memory, a stopped instance, or an answer of the engine that does not fit
// the ABI (EngineAnswerError, which is no EngineCallError) is a failure of the check itself.
//
// The handle of a check is released at its end, so one instance can serve one check after another: a check's worker does so
// (check-worker.ts). The linear memory, which holds about as much as the input, cannot shrink: a worker in which it has grown
// ends once no check waits (worker-checker.ts).
import type { FastaReader } from '../../domain/dataset.js';
import { isInstanceOf } from '../../domain/failure.js';
import type { InputCheck, InputChecker, InputSource } from '../../ports/input-check.js';
import { EngineAllocationError, EngineCallError, ROLE_QUERY, ROLE_SUBJECT, type ReactorAbi } from './abi.js';
import { openInstance } from './instance.js';

export class ReactorInputChecker implements InputChecker {
  /** `instantiate` gives the instance of the serial module for a check: a new one, or the one of the checks before it. */
  constructor(private readonly instantiate: () => Promise<ReactorAbi>) {}

  async check(reader: FastaReader, input: Uint8Array | InputSource): Promise<InputCheck> {
    // An instance that cannot be opened is LOSAT's failure, not the input's.
    const abi = await openInstance(this.instantiate);
    let registered;
    try {
      registered = abi.register(
        reader.program,
        reader.role === 'query' ? ROLE_QUERY : ROLE_SUBJECT,
        reader.dataLoaders,
        reader.parseDeflines,
        input,
      );
    } catch (error) {
      // An allocation failure is a failure of the check itself, not a refusal of the input: it propagates, as does every error
      // that is no EngineCallError (an EngineAnswerError among them).
      if (isInstanceOf(error, EngineAllocationError)) throw error;
      if (isInstanceOf(error, EngineCallError)) return { ok: false, message: error.message };
      throw error;
    }
    abi.release(registered.handle);
    const { readerError } = registered;
    return { ok: true, records: registered.records, ...(readerError === undefined ? {} : { readerError }) };
  }
}
