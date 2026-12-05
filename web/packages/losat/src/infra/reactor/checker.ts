// The input check of the Data worker (ports/input-check.ts): `register` of the program on
// the serial reactor, then `release` (docs/web/abi_v2.md §4). The engine's refusal (an
// export that returned -1) is the verdict with the engine's message; an input that does not
// fit in the instance's memory, or a stopped instance, is a failure of the check itself.
import type { FastaReader } from '../../domain/dataset.js';
import { isInstanceOf } from '../../domain/failure.js';
import type { InputCheck, InputChecker } from '../../ports/input-check.js';
import { EngineAllocationError, EngineCallError, ROLE_QUERY, ROLE_SUBJECT, type ReactorAbi } from './abi.js';

export class ReactorInputChecker implements InputChecker {
  constructor(private readonly reactor: () => Promise<ReactorAbi>) {}

  async check(reader: FastaReader, bytes: Uint8Array): Promise<InputCheck> {
    const abi = await this.reactor();
    let registered;
    try {
      registered = abi.register(
        reader.program,
        reader.role === 'query' ? ROLE_QUERY : ROLE_SUBJECT,
        reader.dataLoaders,
        reader.parseDeflines,
        bytes,
      );
    } catch (error) {
      // An allocation failure is a failure of the check itself, not a refusal of the input: it propagates.
      if (isInstanceOf(error, EngineAllocationError)) throw error;
      if (isInstanceOf(error, EngineCallError)) return { ok: false, message: error.message };
      throw error;
    }
    abi.release(registered.handle);
    const { readerError } = registered;
    return { ok: true, records: registered.records, ...(readerError === undefined ? {} : { readerError }) };
  }
}
