// The npm package `losat`: the host of LOSAT's two Wasm reactors (docs/web/abi_v2.md) for browsers.
// LOSAT Web (web/app) runs the engine through these modules. The layers follow web/AGENTS.md
// rule 5: `domain` depends on nothing, `ports` on the domain, `infra` implements the ports.
export * from './domain/index.js';
export * from './ports/index.js';
export { blockMark } from './infra/block-mark.js';
export { sha256Hex } from './infra/digest.js';
export {
  ABI_VERSION,
  discardedStream,
  discardSignal,
  DISCARD_STREAM,
  EngineAllocationError,
  EngineAnswerError,
  EngineCallError,
  EngineStoppedError,
  FILE_REGISTRY,
  FILE_SEARCH_STRATEGY,
  FILE_CHUNK_BYTES,
  FILE_WINDOW_MASKER_COUNTS,
  isOutOfMemory,
  loadFile,
  MESSAGES_STREAM,
  messagesSignal,
  PLACE_NOWHERE,
  PLACE_RUN,
  ReactorAbi,
  TOOL_FILES_STREAM,
  ROLE_QUERY,
  ROLE_SUBJECT,
  RUN_FILES_STREAM,
  type AbiExports,
  type BegunInflation,
  type ChunkBuffer,
  type CountsFileInfo,
  type DiscardSignal,
  type FileInfo,
  type FileLoader,
  type RegistryFileInfo,
  type RegisteredInput,
  type StrategyFileInfo,
  type StreamSink,
  type ToolSink,
} from './infra/reactor/abi.js';
export { inspectReactor, type MemoryLimits, type ReactorArtifact, type ReactorKind } from './infra/reactor/artifact.js';
export { engineBuildName, type EngineAssets, type ReactorAsset } from './infra/reactor/assets.js';
export { ReactorInputChecker } from './infra/reactor/checker.js';
export { reactorControl, toProgramDescription, type EngineControl, type ToolControl } from './infra/reactor/control.js';
export { ReactorInflater } from './infra/reactor/inflater.js';
export type { LoadOptions } from './infra/reactor/download.js';
export { compileReactor, instantiateSerial, loadReactor, reopening, type CompiledReactor, type ReactorInstance } from './infra/reactor/instance.js';
export { ReactorLetterReader } from './infra/reactor/letters.js';
export { BLOB_WINDOW_BYTES, BlobRanges, BlobSource, fileReaderSync, type BlobRange, type BlobRead, type BlobReader, type RangeColumns, type RangeReader } from './infra/reactor/input-source.js';
export { RunDirectory, TABLE_BYTES } from './infra/reactor/run-directory.js';
export { ReactorScanner } from './infra/reactor/scanner.js';
export { MAX_CHECKS, WorkerInputChecker, type SourceCheck, type SourceChecker } from './infra/reactor/worker-checker.js';
export { ENGINE_ENDED, ENGINE_NOT_STARTED, WasmEngine, type RuntimeEnd, type WasmEngineOptions } from './infra/engine-worker/gateway.js';
export { pieceRanges } from './infra/engine-worker/input-pieces.js';
export { AUTO_MANY_THREADS_FROM_BYTES, chooseThreads, DEFAULT_RENEWAL, type RenewalLimits } from './infra/engine-worker/policy.js';
export { RunOutputReceiver, type RunOutputResult } from './infra/run-output/receiver.js';
export { RunOutputWriter } from './infra/run-output/writer.js';
export { holdLife, watchLife, webLocks, type LifeLocks } from './infra/worker-life.js';
export { limitStart } from './infra/worker-start.js';
