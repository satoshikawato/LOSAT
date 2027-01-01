// The two engine modules of a build (docs/web/abi_v2.md §2), each served as a file compressed with gzip
// (build/reactors.ts, engineFile): web/app/build/reactors.ts writes them into LOSAT Web's build and
// provides this description as `virtual:losat-engine`; this package's build carries them and provides
// it as `ENGINE_ASSETS` of `losat/reactors` (build/build.ts).

export interface ReactorAsset {
  /** Same-origin URL of the module's gzip file (`.wasm.gzip`), which loadReactor decompresses. */
  readonly url: string;
  /** Lower-case hex SHA-256 of the module (the decompressed bytes); checked before the module is compiled. */
  readonly sha256: string;
  /** Size of the module in bytes (decompressed), not of the file. */
  readonly size: number;
  /** SHA-256 of the artifact that web/adapter/tools/build_reactors.py built. */
  readonly artifactSha256: string;
  /** How the served module differs from the artifact: the threaded module's shared-memory guard, the function names left out. */
  readonly transform?: string;
}

export interface EngineAssets {
  /** losat-web-serial.wasm (wasm32-wasip1). */
  readonly serial: ReactorAsset;
  /** losat-web-threads.wasm (wasm32-wasip1-threads). */
  readonly threads: ReactorAsset;
}

/**
 * A short name of a module for records and messages: the artifact's file name and digest
 * prefix, and whether the served module is guarded (the names left out change nothing that runs).
 */
export function engineBuildName(kind: 'serial' | 'threads', asset: ReactorAsset): string {
  const guarded = asset.transform?.startsWith('shared-memory guard') === true ? ' (shared-memory guard)' : '';
  return `losat-web-${kind}.wasm sha256:${asset.artifactSha256.slice(0, 16)}${guarded}`;
}
