// The hash worker: the SHA-256 of what the Data worker writes or reads, taken beside that work (hashing.ts, hash-service.ts).
// The Data worker starts one for a writing of WindowMasker counts and ends it with the writing, and keeps one for the blocks of
// the chosen files from the first of them on.
import { HASH_METHODS, hashService } from './hash-service';
import { serveRpc, type RpcEndpoint } from './rpc';

serveRpc(self as unknown as RpcEndpoint, hashService(), HASH_METHODS);
