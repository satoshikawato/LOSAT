// The hash worker: the SHA-256 of one file of WindowMasker counts beside the Data worker's writing of it (hashing.ts,
// hash-service.ts). The Data worker starts it for a writing and ends it with the writing.
import { HASH_METHODS, hashService } from './hash-service';
import { serveRpc, type RpcEndpoint } from './rpc';

serveRpc(self as unknown as RpcEndpoint, hashService(), HASH_METHODS);
