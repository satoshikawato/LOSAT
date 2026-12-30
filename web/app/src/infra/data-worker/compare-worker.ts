// A compare worker: the readings that tell whether the user's files changed (comparing.ts, compare-service.ts), beside the Data
// worker, whose thread writes the outputs of the runs meanwhile.
import { COMPARE_METHODS, compareService } from './compare-service';
import { serveRpc, type RpcEndpoint } from './rpc';

serveRpc(self as unknown as RpcEndpoint, compareService, COMPARE_METHODS);
