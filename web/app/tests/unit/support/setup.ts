// What a unit test finds in Node as the application finds it in a browser.
import { BlobReaderSync } from './blob-reader';

Object.assign(globalThis, { FileReaderSync: BlobReaderSync });
