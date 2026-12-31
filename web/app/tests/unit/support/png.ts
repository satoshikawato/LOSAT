import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';

/** The width and the height of a PNG in public/: IHDR's follow the signature (8 bytes) and the chunk's length and type. */
export function pngSize(name: string): [number, number] {
  const png = readFileSync(resolve(import.meta.dirname, '../../../public', name));
  return [png.readUInt32BE(16), png.readUInt32BE(20)];
}
