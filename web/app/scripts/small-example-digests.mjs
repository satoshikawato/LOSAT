// Writes tests/e2e/support/small-example-digests.ts: what NCBI BLAST+ writes with -outfmt 6 for the small example of each
// mode (domain/examples.ts, domain/small-examples.ts), as its number of lines and its SHA-256. The command is the one that the
// application shows, with no option set: <mode> -query <the example's query> -subject <the name of its subject set>. Run
// again when a small example changes: node scripts/small-example-digests.mjs <the bin directory of NCBI BLAST+ 2.17.0>
import { execFileSync } from 'node:child_process';
import { createHash } from 'node:crypto';
import { mkdtempSync, rmSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join, resolve } from 'node:path';
import { runnerImport } from 'vite';

const [bin] = process.argv.slice(2);
if (bin === undefined) throw new Error('usage: node scripts/small-example-digests.mjs <NCBI BLAST+ bin directory>');
const ROOT = resolve(import.meta.dirname, '..');
const OUT = join(ROOT, 'tests/e2e/support/small-example-digests.ts');
const VERSION = '2.17.0+';

const load = async (path) => (await runnerImport(join(ROOT, path), { configFile: false, root: ROOT, logLevel: 'error' })).module;
const { EXAMPLE_SETS, exampleQuery } = await load('src/domain/examples.ts');
const { SMALL_EXAMPLES } = await load('src/domain/small-examples.ts');

const rows = [];
const folder = mkdtempSync(join(tmpdir(), 'small-examples-'));
try {
  for (const set of EXAMPLE_SETS.filter((candidate) => candidate.kind === 'bundled')) {
    writeFileSync(join(folder, set.fileName), SMALL_EXAMPLES[set.id]);
    for (const mode of set.programs) {
      const program = join(resolve(bin), mode);
      const version = execFileSync(program, ['-version'], { encoding: 'utf8' }).split('\n')[0];
      if (version !== `${mode}: ${VERSION}`) throw new Error(`${program} is "${version}", not ${VERSION}`);
      writeFileSync(join(folder, 'query.fa'), exampleQuery(set, mode));
      const output = execFileSync(program, ['-query', 'query.fa', '-subject', set.fileName, '-outfmt', '6'], { cwd: folder });
      const lines = output.toString('latin1').split('\n').length - 1;
      const sha256 = createHash('sha256').update(output).digest('hex');
      rows.push(`  ${mode}: { lines: ${lines}, sha256: '${sha256}' },`);
      console.log(`${mode} ${set.fileName}: ${lines} lines, ${sha256}`);
    }
  }
} finally {
  rmSync(folder, { recursive: true });
}

writeFileSync(
  OUT,
  `// Written by scripts/small-example-digests.mjs from the output of NCBI BLAST+ 2.17.0. Do not edit: a difference between
// LOSAT and this table is a difference between LOSAT and NCBI BLAST+.
import type { ProgramId } from 'losat/domain';

/** The -outfmt 6 output of NCBI BLAST+ 2.17.0 for the small example of each mode, with no option set. */
export const SMALL_EXAMPLE_DIGESTS = {
${rows.join('\n')}
} as const satisfies Record<ProgramId, { readonly lines: number; readonly sha256: string }>;
`,
);
