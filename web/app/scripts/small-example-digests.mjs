// Writes src/domain/small-example-digests.ts: what NCBI BLAST+ writes with -outfmt 0, 6 and 7 for the small example of each
// mode (domain/small-examples.ts), as the SHA-256 of each output and the number of lines of outfmt 6. The command is the one
// of the application's run (`smallExampleSearches`), with no option set. The small-example tests and the self-test
// (application/self-test-run.ts) read the table. Run again when a small example changes:
// node scripts/small-example-digests.mjs <the bin directory of NCBI BLAST+ 2.17.0>
import { execFileSync } from 'node:child_process';
import { createHash } from 'node:crypto';
import { mkdtempSync, rmSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join, resolve } from 'node:path';
import { runnerImport } from 'vite';

const [bin] = process.argv.slice(2);
if (bin === undefined) throw new Error('usage: node scripts/small-example-digests.mjs <NCBI BLAST+ bin directory>');
const ROOT = resolve(import.meta.dirname, '..');
const OUT = join(ROOT, 'src/domain/small-example-digests.ts');
const VERSION = '2.17.0+';

const { smallExampleSearches } = (
  await runnerImport(join(ROOT, 'src/domain/small-examples.ts'), { configFile: false, root: ROOT, logLevel: 'error' })
).module;

const rows = [];
const folder = mkdtempSync(join(tmpdir(), 'small-examples-'));
try {
  for (const { program: mode, argv, query, subject } of smallExampleSearches()) {
    const program = join(resolve(bin), mode);
    const version = execFileSync(program, ['-version'], { encoding: 'utf8' }).split('\n')[0];
    if (version !== `${mode}: ${VERSION}`) throw new Error(`${program} is "${version}", not ${VERSION}`);
    for (const file of [query, subject]) writeFileSync(join(folder, file.name), file.text);
    const output = (format) => execFileSync(program, [...argv.slice(1), '-outfmt', String(format)], { cwd: folder });
    const lines = output(6).toString('latin1').split('\n').length - 1;
    const digests = [0, 6, 7].map((format) => `${format}: '${createHash('sha256').update(output(format)).digest('hex')}'`);
    rows.push(`  ${mode}: {\n    lines: ${lines},\n    sha256: {\n${digests.map((digest) => `      ${digest},\n`).join('')}    },\n  },`);
    console.log(`${argv.join(' ')}: ${lines} lines\n  ${digests.join('\n  ')}`);
  }
} finally {
  rmSync(folder, { recursive: true });
}

writeFileSync(
  OUT,
  `// Written by scripts/small-example-digests.mjs from the output of NCBI BLAST+ ${VERSION.replace('+', '')}. Do not edit: a difference between
// LOSAT and this table is a difference between LOSAT and NCBI BLAST+. In outfmt 0 and 7, LOSAT writes its own version in the
// line that names the program (LOSAT/core/src/wording.rs), where these outputs have NCBI's.
import type { OutputFormat, ProgramId } from 'losat/domain';

/** The release of NCBI BLAST+ that made the outputs (\`NCBI BLAST+ 2.17.0\`); their first lines write it with a \`+\` after it. */
export const NCBI_BLAST_VERSION = '${VERSION.replace('+', '')}';

/** The outputs of NCBI BLAST+ for the small example of each mode with no option set: their SHA-256, and the lines of outfmt 6. */
export const SMALL_EXAMPLE_DIGESTS = {
${rows.join('\n')}
} as const satisfies Record<ProgramId, { readonly lines: number; readonly sha256: Readonly<Record<OutputFormat, string>> }>;
`,
);
