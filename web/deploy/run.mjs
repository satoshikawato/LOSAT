// The programs that build.mjs and deploy.mjs start.

import { spawnSync } from 'node:child_process';

/** Runs a program to its end, its output in the log, and throws unless it succeeds. Returns what it wrote to stdout if `options.stdio` pipes that. */
export function run(program, args, options = {}) {
  const line = [program, ...args].join(' ');
  console.log(`$ ${line}`);
  const { error, status, signal, stdout } = spawnSync(program, args, { encoding: 'utf8', stdio: ['ignore', 'inherit', 'inherit'], ...options });
  if (error) throw error;
  if (status !== 0) throw new Error(`failed (${signal ?? `exit status ${status}`}): ${line}`);
  return stdout;
}
