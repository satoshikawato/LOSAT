import { gzipSync } from 'node:zlib';
import { describe, expect, it } from 'vitest';
import type { RunSnapshot } from '../../src/domain/run';
import { PROGRAMS } from '../../src/domain/programs';
import { settingsForm, folderFile, type SettingsForm } from './support/settings-form';

function rng(seed: number) { let s = seed >>> 0; return () => { s = (s + 0x6d2b79f5) >>> 0; let t = s; t = Math.imul(t ^ (t >>> 15), t | 1); t ^= t + Math.imul(t ^ (t >>> 7), t | 61); return ((t ^ (t >>> 14)) >>> 0) / 4294967296; }; }
const dec = (b: Uint8Array) => new TextDecoder().decode(b);
const POOL = [
  '>a\nACGTACGTAC\n', '>a\nACGTACGTAC', '>b\nGGCCGGCCGG\n', '>a\nACGTACGTAC\n>b\nGGCCGGCCGG\n', '>b\nGGCCGGCCGG\n>c x y\nTTTTACGT\n',
  'ACGTACGTAC\n', '>a\r\nACGTACGTAC\r\n>c x y\r\nTTTTACGT\r\n', '# note\n>a\nACGTACGTAC\n', '\n\n>d\nAAAACCCC\n\n\n>a\nACGTACGTAC\n', '>e\n>f\n\n>b\nGGCCGGCCGG', '>a\nACGTACGTAC\n>a\nACGTACGTAC\n>a\nACGTACGTAG\n',
  '>x\nACGT\n>y\n$$$%%%&&&\n>z\nACGT\n', '', '\n', '>c x y\nTTTTACGT\n>a\nACGTACGTAC\n',
];
const PASTES = [...POOL, 'NC_000932.1\nNC_000933.1\n', '  \n', '>a\nACGTACGTAC\n>bad\n$$$%%%&&&\n>tail\nACGT\n', '>uniq1\nACACACAC\n>a\nACGTACGTAC\n', '>uniq2\nACACACAC\n>uniq3\nCCCCCC\n'];
const DBS: Array<() => File[]> = [
  () => [folderFile('mydb/nt.nin'), folderFile('mydb/nr.pin')], () => [folderFile('other/nt.nin', 'xx'), folderFile('other/nr.pin')], () => [folderFile('my db/a.nin'), folderFile('my db/b.nin'), folderFile('my db/p.pin'), folderFile('my db/q.pin')],
];
const LISTS = () => [new File(['9606'], 'taxa.txt'), new File(['9606\n1'], 'taxa.txt'), new File(['1'], 'my list.txt')];
const norm = (argv: readonly string[]) => argv.map((w, i) => ((i === 2 && argv[1] === '-query') || (i === 4 && argv[3] === '-subject') ? '<fa>' : w));
/** whole records of a text by ">" lines, trimmed of line ends; comments before the first dropped */
function recs(text: string): string[] {
  const out: string[] = []; let cur = '';
  for (const line of text.split(/(?<=\n)/)) { if (line.startsWith('>') && cur !== '') { out.push(cur); cur = ''; } cur += line; }
  if (cur !== '') out.push(cur);
  return out.map((r) => r.replace(/[\r\n]+$/, '')).filter((r) => r.trim() !== '' && !r.startsWith('#'));
}

describe('model', () => {
  it.each(Array.from({ length: Number(process.env.SEEDS ?? 60) }, (_, i) => i + Number(process.env.FROM ?? 1)))('seed %i', async (seed) => {
    const r = rng(seed); const pick = <T,>(a: readonly T[]): T => a[Math.floor(r() * a.length)]!;
    const form = settingsForm();
    const log: string[] = []; const runs: RunSnapshot[] = [];
    const originals = new Map<File, string>();
    let title = 0; let edits = 0, asks = 0, partial = 0, saves = 0;
    const fail = (why: string) => { throw new Error(`${why}\n${log.join('\n')}`); };
    const addFile = (role: 'query' | 'subject') => { const text = pick(POOL); const gz = r() < 0.15; const name = pick(['x.fa', 'y.fa', 'z z.fa', 'w.fa', 'v.fa']) + (gz ? '.gz' : ''); const f = new File([gz ? gzipSync(text) : text], name); originals.set(f, text); log.push(`add ${role} ${name} ${JSON.stringify(text)}`); form.draft.addFiles(role, [f]); };
    for (let step = 0; step < 90; step++) {
      const role = pick(['query', 'subject'] as const); const st = form.draft.state.get(); const k = r();
      if (k < 0.1) { const p = pick(PASTES); log.push(`paste ${role} ${JSON.stringify(p)}`); form.draft.setPaste(role, p); }
      else if (k < 0.2) addFile(role);
      else if (k < 0.28) { const s = form.sources(role); if (s.length > 0) { const x = pick(s); log.push(`remove ${role} ${x.name}`); form.draft.removeSource(role, x.key); } }
      else if (k < 0.36) { const s = form.sources(role).filter((x) => (x.base?.records.length ?? 0) > 0); if (s.length > 0) { const x = pick(s); const n = x.base!.records.length; const i = Math.floor(r() * n); const inc = r() < 0.3; log.push(`include ${role} ${x.name} ${i} ${inc}`); form.draft.setIncluded(role, x.key, [i], inc); } }
      else if (k < 0.39) { const m = pick(['combined', 'separate'] as const); log.push(`mode ${role} ${m}`); form.draft.setMode(role, m); }
      else if (k < 0.43) { const p = pick(PROGRAMS).id; log.push(`program ${p}`); form.draft.setProgram(p); }
      else if (k < 0.46) { const q = pick(['fasta', 'pssm', 'msa'] as const); log.push(`qsource ${q}`); form.draft.setQuerySource(q); }
      else if (k < 0.48) { const f = pick([new File(['pssm'], 'p.asn'), new File(['pssm2'], 'p.asn'), new File(['m'], 'm m.aln')]); log.push(`qfile ${f.name} ${f.size}`); form.draft.setQueryFile(f); }
      else if (k < 0.50) { const q = pick(['fasta', 'database'] as const); log.push(`ssource ${q}`); form.draft.setSubjectSource(q); }
      else if (k < 0.54) { log.push('db'); await form.draft.setSubjectDatabaseFiles(pick(DBS)()); }
      else if (k < 0.56) { const flag = pick(['-taxidlist', '-negative_taxidlist', '-seqidlist', '-negative_ipglist']); const f = r() < 0.2 ? undefined : pick(LISTS()); log.push(`list ${flag} ${f?.name} ${f?.size}`); form.draft.setDatabaseFilterFile(flag, f); }
      else if (k < 0.58) { const v = pick(['', '9606', '1,2']); log.push(`taxids ${v}`); form.draft.setDatabaseFilter('-taxids', v); }
      else if (k < 0.60) { const m = pick(['none', 'soft', 'hard'] as const); const a = pick(['', '11']); log.push(`mask ${m} ${a}`); form.draft.setDatabaseMask(m, a); }
      else if (k < 0.62) { log.push('filtering'); if (r() < 0.7) await form.draft.setFilteringDbFiles([folderFile(pick(['rep/rep.nin', 'rep 2/r.nin']))]); else form.draft.setFilteringDbEnabled(r() < 0.5); }
      else if (k < 0.66) { const [f, v] = pick([['-evalue', '1e-5'], ['-evalue', '3'], ['-word_size', '3'], ['-soft_masking', 'true'], ['-soft_masking', 'false'], ['-evalue', ''], ['-max_target_seqs', '7']] as const); log.push(`${f} ${v}`); form.draft.setField(f, v); }
      else if (k < 0.68) { const e = pick(['', "-outfmt '7 qseqid'", '-dbsize=5', "-export_search_strategy 'a \"b\".asn'"]); log.push(`extra ${e}`); form.draft.setExtra(e); }
      else if (k < 0.71) { await form.draft.idle(); const reg = pick([undefined, { start: '2', stop: '5' }, { start: '1', stop: '7' }, { start: '4', stop: '400' }]); log.push(`region ${role} ${JSON.stringify(reg)}`); form.draft.setRegion(role, reg); }
      else if (k < 0.72) { log.push(`idx`); form.draft.setMsaMasterIdx(pick(['', '2'])); }
      else if (k < 0.74) { const t = `t${++title}`; form.draft.setTitle(t); form.draft.setThreads(pick(['auto', 1, 4])); }
      else if (k < 0.87) {
        const res = await form.draft.submit();
        log.push(`run ${res.ok ? 'ok' : res.message}`);
        if (res.ok) {
          for (let i = 0; i < 400 && form.coordinator.state.get().runs.some((v) => !['completed', 'failed', 'canceled', 'cancelled', 'interrupted'].includes(v.status)); i++) await new Promise((d) => setTimeout(d, 2));
          runs.length = 0; for (const v of form.coordinator.state.get().runs) runs.push(v.snapshot as RunSnapshot);
        }
      } else if (k < 0.92) {
        // Save settings and load them again into the same form and a bare one.
        await form.draft.idle();
        const had = form.saved.length; form.files.save();
        if (form.saved.length === had) { log.push(`save refused ${form.files.state.get().message?.text}`); continue; }
        saves++;
        const before = form.draft.settings(); const bytes = form.saved.at(-1)!;
        const left = form.files.state.get().message?.notApplied ?? [];
        const file = new File([bytes.bytes as Uint8Array<ArrayBuffer>], 's.json');
        // the form's options are changed meanwhile
        const queryFileBefore = st.queryFile;
        void queryFileBefore;
        form.draft.setField('-evalue', '77'); form.draft.setExtra('-show_gis');
        await form.files.load(file);
        const after = form.draft.settings(); const msg = form.files.state.get().message!;
        log.push(`save+load [${before.options.join(' ')}] left ${JSON.stringify(left)} -> [${after.options.join(' ')}] ${JSON.stringify(msg.notApplied)}`);
        if (JSON.stringify(after.options) !== JSON.stringify(before.options) || after.program !== before.program || after.threads !== before.threads) fail('ROUND TRIP same form');
        if (msg.notApplied.length > 0) fail('ROUND TRIP names something that it has');
        const bare = settingsForm(); await bare.draft.idle(); await bare.files.load(file);
        const b = bare.draft.settings(); const bm = bare.files.state.get().message!;
        // every flag of before is in b or named
        for (const w of before.options.filter((w, i) => /^-[a-z]/.test(w) && !(i > 0 && ['-dbsize'].includes(before.options[i - 1]!)))) {
          const flag = w; if (!b.options.includes(flag) && !bm.notApplied.some((n) => n.startsWith(flag))) fail(`ROUND TRIP bare lost ${flag}: ${b.options.join(' ')} | ${JSON.stringify(bm.notApplied)}`);
        }
      } else if (runs.length > 0) {
        await form.draft.idle();
        const run = pick(runs);
        const s0 = form.draft.state.get();
        const texts: Array<{ role: string; kind: string; name: string; text: string; excluded: boolean; file: File }> = [];
        for (const ro of ['query', 'subject'] as const) for (const s of s0[ro].sources) texts.push({ role: ro, kind: s.origin, name: s.name, text: s.origin === 'paste' ? await s.file.text() : (originals.get(s.file) ?? await s.file.text()), excluded: s.excludedKeys.size > 0, file: s.file });
        const accs = (['query', 'subject'] as const).filter((ro) => /^NC_/.test(s0[ro].paste));
        let question: string | undefined;
        const stop = form.files.state.subscribe(({ question: q }) => { if (q !== undefined && question === undefined) { question = q.text; const yes = r() < 0.85; if (!yes) question = `NO ${q.text}`; queueMicrotask(() => form.files.answer(yes)); } });
        const ok = await form.files.edit(run); stop(); edits++;
        const msg = form.files.state.get().message;
        log.push(`edit run ${run.number} [${run.argv.join(' ')}] -> ${ok} ${question} ${JSON.stringify(msg)}`);
        if (question !== undefined) asks++;
        if (question?.startsWith('NO ')) { if (ok || form.draft.state.get() !== s0) fail('CANCEL changed the form'); continue; }
        if (!ok) fail('EDIT failed');
        const s1 = form.draft.state.get();
        // I1: nothing is lost without a word
        const nowText = (await Promise.all((['query', 'subject'] as const).flatMap((ro) => s1[ro].sources.map((s) => s.file.text())))).join('\u0001');
        const runTexts = runs.flatMap((v) => [dec(v.query.bytes), dec(v.subject.bytes)]);
        for (const t of texts) {
          const still = s1[t.role as 'query'].sources.some((s) => s.file === t.file);
          if (still) continue;
          for (const rec of recs(t.text)) {
            const there = nowText.includes(rec) || runTexts.some((x) => x.includes(rec));
            if (there) continue;
            const named = question !== undefined && question.includes(t.role) && (t.kind === 'paste' ? /pasted/.test(question) : question.includes(t.name) || /more/.test(question));
            if (!named && !(t.kind === 'file' && t.excluded)) fail(`LOST ${t.role} ${t.kind} ${t.name} ${JSON.stringify(rec)}`);
          }
        }
        for (const ro of accs) if (!/^NC_/.test(s1[ro].paste) && !(question ?? '').includes('accession')) fail('LOST accessions');
        // I2/I3
        if (s1.program !== run.program || s1.title !== (run.title ?? '') || s1.threads !== run.requestedThreads) fail('PROGRAM/TITLE/THREADS');
        const n = form.coordinator.state.get().runs.length;
        const res = await form.draft.submit();
        const fresh = form.coordinator.state.get().runs.slice(n).map((v) => v.snapshot as RunSnapshot);
        if (msg !== undefined) {
          partial++;
          if (res.ok) fail(`PARTIAL but a search starts: ${fresh.map((f) => f.argv.join(' ')).join(' ; ')}`);
        } else {
          if (!res.ok) fail(`NOT READY: ${res.message}`);
          if (fresh.length !== 1) fail(`RUNS ${fresh.length}`);
          const f = fresh[0]!;
          if (JSON.stringify(norm(f.argv)) !== JSON.stringify(norm(run.argv))) fail(`ARGV ${f.argv.join(' ')}`);
          if (run.queryFile === undefined && f.query.sha256 !== run.query.sha256) fail('QUERY BYTES');
          if (run.database === undefined && f.subject.sha256 !== run.subject.sha256) fail('SUBJECT BYTES');
          if (JSON.stringify(f.database) !== JSON.stringify(run.database)) fail('DATABASE');
          if (JSON.stringify(f.filteringDb) !== JSON.stringify(run.filteringDb)) fail('FILTERING');
          if (JSON.stringify(f.queryFile) !== JSON.stringify(run.queryFile)) fail('QFILE');
        }
        for (let i = 0; i < 400 && form.coordinator.state.get().runs.some((v) => !['completed', 'failed', 'canceled', 'cancelled', 'interrupted'].includes(v.status)); i++) await new Promise((d) => setTimeout(d, 2));
        runs.length = 0; for (const v of form.coordinator.state.get().runs) runs.push(v.snapshot as RunSnapshot);
      }
    }
    console.log(`SEED ${seed} runs ${runs.length} edits ${edits} asks ${asks} partial ${partial} saves ${saves}`);
    expect(true).toBe(true);
  }, 60000);
});
