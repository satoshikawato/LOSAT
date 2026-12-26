#!/usr/bin/env python3
"""Run once only in diagnostic worktrees, on base and variant. No Cargo feature required."""
import sys
from pathlib import Path
root=Path(sys.argv[1])/"LOSAT/src/algorithm/blastp"
def before(text,anchor,s):
    assert text.count(anchor)==1,(anchor,text.count(anchor))
    return text.replace(anchor,s+anchor)
p=root/"blast_engine.rs"
b=p.read_text()
b=before(b,"    redo_run::run_redo(\n",'''    // Test instrumentation only. Serial order of the retained candidate lists.
    let k26_order = std::env::var_os("K26_HSP_TRACE").is_some();
    if k26_order {
        for (q, list) in preliminary_hit_lists.iter().enumerate() {
            if let Some(list) = list.as_ref() {
                for (r, pair) in list.hsplist_array.iter().take(list.hsplist_count).enumerate() {
                    for (i, h) in pair.hsps.iter().enumerate() {
                        crate::report::ostream::diag_line!(
                            "[K26] candidate q={q} r={r} s={} i={i} q={}..{} s={}..{} raw={} e={:016x}",
                            pair.oid,h.q_start,h.q_end,h.s_start,h.s_end,h.raw_score,h.e_value.to_bits()
                        );
                    }
                }
            }
        }
        for (q, list) in x_compact_hit_lists.iter().enumerate() {
            if let Some(list) = list.as_ref() {
                for (r, pair) in list.hsplist_array.iter().take(list.hsplist_count).enumerate() {
                    for (i, item) in pair.hsps.iter().enumerate() {
                        let h = &item.hsp;
                        crate::report::ostream::diag_line!(
                            "[K26] candidate q={q} r={r} s={} i={i} q={}..{} s={}..{} raw={} e={:016x}",
                            pair.oid,h.query_start+1,h.query_end,h.subject_start+1,h.subject_end,h.raw_score,item.e_value.to_bits()
                        );
                    }
                }
            }
        }
    }
''')
b=before(b,"    // NCBI's Seq-aligns of the hit lists (`LocalBlastResults2SeqAlign` below):",'''    // Test instrumentation only. Serial rank after traceback, before report formatting.
    if k26_order {
        for (q, list) in hit_lists.iter().enumerate() {
            if let Some(list) = list.as_ref() {
                for (r, pair) in list.hsplist_array.iter().take(list.hsplist_count).enumerate() {
                    for (i, h) in pair.hsps.iter().enumerate() {
                        crate::report::ostream::diag_line!(
                            "[K26] rank q={q} r={r} s={} i={i} q={}..{} s={}..{} raw={} e={:016x} bits={:016x} gap={:?}",
                            pair.oid,h.q_start,h.q_end,h.s_start,h.s_end,h.raw_score,h.e_value.to_bits(),h.bit_score.to_bits(),h.gap_info.as_deref()
                        );
                    }
                }
            }
        }
    }
''')
k=root/"kappa.rs"
v=k.read_text()
v=before(v,"    if hsp_list.hsps.len() > 1 {\n",'''    // Test instrumentation only. Cross-worker completion order is immaterial.
    static K26_DRAW: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    if *K26_DRAW.get_or_init(|| std::env::var_os("K26_HSP_TRACE").is_some()) {
        let q = preliminary_hits[0].q_idx;
        let s = preliminary_hits[0].s_idx;
        for (i, h) in preliminary_hits.iter().enumerate() {
            crate::report::ostream::diag_line!(
                "[K26] pair q={q} s={s} i={i} q={}..{} s={}..{} seed={}..{} raw={}",
                h.query_start+1,h.query_end,h.subject_start+1,h.subject_end,h.gapped_query_start,h.gapped_subject_start,h.raw_score
            );
        }
        for (i, h) in hsp_list.hsps.iter().enumerate() {
            crate::report::ostream::diag_line!(
                "[K26] distinct q={q} s={s} i={i} q={}..{} s={}..{} raw={} gap={:?}",
                h.q_start,h.q_end,h.s_start,h.s_end,h.raw_score,h.gap_info.as_deref()
            );
        }
    }
''')
assert "let k26_order" in b and b.count("let k26_order")==1
p.write_text(b)
k.write_text(v)
