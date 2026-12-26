//! Measurement client, outside the implementation. All modes take the same records.
// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:195-295
use losat::api::{
    read_input_records, run, run_batches, run_collect, run_collect_written, validate, HspRecord,
    Program, QueryRounds, QueryStats,
};
use std::{
    env,
    fs::{self, File},
    io::{self, BufWriter, Write},
};

type Stream = BufWriter<File>;

fn side(name: &str, kind: &str) -> io::Result<Stream> {
    File::create(format!("{name}.{kind}")).map(BufWriter::new)
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:257-288
// run_batches has no report bytes. Compare the same ordered binary consumer of
// HSPs and stats with run_collect. Full records and notifications only in checks.
fn consume(
    out: &mut Stream,
    mut detail: Option<&mut Stream>,
    first: usize,
    next_hit: &mut usize,
    stats: &[Option<QueryStats>],
    rounds: &[QueryRounds],
    hits: &[HspRecord],
) -> io::Result<()> {
    assert_eq!(stats.len(), rounds.len());
    let mut pos = 0;
    for (i, stat) in stats.iter().enumerate() {
        let q = first + i;
        out.write_all(b"Q")?;
        out.write_all(&q.to_le_bytes())?;
        if let Some(s) = stat {
            out.write_all(b"+")?;
            out.write_all(&s.eff_space.to_le_bytes())?;
            out.write_all(&s.hsp_len.to_le_bytes())?;
            out.write_all(&s.lambda.to_le_bytes())?;
            out.write_all(&s.kappa.to_le_bytes())?;
            out.write_all(&s.entropy.to_le_bytes())?;
        } else {
            out.write_all(b"-")?;
        }
        if let Some(w) = detail.as_deref_mut() {
            writeln!(w, "Q {q} {stat:?} {:?}", rounds[i])?;
        }
        while let Some(h) = hits.get(pos).filter(|h| h.q_idx == q) {
            assert_eq!(h.index, *next_hit);
            out.write_all(b"H")?;
            for x in [h.index, h.q_idx, h.s_idx, h.rank, h.q_start, h.q_end, h.s_start, h.s_end] {
                out.write_all(&x.to_le_bytes())?;
            }
            out.write_all(&h.raw_score.to_le_bytes())?;
            out.write_all(&h.bit_score.to_le_bytes())?;
            out.write_all(&h.e_value.to_le_bytes())?;
            if let Some(w) = detail.as_deref_mut() {
                writeln!(w, "H {h:?} {:?} {:?}", h.query_range(), h.subject_range())?;
            }
            *next_hit += 1;
            pos += 1;
        }
    }
    assert_eq!(pos, hits.len());
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:195-295
fn main() -> anyhow::Result<()> {
    let a: Vec<String> = env::args().collect();
    let mode = a[1].as_str();
    let checking = a.get(6).is_some_and(|x| x == "check");
    let task = env::var("SPLIT_TASK").unwrap_or_else(|_| "blastp".to_string());
    let mut opts = vec!["-num_threads", a[5].as_str()];
    if task != "blastp" {
        opts.extend(["-task", task.as_str()]);
    }
    if env::var_os("SPLIT_PARSE").is_some() {
        opts.push("-parse_deflines");
    }
    let search = validate(Program::Blastp, &opts)?;
    let records = read_input_records(&search, &fs::read(&a[2])?, b"")?;
    let input = records.database(&a[3]);
    let name = &a[4];
    let mut writer = BufWriter::new(File::create(name)?);
    let mut err = io::stderr();
    let mut next_hit = 0;
    let mut detail = (checking && mode != "run")
        .then(|| side(name, "records"))
        .transpose()?;
    match mode {
        "run" => {
            let result = run(&search, input, &mut [("6", &mut writer)], &mut err);
            writer.flush()?;
            result?;
        }
        "collect" | "typed" => {
            let result = if checking {
                match run_collect_written(&search, input, &["6"]) {
                    Ok(r) => r,
                    Err(f) => {
                        if let Some(report) = f.reports.first() {
                            writer.write_all(&report.bytes)?;
                        }
                        writer.flush()?;
                        err.write_all(&f.diagnostics)?;
                        return Err(f.error.into());
                    }
                }
            } else {
                run_collect(&search, input, &["6"])?
            };
            err.write_all(&result.diagnostics)?;
            let report = &result.reports[0];
            if mode == "collect" {
                writer.write_all(&report.bytes)?;
            }
            if checking {
                let mut meta = side(name, "meta")?;
                writeln!(meta, "{:?} {:?}", report.spans, report.subject_headings)?;
                meta.flush()?;
                assert_eq!(report.spans.len(), result.hsps.len());
                for span in report.spans.iter().flatten() {
                    assert!(span.start < span.end && span.end <= report.bytes.len());
                }
            }
            if checking || mode == "typed" {
                let mut shadow = (mode == "collect").then(|| side(name, "binary")).transpose()?;
                consume(
                    shadow.as_mut().unwrap_or(&mut writer),
                    detail.as_mut(),
                    0,
                    &mut next_hit,
                    &result.query_stats,
                    &result.rounds,
                    &result.hsps,
                )?;
                if let Some(mut w) = shadow {
                    w.flush()?;
                }
            }
        }
        "batches" => {
            let mut ranges = checking.then(|| side(name, "meta")).transpose()?;
            let mut batches = run_batches(&search, input)?;
            let mut first = 0;
            while let Some(step) = batches.next() {
                let b = match step {
                    Ok(b) => b,
                    Err(e) => {
                        writer.flush()?;
                        err.write_all(batches.failed_diagnostics())?;
                        return Err(e.into());
                    }
                };
                err.write_all(&b.diagnostics)?;
                assert_eq!(b.query_indices.start, first);
                assert_eq!(b.query_indices.len(), b.query_stats.len());
                if let Some(w) = ranges.as_mut() {
                    writeln!(w, "{:?} {} {:?}", b.query_indices, b.hsps.len(), b.diagnostics)?;
                }
                consume(
                    &mut writer,
                    detail.as_mut(),
                    first,
                    &mut next_hit,
                    &b.query_stats,
                    &b.rounds,
                    &b.hsps,
                )?;
                first = b.query_indices.end;
            }
            assert_eq!(first, batches.query_count());
            if let Some(w) = ranges.as_mut() {
                w.flush()?;
            }
        }
        _ => anyhow::bail!("expected run, collect, typed or batches"),
    }
    if let Some(w) = detail.as_mut() {
        w.flush()?;
    }
    writer.flush()?;
    Ok(())
}
