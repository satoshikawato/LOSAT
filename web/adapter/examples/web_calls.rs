//! The `run_local` calls that LOSAT Web makes for an argv: for each line of standard input,
//! `key<TAB>program<TAB>word<TAB>word...` (the argv after `losat`, one word per field), one JSON
//! line on standard output, `{"key": ..., "calls": [[{"outfmt": ..., "number": ..., "stream": ...,
//! "fails": "call"|"alone", "handler": ...}, ...], ...]}`: the argv's outputs (`run::outputs`) in
//! the calls of the run (`run::search_groups`), each call's formats in its order, a format failing
//! the call where it is the argv's own (`Output::requested`, `FormatRefusal::FailsCall`) and alone
//! otherwise (`FormatRefusal::FailsAlone`), as `run::search` gives them; `handler`, where it is
//! not empty, the formatting handler's warnings that the run adds to stream 3 for a format after
//! the first of its call (`run::handler_warnings`, which the search does not write: `search_all`).
//! An argv that the adapter does not parse gives `{"key": ..., "error": ...}`.
//!
//! A test-only tool (line RG-XT item X7-2h): `LOSAT/tests/multi_format_diff.py` runs each call with
//! the library's entries (`LOSAT/examples/library_command_line.rs`, `-outfmt_alone`) and compares
//! each format, its report and what the run posts for it, with its run alone.
//!
//! ```text
//! printf 'k1\tblastp\t-query\tq.faa\t-subject\ts.faa\t-outfmt\t6\n' |
//!     cargo run --example web_calls
//! ```

use std::io::{BufRead, Write};

use losat_web_adapter::json;
use losat_web_adapter::run::{handler_warnings, outputs, parse_run, search_groups};

fn main() {
    let stdin = std::io::stdin();
    let mut stdout = std::io::stdout().lock();
    for line in stdin.lock().lines() {
        let line = line.expect("standard input");
        if line.is_empty() {
            continue;
        }
        let mut fields = line.split('\t');
        let key = fields.next().unwrap_or("");
        let words: Vec<&str> = fields.collect();
        let mut out = String::from("{\"key\": ");
        json::string(&mut out, key);
        match parse_run(&words) {
            Ok((program, command, requested)) => {
                out.push_str(", \"calls\": [");
                let groups = search_groups(&outputs(program, &requested), &command);
                for (position, group) in groups.iter().enumerate() {
                    if position > 0 {
                        out.push_str(", ");
                    }
                    out.push('[');
                    for (at, format) in group.iter().enumerate() {
                        if at > 0 {
                            out.push_str(", ");
                        }
                        out.push_str("{\"outfmt\": ");
                        json::string(&mut out, &format.outfmt);
                        out.push_str(&format!(
                            ", \"number\": {}, \"stream\": {}, \"fails\": \"{}\"",
                            format.number,
                            format.stream,
                            if format.requested { "call" } else { "alone" }
                        ));
                        // What the run adds for a format after the first of its call: the
                        // handler's warnings, NCBI's fixed ASCII texts with the program's name.
                        let handler = match at {
                            0 => Vec::new(),
                            _ => handler_warnings(program, &command, format.number),
                        };
                        if !handler.is_empty() {
                            out.push_str(", \"handler\": ");
                            json::string(&mut out, &String::from_utf8_lossy(&handler));
                        }
                        out.push('}');
                    }
                    out.push(']');
                }
                out.push(']');
            }
            Err(error) => {
                out.push_str(", \"error\": ");
                json::string(&mut out, &error);
            }
        }
        out.push_str("}\n");
        stdout.write_all(out.as_bytes()).expect("standard output");
    }
}
