//! Frozen official NCBI BLAST+ 2.17.0 comparison tests for
//! `losat makeblastdb -input_type asn1_txt` and `-input_type asn1_bin`.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use super::*;
use crate::utils::test_dir::TempDir;
use crate::writedb::tests::parse_makedb_words;

const FIXED_TIME: LocalTime = LocalTime {
    year: 2026,
    month: 11,
    day: 25,
    hour: 7,
    minute: 0,
    second: 0,
    unix_seconds: 1_795_503_600,
};

fn asn1_fixture_paths() -> (PathBuf, PathBuf, String, String) {
    let fix_a = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/asn1");
    let fix_m = fix_a.join("makeblastdb/in");
    let fix_a_str = fix_a.to_string_lossy().into_owned();
    let fix_m_str = fix_m.to_string_lossy().into_owned();
    (fix_a, fix_m, fix_a_str, fix_m_str)
}

fn dir_string(dir: &TempDir) -> String {
    dir.to_string_lossy().into_owned()
}

fn assert_refusal(label: &str, rc: i32, stderr: &[u8], expected_substr: &str) {
    let err_text = String::from_utf8_lossy(stderr);
    assert_eq!(rc, 1, "{label}: expected rc 1, err={err_text}");
    assert!(
        err_text.starts_with("losat makeblastdb:"),
        "{label}: {err_text}"
    );
    assert!(err_text.contains(expected_substr), "{label}: {err_text}");
}

fn sha256_hex(data: &[u8]) -> String {
    const K: [u32; 64] = [
        0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4,
        0xab1c5ed5, 0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe,
        0x9bdc06a7, 0xc19bf174, 0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f,
        0x4a7484aa, 0x5cb0a9dc, 0x76f988da, 0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7,
        0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967, 0x27b70a85, 0x2e1b2138, 0x4d2c6dfc,
        0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85, 0xa2bfe8a1, 0xa81a664b,
        0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070, 0x19a4c116,
        0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
        0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7,
        0xc67178f2,
    ];
    let mut h: [u32; 8] = [
        0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab,
        0x5be0cd19,
    ];
    let bit_len = (data.len() as u64).wrapping_mul(8);
    let mut msg = data.to_vec();
    msg.push(0x80);
    while msg.len() % 64 != 56 {
        msg.push(0);
    }
    msg.extend_from_slice(&bit_len.to_be_bytes());
    for chunk in msg.chunks_exact(64) {
        let mut w = [0u32; 64];
        for i in 0..16 {
            w[i] = u32::from_be_bytes(chunk[i * 4..i * 4 + 4].try_into().unwrap());
        }
        for i in 16..64 {
            let s0 = w[i - 15].rotate_right(7) ^ w[i - 15].rotate_right(18) ^ (w[i - 15] >> 3);
            let s1 = w[i - 2].rotate_right(17) ^ w[i - 2].rotate_right(19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16]
                .wrapping_add(s0)
                .wrapping_add(w[i - 7])
                .wrapping_add(s1);
        }
        let [mut a, mut b, mut c, mut d, mut e, mut f, mut g, mut hh] = h;
        for i in 0..64 {
            let s1 = e.rotate_right(6) ^ e.rotate_right(11) ^ e.rotate_right(25);
            let ch = (e & f) ^ ((!e) & g);
            let t1 = hh
                .wrapping_add(s1)
                .wrapping_add(ch)
                .wrapping_add(K[i])
                .wrapping_add(w[i]);
            let s0 = a.rotate_right(2) ^ a.rotate_right(13) ^ a.rotate_right(22);
            let maj = (a & b) ^ (a & c) ^ (b & c);
            let t2 = s0.wrapping_add(maj);
            hh = g;
            g = f;
            f = e;
            e = d.wrapping_add(t1);
            d = c;
            c = b;
            b = a;
            a = t1.wrapping_add(t2);
        }
        for (dst, add) in h.iter_mut().zip([a, b, c, d, e, f, g, hh]) {
            *dst = dst.wrapping_add(add);
        }
    }
    let mut out = String::with_capacity(64);
    for word in h {
        use std::fmt::Write;
        let _ = write!(out, "{word:08x}");
    }
    out
}

fn decode_hex(hex: &str) -> Vec<u8> {
    assert_eq!(hex.len() % 2, 0);
    (0..hex.len())
        .step_by(2)
        .map(|i| u8::from_str_radix(&hex[i..i + 2], 16).unwrap())
        .collect()
}

fn norm_index(b: &[u8]) -> Vec<u8> {
    if b.len() < 20 {
        return b.to_vec();
    }
    let ver = u32::from_be_bytes(b[0..4].try_into().unwrap());
    let mut off = 8 + if ver == 5 { 4 } else { 0 };
    if off + 4 > b.len() {
        return b.to_vec();
    }
    let tlen = u32::from_be_bytes(b[off..off + 4].try_into().unwrap()) as usize;
    off += 4 + tlen;
    if ver == 5 {
        if off + 4 > b.len() {
            return b.to_vec();
        }
        let lmdb_len = u32::from_be_bytes(b[off..off + 4].try_into().unwrap()) as usize;
        off += 4 + lmdb_len;
    }
    if off + 4 > b.len() {
        return b.to_vec();
    }
    let dlen = u32::from_be_bytes(b[off..off + 4].try_into().unwrap()) as usize;
    if off + 4 + dlen > b.len() {
        return b.to_vec();
    }
    let mut out = Vec::with_capacity(b.len() - dlen + 6);
    out.extend_from_slice(&b[..off]);
    out.extend_from_slice(b"<DATE>");
    out.extend_from_slice(&b[off + 4 + dlen..]);
    out
}

fn norm_col_index(b: &[u8]) -> Vec<u8> {
    if b.len() < 33 {
        return b.to_vec();
    }
    let meta_off = u32::from_be_bytes(b[24..28].try_into().unwrap()) as usize;
    let array_off = u32::from_be_bytes(b[28..32].try_into().unwrap()) as usize;
    let title_len = usize::from(b[32]);
    let title_end = 33 + title_len;
    if title_end > meta_off || meta_off > array_off || array_off > b.len() {
        return b.to_vec();
    }
    let mut meta_end = array_off;
    while meta_end > meta_off && b[meta_end - 1] == 0 {
        meta_end -= 1;
    }
    let mut out = Vec::with_capacity(b.len());
    out.extend_from_slice(&b[..24]);
    out.extend_from_slice(&b[32..title_end]);
    out.extend_from_slice(b"<DATE>");
    out.extend_from_slice(&b[meta_off..meta_end]);
    out.extend_from_slice(b"<PAD>");
    out.extend_from_slice(&b[array_off..]);
    out
}

fn norm_js(b: &[u8]) -> Vec<u8> {
    let needle = b"\"last-updated\": \"";
    let Some(start) = b.windows(needle.len()).position(|w| w == needle) else {
        return b.to_vec();
    };
    let val_start = start + needle.len();
    let Some(rel_end) = b[val_start..].iter().position(|&c| c == b'"') else {
        return b.to_vec();
    };
    let mut out = Vec::with_capacity(b.len() + 6);
    out.extend_from_slice(&b[..val_start]);
    out.extend_from_slice(b"<DATE>");
    out.extend_from_slice(&b[val_start + rel_end..]);
    out
}

fn norm_log(b: &[u8], dir_str: &str, fix_a_str: &str, fix_m_str: &str) -> Vec<u8> {
    let mut s = String::from_utf8_lossy(b).into_owned();
    s = s
        .replace(dir_str, "<DIR>")
        .replace(fix_m_str, "<M>")
        .replace(fix_a_str, "<A>")
        .replace("<DIR>\\", "<DIR>/")
        .replace("<M>\\", "<M>/")
        .replace("<A>\\", "<A>/");
    if let Some(pos) = s.find("Building a new DB, current time: ") {
        let start = pos + "Building a new DB, current time: ".len();
        if start + 19 <= s.len() {
            s.replace_range(start..start + 19, "<TIME>");
        }
    }
    let mut out = String::with_capacity(s.len());
    let mut rest = s.as_str();
    while let Some(idx) = rest.find(" in ") {
        let after = &rest[idx + 4..];
        if let Some(sec_pos) = after.find(" seconds.") {
            let num = &after[..sec_pos];
            if !num.is_empty()
                && num
                    .bytes()
                    .all(|c| c.is_ascii_digit() || matches!(c, b'.' | b'e' | b'E' | b'+' | b'-'))
            {
                out.push_str(&rest[..idx + 4]);
                out.push_str("<SEC> seconds.");
                rest = &after[sec_pos + " seconds.".len()..];
                continue;
            }
        }
        out.push_str(&rest[..idx + 4]);
        rest = after;
    }
    out.push_str(rest);
    out.into_bytes()
}

fn replace_bytes(haystack: &[u8], needle: &[u8], replacement: &[u8]) -> Vec<u8> {
    if needle.is_empty() {
        return haystack.to_vec();
    }
    let mut out = Vec::with_capacity(haystack.len());
    let mut i = 0;
    while i < haystack.len() {
        if haystack[i..].starts_with(needle) {
            out.extend_from_slice(replacement);
            i += needle.len();
        } else {
            out.push(haystack[i]);
            i += 1;
        }
    }
    out
}

fn snapshot_dir(
    dir: &Path,
    dir_str: &str,
    fix_a_str: &str,
    fix_m_str: &str,
) -> BTreeMap<String, (usize, String)> {
    let mut map = BTreeMap::new();
    for entry in std::fs::read_dir(dir).unwrap() {
        let entry = entry.unwrap();
        if !entry.file_type().unwrap().is_file() {
            continue;
        }
        let name = entry.file_name().to_string_lossy().into_owned();
        if name.ends_with("-lock") {
            continue;
        }
        let raw = std::fs::read(entry.path()).unwrap();
        let norm = if name.ends_with(".nin") || name.ends_with(".pin") {
            norm_index(&raw)
        } else if name.ends_with(".naa") || name.ends_with(".paa") {
            norm_col_index(&raw)
        } else if name.ends_with(".njs") || name.ends_with(".pjs") {
            norm_js(&raw)
        } else if name.ends_with(".log") {
            norm_log(&raw, dir_str, fix_a_str, fix_m_str)
        } else {
            raw
        };
        map.insert(name, (norm.len(), sha256_hex(&norm)));
    }
    map
}

/// The names of every entry of `dir`, sorted: the lock files of the LMDB writers too, which
/// `snapshot_dir` leaves out.
fn files_in(dir: &Path) -> Vec<String> {
    let mut names: Vec<String> = std::fs::read_dir(dir)
        .unwrap()
        .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    names.sort();
    names
}

fn run_case(args_words: &[String], env: MakedbEnv, stdin_bytes: &[u8]) -> (i32, Vec<u8>, Vec<u8>) {
    let args = parse_makedb_words(args_words);
    let mut stdin = std::io::Cursor::new(stdin_bytes);
    let mut stdout = Vec::new();
    let mut stderr = Vec::new();
    let rc = run_with_env(
        &args,
        env,
        &ApplicationSettings::default(),
        Some(&FIXED_TIME),
        Platform::LINUX_X86_64,
        &mut stdin,
        &mut stdout,
        &mut stderr,
    );
    (rc, stdout, stderr)
}

/// The rows whose object's text fails to reach the failed diagnostic stream of the main thread
/// (`objmgr::annot_index::End::FailedWrite`, survey D3c-6 x48 and x51), where NCBI's makeblastdb
/// 2.17.0 ends with exit status 0 and nothing more: LOSAT's run ends as a failed write, exit
/// status 6 and the line feed that the failed stream writes of its text after NCBI's standard
/// error (`cli::NativeError::write_failure`, `cli::catch_all_text`; Owner decision RGCUT-1,
/// 2026-12-04); its log and files are NCBI's.
const WRITE_FAILURE_ROWS: [&str; 2] = [
    "d3c6a_x48_failed_parse_then_empty",
    "d3c6a_x51_ok_then_muted_failed_write",
];

#[test]
fn all_frozen_ncbi_2_17_0_asn1_cases_match_byte_for_byte() {
    let (fix_a, _fix_m, fix_a_str, fix_m_str) = asn1_fixture_paths();
    let manifest_path = fix_a.join("makeblastdb/ncbi_2_17_0_manifest.tsv");
    let manifest = std::fs::read_to_string(&manifest_path).unwrap();

    let mut checked = 0usize;
    for line in manifest.lines().skip(1) {
        let cols: Vec<&str> = line.split('\t').collect();
        assert_eq!(cols.len(), 11, "malformed manifest row: {line}");
        let [name, in_spec, itype, dbtype, extra_str, env_spec, stdin_file, rc_str, out_hex, err_hex, files_spec] =
            cols.as_slice()
        else {
            unreachable!();
        };
        let tmp = TempDir::unique(&format!("asn1-frozen-{name}"));
        let dir_str = dir_string(&tmp);
        let subst = |s: &str| {
            s.replace("@A", &fix_a_str)
                .replace("@M", &fix_m_str)
                .replace("@D", &dir_str)
        };
        let mut words = vec![
            "-in".into(),
            subst(in_spec),
            "-input_type".into(),
            (*itype).into(),
            "-dbtype".into(),
            (*dbtype).into(),
            "-title".into(),
            "T".into(),
            "-out".into(),
            format!("{dir_str}/db"),
        ];
        for tok in extra_str.split_whitespace() {
            words.push(subst(tok));
        }
        let env = MakedbEnv {
            skip_unverified: *env_spec == "SKIP_UNVER=1",
            scan_cfastareader: *env_spec != "NOSCAN=1",
        };
        let stdin_bytes = if stdin_file.is_empty() {
            Vec::new()
        } else {
            std::fs::read(subst(stdin_file)).unwrap()
        };

        let (rc, stdout, stderr) = run_case(&words, env, &stdin_bytes);
        let ncbi_rc: i32 = rc_str.parse().unwrap();
        let failed_write = WRITE_FAILURE_ROWS.contains(name);
        let expected_rc = if failed_write {
            assert_eq!(
                ncbi_rc, 0,
                "case {name}: NCBI's exit status of a write-failure row"
            );
            6
        } else {
            ncbi_rc
        };
        assert_eq!(rc, expected_rc, "case {name}: rc mismatch");

        let actual_out = norm_log(&stdout, &dir_str, &fix_a_str, &fix_m_str);
        let expected_out = decode_hex(out_hex);
        assert_eq!(
            String::from_utf8_lossy(&actual_out),
            String::from_utf8_lossy(&expected_out),
            "case {name}: stdout mismatch"
        );

        let raw_expected_err = decode_hex(err_hex);
        let mut expected_err = crate::wording::losat_bytes(&raw_expected_err);
        if failed_write {
            expected_err.to_mut().push(b'\n');
        }
        let actual_err = replace_bytes(
            &replace_bytes(
                &replace_bytes(&stderr, dir_str.as_bytes(), b"<DIR>"),
                fix_m_str.as_bytes(),
                b"<M>",
            ),
            fix_a_str.as_bytes(),
            b"<A>",
        );
        assert_eq!(
            String::from_utf8_lossy(&actual_err),
            String::from_utf8_lossy(&expected_err),
            "case {name}: stderr mismatch"
        );

        let actual_files = snapshot_dir(&tmp, &dir_str, &fix_a_str, &fix_m_str);
        let mut expected_files = BTreeMap::new();
        if !files_spec.is_empty() {
            for item in files_spec.split(',') {
                let mut parts = item.splitn(3, ':');
                let fname = parts.next().unwrap().to_string();
                let flen: usize = parts.next().unwrap().parse().unwrap();
                let fsha = parts.next().unwrap().to_string();
                expected_files.insert(fname, (flen, fsha));
            }
        }
        assert_eq!(actual_files, expected_files, "case {name}: DB files differ");
        checked += 1;
    }
    assert!(
        checked >= 412,
        "expected >= 412 frozen cases, got {checked}"
    );
}

/// The objects that NCBI's makeblastdb reads with a report of memory addresses (an empty region's
/// post before the diagnostic stream failed, the `CCoreException::eNullPtr` report of an element
/// stated as NULL) or crashes on (a division by zero): LOSAT refuses each in its words, with exit
/// status 1, writes exactly the lines of NCBI's log that come before that point, and leaves no
/// file of the database. The table holds NCBI 2.17.0's exit status, log and standard error of
/// each, and the number of lines of the log written before the report or the crash
/// (`stdout_lines_before`, from a run with both streams on one pipe).
#[test]
fn object_manager_address_and_crash_cases_are_refused() {
    use crate::objmgr::annot_index::Refusal;
    let (fix_a, _fix_m, fix_a_str, fix_m_str) = asn1_fixture_paths();
    let table = std::fs::read_to_string(fix_a.join("makeblastdb/ncbi_2_17_0_refused.tsv")).unwrap();
    let mut checked = 0usize;
    for line in table.lines().skip(1) {
        let cols: Vec<&str> = line.split('\t').collect();
        let [name, in_spec, itype, dbtype, refusal, ncbi_rc, ncbi_out_hex, ncbi_err_hex, lines_before] =
            cols.as_slice()
        else {
            panic!("malformed row: {line}");
        };
        let refusal = match *refusal {
            "EmptyRegion" => Refusal::EmptyRegion,
            "NullElement" => Refusal::NullElement,
            "DivideByZero" => Refusal::DivideByZero,
            other => panic!("case {name}: refusal {other}"),
        };
        // The row is one that NCBI writes with memory addresses or crashes on.
        let ncbi_err = String::from_utf8_lossy(&decode_hex(ncbi_err_hex)).into_owned();
        match refusal {
            Refusal::EmptyRegion => assert!(
                ncbi_err
                    .lines()
                    .find(|line| line.contains("Empty region in "))
                    .is_some_and(|line| line.contains("0x")),
                "case {name}"
            ),
            Refusal::NullElement => assert!(
                *ncbi_rc == "255"
                    && ncbi_err.contains("(CCoreException::eNullPtr)")
                    && ncbi_err.contains(" addr=0x"),
                "case {name}"
            ),
            _ => assert_eq!(*ncbi_rc, "136", "case {name}"),
        }
        let tmp = TempDir::unique(&format!("asn1-refused-{name}"));
        let dir_str = dir_string(&tmp);
        let words = vec![
            "-in".into(),
            in_spec.replace("@M", &fix_m_str).replace("@A", &fix_a_str),
            "-input_type".into(),
            (*itype).into(),
            "-dbtype".into(),
            (*dbtype).into(),
            "-title".into(),
            "T".into(),
            "-out".into(),
            format!("{dir_str}/db"),
        ];
        let env = MakedbEnv {
            skip_unverified: false,
            scan_cfastareader: true,
        };
        let (rc, stdout, stderr) = run_case(&words, env, &[]);
        assert_eq!(rc, 1, "case {name}: {}", String::from_utf8_lossy(&stderr));
        assert_eq!(
            String::from_utf8_lossy(&stderr),
            format!(
                "losat makeblastdb: {} is not supported by LOSAT's makeblastdb\n",
                refusal.text(crate::writedb::asn_source::ASN_OBJECT)
            ),
            "case {name}: stderr"
        );
        let actual_out = norm_log(&stdout, &dir_str, &fix_a_str, &fix_m_str);
        let ncbi_out = decode_hex(ncbi_out_hex);
        let lines_before: usize = lines_before.parse().unwrap();
        let expected_out: Vec<u8> = ncbi_out
            .split_inclusive(|&b| b == b'\n')
            .take(lines_before)
            .flatten()
            .copied()
            .collect();
        assert_eq!(
            String::from_utf8_lossy(&actual_out),
            String::from_utf8_lossy(&expected_out),
            "case {name}: the log before the refusal"
        );
        let left = files_in(&tmp);
        assert!(
            left.is_empty(),
            "case {name}: files of the database were left: {left:?}"
        );
        checked += 1;
    }
    assert!(checked >= 45, "expected >= 45 refused cases, got {checked}");
}

/// An object refused after a sequence was written leaves no file of the build: neither those of
/// NCBI's `ListFiles` nor the others that a failed build of NCBI's leaves (the LMDB writers'
/// `.nos`, `.not`, `.ntf` and `.nto` and their lock files, the GI-mask files and the alias file
/// of a single volume with GI masks; `WriteDb::every_file`). The build of the first object alone shows that each
/// of them is written but `.nos`, which a database of GIs alone does not have (the refused row
/// `d3c6a_x42_two_objects_second_empty` has it).
#[test]
fn a_refused_object_after_a_written_sequence_leaves_no_file() {
    use crate::objmgr::annot_index::Refusal;
    let first =
        "Seq-entry ::= seq {\n  id { gi 5 },\n  descr { title \"t\" },\n  inst { repr raw, \
                 mol dna, length 60, seq-data iupacna \
                 \"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\" }\n}\n";
    let refused = "Seq-entry ::= seq {\n  id { local str \"s2\" },\n  descr { title \"t\" },\n  \
                   inst { repr raw, mol dna, length 60, seq-data iupacna \
                   \"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\" },\n  annot { { \
                   data ftable {\n    { data imp { key \"misc_feature\" }, location mix { empty \
                   local str \"X\", int { from 0, to 29, id local str \"s2\" } } }\n  } } }\n}\n";
    let masks = "Blast-db-mask-info ::= {\n  algo-id 0,\n  algo-program dust,\n  algo-options \
                 \"window=64; level=20; linker=1\",\n  masks {\n    masks {\n      int { from 10, \
                 to 40, id gi 5 }\n    },\n    more FALSE\n  }\n}\n";
    let inputs = TempDir::unique("asn1-refused-every-file-in");
    std::fs::write(inputs.join("one.asn"), first).unwrap();
    std::fs::write(inputs.join("two.asn"), [first, refused].concat()).unwrap();
    std::fs::write(inputs.join("masks.asn"), masks).unwrap();
    let path = |dir: &Path, name: &str| dir.join(name).to_string_lossy().into_owned();
    let build = |input: &str| {
        let out = TempDir::unique(&format!("asn1-refused-every-file-{input}"));
        let words: Vec<String> = vec![
            "-in".into(),
            path(&inputs, input),
            "-input_type".into(),
            "asn1_txt".into(),
            "-dbtype".into(),
            "nucl".into(),
            "-parse_seqids".into(),
            "-mask_data".into(),
            path(&inputs, "masks.asn"),
            "-gi_mask".into(),
            "-gi_mask_name".into(),
            path(&out, "gm"),
            "-title".into(),
            "T".into(),
            "-out".into(),
            path(&out, "db"),
        ];
        let env = MakedbEnv {
            skip_unverified: false,
            scan_cfastareader: true,
        };
        let (rc, _, stderr) = run_case(&words, env, &[]);
        (
            rc,
            String::from_utf8_lossy(&stderr).into_owned(),
            files_in(&out),
        )
    };
    let (rc, stderr, files) = build("one.asn");
    assert_eq!(rc, 0, "{stderr}");
    for name in [
        "db.nal", "db.not", "db.ntf", "db.nto", "gm.gmd", "gm.gmi", "gm.gmo", "gm.gnd", "gm.gni",
        "gm.gno",
    ] {
        assert!(files.iter().any(|file| file == name), "{name}: {files:?}");
    }
    let (rc, stderr, files) = build("two.asn");
    assert_eq!(rc, 1, "{stderr}");
    assert_eq!(
        stderr,
        format!(
            "losat makeblastdb: {} is not supported by LOSAT's makeblastdb\n",
            Refusal::EmptyRegion.text(crate::writedb::asn_source::ASN_OBJECT)
        )
    );
    assert!(files.is_empty(), "{files:?}");
}

/// The refusal at the close of a build whose masks NCBI writes in the order of memory addresses
/// (`address_order_refusal`) leaves no file of the build, from FASTA and from ASN.1 input alike
/// (one rule for every refusal of LOSAT's). NCBI's makeblastdb 2.17.0 builds both (exit status 0).
#[test]
fn the_address_order_refusal_leaves_no_file_from_fasta_or_asn1() {
    let seq = "ACGT".repeat(25);
    let fasta = format!(">gi|5|gb|AY000005.1| ao\n{seq}\n");
    let asn = format!(
        "Bioseq-set ::= {{\n  seq-set {{\n    seq {{\n      id {{ gi 5, genbank {{ accession \
         \"AY000005\", version 1 }} }},\n      descr {{ title \"ao\" }},\n      inst {{ repr raw, \
         mol dna, length 100, seq-data iupacna \"{seq}\" }}\n    }}\n  }}\n}}\n"
    );
    // Masks of both Seq-ids of the sequence on the plus strand: NCBI orders them by the
    // addresses of their handles.
    let masks = "Blast-db-mask-info ::= {\n  algo-id 0,\n  algo-program dust,\n  algo-options \
                 \"window=64; level=20; linker=1\",\n  masks {\n    masks {\n      int { from 10, \
                 to 40, id gi 5 },\n      int { from 50, to 60, id genbank { accession \"AY000005\", \
                 version 1 } }\n    },\n    more FALSE\n  }\n}\n";
    let inputs = TempDir::unique("address-order-in");
    std::fs::write(inputs.join("ao.fa"), fasta).unwrap();
    std::fs::write(inputs.join("ao.asn"), asn).unwrap();
    std::fs::write(inputs.join("masks.asn"), masks).unwrap();
    for (input, input_type) in [("ao.fa", "fasta"), ("ao.asn", "asn1_txt")] {
        let out = TempDir::unique(&format!("address-order-{input_type}"));
        let words: Vec<String> = vec![
            "-in".into(),
            inputs.join(input).to_string_lossy().into_owned(),
            "-input_type".into(),
            input_type.into(),
            "-dbtype".into(),
            "nucl".into(),
            "-parse_seqids".into(),
            "-mask_data".into(),
            inputs.join("masks.asn").to_string_lossy().into_owned(),
            "-title".into(),
            "t".into(),
            "-out".into(),
            out.join("db").to_string_lossy().into_owned(),
        ];
        let env = MakedbEnv {
            skip_unverified: false,
            scan_cfastareader: true,
        };
        let (rc, _, stderr) = run_case(&words, env, &[]);
        let stderr = String::from_utf8_lossy(&stderr);
        assert_eq!(rc, 1, "{input_type}: {stderr}");
        assert!(
            stderr.starts_with(
                "losat makeblastdb: the masks of the Seq-ids gi|5 and gb|AY000005.1| "
            ) && stderr.ends_with("LOSAT does not write this database\n"),
            "{input_type}: {stderr}"
        );
        let left = files_in(&out);
        assert!(left.is_empty(), "{input_type}: {left:?}");
    }
}

/// LOSAT's refusals that the close raises leave no file of the build either, from FASTA and from
/// ASN.1 input alike: a version 5 database with a GI-only sequence between sequences with other
/// ids (makeblastdb 2.17.0 aborts in its LMDB writer's destructor after writing its volumes, the
/// GI-mask files and the alias file; review 3 S1 `gionly_fa`, `ok_asn`), here with `-gi_mask`
/// files on the ASN.1 input.
#[test]
fn a_refusal_at_the_close_leaves_no_file_from_fasta_or_asn1() {
    let seq = |n: usize| "ACGTTGCA".repeat(n);
    let fasta = format!(
        ">gb|AB000001.1| one\n{}\n>gi|1006 two\n{}\n>gb|AB000003.1| three\n{}\n",
        seq(4),
        seq(3),
        seq(5)
    );
    let bioseq = |ids: &str, title: &str, n: usize| {
        format!(
            "    seq {{\n      id {{ {ids} }},\n      descr {{ title \"{title}\" }},\n      inst \
             {{ repr raw, mol dna, length {}, seq-data iupacna \"{}\" }}\n    }}",
            8 * n,
            seq(n)
        )
    };
    let asn = format!(
        "Bioseq-set ::= {{\n  seq-set {{\n{},\n{},\n{}\n  }}\n}}\n",
        bioseq(
            "gi 1001, genbank { accession \"AB000001\", version 1 }",
            "one",
            4
        ),
        bioseq("gi 1006", "two", 3),
        bioseq(
            "gi 1003, genbank { accession \"AB000003\", version 1 }",
            "three",
            5
        )
    );
    let masks = "Blast-db-mask-info ::= {\n  algo-id 0,\n  algo-program dust,\n  algo-options \
                 \"window=64; level=20; linker=1\",\n  masks {\n    masks {\n      int { from 2, \
                 to 9, id gi 1001 }\n    },\n    more FALSE\n  }\n}\n";
    let inputs = TempDir::unique("close-refusal-in");
    std::fs::write(inputs.join("gionly.fa"), fasta).unwrap();
    std::fs::write(inputs.join("gionly.asn"), asn).unwrap();
    std::fs::write(inputs.join("masks.asn"), masks).unwrap();
    for (input, input_type) in [("gionly.fa", "fasta"), ("gionly.asn", "asn1_txt")] {
        let out = TempDir::unique(&format!("close-refusal-{input_type}"));
        let path = |dir: &Path, name: &str| dir.join(name).to_string_lossy().into_owned();
        let mut words: Vec<String> = vec![
            "-in".into(),
            path(&inputs, input),
            "-input_type".into(),
            input_type.into(),
            "-dbtype".into(),
            "nucl".into(),
            "-parse_seqids".into(),
            "-title".into(),
            "t".into(),
            "-out".into(),
            path(&out, "db"),
        ];
        if input_type == "asn1_txt" {
            words.extend([
                "-mask_data".into(),
                path(&inputs, "masks.asn"),
                "-gi_mask".into(),
                "-gi_mask_name".into(),
                path(&out, "gm"),
            ]);
        }
        let env = MakedbEnv {
            skip_unverified: false,
            scan_cfastareader: true,
        };
        let (rc, _, stderr) = run_case(&words, env, &[]);
        let stderr = String::from_utf8_lossy(&stderr);
        assert_eq!(rc, 1, "{input_type}: {stderr}");
        assert!(
            stderr.starts_with(
                "LOSAT database creation error: Input id list not in ascending oid order: the \
                 sequence gi|1006 (OID 1) has only GI ids"
            ),
            "{input_type}: {stderr}"
        );
        let left = files_in(&out);
        assert!(left.is_empty(), "{input_type}: {left:?}");
    }
}

#[test]
fn text_and_binary_asn1_produce_identical_databases() {
    let (fix_a, fix_m, fix_a_str, fix_m_str) = asn1_fixture_paths();
    let pairs = [
        ("e1", fix_a.join("e1.asn"), fix_a.join("e1.asnb"), "nucl"),
        (
            "np_n",
            fix_a.join("nucprot.asn"),
            fix_a.join("nucprot.asnb"),
            "nucl",
        ),
        (
            "np_p",
            fix_a.join("nucprot.asn"),
            fix_a.join("nucprot.asnb"),
            "prot",
        ),
        ("ids", fix_a.join("ids.asn"), fix_a.join("ids.asnb"), "nucl"),
        (
            "ptitles",
            fix_a.join("ptitles.asn"),
            fix_a.join("ptitles.asnb"),
            "prot",
        ),
        (
            "titles",
            fix_a.join("titles.asn"),
            fix_a.join("titles.asnb"),
            "nucl",
        ),
        ("fr", fix_a.join("fr.asn"), fix_a.join("fr.asnb"), "nucl"),
        (
            "multi",
            fix_a.join("multi.asn"),
            fix_a.join("multi.asnb"),
            "nucl",
        ),
        (
            "big1",
            fix_m.join("big1.asn"),
            fix_m.join("big1.asnb"),
            "nucl",
        ),
        (
            "big4",
            fix_m.join("big4.asn"),
            fix_m.join("big4.asnb"),
            "nucl",
        ),
        (
            "gz",
            fix_m.join("e1.asn.gz"),
            fix_m.join("e1.asnb.gz"),
            "nucl",
        ),
        (
            "zst",
            fix_m.join("e1.asn.zst"),
            fix_m.join("e1.asnb.zst"),
            "nucl",
        ),
        (
            "d3c5_unver",
            fix_m.join("d3c5_unver.asn"),
            fix_m.join("d3c5_unver.asnb"),
            "nucl",
        ),
        (
            "d3c5_htgs_tech",
            fix_m.join("d3c5_htgs_tech.asn"),
            fix_m.join("d3c5_htgs_tech.asnb"),
            "nucl",
        ),
        (
            "d3c5_prot_feats",
            fix_m.join("d3c5_prot_feats.asn"),
            fix_m.join("d3c5_prot_feats.asnb"),
            "prot",
        ),
    ];
    let env = MakedbEnv {
        skip_unverified: false,
        scan_cfastareader: true,
    };
    for (label, txt_path, bin_path, dbtype) in pairs {
        let t_dir = TempDir::unique(&format!("asn1-twin-txt-{label}"));
        let b_dir = TempDir::unique(&format!("asn1-twin-bin-{label}"));
        let t_str = dir_string(&t_dir);
        let b_str = dir_string(&b_dir);
        let t_words = vec![
            "-in".into(),
            txt_path.to_string_lossy().into_owned(),
            "-input_type".into(),
            "asn1_txt".into(),
            "-dbtype".into(),
            dbtype.into(),
            "-title".into(),
            "T".into(),
            "-out".into(),
            format!("{t_str}/db"),
        ];
        let b_words = vec![
            "-in".into(),
            bin_path.to_string_lossy().into_owned(),
            "-input_type".into(),
            "asn1_bin".into(),
            "-dbtype".into(),
            dbtype.into(),
            "-title".into(),
            "T".into(),
            "-out".into(),
            format!("{b_str}/db"),
        ];
        let (trc, _, terr) = run_case(&t_words, env, &[]);
        let (brc, _, berr) = run_case(&b_words, env, &[]);
        assert_eq!(
            trc,
            0,
            "{label} txt failed: {}",
            String::from_utf8_lossy(&terr)
        );
        assert_eq!(
            brc,
            0,
            "{label} bin failed: {}",
            String::from_utf8_lossy(&berr)
        );
        assert_eq!(
            snapshot_dir(&t_dir, &t_str, &fix_a_str, &fix_m_str),
            snapshot_dir(&b_dir, &b_str, &fix_a_str, &fix_m_str),
            "text vs binary DB mismatch for {label}"
        );
    }
}

#[test]
fn asn1_ub_cases_are_refused_cleanly() {
    let (_fix_a, fix_m, _, _) = asn1_fixture_paths();
    let env_default = MakedbEnv {
        skip_unverified: false,
        scan_cfastareader: true,
    };
    let file_cases = [(
        "llong",
        fix_m.join("llong.asn"),
        "nucl",
        env_default,
        "past the data",
    )];
    for (label, path, dbtype, env, expected_substr) in file_cases {
        let dir = TempDir::unique(&format!("asn1-refuse-{label}"));
        let dir_str = dir_string(&dir);
        let words = vec![
            "-in".into(),
            path.to_string_lossy().into_owned(),
            "-input_type".into(),
            "asn1_txt".into(),
            "-dbtype".into(),
            dbtype.into(),
            "-title".into(),
            "T".into(),
            "-out".into(),
            format!("{dir_str}/db"),
        ];
        let (rc, _, stderr) = run_case(&words, env, &[]);
        assert_refusal(label, rc, &stderr, expected_substr);
        for entry in std::fs::read_dir(&dir).unwrap() {
            let fname = entry.unwrap().file_name().to_string_lossy().into_owned();
            assert!(
                !fname.ends_with(".nin")
                    && !fname.ends_with(".pin")
                    && !fname.ends_with(".nhr")
                    && !fname.ends_with(".phr")
                    && !fname.ends_with(".nsq")
                    && !fname.ends_with(".psq")
                    && !fname.ends_with(".ndb")
                    && !fname.ends_with(".pdb"),
                "{label}: volume/LMDB file {fname} was left behind after refusal"
            );
        }
    }

    let empty_delta = br#"Seq-entry ::= seq {
  id { local str "ed" },
  descr { title "t" },
  inst { repr delta, mol dna, length 4, ext delta {} }
}
"#;
    let null_id = br#"Seq-entry ::= seq {
  id { NULL },
  descr { title "t" },
  inst { repr raw, mol dna, length 4, seq-data iupacna "ACGT" }
}
"#;
    for (label, bytes, env, substr) in [
        (
            "empty_delta",
            empty_delta.as_slice(),
            env_default,
            "empty Delta-ext",
        ),
        (
            "null_id",
            null_id.as_slice(),
            env_default,
            "an ASN.1 input object with an element stated as NULL in a list that NCBI's makeblastdb reads",
        ),
    ] {
        let dir = TempDir::unique(&format!("asn1-refuse-inline-{label}"));
        let dir_str = dir_string(&dir);
        let words = vec![
            "-in".into(),
            "-".into(),
            "-input_type".into(),
            "asn1_txt".into(),
            "-dbtype".into(),
            "nucl".into(),
            "-title".into(),
            "T".into(),
            "-out".into(),
            format!("{dir_str}/db"),
        ];
        let (rc, _, stderr) = run_case(&words, env, bytes);
        assert_refusal(label, rc, &stderr, substr);
        for entry in std::fs::read_dir(&dir).unwrap() {
            let fname = entry.unwrap().file_name().to_string_lossy().into_owned();
            assert!(
                !fname.ends_with(".nin")
                    && !fname.ends_with(".nhr")
                    && !fname.ends_with(".nsq")
                    && !fname.ends_with(".ndb"),
                "{label}: volume/LMDB file {fname} was left behind after refusal"
            );
        }
    }
}

/// Feature-made titles that change with the Bioseq NCBI's scope finds for a location Seq-id are
/// refused before any volume is written, with nothing on stderr before the refusal: an accession
/// without a version that two Bioseqs in two Seq-id trees have with one version, one of them the
/// Bioseq of the CDS; and a packed `pir` accession alone whose name match NCBI skips when
/// another Seq-id of the entry has an accession of its prefix that is not packed, which here
/// only an alignment annotation (whose Seq-ids LOSAT does not read) may hold; a name match that
/// an earlier title resolves at one pick of a tie only; and a CDS label from a product whose
/// parts carry the protein features.
///
/// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1438-1510,1564-1572
/// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-882
/// NCBI reference (598d8ae6): c++/src/objmgr/seqdesc_ci.cpp:84-96,258-283
/// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:179-197
#[test]
fn d3c5_scope_order_cases_are_refused_cleanly() {
    let pir_accession_with_align_annot = br#"Seq-entry ::= seq {
  id { other { accession "NM_000814", version 1 }, pir { name "PIR814" }, gi 900814 },
  descr { molinfo { biomol mRNA }, source { org { taxname "Homo sapiens" } } },
  inst { repr raw, mol rna, length 30, seq-data iupacna "CGCACGCTTCAGAGCATGCCTCATGAGCGG" },
  annot {
    { data ftable {
      { data gene { locus-tag "LTORF" }, location int { from 0, to 29, id other { accession "NM_000814", version 1 } } },
      { data cdregion { orf TRUE }, location mix { int { from 0, to 29, strand minus, id gi 900814 }, empty pir { accession "PIR814" } } }
    } },
    { data align { { type global, dim 2, segs denseg { dim 2, numseg 1, ids { pir { accession "PIR8140" }, gi 900814 }, starts { 0, 0 }, lens { 10 } } } } }
  }
}
"#;
    let tie_across_trees = br#"Bioseq-set ::= {
  seq-set {
    seq {
      id { other { accession "NM_000830", version 1 }, gi 900830, genbank { accession "AB000831", version 1 } },
      descr { molinfo { biomol mRNA }, source { org { taxname "Homo sapiens" } } },
      inst { repr raw, mol rna, length 30, seq-data iupacna "CGCACGCTTCAGAGCATGCCTCATGAGCGG" },
      annot { { data ftable {
        { data gene { locus-tag "LTORF" }, location int { from 0, to 29, id other { accession "NM_000830", version 1 } } },
        { data cdregion { orf TRUE }, location mix { int { from 0, to 29, strand minus, id gi 900830 }, empty tpg { accession "AB000831" } } }
      } } }
    },
    seq {
      id { other { accession "AB000831", version 1 } },
      descr { title "ref one" },
      inst { repr raw, mol dna, length 4, seq-data iupacna "ACGT" }
    }
  }
}
"#;
    for (label, bytes) in [
        (
            "pir_accession_with_align_annot",
            pir_accession_with_align_annot.as_slice(),
        ),
        ("tie_across_trees", tie_across_trees.as_slice()),
    ] {
        refuse_scope_order(
            label,
            bytes,
            "nucl",
            "changes with the Bioseq NCBI's object manager",
        );
    }
    // A titled `ref` X whose reference two PDB Bioseqs match alike: at one pick (a `ref` to the
    // name-matched `prf` accession) X's descriptor iterator resolves that accession, at the other
    // it does not; a `ref` to another `prf` accession then makes the handle that blocks the name
    // match, so the protein's title depends on the pick (`Fixed::Maybe`). NCBI's own two picks
    // are frozen as `t_d3c5_ref_chain_then_blocker` and `t_d3c5_ref_raw_then_blocker`.
    // An NM title whose CDS product is a `seg` protein with a protein feature on its part: NCBI
    // maps that feature onto the product and names the CDS after it.
    let fix_m = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/asn1/makeblastdb/in");
    for (label, file, dbtype, substr) in [
        (
            "tie_ref_chain_then_blocker",
            "d3c5_refuse_tie_ref_chain_then_blocker.asn",
            "prot",
            "changes with the Bioseq NCBI's object manager",
        ),
        (
            "nm_product_seg_part_prot",
            "d3c5_refuse_nm_product_seg_part_prot.asn",
            "nucl",
            "CDS product whose sequence map",
        ),
        // Two `ref` Bioseqs that reference each other: the descriptor iterator of the titled one
        // follows the chain forever, and NCBI's makeblastdb 2.17.0 does not end.
        (
            "ref_cycle",
            "d3c5_refuse_ref_cycle.asn",
            "prot",
            "follows a chain of references that comes back",
        ),
        // A segmented set whose master has one `whole` segment that a `prf` accession alone names:
        // NCBI 2.17.0 writes the titles (rc 0), as the handles made by the entry start leave one
        // answer for the name match; `start_entry` does not decide it there (an over-refusal).
        (
            "segset_one_prf_whole_segment",
            "d3c5_r4e_lc_v3_segset.asn",
            "nucl",
            "accession alone names",
        ),
        // A `seg` Bioseq with an interval on the `prf` accession that names the CDS's Bioseq and
        // then one on another `prf` Seq-id: the handles made inside the protein's own title decide
        // that name match, and NCBI 2.17.0 writes `probe protein 119 [Escherichia coli]` (rc 0);
        // LOSAT does not order the lookups inside one title (`title_reach`), an over-refusal.
        (
            "seg_x_then_int_blocker",
            "d3c5_r4d_d3a9i_seg_x_then_int_blocker.asn",
            "prot",
            "changes with the Bioseq NCBI's object manager",
        ),
    ] {
        let bytes = std::fs::read(fix_m.join(file)).unwrap();
        refuse_scope_order(label, &bytes, dbtype, substr);
    }
}

/// Titles whose picks of an order tie (an order of features LOSAT does not model) differ in the
/// text alone go on where makeblastdb does not keep the title, as in NCBI BLAST+ 2.17.0 (rc 0,
/// no message, NCBI's `.nhr` and `.nsq`): the seg Bioseq `S` (no sequence data) over a CDS pick
/// with a circular CDS (`FEAT_CIRCULAR`) or a gene pick with a circular gene, and the protein of
/// a CDS on two Bioseqs whose two sources hold it alike in a nucleotide run (`FEAT_HANDLE_ORDER`).
/// The protein run of that entry keeps the title and is refused with the tie's code
/// (impl/fix7/tie4/gen `s_seg_circ_cds`, `s_seg_circ_gene`, `m_src_bn_cnb` of PR #1675's
/// records).
#[test]
fn order_ties_of_titles_makeblastdb_does_not_keep_go_on() {
    let seg_circ_cds = br#"Bioseq-set ::= {
  class genbank,
  seq-set {
    seq { id { local str "B" }, descr { title "b", molinfo { biomol genomic } }, inst { repr raw, mol dna, length 30, seq-data iupacna "ACGTACGTACGTACGTACGTACGTACGTAC" } },
    seq { id { local str "N" }, descr { title "n", molinfo { biomol genomic } }, inst { repr raw, mol dna, length 30, seq-data iupacna "ACGTACGTACGTACGTACGTACGTACGTAC" }, annot { { data ftable { { data cdregion { frame one }, location int { from 0, to 14, strand plus, id local str "N" } }, { data cdregion { frame one }, product whole local str "P", location mix { int { from 20, to 29, strand plus, id local str "N" }, int { from 0, to 4, strand plus, id local str "N" } } } } } } },
    seq { id { local str "S" }, descr { molinfo { biomol genomic } }, inst { repr seg, mol dna, length 30, ext seg { int { from 0, to 29, id local str "N" } } } },
    seq { id { local str "P" }, descr { molinfo { biomol peptide } }, inst { repr raw, mol aa, length 5, seq-data ncbieaa "MKLVA" } },
    seq { id { local str "D" }, descr { title "after dna" }, inst { repr raw, mol dna, length 10, seq-data iupacna "ACGTACGTAC" } }
  }
}
"#;
    let seg_circ_gene = br#"Bioseq-set ::= {
  class genbank,
  seq-set {
    seq { id { local str "B" }, descr { title "b", molinfo { biomol genomic } }, inst { repr raw, mol dna, length 30, seq-data iupacna "ACGTACGTACGTACGTACGTACGTACGTAC" } },
    seq { id { local str "N" }, descr { title "n", molinfo { biomol genomic } }, inst { repr raw, mol dna, length 30, seq-data iupacna "ACGTACGTACGTACGTACGTACGTACGTAC" }, annot { { data ftable { { data gene { locus "G1" }, location int { from 0, to 29, strand plus, id local str "N" } }, { data gene { locus "G2" }, location mix { int { from 15, to 29, strand plus, id local str "N" }, int { from 0, to 14, strand plus, id local str "N" } } }, { data cdregion { frame one }, location int { from 0, to 14, strand plus, id local str "N" } } } } } },
    seq { id { local str "S" }, descr { molinfo { biomol genomic } }, inst { repr seg, mol dna, length 30, ext seg { int { from 0, to 29, id local str "N" } } } },
    seq { id { local str "D" }, descr { title "after dna" }, inst { repr raw, mol dna, length 10, seq-data iupacna "ACGTACGTAC" } }
  }
}
"#;
    let src_bn_cnb = br#"Bioseq-set ::= {
  class genbank,
  seq-set {
    seq { id { local str "B" }, descr { title "b", molinfo { biomol genomic } }, inst { repr raw, mol dna, length 30, seq-data iupacna "ACGTACGTACGTACGTACGTACGTACGTAC" } },
    seq { id { local str "N" }, descr { title "n", molinfo { biomol genomic } }, inst { repr raw, mol dna, length 30, seq-data iupacna "ACGTACGTACGTACGTACGTACGTACGTAC" }, annot { { data ftable { { data biosrc { org { taxname "Xb" } }, location mix { int { from 0, to 29, strand plus, id local str "B" }, int { from 0, to 29, strand plus, id local str "N" } } }, { data biosrc { org { taxname "Xa" } }, location mix { int { from 0, to 29, strand plus, id local str "N" }, int { from 0, to 29, strand plus, id local str "B" } } }, { data cdregion { frame one }, product whole local str "P", location mix { int { from 10, to 19, strand plus, id local str "N" }, int { from 0, to 4, strand plus, id local str "B" } } } } } } },
    seq { id { local str "P" }, descr { molinfo { biomol peptide } }, inst { repr raw, mol aa, length 5, seq-data ncbieaa "MKLVA" } },
    seq { id { local str "D" }, descr { title "after prot" }, inst { repr raw, mol aa, length 5, seq-data ncbieaa "MKLVA" } }
  }
}
"#;
    let seg_files = [
        "bd0418d1011e2baa70432e665a6dcabd08db731c2ac85d8a81a504e6f3d408b4",
        "5b9d57248d1848fe744b851e7f193dd6b0bb59450cce0a06f8911a5e774edbe7",
    ];
    let src_files = [
        "ae1a9301ce1171f2dff849cd49c8db5227c97286e5750dab222ee033bcc58d2e",
        "9c2a7617faaf79870e6e291f94f33c1d0d5fbb44105de8bce89279d9e609ffa1",
    ];
    for (label, bytes, files) in [
        ("s_seg_circ_cds", seg_circ_cds.as_slice(), seg_files),
        ("s_seg_circ_gene", seg_circ_gene.as_slice(), seg_files),
        ("m_src_bn_cnb_nucl", src_bn_cnb.as_slice(), src_files),
    ] {
        let dir = TempDir::unique(&format!("asn1-order-tie-{label}"));
        let out = format!("{}/db", dir_string(&dir));
        let words: Vec<String> = [
            "-in",
            "-",
            "-input_type",
            "asn1_txt",
            "-dbtype",
            "nucl",
            "-title",
            "T",
            "-out",
            out.as_str(),
        ]
        .iter()
        .map(|w| w.to_string())
        .collect();
        let env = MakedbEnv {
            skip_unverified: false,
            scan_cfastareader: true,
        };
        let (rc, _, stderr) = run_case(&words, env, bytes);
        assert_eq!(rc, 0, "{label}: {}", String::from_utf8_lossy(&stderr));
        assert!(
            stderr.is_empty(),
            "{label}: {}",
            String::from_utf8_lossy(&stderr)
        );
        for (ext, want) in ["nhr", "nsq"].iter().zip(files) {
            let got = sha256_hex(&std::fs::read(dir.join(format!("db.{ext}"))).unwrap());
            assert_eq!(got, want, "{label}: db.{ext}");
        }
    }
    refuse_scope_order(
        "m_src_bn_cnb",
        src_bn_cnb,
        "prot",
        "the pick changes with the Bioseq NCBI searches first",
    );
}

/// Runs `makeblastdb` on `bytes` and checks that it refuses with `substr` and leaves no volume.
fn refuse_scope_order(label: &str, bytes: &[u8], dbtype: &str, substr: &str) {
    let env_default = MakedbEnv {
        skip_unverified: false,
        scan_cfastareader: true,
    };
    let dir = TempDir::unique(&format!("asn1-refuse-inline-{label}"));
    let dir_str = dir_string(&dir);
    let words = vec![
        "-in".into(),
        "-".into(),
        "-input_type".into(),
        "asn1_txt".into(),
        "-dbtype".into(),
        dbtype.into(),
        "-title".into(),
        "T".into(),
        "-out".into(),
        format!("{dir_str}/db"),
    ];
    let (rc, _, stderr) = run_case(&words, env_default, bytes);
    assert_refusal(label, rc, &stderr, substr);
    for entry in std::fs::read_dir(&dir).unwrap() {
        let fname = entry.unwrap().file_name().to_string_lossy().into_owned();
        assert!(
            ![".nin", ".nhr", ".nsq", ".ndb", ".pin", ".phr", ".psq", ".pdb"]
                .iter()
                .any(|ext| fname.ends_with(ext)),
            "{label}: volume/LMDB file {fname} was left behind after refusal"
        );
    }
}

#[test]
fn check_environment_allows_cfastareader_override_for_asn1_inputs() {
    const DONT_SCAN: &str = "NCBI_MAKEBLASTDB_DONT_SCAN_BIOSEQ_FOR_CFASTAREADER_USER_OBJECTS";
    let with_dont_scan = |name: &str| (name == DONT_SCAN).then(|| std::ffi::OsString::from("1"));
    for input_type in ["asn1_txt", "asn1_bin"] {
        let mut args = parse_makedb_words(&["-dbtype".into(), "nucl".into()]);
        args.input_type = input_type.to_string();
        assert!(
            check_environment(&args, &with_dont_scan).is_ok(),
            "{input_type} should allow {DONT_SCAN}"
        );
    }
}

/// Review R0 of WW4f, N3: an ASN.1 input file that exists and is non-empty to `CFile` (a trailing
/// `/` or mode 000) cannot be opened by `CNcbiIfstream`. In NCBI makeblastdb 2.17.0 (probes of
/// 2026-11-28 and 2026-11-29), `CIStreamBuffer::FillBuffer` throws `CIOException::eRead`, which
/// escapes `x_AddSeqEntries`, `x_ProcessInputData` and `x_BuildDatabase` (no "No sequences
/// written", no later `-in` files, no `EndBuild`, no "No volumes were created.", no metadata
/// `.njs` file), is swallowed by `CATCH_ALL` (exit status 0), and `~CBuildDatabase` /
/// `~CWriteDB_Impl` post destructor diagnostics and close any volumes already written.
#[test]
fn asn1_input_files_that_cannot_be_opened_end_without_end_build() {
    let (_, fix_m, _, _) = asn1_fixture_paths();
    let env = MakedbEnv {
        skip_unverified: false,
        scan_cfastareader: true,
    };
    let head = |db_name: &str, title: &str| {
        format!(
            "\n\nBuilding a new DB, current time: 11/25/2026 07:00:00\n\
             New DB name:   {db_name}\n\
             New DB title:  {title}\n\
             Sequence type: Nucleotide\n\
             Keep MBits: T\n\
             Maximum file size: 3000000000B\n"
        )
    };
    let dir_entries = |dir: &Path| -> Vec<String> {
        let mut names: Vec<String> = std::fs::read_dir(dir)
            .unwrap()
            .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
            .collect();
        names.sort();
        names
    };
    let db_files = |dir: &Path| -> Vec<String> {
        dir_entries(dir)
            .into_iter()
            .filter(|name| name.starts_with("db."))
            .collect()
    };
    let run_with_db = |dir: &TempDir,
                       input_type: &str,
                       input: &str,
                       version: &str,
                       extra: &[&str]|
     -> (String, i32, String, String) {
        let out_db = format!("{}/db", dir_string(dir));
        let mut words: Vec<String> = vec![
            "-input_type".into(),
            input_type.into(),
            "-in".into(),
            input.into(),
            "-dbtype".into(),
            "nucl".into(),
            "-title".into(),
            "t".into(),
            "-out".into(),
            out_db.clone(),
            "-blastdb_version".into(),
            version.into(),
            "-max_file_sz".into(),
            "3GB".into(),
        ];
        words.extend(extra.iter().map(|s| (*s).to_string()));
        let (rc, stdout, stderr) = run_case(&words, env, &[]);
        (
            out_db,
            rc,
            String::from_utf8(stdout).unwrap(),
            String::from_utf8(stderr).unwrap(),
        )
    };
    let assert_aborted_empty = |label: &str,
                                dir: &TempDir,
                                out_db: &str,
                                rc: i32,
                                stdout: &str,
                                stderr: &str,
                                err: &str| {
        assert_eq!((rc, stderr), (0, err), "{label}");
        // `CreateAbsolutePath` (`NormalizePath`) joins the name's parts with the platform's
        // separator.
        let db_name = crate::utils::test_dir::ncbi_platform_path(out_db);
        assert_eq!(stdout, head(&db_name, "t"), "{label}");
        assert!(db_files(dir).is_empty(), "{label}");
    };

    for (input_type, file) in [("asn1_txt", "big4.asn"), ("asn1_bin", "big4.asnb")] {
        let src = fix_m.join(file);
        // Trailing `/` with `-out db`: exit 0, no "No volumes were created.", no stderr, no files.
        for version in ["4", "5"] {
            let dir = TempDir::unique(&format!("asn1-n3-slash-{input_type}-v{version}"));
            let slash_in = format!("{}/", src.display());
            let (out_db, rc, stdout, stderr) =
                run_with_db(&dir, input_type, &slash_in, version, &[]);
            assert_aborted_empty(
                &format!("{input_type} v{version}"),
                &dir,
                &out_db,
                rc,
                &stdout,
                &stderr,
                "",
            );
        }

        // Trailing `/` without `-out`: `New DB name` strips `/`, default title keeps `/`.
        {
            let dir = TempDir::unique(&format!("asn1-n3-noout-{input_type}"));
            let copy = dir.join(file);
            std::fs::copy(&src, &copy).unwrap();
            let slash_in = format!("{}/", copy.display());
            let (rc, stdout, stderr) = run_case(
                &[
                    "-input_type".into(),
                    input_type.into(),
                    "-in".into(),
                    slash_in.clone(),
                    "-dbtype".into(),
                    "nucl".into(),
                    "-blastdb_version".into(),
                    "4".into(),
                    "-max_file_sz".into(),
                    "3GB".into(),
                ],
                env,
                &[],
            );
            assert_eq!(
                (rc, stderr.as_slice()),
                (0, b"".as_slice()),
                "{input_type} noout"
            );
            assert_eq!(
                String::from_utf8(stdout).unwrap(),
                head(&copy.to_string_lossy(), &slash_in)
            );
            assert_eq!(dir_entries(&dir), vec![file.to_string()]);
        }

        // Missing file with trailing `/`: exit 1 "File ... does not exist".
        {
            let dir = TempDir::unique(&format!("asn1-n3-missing-{input_type}"));
            let missing = format!("{}/none.asn/", dir_string(&dir));
            let (_, rc, _, stderr) = run_with_db(&dir, input_type, &missing, "4", &[]);
            assert_eq!(
                (rc, stderr),
                (
                    1,
                    format!("LOSAT options error: File {missing} does not exist\n")
                ),
                "{input_type} missing"
            );
        }

        // Two inputs `"<good> <good>/"` (the earlier input's volume closed at destruction without
        // `EndBuild`: no trailing blank lines, no `.njs`, no "No sequences written"), with and
        // without `-taxid_map`: NCBI 2.17.0's bytes, the volumes' too, are the manifest's rows
        // `ww4f_n3_two_*` (`all_frozen_ncbi_2_17_0_asn1_cases_match_byte_for_byte`).
    }

    // First input unopenable (`"big4.asn/ big4.asn"`): second input is not read, 0 files written.
    {
        let dir = TempDir::unique("asn1-n3-first-bad");
        let src = fix_m.join("big4.asn");
        let first_bad = format!("{}/ {}", src.display(), src.display());
        let (out_db, rc, stdout, stderr) = run_with_db(&dir, "asn1_txt", &first_bad, "4", &[]);
        assert_aborted_empty("first_bad", &dir, &out_db, rc, &stdout, &stderr, "");
    }

    // `-taxid_map` + `-parse_seqids` with unopenable ASN.1 (`~CBuildDatabase` still posts its
    // taxid diagnostic): the manifest's rows `ww4f_n3_taxmap_*`, NCBI 2.17.0's bytes.

    // Mode 000 (plain and `.gz`, text and binary): same `CIOException::eRead` path (NCBI 2.17.0:
    // exit status 0, no standard error, no file; WW/ww4f/logs/r2n/ncbi-rows.jsonl `n3_locked_*`).
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        /// Gives the files mode 644 back when it is dropped, after a failed assertion too.
        struct Locked<'a>(&'a [&'a Path]);
        impl Drop for Locked<'_> {
            fn drop(&mut self) {
                for path in self.0 {
                    let _ = std::fs::set_permissions(path, std::fs::Permissions::from_mode(0o644));
                }
            }
        }
        let dir = TempDir::unique("asn1-n3-locked");
        let locked_txt = dir.join("locked.asn");
        let locked_gz = dir.join("locked.asn.gz");
        let locked_bin = dir.join("locked.asnb");
        std::fs::copy(fix_m.join("big4.asn"), &locked_txt).unwrap();
        std::fs::copy(fix_m.join("e1.asn.gz"), &locked_gz).unwrap();
        std::fs::copy(fix_m.join("big4.asnb"), &locked_bin).unwrap();
        let paths = [
            locked_txt.as_path(),
            locked_gz.as_path(),
            locked_bin.as_path(),
        ];
        let _locked = Locked(&paths);
        for path in paths {
            std::fs::set_permissions(path, std::fs::Permissions::from_mode(0o000)).unwrap();
        }
        // Root reads any file; the case then says nothing.
        if std::fs::File::open(&locked_txt).is_ok() {
            eprintln!("skipped (running as root)");
            return;
        }
        for (input_type, path) in [
            ("asn1_txt", &locked_txt),
            ("asn1_txt", &locked_gz),
            ("asn1_bin", &locked_bin),
        ] {
            let input = path.to_string_lossy().into_owned();
            let (out_db, rc, stdout, stderr) = run_with_db(&dir, input_type, &input, "4", &[]);
            assert_aborted_empty(&input, &dir, &out_db, rc, &stdout, &stderr, "");
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:1292-1294
// The mask data of `-mask_data` is read before the entries, and the classes of what its reader
// reads are in the registry when the entries are read: after a mask of `int`, `:Seq-interval` in
// an entry's Seq-id is the class Seq-interval, read where a Seq-id belongs, and `:Packed-seqint`
// is not found; after a mask of `packed-int` both are (Packed-seqint is not a Seq-id's type).
// NCBI 2.17.0 makeblastdb, exit status 255, its standard error in LOSAT's words (each of the two
// classes without a mask, after a mask of `int` and after one of `packed-int`).
#[test]
fn the_classes_that_the_mask_data_builds_are_in_the_registry_of_the_entries() {
    let int = "Blast-db-mask-info ::= {\n  algo-id 0,\n  algo-program seg,\n  algo-options \
               \"window=12; locut=2.2; hicut=2.5\",\n  masks {\n    masks {\n      int {\n        \
               from 0,\n        to 2,\n        id local str \"ok\"\n      }\n    },\n    more \
               FALSE\n  }\n}\n";
    let packed = "Blast-db-mask-info ::= {\n  algo-id 0,\n  algo-program seg,\n  algo-options \
                  \"window=12; locut=2.2; hicut=2.5\",\n  masks {\n    masks {\n      packed-int \
                  {\n        {\n          from 0,\n          to 2,\n          id local str \"ok\"\n\
                  \x20       }\n      }\n    },\n    more FALSE\n  }\n}\n";
    let entry = |name: &str| {
        format!(
            "Seq-entry ::= seq {{ id {{ :{name} {{ }} }}, inst {{ repr raw, mol aa, length 4, \
             seq-data ncbieaa \"ACDE\" }} }}\n"
        )
    };
    let no_match = "Error: [makeblastdb] No sequences matched any of the masks provided.\n\
                    Please ensure that the -parse_seqids option is used in the\n\
                    filtering program as well as makeblastdb.\n";
    let not_found = |name: &str| {
        format!(
            "Error: class not found: {name} ( at [].[])\n    error while reading id ( at \
             Seq-entry.seq.id.[].[])\n\n"
        )
    };
    let interval = "Error: line 1: member from expected ( at [].[].Seq-interval)\n    error while \
                    reading id ( at Seq-entry.seq.id.[].[].Seq-interval)\n\n";
    let incompatible = "Error: line 1: incompatible member type ( at [].[])\n    error while \
                        reading id ( at Seq-entry.seq.id.[].[])\n\n";
    let dir = TempDir::unique("asn1-mask-data-classes");
    std::fs::write(dir.join("int.asn"), int).unwrap();
    std::fs::write(dir.join("packed.asn"), packed).unwrap();
    let path = |name: &str| dir.join(name).to_string_lossy().into_owned();
    for (name, mask, want) in [
        ("Seq-interval", None, not_found("Seq-interval")),
        (
            "Seq-interval",
            Some("int.asn"),
            [interval, no_match].concat(),
        ),
        (
            "Seq-interval",
            Some("packed.asn"),
            [interval, no_match].concat(),
        ),
        (
            "Packed-seqint",
            Some("int.asn"),
            not_found("Packed-seqint") + no_match,
        ),
        (
            "Packed-seqint",
            Some("packed.asn"),
            [incompatible, no_match].concat(),
        ),
    ] {
        let input = format!("{name}.asn");
        std::fs::write(dir.join(&input), entry(name)).unwrap();
        let out = TempDir::unique("asn1-mask-data-classes-db");
        let mut words: Vec<String> = vec![
            "-in".into(),
            path(&input),
            "-input_type".into(),
            "asn1_txt".into(),
            "-dbtype".into(),
            "prot".into(),
            "-out".into(),
            out.join("db").to_string_lossy().into_owned(),
        ];
        if let Some(mask) = mask {
            words.extend(["-mask_data".into(), path(mask)]);
        }
        let env = MakedbEnv {
            skip_unverified: false,
            scan_cfastareader: true,
        };
        let (rc, _, stderr) = run_case(&words, env, &[]);
        assert_eq!(
            (rc, String::from_utf8_lossy(&stderr).into_owned()),
            (255, want),
            "{name} after the mask {mask:?}"
        );
    }
}
