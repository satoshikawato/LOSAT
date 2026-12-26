//! Measuring only (PAUD-D2, never merged): events, byte gauges and an RSS sampler, written to LOSAT_X_TRACE.
use std::sync::atomic::{AtomicI64, Ordering::Relaxed};
use std::sync::{Mutex, OnceLock};
use std::time::Instant;
pub static UNG: AtomicI64 = AtomicI64::new(0);
pub static PART_HITS: AtomicI64 = AtomicI64::new(0);
pub static PART_OTHER: AtomicI64 = AtomicI64::new(0);
pub static PARTS: AtomicI64 = AtomicI64::new(0);
pub static LISTS: AtomicI64 = AtomicI64::new(0);
pub static COMB: AtomicI64 = AtomicI64::new(0);
pub static TREE: AtomicI64 = AtomicI64::new(0);
pub static GAPPED: AtomicI64 = AtomicI64::new(0);
pub static SCANNING: AtomicI64 = AtomicI64::new(0);
pub static WAITING: AtomicI64 = AtomicI64::new(0);
static EV: Mutex<Vec<(u64, u64, &'static str, i64, i64, i64)>> = Mutex::new(Vec::new());
static SAMPLES: Mutex<Vec<[i64; 13]>> = Mutex::new(Vec::new());
fn path() -> Option<&'static str> {
    static P: OnceLock<Option<String>> = OnceLock::new();
    P.get_or_init(|| {
        let p = std::env::var("LOSAT_X_TRACE").ok();
        if p.is_some() {
            std::thread::spawn(|| loop {
                sample();
                std::thread::sleep(std::time::Duration::from_millis(4));
            });
        }
        p
    })
    .as_deref()
}
pub fn on() -> bool {
    path().is_some()
}
fn t0() -> Instant {
    static T: OnceLock<Instant> = OnceLock::new();
    *T.get_or_init(Instant::now)
}
fn now() -> u64 {
    t0().elapsed().as_micros() as u64
}
fn sample() {
    let s = std::fs::read_to_string("/proc/self/statm").unwrap_or_default();
    let f: Vec<i64> = s.split(' ').filter_map(|v| v.parse().ok()).collect();
    let (rss, file) = (f.get(1).copied().unwrap_or(0) * 4096, f.get(2).copied().unwrap_or(0) * 4096);
    let g = |a: &AtomicI64| a.load(Relaxed);
    let row = [
        now() as i64, rss, rss - file, g(&UNG), g(&PART_HITS), g(&PART_OTHER), g(&PARTS), g(&LISTS), g(&COMB), g(&TREE), g(&SCANNING), g(&GAPPED), g(&WAITING),
    ];
    SAMPLES.lock().unwrap().push(row);
}
std::thread_local! {
    pub static T_UNG: std::cell::Cell<i64> = const { std::cell::Cell::new(0) };
    pub static T_TREE: std::cell::Cell<i64> = const { std::cell::Cell::new(0) };
    static TID: u64 = { static N: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0); N.fetch_add(1, Relaxed) };
}
/// this thread's retained bytes of one kind are now `bytes` (`max`: at least)
pub fn hold(cell: &'static std::thread::LocalKey<std::cell::Cell<i64>>, g: &AtomicI64, bytes: i64, max: bool) {
    cell.with(|c| {
        let new = if max { bytes.max(c.get()) } else { bytes };
        g.fetch_add(new - c.get(), Relaxed);
        c.set(new);
    });
}
pub fn ev(kind: &'static str, a: i64, b: i64, c: i64) {
    if on() {
        let row = (now(), TID.with(|t| *t), kind, a, b, c);
        EV.lock().unwrap().push(row);
    }
}
pub fn rel() -> bool {
    static R: OnceLock<bool> = OnceLock::new();
    *R.get_or_init(|| std::env::var("LOSAT_X_TREL").map_or(true, |v| v != "0"))
}
fn var(name: &str, or: i64) -> i64 {
    std::env::var(name).ok().and_then(|v| v.parse().ok()).unwrap_or(or)
}
/// the stage's long lists given back (1), its store of pieces too (2)
pub fn m1() -> i64 {
    static R: OnceLock<i64> = OnceLock::new();
    *R.get_or_init(|| var("LOSAT_X_M1", 1))
}
/// the gapped loop's list given back in pieces
pub fn m2() -> bool {
    static R: OnceLock<bool> = OnceLock::new();
    *R.get_or_init(|| var("LOSAT_X_M2", 1) != 0)
}
/// the merged list mapped whatever its size
pub fn m3() -> bool {
    static R: OnceLock<bool> = OnceLock::new();
    *R.get_or_init(|| var("LOSAT_X_M3", 0) != 0)
}
pub fn dump() {
    let Some(p) = path() else { return };
    let mut s = String::from("#S us rss anon ung part_hits part_other parts lists comb tree scanning gapped waiting\n");
    for r in SAMPLES.lock().unwrap().iter() {
        s.push('S');
        for v in r {
            s.push_str(&format!(" {v}"));
        }
        s.push('\n');
    }
    for (t, id, k, a, b, c) in EV.lock().unwrap().iter() {
        s.push_str(&format!("E {t} {id} {k} {a} {b} {c}\n"));
    }
    let _ = std::fs::write(p, s);
}
