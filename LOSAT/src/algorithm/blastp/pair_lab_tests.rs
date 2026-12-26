use super::*;
fn events(h: &[i32], until: i32, delay: i32) -> Vec<(i32, i32)> {
    let mut e = DiagStruct::clear(40);
    if until >= 0 {
        e.set_flag(1);
        e.set_last_hit(until + 40);
    }
    let mut out = Vec::new();
    for &s in h {
        if let Some((p, _)) = x_test_hit(&mut e, s, 40, 40, 3) {
            out.push((p, s));
            e.set_flag(u32::from(delay != 0));
            e.set_last_hit(s + 40 + delay);
        }
    }
    out
}
#[test]
fn pair_lab_overlap() {
    for n in 0..=5 {
        for mut bits in 0..8usize.pow(n) {
            let mut h = vec![0i32];
            for _ in 0..n {
                h.push(*h.last().unwrap() + [1, 2, 3, 4, 38, 39, 40, 41][bits % 8]);
                bits /= 8;
            }
            let mut keep = vec![];
            for &a in &h {
                for &b in &h {
                    let d = b - a;
                    if !(3..40).contains(&d) {
                        continue;
                    }
                    keep.extend([a, b]);
                    if d == 3 {
                        keep.push(a + 1);
                    }
                    if d <= 4 {
                        keep.push(a + 2);
                    }
                    for k in 40 - d..=2 {
                        keep.extend([a - k, b + k]);
                    }
                }
            }
            let back: Vec<_> = h.iter().filter(|p| keep.contains(p)).copied().collect();
            for until in [-1, 0, 1, 2, 3, 39, 40, 41, 78] {
                for delay in [0, 1, 4, 40, 83] {
                    assert_eq!(events(&h, until, delay), events(&back, until, delay));
                }
            }
        }
    }
}
