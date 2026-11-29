//! Adapter checks against the existing concrete amino-acid LUT and its occurrence order.
use super::*;

// No NCBI counterpart: tests of the process-wide construction reservation run serially.
static TEST_LOCK: std::sync::Mutex<()> = std::sync::Mutex::new(());

// No NCBI counterpart: deterministic fixture; the original table supplies the event oracle.
fn fixture(threshold: i32) -> (BlastAaLookupTable, Vec<u8>, Vec<(i32, i32)>, Vec<u8>) {
    let query: Vec<u8> = (0..72).map(|i| 1 + ((i * 13 + i / 7) % 20) as u8).collect();
    // Nonmonotone query lookup segments deliberately exercise insertion order. Subject scan
    // order stays monotone. The segments do not overlap.
    let locations = vec![(39, 71), (0, 28)];
    let context = super::super::QueryContext {
        q_idx: 0,
        frame: 0,
        aa_seq: query.clone(),
        aa_seq_nomask: None,
        aa_len: query.len(),
        orig_len: query.len(),
        frame_base: 0,
        is_valid: true,
        karlin_params: crate::stats::KarlinParams::default(),
    };
    let mut encoded = query.clone();
    encoded.push(0);
    let built = super::super::build_ncbi_lookup_from_prepared(
        encoded,
        locations.clone(),
        vec![context],
        threshold,
        false,
        1,
        None,
    );
    let mut table = match built {
        super::super::XBxTable::Wide(table) => table,
        super::super::XBxTable::Narrow(_) => panic!("fixture requested a wide table"),
    };
    table.x_pair = Some(build_inner(&query, &locations, threshold).expect("small pair index"));
    let mut subject: Vec<u8> = (0..340)
        .map(|i| 1 + ((i * 17 + i / 11) % 20) as u8)
        .collect();
    subject[220..292].copy_from_slice(&query);
    (table, query, locations, subject)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:83-114
// Test-only full-H enumeration, then a separate adjacent-event isolation filter.
fn retained(table: &BlastAaLookupTable, subject: &[u8]) -> Vec<(u32, u32)> {
    let mut events = Vec::new();
    for s in 0..subject.len() - 2 {
        for &q in hits(table, &[], word(&subject[s..s + 3]) as usize) {
            events.push((q as u32, s as u32));
        }
    }
    let ring = (table.query_length as usize + 40).next_power_of_two();
    let mut previous = vec![usize::MAX; ring];
    let mut keep = vec![false; events.len()];
    for (i, &(q, s)) in events.iter().enumerate() {
        let cell = q.wrapping_sub(s) as usize & (ring - 1);
        let before = previous[cell];
        if before != usize::MAX && s - events[before].1 < 40 {
            keep[before] = true;
            keep[i] = true;
        }
        previous[cell] = i;
    }
    events
        .into_iter()
        .zip(keep)
        .filter_map(|(event, kept)| kept.then_some(event))
        .collect()
}

#[test]
fn adapter_preserves_real_lookup_order_and_compact_rank() {
    let _serial = TEST_LOCK.lock().expect("adapter test lock");
    for threshold in [0, 11, 50] {
        let (mut table, _, _, subject) = fixture(threshold);
        let expected = retained(&table, &subject);
        assert!(
            !expected.is_empty(),
            "fixture must exercise retained endpoints"
        );
        let mut actual = Vec::new();
        assert!(scan(0, &table, &[], &subject, subject.len(), 40, |q, s| {
            actual.push((q, s))
        }));
        assert_eq!(actual, expected, "ordinary table, threshold {threshold}");
        let mut total = 0;
        let rank: Vec<u32> = table
            .pv
            .iter()
            .map(|&bits| {
                let before = total;
                total += bits.count_ones();
                before
            })
            .collect();
        table.backbone = table
            .backbone
            .into_iter()
            .filter(|cell| cell.num_used > 0)
            .collect();
        actual.clear();
        assert!(scan(
            3,
            &table,
            &rank,
            &subject,
            subject.len(),
            40,
            |q, s| actual.push((q, s))
        ));
        assert_eq!(actual, expected, "compact table, threshold {threshold}");
    }
}

#[test]
fn adapter_declines_unrepresented_eligible_codes_and_duplicate_locations() {
    let _serial = TEST_LOCK.lock().expect("adapter test lock");
    let query = vec![1u8; 12];
    assert!(build_inner(&query, &[(0, 11), (2, 8)], 11).is_none());
    let mut unsupported = query.clone();
    unsupported[5] = 28;
    assert!(build_inner(&unsupported, &[(0, 11)], 11).is_none());
    unsupported[5] = 32; // Original LUT rejects words containing this code.
    assert!(build_inner(&unsupported, &[(0, 11)], 11).is_some());
}
