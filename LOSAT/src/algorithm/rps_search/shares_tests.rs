use super::*;
use crate::utils::threading::with_search_pool;

// The results come in the order of the numbers and the first error of that order is the one
// reported, at every number of threads; the scratches go back to the list, no more than threads.
#[test]
fn the_results_and_the_first_error_come_in_order_at_every_thread_count() {
    for threads in [1, 2, 8] {
        with_search_pool(threads, "RPSBLAST", |pool| {
            let free = FreeList::new();
            let shares = ProfileShares { pool, free: &free };
            let all = shares.each(500, |_, index| Ok(index)).unwrap();
            assert_eq!(all, (0..500).collect::<Vec<_>>());
            assert!(shares.each(0, |_, index| Ok(index)).unwrap().is_empty());
            for _ in 0..20 {
                let error = shares.each(500, |_, index| {
                    anyhow::ensure!(index < 40, "number {index}");
                    Ok(index)
                });
                assert_eq!(error.unwrap_err().to_string(), "number 40");
            }
            let kept = free.0.lock().unwrap().len();
            assert!((1..=threads).contains(&kept), "{kept} of {threads}");
            Ok(())
        })
        .unwrap();
    }
}
