//! No NCBI counterpart (scheduling only): the steps of a hand-over in item order, for the drivers of a
//! pass (`x_bnstream.rs`, `database/x_db_stream.rs`, and the loops without a pool, which hand each item
//! over at once).

/// No NCBI counterpart (scheduling only): the hand-over in item order of results `R` of items `I` (an
/// index, or a database's ordinal id). A closure hands each item over at once.
pub(super) trait InOrder<I, R>: Send {
    /// An item that is settled and not yet saved.
    type Settled: Send;
    type Finish: Finish<I, R, Self::Settled>;

    /// What finishes the items whose `settle_next` says so.
    fn finisher(&self) -> Self::Finish;

    /// Settles and saves item `i`: every item before it is saved, and it has no finish.
    fn hand_over(&mut self, i: I, found: R);

    /// What of item `i` needs the items before it settled: what is left of it, and whether that has
    /// work for `finisher`.
    fn settle_next(&mut self, i: I, found: R) -> (Self::Settled, bool);

    /// Saves item `i`, finished: every item before it is saved.
    fn save(&mut self, i: I, settled: Self::Settled);
}

/// No NCBI counterpart (scheduling only): the work of settled items that needs no order: any thread,
/// several items at once.
pub(super) trait Finish<I, R, U>: Sync + Send {
    /// Whether `found` has such work, and so goes through `InOrder::settle_next`.
    fn has_finish(&self, found: &R) -> bool;

    /// Does that work of item `i`; nothing where there is none (`InOrder::settle_next`).
    fn finish(&self, i: I, settled: &mut U);
}

/// The items of a closure have no finish.
pub(super) struct NoFinish;

impl<I, R> Finish<I, R, std::convert::Infallible> for NoFinish {
    fn has_finish(&self, _: &R) -> bool {
        false
    }

    fn finish(&self, _: I, settled: &mut std::convert::Infallible) {
        match *settled {}
    }
}

impl<I, R, F: FnMut(I, R) + Send + ?Sized> InOrder<I, R> for F {
    type Settled = std::convert::Infallible;
    type Finish = NoFinish;

    fn finisher(&self) -> NoFinish {
        NoFinish
    }

    fn hand_over(&mut self, i: I, found: R) {
        self(i, found);
    }

    fn settle_next(&mut self, _: I, _: R) -> (Self::Settled, bool) {
        unreachable!("no item has a finish")
    }

    fn save(&mut self, _: I, settled: Self::Settled) {
        match settled {}
    }
}
