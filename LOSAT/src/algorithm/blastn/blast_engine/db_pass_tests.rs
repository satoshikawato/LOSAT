use super::Counts;

thread_local! {
    /// The switch for the searches of this thread (`None`: the variable's).
    pub(super) static ON: std::cell::Cell<Option<bool>> = const { std::cell::Cell::new(None) };
    /// What the passes of each search of this thread did, in the order of the searches' ends.
    pub(super) static SEEN: std::cell::RefCell<Vec<Counts>> =
        const { std::cell::RefCell::new(Vec::new()) };
}
