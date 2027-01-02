//! The buffer of a query batch's encoded contexts: kept from batch to batch, without a pass that
//! clears it for each batch that writes the kept block again.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:500-603
//! NCBI allocates the buffer of each batch and writes a sentinel beside every sequence as it writes
//! the sequence. So does this buffer: whoever writes a context writes the sentinels before it
//! (`context_bytes`), on the same thread, and the caller writes those after the last context
//! (`last_sentinels`). Only the bytes of the block that no batch has reached yet are cleared before
//! that, once. (Where `x_mapped_capacity` adds no room, so anywhere but on 64-bit glibc Linux, a
//! batch of 1 MiB or more takes a new block if its length is another one, and that is cleared.)
//!
//! LOSAT's batch loop keeps one buffer from batch to batch (LOSAT's memory). A buffer freed by each
//! batch leaves a hole of its size under the blocks allocated after it, and glibc raises its mmap
//! threshold to the size of the freed buffer: the next batch's buffer, a few KiB larger, did not
//! fit the hole once small blocks had split it, was mapped on its own, and the 8.5 MiB hole stayed
//! resident (31,168 cDNAs x 3 Mb, dc-megablast `-db`, 1 thread: +9.5 MiB in half the runs, set off
//! by the length of the output file's name). The kept buffer has the room of `x_mapped_capacity`,
//! so from 1 MiB glibc maps it and its free leaves the threshold as it is. A batch takes the kept
//! room while it is long enough and no longer than the larger of the batch's own room and that of
//! 1 MiB (glibc's 32 MiB ceiling and a page; 1 MiB elsewhere), and otherwise takes a new block: a
//! batch below 1 MiB writes the mapped buffer of a longer batch again, while a batch shorter than
//! one past the ceiling does not keep that batch's buffer. So the kept pages beyond a batch's length
//! are at most 32 MiB, and pages fault once, when a batch first writes them. (Taking a new block for
//! each batch below 1 MiB mapped the buffer again for each longer batch after it: the cDNAs above,
//! 16 threads: 18 maps of 32 MiB instead of 1, +40,000 minor faults, +5 % wall.)

use std::ops::{Deref, DerefMut, Range};

use super::NUCL_SENTINEL;
use crate::utils::x_mapped::{x_mapped_capacity, X_MAPPED_FROM};

/// The query buffer of a batch, which reads as its bytes: the room that the batch loop keeps, and
/// how much of it the batch takes.
#[derive(Default)]
pub(super) struct QueryBuffer {
    /// The room is the capacity. The initialised bytes are those of the longest batch written here,
    /// so the pages past them are not touched.
    room: Vec<u8>,
    /// The batch's bytes. Initialised bytes past them are those of other batches and are not read.
    length: usize,
}

impl QueryBuffer {
    /// The `length` bytes of a batch. They hold what the room held: the caller writes every one of
    /// them (`context_bytes` and `last_sentinels`).
    pub(super) fn start(&mut self, length: usize) -> &mut [u8] {
        let room = x_mapped_capacity(length, 1);
        if self.room.capacity() < length
            || self.room.capacity() > room.max(x_mapped_capacity(X_MAPPED_FROM, 1))
        {
            // The old contents are not kept: the old block is freed first, then a new one, not a
            // copy.
            drop(std::mem::take(&mut self.room));
            self.room = Vec::with_capacity(room);
        }
        if self.room.len() < length {
            // Not `vec![0; room]`: where the block does not come fresh from the system, that
            // clears, and makes resident, the whole room.
            self.room.resize(length, 0);
        }
        self.length = length;
        let bytes = &mut self.room[..length];
        // A byte that no one writes is then no letter and no sentinel, whatever the batch before
        // was.
        #[cfg(debug_assertions)]
        bytes.fill(0xA5);
        bytes
    }
}

#[cfg(test)]
impl QueryBuffer {
    /// The kept block: its address and its room.
    pub(super) fn block(&self) -> (*const u8, usize) {
        (self.room.as_ptr(), self.room.capacity())
    }
}

impl Deref for QueryBuffer {
    type Target = [u8];

    fn deref(&self) -> &[u8] {
        &self.room[..self.length]
    }
}

impl DerefMut for QueryBuffer {
    fn deref_mut(&mut self) -> &mut [u8] {
        &mut self.room[..self.length]
    }
}

/// The place of a context in `bytes`, where `range` is, to write its letters into. The bytes
/// between what is written so far (`written` bytes from the start) and the context become sentinels.
/// In any order of the contexts every byte below `written` is a letter or a sentinel; a context
/// placed there writes over it, as in a buffer filled with sentinels first.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:500-603
pub(super) fn context_bytes<'b>(
    bytes: &'b mut [u8],
    written: &mut usize,
    range: Range<usize>,
) -> &'b mut [u8] {
    if *written + 1 == range.start {
        // one sentinel between two contexts, as a batch lays them out: no call
        bytes[*written] = NUCL_SENTINEL;
    } else if *written < range.start {
        bytes[*written..range.start].fill(NUCL_SENTINEL);
    }
    *written = range.end.max(*written);
    &mut bytes[range]
}

/// The bytes after the last context become sentinels.
pub(super) fn last_sentinels(bytes: &mut [u8], written: usize) {
    bytes[written..].fill(NUCL_SENTINEL);
}
