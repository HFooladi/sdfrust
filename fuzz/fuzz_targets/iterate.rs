//! Streaming iterators over raw bytes (including invalid UTF-8) never panic
//! and always terminate: an iterator may yield errors, but each item must
//! consume input, so it cannot yield more items than the input has lines.
#![no_main]

use libfuzzer_sys::fuzz_target;
use std::io::Cursor;

fn drain<T, E>(name: &str, iter: impl Iterator<Item = Result<T, E>>, limit: usize) {
    let yielded = iter.take(limit + 1).count();
    assert!(
        yielded <= limit,
        "{name} iterator yielded more than {limit} items and may never end"
    );
}

fuzz_target!(|data: &[u8]| {
    // One item per line at most, plus one for a final unterminated record
    let limit = data.iter().filter(|&&b| b == b'\n').count() + 2;
    drain("SDF", sdfrust::SdfIterator::new(Cursor::new(data)), limit);
    drain(
        "V3000",
        sdfrust::SdfV3000Iterator::new(Cursor::new(data)),
        limit,
    );
    drain("MOL2", sdfrust::Mol2Iterator::new(Cursor::new(data)), limit);
    drain("XYZ", sdfrust::XyzIterator::new(Cursor::new(data)), limit);
});
