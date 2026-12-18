# Fuzzing sdfrust

Coverage-guided fuzz targets for [cargo-fuzz](https://github.com/rust-fuzz/cargo-fuzz).
They complement the property tests in `tests/property_tests.rs`, which run on
stable Rust with every `cargo test`.

| Target | Property |
|---|---|
| `parse` | Every string parser returns `Ok` or `Err` on any input |
| `iterate` | Streaming iterators over raw bytes never panic and always terminate |
| `perceive` | Every descriptor, featurizer, fingerprint and writer accepts whatever the parsers accept |
| `roundtrip` | A parsed molecule that can be written reads back identical, and rewriting gives the same text |

```bash
rustup toolchain install nightly
cargo install cargo-fuzz --locked

cd fuzz
cargo +nightly fuzz run parse corpus/parse ../tests/test_data ../tests/test_data/parity -- \
    -max_total_time=300 -max_len=4096 -dict=formats.dict
```

A crash is saved under `fuzz/artifacts/<target>/`. Re-run it with
`cargo +nightly fuzz run <target> <file>`, fix the bug, and add the case to
`tests/regression_tests.rs` so it stays fixed on stable Rust.

The `Fuzz` workflow runs each target for five minutes every week and keeps
its corpus between runs.
