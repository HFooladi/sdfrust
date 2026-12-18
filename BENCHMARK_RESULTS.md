# sdfrust Benchmark Results

This document contains performance benchmark results for sdfrust, comparing it against Python-based alternatives.

## Quick Summary: sdfrust vs RDKit on the same molecules

Measured with `sdfrust-python/benchmarks/speed_vs_rdkit.py`: both libraries are
called from Python on the same SDF text, single-threaded, best of 5 runs.
Dataset: 1,999 PDBbind 2024 ligands (61 atoms on average, hydrogens explicit).
sdfrust 0.8.0, RDKit 2025.09.5, ogb 1.3.6, Python 3.11, AMD EPYC 7713.

| Task | sdfrust (mol/s) | RDKit (mol/s) | sdfrust vs RDKit |
|---|---|---|---|
| Parse SDF (RDKit with `sanitize=False`) | 52,400 | 8,700 | 6.0x faster |
| Parse + rings, aromaticity, hybridization, conjugation (RDKit with `sanitize=True`) | 6,000 | 4,000 | 1.5x faster |
| OGB atom + bond features (`ogb.utils.features` on RDKit molecules) | 2,200 | 2,150 | the same |
| ECFP4 / Morgan fingerprint, 2048 bits | 8,500 | 11,400 | 1.3x slower |
| Gasteiger charges | 8,300 | 22,700 | 2.7x slower |

sdfrust is faster where the work is reading text and walking the graph, and
slower than RDKit's C++ at Gasteiger charges and Morgan fingerprints. Whether
the two libraries compute the *same* values is a separate question, answered
in [VALIDATION.md](VALIDATION.md): on these features they do.

```bash
cd sdfrust-python && source .venv/bin/activate
python benchmarks/speed_vs_rdkit.py                 # RDKit's bundled EGFR/CDK2 ligands
PDBBIND_2024_DIR=/path/to/PDBbind_2024 python benchmarks/speed_vs_rdkit.py --pdbbind 2000
```

The throughput figures further down (200,000+ molecules/s) are for the Rust
API on five-atom synthetic molecules and are not comparable with this table.

## Running the Benchmarks

### Rust Benchmarks (Criterion)

```bash
# Run all Rust benchmarks
cargo bench

# Run specific benchmark
cargo bench --bench sdf_parse_benchmark
cargo bench --bench mol2_parse_benchmark
cargo bench --bench roundtrip_benchmark

# View HTML report
open target/criterion/report/index.html
```

### Quick Example Benchmark

```bash
# Run the example benchmark for quick results
cargo run --release --example benchmark
```

### Full Comparison Suite

```bash
# Run all benchmarks including Python comparison
cd benches/comparison
./run_all.sh

# With custom molecule count
./run_all.sh 100000
```

## Benchmark Groups

### SDF Parsing (`sdf_parse_benchmark`)

| Group | Benchmark | Description |
|-------|-----------|-------------|
| `parse_single` | `methane_5_atoms` | Parse single small molecule |
| `parse_single` | `aspirin_21_atoms` | Parse single medium molecule |
| `parse_single` | `synthetic_chain/N` | Parse synthetic N-atom chains (10-1000) |
| `parse_multi` | `methane_molecules/N` | Parse N molecules (10-10000) |
| `parse_iterator` | `iterator_methane/N` | Streaming parse N molecules |
| `parse_real_files` | Various | Parse real PubChem molecules |

### MOL2 Parsing (`mol2_parse_benchmark`)

| Group | Benchmark | Description |
|-------|-----------|-------------|
| `mol2_parse_single` | `methane_5_atoms` | Parse single MOL2 molecule |
| `mol2_parse_single` | `benzene_12_atoms` | Parse aromatic MOL2 molecule |
| `mol2_parse_multi` | `methane_molecules/N` | Parse N MOL2 molecules |
| `mol2_parse_iterator` | `iterator_methane/N` | Streaming parse MOL2 |

### Roundtrip (`roundtrip_benchmark`)

| Group | Benchmark | Description |
|-------|-----------|-------------|
| `roundtrip_single` | Various | Parse + write cycle |
| `write_only` | `write_molecule/N` | Write pre-built molecules |
| `molecule_operations` | `formula`, `centroid`, etc. | Molecule operations |
| `property_operations` | `property_get`, `property_set` | Property access |

## Baseline Results

From `cargo run --release --example benchmark`:

```
=== sdfrust Performance Benchmark ===

--- Benchmark: Parse Simple Molecules ---
  Parsed 10000 molecules in 40.79ms
  Average: 4079 ns/molecule
  Rate: 245,145 molecules/sec

--- Benchmark: Parse + Write Round-trip ---
  Round-tripped 5000 molecules in 309.86ms
  Average: 61971 ns/molecule
  Rate: 16,136 round-trips/sec

--- Benchmark: Large Molecule Operations ---
  Formula calculation: 50.63ms for 10000 iterations (5063 ns/call)
  Centroid calculation: 2.68ms for 10000 iterations (268 ns/call)
  Neighbor lookup: 2.13ms for 10000 iterations (213 ns/call)
  Element counts: 94.07ms for 10000 iterations (9407 ns/call)

--- Benchmark: Multi-molecule File ---
  Parsed 100,000 molecules in 493.56ms
  Average: 4936 ns/molecule
  Rate: 202,609 molecules/sec

--- Benchmark: Property Access ---
  Property lookup: 5.13ms for 100000 iterations (51 ns/call)
  Property set: 23.51ms for 100000 iterations (235 ns/call)
```

## Comparison Methodology

### Tools Compared

1. **sdfrust (Rust)**: This library
2. **RDKit (Python)**: Industry standard cheminformatics toolkit
3. **Pure Python**: Simple line-by-line SDF parser

### Metrics

| Metric | Description | Measurement |
|--------|-------------|-------------|
| Throughput | Molecules parsed per second | `molecules / elapsed_time` |
| Peak Memory | Maximum RSS during parsing | `/proc/self/statm` (Rust), `psutil` (Python) |
| First Molecule Latency | Time to return first molecule | `time_to_first_result` |

### Test Environment

Benchmarks should be run on:
- Release builds (`--release` for Rust)
- Fresh interpreter (for Python)
- Multiple iterations for statistical significance
- Same machine for comparison

## Expected Performance

Based on implementation characteristics:

| Scenario | Expected sdfrust Performance |
|----------|------------------------------|
| Small molecules (5 atoms) | >200,000 mol/s |
| Medium molecules (20 atoms) | >150,000 mol/s |
| Large molecules (100 atoms) | >50,000 mol/s |
| Multi-molecule streaming | >200,000 mol/s |

### Why sdfrust is Fast

1. **Zero-copy parsing**: Strings are borrowed where possible
2. **No GIL**: Full CPU utilization without interpreter lock
3. **Stack allocation**: Small values don't hit the heap
4. **Cache-friendly**: Linear memory access patterns
5. **Compile-time optimizations**: Aggressive inlining and SIMD

## Reproducing Results

### Requirements

- Rust 1.85+ with `cargo bench`
- Python 3.10+ with RDKit and psutil
- `uv` package manager (optional, for Python environment)

### Steps

1. Build in release mode:
   ```bash
   cargo build --release
   ```

2. Run Criterion benchmarks:
   ```bash
   cargo bench
   ```

3. Run Python comparison:
   ```bash
   cd benches/comparison
   ./run_all.sh
   ```

4. View results:
   - Criterion: `target/criterion/report/index.html`
   - Comparison: `BENCHMARK_RESULTS.md` (regenerated)

## Real-World Validation: PDBbind 2024

The library has been validated against the PDBbind 2024 dataset, which contains real-world ligand SDF files from protein-ligand crystal structures.

| Metric | Value |
|--------|-------|
| Total files | 27,670 |
| Success rate | 100.00% |
| Throughput | ~14,000 files/sec |
| Parse time | ~2s (release build) |

### Per Year-Range Breakdown

| Range | Files | Success |
|-------|-------|---------|
| 1981-2000 | 1,234 | 100% |
| 2001-2010 | 6,213 | 100% |
| 2011-2020 | 15,455 | 100% |
| 2021-2023 | 4,483 | 100% |

### Molecule Statistics

- Atoms: min=6, max=370, avg=60.6
- Bonds: min=5, max=380, avg=62.6
- 20 distinct elements observed (H, C, O, N, S, F, P, Cl, Br, B, I, Se, Fe, Ru, Si, Ir, Co, As, Cu, V)

To reproduce:

```bash
PDBBIND_2024_DIR=/path/to/PDBbind_2024 cargo test --release pdbbind_benchmark -- --ignored --nocapture
```

## Historical Results

Results will be tracked here as the library evolves:

| Version | Date | Parse Rate | Notes |
|---------|------|------------|-------|
| 0.1.0 | 2025-01 | ~200-245K mol/s | Initial baseline with Criterion benchmarks |
| 0.2.0 | 2026-01 | ~200-245K mol/s | MOL2 support, comprehensive testing |

## Contributing

When adding new features, please:
1. Add appropriate benchmarks
2. Run `cargo bench` to check for regressions
3. Update this document if results change significantly
