# How sdfrust is verified

sdfrust is checked against established toolkits rather than only against its
own expectations. This page says what is compared, how to reproduce it, and
where sdfrust knowingly differs.

## Differential testing against RDKit, OpenBabel and ogb

`sdfrust-python/benchmarks/compare_tools.py` runs every sdfrust feature that
has an equivalent in another toolkit on the same files and counts agreement
value by value:

| Area | Reference | What is compared |
|---|---|---|
| Parsing | RDKit | record count, atom and bond counts, formal charges, isotopes, radicals |
| Round trip | RDKit | sdfrust writes, RDKit reads back: atoms, bond orders, charges, isotopes, radicals |
| Descriptors | RDKit, OpenBabel | molecular weight, exact mass, formula, ring count, SSSR sizes, rotatable bonds |
| Perception | RDKit | aromaticity, hybridization, conjugation, implicit H, ring membership, smallest ring size, chiral tags, double-bond stereo |
| Charges | RDKit, OpenBabel | Gasteiger partial charges |
| Fingerprints | RDKit | Morgan/ECFP bits at radius 2 and 3 |
| GNN features | `ogb.utils.features` | all 9 atom and 3 bond features |
| XYZ | RDKit | RDKit writes, sdfrust reads: elements, coordinates, formula |
| MOL2 | OpenBabel, RDKit | OpenBabel writes, sdfrust reads (elements, bonds, formula; bond types and partial charges as RDKit reads the same text); sdfrust writes, OpenBabel reads back |
| Bond inference | source file, RDKit `rdDetermineBonds`, OpenBabel | connectivity recovered from coordinates alone |
| Robustness | — | 17 edge cases (malformed records, huge counts, non-ASCII input, limits) |

The corpus is the repository's test files, 61 hand-picked edge-case molecules
(with and without explicit hydrogens), the first 5,000 NCI SMILES bundled with
RDKit, and RDKit's EGFR and CDK2 ligand sets: 4,553 molecules, 113,318 atoms.

### Current agreement

On that corpus sdfrust agrees with RDKit 2025.09.5 and ogb 1.3.6 on **every
value of every feature**, and reads and writes MOL2 and XYZ consistently with
RDKit and OpenBabel on every molecule tried. Of the 59 features compared, the
only ones below 100% are bond inference (see below) and two OpenBabel
conventions. The full table is in
[`sdfrust-python/benchmarks/reports/latest.md`](sdfrust-python/benchmarks/reports/latest.md).

On a further 2,140 ligands from PDBbind 2024 (122,731 atoms), which contain
far messier structures, agreement with RDKit is:

| Feature | Agree | Total |
|---|---|---|
| Atom/bond counts, isotopes, radicals, MW, exact mass, formula, rings, rotatable bonds | all | 2,140 molecules |
| Aromaticity, implicit H, ring membership, conjugation | all | 122,731 atoms / 125,649 bonds |
| Chiral tags | 122,730 | 122,731 |
| Hybridization | 122,728 | 122,731 |
| Gasteiger charges | 122,582 | 122,611 |
| Formal charges, ECFP bits (per molecule) | 2,138 | 2,140 |

Each remaining difference is explained under [Known differences](#known-differences).
Report: [`pdbbind2024_sample2000.md`](sdfrust-python/benchmarks/reports/pdbbind2024_sample2000.md).

### Other formats and bond inference

For every 3D molecule with explicit hydrogens (474 in the main corpus, 2,043
PDBbind ligands) the molecule is written to XYZ by RDKit and read by sdfrust;
for a subset (150 and 300; each needs several OpenBabel runs) it also goes
through MOL2 in both directions.

| Check | Main corpus | PDBbind sample |
|---|---|---|
| XYZ elements, coordinates, formula | 474 / 474 | 2,043 / 2,043 |
| MOL2 written by OpenBabel: elements, bonds, formula | 150 / 150 | 300 / 300 |
| …bond types and partial charges equal to RDKit's reading of the same text | 150 / 150 | 300 / 300 |
| MOL2 written by sdfrust: OpenBabel reads the same atoms and bonds | 150 / 150 | 300 / 300 |
| Inferred bonds equal to the bonds in the source file | 471 / 474 | 2,018 / 2,043 |
| Inferred bonds equal to RDKit `DetermineConnectivity` | 473 / 474 | 2,032 / 2,043 |
| Inferred bonds equal to OpenBabel | 147 / 150 | 294 / 300 |

Bond inference is the one feature here that is a heuristic rather than a port,
so it is not expected to reach 100%: see [Known differences](#bond-inference).

### It is enforced in CI

The `Parity with RDKit, OpenBabel and ogb` job runs the comparison on every
pull request with pinned toolkit versions and fails if any feature disagrees
more often than [`parity_baseline.json`](sdfrust-python/benchmarks/parity_baseline.json)
allows, if an edge-case check fails, or if a feature stops being compared.
The baseline can only be loosened by editing that file in the same pull
request, where the change is visible in review.

### Reproduce it

```bash
cd sdfrust-python && source .venv/bin/activate
uv pip install rdkit==2025.9.5 && uv pip install --no-deps ogb==1.3.6   # obabel CLI optional
maturin develop --release --features numpy,gzip,geometry

# The CI gate
python benchmarks/compare_tools.py --rdkit-data --check benchmarks/parity_baseline.json

# A full report, optionally with PDBbind ligands or your own files
PDBBIND_2024_DIR=/path/to/PDBbind_2024 \
  python benchmarks/compare_tools.py --rdkit-data --pdbbind 2000 --extra my.sdf --label mine

# After an intended behaviour change
python benchmarks/compare_tools.py --rdkit-data --update-baseline benchmarks/parity_baseline.json
```

Cases that once disagreed are also pinned as plain Rust tests in
`tests/rdkit_parity_tests.rs`, so `cargo test` catches them without Python.

## Property-based tests

`tests/property_tests.rs` states invariants that must hold for any input and
checks each on 512 generated cases per `cargo test` run (set `PROPTEST_CASES`
for more; 30,000 cases per property take about 40 seconds in release mode):

| Property | Inputs |
|---|---|
| No parser panics; each returns `Ok` or `Err` | arbitrary Unicode, arbitrary bytes, random lines, format vocabulary, and valid files with 1–6 random edits |
| Every descriptor, featurizer, fingerprint and writer accepts whatever a parser accepts | the same inputs, plus random molecules |
| Write then read gives the same molecule (name, elements, coordinates, charges, bonds, properties) | random molecules through V2000, V3000 and MOL2 |
| Writing what was read reproduces the text exactly | the same |
| V2000 and V3000 copies of a molecule get identical formula, rings, aromaticity, hybridization, chirality and ECFP bits | random molecules |

Failing cases are stored in `tests/property_tests.proptest-regressions` and
replayed first on every later run.

## Consistency

**Golden file.** `tests/golden/features.txt` records every descriptor and
feature (formula, masses, rings, implicit H, aromaticity, conjugation,
hybridization, chirality, Gasteiger charges, ECFP bits, OGB atom and bond
features) of the 31 molecules in the test data. `cargo test` fails on any
difference, on Linux, Windows and macOS and on the minimum supported Rust
version, so a change in output is always a visible diff of that file:

```bash
UPDATE_GOLDEN=1 cargo test --test golden_tests && git diff tests/golden/features.txt
```

**Rust and Python agree.** `sdfrust-python/tests/test_golden.py` rebuilds the
same text through the Python bindings and compares it with the same file.

**Representation does not matter.** `tests/invariance_tests.rs` checks, for
every test molecule under random permutations and motions, that

- renumbering atoms and reordering bonds permutes per-atom and per-bond
  results and changes nothing else (which atoms are stereocentres included;
  the CW/CCW label itself is defined by neighbour order, as in RDKit);
- rotating and translating the coordinates changes nothing, including
  inferred bonds;
- mirroring swaps CW and CCW on every stereocentre and changes nothing else;
- reading the molecule back from V2000, V3000 or MOL2 gives identical results.

**What each format can hold.** SDF V2000 and V3000 round-trip everything
sdfrust models. MOL2 has no field for formal charges, isotopes, radicals or
wedge bonds, and expects every hydrogen as an explicit atom; XYZ holds only
elements and coordinates. Writing to those formats drops what they cannot
express.

## Fuzzing

`fuzz/` holds four [cargo-fuzz](https://github.com/rust-fuzz/cargo-fuzz)
targets (`parse`, `iterate`, `perceive`, `roundtrip`) that use coverage
feedback to reach parser states random generation does not. The `Fuzz`
workflow runs each for five minutes every week and keeps its corpus between
runs; see [`fuzz/README.md`](fuzz/README.md) to run them locally.

Every defect found this way is fixed and pinned in `tests/regression_tests.rs`.

## Speed

Agreement says nothing about speed, so that is measured separately, on the
same molecules through the Python bindings of both libraries
(`sdfrust-python/benchmarks/speed_vs_rdkit.py`). sdfrust is faster at parsing
and perception and slower at Gasteiger charges and fingerprints; the numbers
are in [BENCHMARK_RESULTS.md](BENCHMARK_RESULTS.md).

## Real-world corpus

All 27,670 ligand SDF files of PDBbind 2024 parse without error:

```bash
PDBBIND_2024_DIR=/path/to/PDBbind_2024 cargo test --release pdbbind_benchmark -- --ignored --nocapture
```

## Known differences

### From RDKit

**sdfrust reports the molecule as the file states it; RDKit normalises some
groups first.** RDKit's sanitisation rewrites a pentavalent nitrogen drawn with
a neutral `N=O` (nitro groups, N-oxides) to the charge-separated `[N+]–[O-]`.
sdfrust does not edit the molecule, so for such files formal charges, the N–O
bond type, Gasteiger charges and ECFP bits differ. Aromaticity, hybridization
and conjugation still agree. Seen in 2 of 2,140 PDBbind ligands (1ksn, 1mue).

**Hybridization of four-coordinate atoms RDKit tagged as chiral.** When RDKit
reads 3D coordinates it marks any non-planar four-coordinate atom as SP3 before
looking at its electrons. sdfrust derives hybridization from topology alone, as
RDKit itself does when the same molecule comes from SMILES. A four-coordinate
S(IV) is therefore SP3D in sdfrust and SP3 in RDKit-from-3D. Seen on 3 atoms
(1epq, 1yyy, 1zzz), which also shifts their Gasteiger charges.

**Pseudo-asymmetric centres.** An atom whose two substituents differ only in
the configuration of their own stereocentres is left `Unspecified`; RDKit
re-ranks after assigning stereo and tags it. Seen on 1 atom (1j5i). The same
ranking difference can flip E/Z on a double bond whose substituents tie
constitutionally (1 bond, 1fd0).

**Molecules RDKit rejects.** sdfrust parses files with valences RDKit refuses
(1 PDBbind ligand, 1lvk). Check `implicit_hydrogen_count` and formal charges
yourself if your pipeline depends on valence sanity.

### Bond inference

`infer_bonds` bonds two atoms that are closer than the sum of their covalent
radii plus 0.45 Å, and gives each hydrogen only its closest partner. It cannot
match the source file where the file's own bonds do not follow from distances:

- **Metal contacts.** Ligands drawn without bonds to a metal that sits at
  bonding distance (Fe–O, V–O) get those bonds (most of the PDBbind cases).
- **Distorted coordinates.** Crystal-structure ligands with a hydrogen 0.25–0.9 Å
  from a second atom, or heavy atoms squeezed to bonding distance (S···S at
  2.05 Å drawn as non-bonded), and the hand-written test files with schematic
  geometry.

RDKit and OpenBabel use different radii and rules and disagree with the source
file about as often on the same molecules. Use the bonds from the file when it
has them.

### From OpenBabel

OpenBabel is a second opinion, not the specification: where RDKit and
OpenBabel disagree, sdfrust follows RDKit.

- **Formula text.** Charges are written `Fe+2` (OpenBabel: `Fe++`), deuterium
  is counted as H (OpenBabel: `D`), and carbon-free formulas follow RDKit's
  element order (`H6Cl2N2Pt`; OpenBabel: `Cl2H6N2Pt`). Molecular weights agree
  to 0.05 Da on every molecule.
- **Gasteiger charges.** OpenBabel's implementation gives different values for charged and
  aromatic atoms; about 72–81% of atoms agree within 0.02 e. sdfrust matches
  RDKit's implementation to 0.02 e on every atom of the main corpus.

## Verifying a change yourself

Before changing any perception code (aromaticity, hybridization, conjugation,
chirality, Gasteiger, rotatable bonds, ECFP, OGB features), run the gate above.
RDKit's behaviour is the specification for these features: a change that lowers
agreement needs a reason written down here.
