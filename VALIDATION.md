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
| Perception | RDKit | aromaticity, hybridization, conjugation, implicit H, ring membership, chiral tags |
| Charges | RDKit, OpenBabel | Gasteiger partial charges |
| Fingerprints | RDKit | Morgan/ECFP bits at radius 2 and 3 |
| GNN features | `ogb.utils.features` | all 9 atom and 3 bond features |
| Robustness | — | 17 edge cases (malformed records, huge counts, non-ASCII input, limits) |

The corpus is the repository's test files, 61 hand-picked edge-case molecules
(with and without explicit hydrogens), the first 5,000 NCI SMILES bundled with
RDKit, and RDKit's EGFR and CDK2 ligand sets: 4,553 molecules, 113,318 atoms.

### Current agreement

On that corpus sdfrust agrees with RDKit 2025.09.5 and ogb 1.3.6 on **every
value of every feature** (44 features, no disagreements). The full table is in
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
