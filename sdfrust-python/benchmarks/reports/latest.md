# sdfrust comparison: latest

Files: 140 · RDKit 2025.09.5 · OpenBabel: True · ogb: True

## Edge-case checks

| Check | Result | Got | Expected |
|---|---|---|---|
| V3000 via parse_sdf_string gives atoms (or error), not empty | PASS | `6` | `6` |
| Mixed V2000+V3000 file parses both records | PASS | `[21, 6]` | `[21, 6]` |
| Trailing blank line after $$$$ | PASS | `1` | `1` |
| Iterator recovers after malformed record | PASS | `2` | `2` |
| Non-ASCII junk raises an error, not a panic | PASS | `True` | `True` |
| Huge V3000 count raises an error, not an abort | PASS | `True` | `True` |
| MOL2 'am' bond is single, not aromatic | PASS | `'single'` | `'single'` |
| MOL2 partial charges not rounded into formal charges | PASS | `[0, 0, 0, 0]` | `[0, 0, 0, 0]` |
| Charges +1 and +4 survive write -> RDKit read | PASS | `[1, 4]` | `[1, 4]` |
| M ISO 13 round-trips (RDKit -> sdfrust -> RDKit) | PASS | `13` | `13` |
| M ISO 235 round-trips | PASS | `235` | `235` |
| M RAD doublet round-trips | PASS | `1` | `1` |
| V2000 writer with 1000 atoms errors or writes valid file | PASS | `'error'` | `'error'` |
| ecfp(n_bits=0) raises a clean error | PASS | `True` | `True` |
| add_bond with out-of-range index raises | PASS | `True` | `True` |
| Multi-member gzip reads all members | PASS | `2` | `2` |
| Property output is deterministic | PASS | `1` | `1` |

## Feature agreement with reference toolkits

| Feature | Agree | Total | % | MAE | Max err |
|---|---|---|---|---|---|
| atom.aromatic | 113318 | 113318 | 100.0 |  |  |
| atom.chiral_tag | 113318 | 113318 | 100.0 |  |  |
| atom.hybridization | 113318 | 113318 | 100.0 |  |  |
| atom.implicit_h | 113318 | 113318 | 100.0 |  |  |
| atom.in_ring | 113318 | 113318 | 100.0 |  |  |
| atom.smallest_ring | 113318 | 113318 | 100.0 |  |  |
| atom.total_degree | 113318 | 113318 | 100.0 |  |  |
| bond.aromatic | 115958 | 115958 | 100.0 |  |  |
| bond.conjugated | 115958 | 115958 | 100.0 |  |  |
| bond.in_ring | 115958 | 115958 | 100.0 |  |  |
| charge.gasteiger_vs_openbabel | 1299 | 1794 | 72.4 | 0.0277 | 0.7459 |
| charge.gasteiger_vs_rdkit | 106524 | 106524 | 100.0 |  |  |
| desc.exact_mass | 4553 | 4553 | 100.0 |  |  |
| desc.formula | 4553 | 4553 | 100.0 |  |  |
| desc.molecular_weight | 4553 | 4553 | 100.0 |  |  |
| desc.ring_count | 4553 | 4553 | 100.0 |  |  |
| desc.rotatable_bonds | 4553 | 4553 | 100.0 |  |  |
| desc.sssr_sizes | 4553 | 4553 | 100.0 |  |  |
| ecfp.morgan_bits_r2 | 4553 | 4553 | 100.0 |  |  |
| ecfp.morgan_bits_r3 | 4553 | 4553 | 100.0 |  |  |
| infer_bonds.vs_openbabel | 147 | 150 | 98.0 |  |  |
| infer_bonds.vs_rdkit | 473 | 474 | 99.8 |  |  |
| infer_bonds.vs_source | 471 | 474 | 99.4 |  |  |
| mol2.read.bond_orders_vs_rdkit | 150 | 150 | 100.0 |  |  |
| mol2.read.bond_pairs | 150 | 150 | 100.0 |  |  |
| mol2.read.elements | 150 | 150 | 100.0 |  |  |
| mol2.read.formula | 150 | 150 | 100.0 |  |  |
| mol2.read.partial_charges_vs_rdkit | 150 | 150 | 100.0 |  |  |
| mol2.write.bond_pairs | 150 | 150 | 100.0 |  |  |
| mol2.write.elements | 150 | 150 | 100.0 |  |  |
| mol2.write.openbabel_can_read | 150 | 150 | 100.0 |  |  |
| ogb.atom.aromatic | 113318 | 113318 | 100.0 |  |  |
| ogb.atom.atomic_num | 113318 | 113318 | 100.0 |  |  |
| ogb.atom.chirality | 113318 | 113318 | 100.0 |  |  |
| ogb.atom.degree | 113318 | 113318 | 100.0 |  |  |
| ogb.atom.formal_charge | 113318 | 113318 | 100.0 |  |  |
| ogb.atom.hybridization | 113318 | 113318 | 100.0 |  |  |
| ogb.atom.in_ring | 113318 | 113318 | 100.0 |  |  |
| ogb.atom.num_h | 113318 | 113318 | 100.0 |  |  |
| ogb.atom.radical_e | 113318 | 113318 | 100.0 |  |  |
| ogb.bond.bond_type | 115958 | 115958 | 100.0 |  |  |
| ogb.bond.conjugated | 115958 | 115958 | 100.0 |  |  |
| ogb.bond.stereo | 115958 | 115958 | 100.0 |  |  |
| openbabel.formula | 128 | 135 | 94.8 |  |  |
| openbabel.molecular_weight | 135 | 135 | 100.0 | 0.0025 | 0.012 |
| parse.atom_count | 4553 | 4553 | 100.0 |  |  |
| parse.bond_count | 4553 | 4553 | 100.0 |  |  |
| parse.formal_charges | 4553 | 4553 | 100.0 |  |  |
| parse.isotopes | 4553 | 4553 | 100.0 |  |  |
| parse.radical_electrons | 4553 | 4553 | 100.0 |  |  |
| parse.record_count | 140 | 140 | 100.0 |  |  |
| roundtrip.atom_count | 4553 | 4553 | 100.0 |  |  |
| roundtrip.bond_orders | 4553 | 4553 | 100.0 |  |  |
| roundtrip.formal_charges | 4553 | 4553 | 100.0 |  |  |
| roundtrip.isotopes | 4553 | 4553 | 100.0 |  |  |
| roundtrip.radicals | 4553 | 4553 | 100.0 |  |  |
| xyz.coordinates | 474 | 474 | 100.0 |  |  |
| xyz.elements | 474 | 474 | 100.0 |  |  |
| xyz.formula | 474 | 474 | 100.0 |  |  |

ECFP pairwise-similarity Spearman vs RDKit Morgan (r=2, 2048): **1.0** over 79800 pairs

## Largest numeric errors

- **charge.gasteiger_vs_openbabel**: `v3000_charged.sdf#0 atom 0` -0.3689 vs 0.377; `glycine_zw__h.sdf#0 atom 0` -0.3528 vs 0.3852; `tetramethylammonium__noh.sdf#0 atom 1` -0.3334 vs 0.3843
- **charge.gasteiger_vs_rdkit**: `z_2_butene__noh.sdf#0 atom 3` -0.047 vs -0.047; `z_2_butene__noh.sdf#0 atom 2` -0.0919 vs -0.0919; `z_2_butene__noh.sdf#0 atom 1` -0.0919 vs -0.0919
- **desc.exact_mass**: `first_5K__noh.sdf#1986` 828.3638 vs 828.3638; `first_5K__noh.sdf#1994` 716.2386 vs 716.2386; `first_5K__noh.sdf#1812` 828.3638 vs 828.3638
- **desc.molecular_weight**: `z_2_butene__noh.sdf#0` 56.108 vs 56.108; `z_2_butene__h.sdf#0` 56.108 vs 56.108; `v3000_stereo.sdf#0` 147.374 vs 147.374
- **openbabel.molecular_weight**: `imatinib__noh.sdf#0` 493.615 vs 493.603; `imatinib__h.sdf#0` 493.615 vs 493.603; `sildenafil__noh.sdf#0` 474.587 vs 474.576

## Sample disagreements

### charge.gasteiger_vs_openbabel
- `acetaminophen.sdf#0 atom 2`: sdfrust=`-0.3263` reference=`-0.2857`
- `v3000_benzene.sdf#0 atom 0`: sdfrust=`-0.0623` reference=`0.0`
- `v3000_benzene.sdf#0 atom 1`: sdfrust=`-0.0623` reference=`0.0`
- `v3000_benzene.sdf#0 atom 2`: sdfrust=`-0.0623` reference=`0.0`
- `v3000_benzene.sdf#0 atom 3`: sdfrust=`-0.0623` reference=`0.0`
- `v3000_benzene.sdf#0 atom 4`: sdfrust=`-0.0623` reference=`0.0`
- `v3000_benzene.sdf#0 atom 5`: sdfrust=`-0.0623` reference=`0.0`
- `v3000_charged.sdf#0 atom 0`: sdfrust=`-0.3689` reference=`0.377`

### infer_bonds.vs_openbabel
- `v3000_stereo.sdf#0`: sdfrust=`[(0, 1), (0, 2), (0, 3), (0, 4), (1, 2)]` reference=`[(0, 1), (0, 2), (0, 3), (0, 4)]`
- `cisplatin__h.sdf#0`: sdfrust=`[(0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 3), (3, 4), (3, 5), (3, 6), (3, 7), (3, 8), (3, 9), (3, 10)]` reference=`[(1, 3), (1, 8), (2, 9)]`
- `paclitaxel_core__h.sdf#0`: sdfrust=`[(0, 1), (0, 42), (0, 43), (0, 44), (1, 2), (1, 37), (2, 3), (2, 39), (3, 4), (3, 8), (3, 45), (4, 5), (5, 6), (5, 7), (6, 46), (6, 47), (6, 48), (8, 9), (8, 10), (10, 11), (10, 12), (10, 23), (11, 49), (11, 50), (11, 51), (12, 13), (12, 14), (12, 52), (13, 53), (14, 15), (14, 54), (14, 55), (15, 16), (15, 17), (15, 18), (15, 56), (16, 17), (17, 18), (17, 57), (17, 58), (18, 19), (18, 23), (19, 20), (20, 21), (20, 22), (21, 59), (21, 60), (21, 61), (23, 24), (23, 62), (24, 25), (24, 34), (24, 63), (25, 26), (26, 27), (26, 28), (28, 29), (28, 33), (29, 30), (29, 64), (30, 31), (30, 65), (31, 32), (31, 66), (32, 33), (32, 67), (33, 68), (34, 35), (34, 36), (34, 39), (35, 69), (36, 37), (36, 70), (36, 71), (37, 38), (37, 72), (38, 73), (39, 40), (39, 41), (40, 74), (40, 75), (40, 76), (41, 77), (41, 78), (41, 79)]` reference=`[(0, 1), (0, 42), (0, 43), (0, 44), (1, 2), (1, 37), (2, 3), (2, 39), (3, 4), (3, 8), (3, 45), (4, 5), (5, 6), (5, 7), (6, 46), (6, 47), (6, 48), (8, 9), (8, 10), (10, 11), (10, 12), (10, 23), (11, 49), (11, 50), (11, 51), (12, 13), (12, 14), (12, 52), (13, 53), (14, 15), (14, 54), (14, 55), (15, 16), (15, 18), (15, 56), (16, 17), (17, 18), (17, 57), (17, 58), (18, 19), (18, 23), (19, 20), (20, 21), (20, 22), (21, 59), (21, 60), (21, 61), (23, 24), (23, 62), (24, 25), (24, 34), (24, 63), (25, 26), (26, 27), (26, 28), (28, 29), (28, 33), (29, 30), (29, 64), (30, 31), (30, 65), (31, 32), (31, 66), (32, 33), (32, 67), (33, 68), (34, 35), (34, 36), (34, 39), (35, 69), (36, 37), (36, 70), (36, 71), (37, 38), (37, 72), (38, 73), (39, 40), (39, 41), (40, 74), (40, 75), (40, 76), (41, 77), (41, 78), (41, 79)]`

### infer_bonds.vs_rdkit
- `cisplatin__h.sdf#0`: sdfrust=`[(0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 3), (3, 4), (3, 5), (3, 6), (3, 7), (3, 8), (3, 9), (3, 10)]` reference=`[(0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (1, 5), (1, 6), (1, 7), (1, 8), (1, 9), (1, 10), (2, 3), (2, 7), (2, 10), (3, 4), (3, 5), (3, 6), (3, 8), (3, 9)]`

### infer_bonds.vs_source
- `v3000_stereo.sdf#0`: sdfrust=`[(0, 1), (0, 2), (0, 3), (0, 4), (1, 2)]` reference=`[(0, 1), (0, 2), (0, 3), (0, 4)]`
- `cisplatin__h.sdf#0`: sdfrust=`[(0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 3), (3, 4), (3, 5), (3, 6), (3, 7), (3, 8), (3, 9), (3, 10)]` reference=`[(0, 5), (0, 6), (0, 7), (1, 8), (1, 9), (1, 10), (2, 3), (3, 4)]`
- `paclitaxel_core__h.sdf#0`: sdfrust=`[(0, 1), (0, 42), (0, 43), (0, 44), (1, 2), (1, 37), (2, 3), (2, 39), (3, 4), (3, 8), (3, 45), (4, 5), (5, 6), (5, 7), (6, 46), (6, 47), (6, 48), (8, 9), (8, 10), (10, 11), (10, 12), (10, 23), (11, 49), (11, 50), (11, 51), (12, 13), (12, 14), (12, 52), (13, 53), (14, 15), (14, 54), (14, 55), (15, 16), (15, 17), (15, 18), (15, 56), (16, 17), (17, 18), (17, 57), (17, 58), (18, 19), (18, 23), (19, 20), (20, 21), (20, 22), (21, 59), (21, 60), (21, 61), (23, 24), (23, 62), (24, 25), (24, 34), (24, 63), (25, 26), (26, 27), (26, 28), (28, 29), (28, 33), (29, 30), (29, 64), (30, 31), (30, 65), (31, 32), (31, 66), (32, 33), (32, 67), (33, 68), (34, 35), (34, 36), (34, 39), (35, 69), (36, 37), (36, 70), (36, 71), (37, 38), (37, 72), (38, 73), (39, 40), (39, 41), (40, 74), (40, 75), (40, 76), (41, 77), (41, 78), (41, 79)]` reference=`[(0, 1), (0, 42), (0, 43), (0, 44), (1, 2), (1, 37), (2, 3), (2, 39), (3, 4), (3, 8), (3, 45), (4, 5), (5, 6), (5, 7), (6, 46), (6, 47), (6, 48), (8, 9), (8, 10), (10, 11), (10, 12), (10, 23), (11, 49), (11, 50), (11, 51), (12, 13), (12, 14), (12, 52), (13, 53), (14, 15), (14, 54), (14, 55), (15, 16), (15, 18), (15, 56), (16, 17), (17, 18), (17, 57), (17, 58), (18, 19), (18, 23), (19, 20), (20, 21), (20, 22), (21, 59), (21, 60), (21, 61), (23, 24), (23, 62), (24, 25), (24, 34), (24, 63), (25, 26), (26, 27), (26, 28), (28, 29), (28, 33), (29, 30), (29, 64), (30, 31), (30, 65), (31, 32), (31, 66), (32, 33), (32, 67), (33, 68), (34, 35), (34, 36), (34, 39), (35, 69), (36, 37), (36, 70), (36, 71), (37, 38), (37, 72), (38, 73), (39, 40), (39, 41), (40, 74), (40, 75), (40, 76), (41, 77), (41, 78), (41, 79)]`

### openbabel.formula
- `v3000_benzene.sdf#0`: sdfrust=`C6H6` reference=`C6`
- `cisplatin__h.sdf#0`: sdfrust=`H6Cl2N2Pt` reference=`Cl2H6N2Pt`
- `cisplatin__noh.sdf#0`: sdfrust=`H6Cl2N2Pt` reference=`Cl2H6N2Pt`
- `deuterated_benzene__h.sdf#0`: sdfrust=`C6H6` reference=`C6H5D`
- `deuterated_benzene__noh.sdf#0`: sdfrust=`C6H6` reference=`C6H5D`
- `ferrocene_like__h.sdf#0`: sdfrust=`Fe+2` reference=`Fe++`
- `ferrocene_like__noh.sdf#0`: sdfrust=`Fe+2` reference=`Fe++`
