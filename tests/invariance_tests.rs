//! Results must not depend on how a molecule happens to be written down.
//!
//! - **Atom and bond order**: renumbering atoms and reordering bonds permutes
//!   per-atom and per-bond results and changes nothing else.
//! - **Rigid motion**: rotating and translating the coordinates changes nothing.
//! - **Reflection**: mirroring swaps CW and CCW and changes nothing else.
//! - **File format**: the same molecule read from V2000, V3000 or MOL2 gives
//!   the same results.
//!
//! Each property is checked on every molecule in the test data with random
//! permutations and motions.

use std::collections::BTreeSet;
use std::sync::OnceLock;

use proptest::prelude::*;
use rand::rngs::StdRng;
use rand::seq::SliceRandom;
use rand::{Rng, SeedableRng};
use sdfrust::descriptors::chirality::ChiralTag;
use sdfrust::descriptors::hybridization::Hybridization;
use sdfrust::descriptors::{self, chirality, conjugation, hybridization};
use sdfrust::featurize::ogb;
use sdfrust::fingerprints::ecfp;
use sdfrust::{
    BondStereo, Molecule, infer_bonds, parse_auto_file_multi, parse_mol2_string, parse_sdf_string,
    parse_sdf_v3000_string, write_mol2_string, write_sdf_string, write_sdf_v3000_string,
};

/// Every molecule in the test data, with its source for error messages.
fn pool() -> &'static [(String, Molecule)] {
    static POOL: OnceLock<Vec<(String, Molecule)>> = OnceLock::new();
    POOL.get_or_init(|| {
        let mut pool = Vec::new();
        for dir in [
            "tests/test_data",
            "tests/test_data/parity",
            "sdfrust-python/examples/data",
        ] {
            let mut files: Vec<_> = std::fs::read_dir(dir)
                .unwrap()
                .map(|e| e.unwrap().path())
                .filter(|p| {
                    matches!(
                        p.extension().and_then(|e| e.to_str()),
                        Some("sdf" | "mol2" | "xyz")
                    )
                })
                .collect();
            files.sort();
            for file in files {
                for (i, mol) in parse_auto_file_multi(&file)
                    .unwrap()
                    .into_iter()
                    .enumerate()
                {
                    pool.push((format!("{}#{i}", file.display()), mol));
                }
            }
        }
        pool
    })
}

/// Everything sdfrust computes that should not depend on representation.
#[derive(Debug, Clone, PartialEq)]
struct Features {
    formula: String,
    weight: Option<i64>,
    rings: usize,
    rotatable: usize,
    ring_sizes: Vec<usize>,
    ecfp: Vec<usize>,
    // Per atom
    implicit_h: Vec<u8>,
    aromatic_atoms: Vec<bool>,
    in_ring: Vec<bool>,
    hybridization: Vec<Hybridization>,
    chirality: Vec<ChiralTag>,
    gasteiger: Vec<i64>,
    ogb_atoms: Vec<Vec<i32>>,
    // Per bond
    aromatic_bonds: Vec<bool>,
    conjugated: Vec<bool>,
    ogb_bonds: Vec<Vec<i32>>,
}

/// Round to 1e-6 so sums taken in a different order still compare equal.
fn micro(x: f64) -> i64 {
    (x * 1e6).round() as i64
}

fn features(mol: &Molecule) -> Features {
    let n = mol.atom_count();
    let mut ring_sizes: Vec<usize> = descriptors::sssr(mol).iter().map(|r| r.size()).collect();
    ring_sizes.sort_unstable();
    Features {
        formula: mol.formula(),
        weight: mol.molecular_weight().map(micro),
        rings: mol.ring_count(),
        rotatable: mol.rotatable_bond_count(),
        ring_sizes,
        ecfp: ecfp::ecfp(mol, 2, 2048).on_bits(),
        implicit_h: (0..n)
            .map(|i| descriptors::implicit_hydrogen_count(mol, i))
            .collect(),
        aromatic_atoms: descriptors::all_aromatic_atoms(mol),
        in_ring: (0..n).map(|i| mol.is_atom_in_ring(i)).collect(),
        hybridization: hybridization::all_hybridizations(mol),
        chirality: chirality::all_chiralities(mol),
        gasteiger: descriptors::gasteiger_charges(mol)
            .into_iter()
            .map(micro)
            .collect(),
        ogb_atoms: ogb::ogb_atom_features(mol).features,
        aromatic_bonds: descriptors::all_aromatic_bonds(mol),
        conjugated: conjugation::all_conjugated_bonds(mol),
        ogb_bonds: ogb::ogb_bond_features(mol).features,
    }
}

fn is_2d(mol: &Molecule) -> bool {
    mol.atoms.iter().all(|a| a.z.abs() < 1e-6)
}

/// Rotate about the z axis by `angle`, then about x by `tilt`, then translate.
fn moved(mol: &Molecule, angle: f64, tilt: f64, shift: (f64, f64, f64)) -> Molecule {
    let mut out = mol.clone();
    for a in &mut out.atoms {
        let (x, y) = (
            a.x * angle.cos() - a.y * angle.sin(),
            a.x * angle.sin() + a.y * angle.cos(),
        );
        let (y, z) = (
            y * tilt.cos() - a.z * tilt.sin(),
            y * tilt.sin() + a.z * tilt.cos(),
        );
        (a.x, a.y, a.z) = (x + shift.0, y + shift.1, z + shift.2);
    }
    out
}

/// Renumber atoms and reorder bonds at random. Returns the new molecule, the
/// old index of each new atom, and the old index of each new bond.
fn shuffled(mol: &Molecule, seed: u64) -> (Molecule, Vec<usize>, Vec<usize>) {
    let mut rng = StdRng::seed_from_u64(seed);
    let mut atom_order: Vec<usize> = (0..mol.atom_count()).collect();
    atom_order.shuffle(&mut rng);
    let mut bond_order: Vec<usize> = (0..mol.bond_count()).collect();
    bond_order.shuffle(&mut rng);

    let mut new_index = vec![0; mol.atom_count()];
    for (new, &old) in atom_order.iter().enumerate() {
        new_index[old] = new;
    }
    let mut out = mol.clone();
    out.atoms = atom_order
        .iter()
        .enumerate()
        .map(|(new, &old)| {
            let mut atom = mol.atoms[old].clone();
            atom.index = new;
            atom.v3000_id = None;
            atom
        })
        .collect();
    out.bonds = bond_order
        .iter()
        .map(|&old| {
            let mut bond = mol.bonds[old].clone();
            bond.atom1 = new_index[bond.atom1];
            bond.atom2 = new_index[bond.atom2];
            bond.v3000_id = None;
            // A wedge is drawn from its stereocenter, so only plain bonds
            // may be written in either direction.
            if bond.stereo == BondStereo::None && rng.gen_bool(0.5) {
                std::mem::swap(&mut bond.atom1, &mut bond.atom2);
            }
            bond
        })
        .collect();
    out.sgroups.clear();
    out.stereogroups.clear();
    out.collections.clear();
    (out, atom_order, bond_order)
}

fn picked<T: Clone>(values: &[T], order: &[usize]) -> Vec<T> {
    order.iter().map(|&old| values[old].clone()).collect()
}

fn bond_set(mol: &Molecule) -> BTreeSet<(usize, usize)> {
    mol.bonds
        .iter()
        .map(|b| (b.atom1.min(b.atom2), b.atom1.max(b.atom2)))
        .collect()
}

fn config() -> ProptestConfig {
    let cases = std::env::var("PROPTEST_CASES")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(200);
    ProptestConfig {
        cases,
        failure_persistence: None,
        ..ProptestConfig::default()
    }
}

proptest! {
    #![proptest_config(config())]

    #[test]
    fn atom_and_bond_order_do_not_matter(which in 0..pool().len(), seed in any::<u64>()) {
        let (name, mol) = &pool()[which];
        let before = features(mol);
        let (shuffled_mol, atoms, bonds) = shuffled(mol, seed);
        let after = features(&shuffled_mol);

        prop_assert_eq!(&after.formula, &before.formula, "{}", name);
        prop_assert_eq!(after.weight, before.weight, "{}", name);
        prop_assert_eq!(after.rings, before.rings, "{}", name);
        prop_assert_eq!(after.rotatable, before.rotatable, "{}", name);
        prop_assert_eq!(&after.ring_sizes, &before.ring_sizes, "{}", name);
        prop_assert_eq!(&after.ecfp, &before.ecfp, "{}: ECFP bits", name);

        prop_assert_eq!(&after.implicit_h, &picked(&before.implicit_h, &atoms), "{}", name);
        prop_assert_eq!(&after.aromatic_atoms, &picked(&before.aromatic_atoms, &atoms), "{}", name);
        prop_assert_eq!(&after.in_ring, &picked(&before.in_ring, &atoms), "{}", name);
        prop_assert_eq!(&after.hybridization, &picked(&before.hybridization, &atoms), "{}", name);
        prop_assert_eq!(&after.gasteiger, &picked(&before.gasteiger, &atoms), "{}", name);
        prop_assert_eq!(&after.aromatic_bonds, &picked(&before.aromatic_bonds, &bonds), "{}", name);
        prop_assert_eq!(&after.conjugated, &picked(&before.conjugated, &bonds), "{}", name);
        prop_assert_eq!(&after.ogb_bonds, &picked(&before.ogb_bonds, &bonds), "{}", name);

        // CW/CCW is defined by neighbour order, so the label may flip, but
        // which atoms are stereocenters may not.
        let tagged = |f: &Features| -> Vec<bool> {
            f.chirality.iter().map(|&t| t != ChiralTag::Unspecified).collect()
        };
        prop_assert_eq!(tagged(&after), picked(&tagged(&before), &atoms), "{}: stereocenters", name);
        // OGB atom features: all but the chirality column (index 1)
        let without_chirality = |rows: &[Vec<i32>]| -> Vec<Vec<i32>> {
            rows.iter().map(|r| { let mut r = r.clone(); r[1] = 0; r }).collect()
        };
        prop_assert_eq!(
            without_chirality(&after.ogb_atoms),
            without_chirality(&picked(&before.ogb_atoms, &atoms)),
            "{}: OGB atom features", name
        );
    }

    #[test]
    fn rigid_motion_does_not_matter(
        which in 0..pool().len(),
        angle in 0.0..std::f64::consts::TAU,
        tilt in 0.0..std::f64::consts::TAU,
        shift in (-50.0..50.0f64, -50.0..50.0f64, -50.0..50.0f64),
    ) {
        let (name, mol) = &pool()[which];
        // A flat drawing with wedges must stay in its plane to keep its meaning
        let (tilt, shift) = if is_2d(mol) { (0.0, (shift.0, shift.1, 0.0)) } else { (tilt, shift) };
        let after = moved(mol, angle, tilt, shift);
        prop_assert_eq!(features(&after), features(mol), "{}", name);
    }

    #[test]
    fn bond_inference_does_not_depend_on_orientation(
        which in 0..pool().len(),
        angle in 0.0..std::f64::consts::TAU,
        tilt in 0.0..std::f64::consts::TAU,
        shift in (-50.0..50.0f64, -50.0..50.0f64, -50.0..50.0f64),
    ) {
        let (name, mol) = &pool()[which];
        let mut here = mol.clone();
        here.bonds.clear();
        let mut there = moved(&here, angle, tilt, shift);
        let (a, b) = (infer_bonds(&mut here, None), infer_bonds(&mut there, None));
        prop_assert_eq!(a.is_ok(), b.is_ok(), "{}", name);
        prop_assert_eq!(bond_set(&here), bond_set(&there), "{}", name);
    }
}

#[test]
fn reflection_swaps_cw_and_ccw_and_nothing_else() {
    let mut stereocenters = 0;
    for (name, mol) in pool() {
        let mut mirrored = mol.clone();
        for a in &mut mirrored.atoms {
            a.x = -a.x;
        }
        let (before, mut after) = (features(mol), features(&mirrored));
        for (i, (&b, &a)) in before.chirality.iter().zip(&after.chirality).enumerate() {
            let expected = match b {
                ChiralTag::CW => ChiralTag::CCW,
                ChiralTag::CCW => ChiralTag::CW,
                other => other,
            };
            assert_eq!(a, expected, "{name}: atom {i}");
            stereocenters += usize::from(b != ChiralTag::Unspecified);
        }
        // Apart from chirality (and the OGB column that carries it), a
        // mirror image is the same molecule
        after.chirality = before.chirality.clone();
        for (row, original) in after.ogb_atoms.iter_mut().zip(&before.ogb_atoms) {
            row[1] = original[1];
        }
        assert_eq!(after, before, "{name}");
    }
    assert!(stereocenters > 20, "test data should contain stereocenters");
}

#[test]
fn file_format_does_not_matter() {
    for (name, mol) in pool() {
        let expected = features(mol);
        let v2000 = parse_sdf_string(&write_sdf_string(mol).unwrap()).unwrap();
        assert_eq!(features(&v2000), expected, "{name}: via V2000");
        let v3000 = parse_sdf_v3000_string(&write_sdf_v3000_string(mol).unwrap()).unwrap();
        assert_eq!(features(&v3000), expected, "{name}: via V3000");

        // MOL2 stores neither formal charges, isotopes, radicals nor wedges,
        // and every hydrogen must be an explicit atom
        let plain = mol
            .atoms
            .iter()
            .all(|a| a.formal_charge == 0 && a.isotope.is_none() && a.radical_electrons() == 0)
            && mol.bonds.iter().all(|b| b.stereo == BondStereo::None);
        let all_h_explicit =
            (0..mol.atom_count()).all(|i| descriptors::implicit_hydrogen_count(mol, i) == 0);
        if plain && all_h_explicit {
            let mol2 = parse_mol2_string(&write_mol2_string(mol).unwrap()).unwrap();
            assert_eq!(features(&mol2), expected, "{name}: via MOL2");
        }
    }
}
