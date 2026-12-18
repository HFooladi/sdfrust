//! Perception cases where sdfrust once disagreed with RDKit.
//!
//! Fixtures in `tests/test_data/parity/` were written by RDKit 2025.09.5 and
//! the expected values are RDKit's answers for the same files. The full
//! comparison lives in `sdfrust-python/benchmarks/compare_tools.py`.

use sdfrust::descriptors::chirality::{ChiralTag, all_chiralities};
use sdfrust::descriptors::conjugation::all_conjugated_bonds;
use sdfrust::descriptors::hybridization::{Hybridization, all_hybridizations};
use sdfrust::{Molecule, parse_sdf_file};

fn load(name: &str) -> Molecule {
    parse_sdf_file(format!("tests/test_data/parity/{name}.sdf")).unwrap()
}

/// Indices and tags of every atom that is not `Unspecified`.
fn tagged(mol: &Molecule) -> Vec<(usize, ChiralTag)> {
    all_chiralities(mol)
        .into_iter()
        .enumerate()
        .filter(|&(_, t)| t != ChiralTag::Unspecified)
        .collect()
}

#[test]
fn ring_stereo_keeps_tags_on_cis_14_disubstituted_ring() {
    // Neither carbon has four different substituents, but together they
    // define cis/trans, so RDKit keeps both tags.
    let mol = load("cis_14_dimethylcyclohexane");
    assert_eq!(tagged(&mol), vec![(1, ChiralTag::CW), (4, ChiralTag::CW)]);
}

#[test]
fn ring_stereo_distinguishes_trans_from_cis() {
    let mol = load("trans_14_dimethylcyclohexane");
    assert_eq!(tagged(&mol), vec![(1, ChiralTag::CW), (4, ChiralTag::CCW)]);
}

#[test]
fn stereocenter_with_branches_differing_eleven_bonds_away() {
    // The two chains only differ in their terminal halogen
    let mol = load("deep_stereocenter");
    assert_eq!(tagged(&mol), vec![(1, ChiralTag::CCW)]);
}

#[test]
fn explicit_plus_implicit_hydrogen_is_not_a_stereocenter() {
    // F-CH2-Cl with only one of the two hydrogens written out
    let mol = load("ch2_one_explicit_h");
    assert_eq!(tagged(&mol), vec![]);
}

#[test]
fn double_bond_to_non_conjugating_partner_does_not_conjugate() {
    // CN(C)C(C)=[S+]C: the S+ cannot extend a π system, so the amine stays sp3
    let mol = load("thiocarbenium");
    assert!(all_conjugated_bonds(&mol).iter().all(|&c| !c));
    assert_eq!(all_hybridizations(&mol)[1], Hybridization::SP3);
}

#[test]
fn pentavalent_n_oxide_is_conjugated_like_its_charge_separated_form() {
    // Pyridine N-oxide drawn with a neutral N=O, as PDBbind ligands often are
    let mol = load("pyridine_n_oxide_pentavalent");
    assert!(all_conjugated_bonds(&mol).iter().all(|&c| c));
    assert!(
        all_hybridizations(&mol)
            .iter()
            .all(|&h| h == Hybridization::SP2)
    );
}
