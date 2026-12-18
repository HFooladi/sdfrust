//! Whatever the parsers accept, every descriptor, featurizer, fingerprint and
//! writer processes without panicking.
#![no_main]

use libfuzzer_sys::fuzz_target;
use sdfrust::descriptors::{self, chirality, conjugation, hybridization, stereo};
use sdfrust::{AdjacencyList, Molecule};

fn use_everything(mol: &Molecule) {
    let n = mol.atom_count();
    let _ = (mol.formula(), mol.molecular_weight(), mol.exact_mass());
    let _ = (mol.centroid(), mol.total_charge(), mol.heavy_atom_count());
    let _ = (mol.ring_count(), mol.rotatable_bond_count());
    let adj = AdjacencyList::from_molecule(mol);
    for i in 0..n {
        let _ = (adj.degree(i), mol.neighbors(i), mol.is_atom_in_ring(i));
        let _ = descriptors::implicit_hydrogen_count(mol, i);
    }
    let _ = descriptors::sssr(mol);
    let _ = descriptors::all_aromatic_atoms(mol);
    let _ = descriptors::all_aromatic_bonds(mol);
    let _ = hybridization::all_hybridizations(mol);
    let _ = conjugation::all_conjugated_bonds(mol);
    let _ = chirality::all_chiralities(mol);
    let _ = stereo::double_bond_stereo(mol);
    let _ = descriptors::gasteiger_charges(mol);
    let _ = sdfrust::featurize::ogb::ogb_graph_features(mol);
    let _ = sdfrust::fingerprints::ecfp::ecfp(mol, 2, 1024);
    let _ = sdfrust::geometry::neighbor_list(mol, 5.0);
    let _ = sdfrust::write_sdf_string(mol);
    let _ = sdfrust::write_sdf_v3000_string(mol);
    let _ = sdfrust::write_mol2_string(mol);

    let mut inferred = mol.clone();
    inferred.bonds.clear();
    let _ = sdfrust::infer_bonds(&mut inferred, None);
}

fuzz_target!(|data: &[u8]| {
    let text = String::from_utf8_lossy(data);
    let Ok(mols) = sdfrust::parse_auto_string_multi(&text) else {
        return;
    };
    // Perception cost grows with size; small molecules reach the same code
    for mol in mols.iter().filter(|m| m.atom_count() <= 64).take(2) {
        use_everything(mol);
    }
});
