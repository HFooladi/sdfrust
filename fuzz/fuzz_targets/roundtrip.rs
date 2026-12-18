//! A molecule that was parsed and can be written reads back as the same
//! molecule, and writing it again produces the same text.
#![no_main]

use libfuzzer_sys::fuzz_target;
use sdfrust::Molecule;

type Graph = (Vec<String>, Vec<i8>, Vec<(usize, usize, u8)>);

fn graph(mol: &Molecule) -> Graph {
    (
        mol.atoms.iter().map(|a| a.element.clone()).collect(),
        mol.atoms.iter().map(|a| a.formal_charge).collect(),
        mol.bonds
            .iter()
            .map(|b| (b.atom1, b.atom2, b.order.to_sdf()))
            .collect(),
    )
}

fn check(
    format: &str,
    mol: &Molecule,
    write: fn(&Molecule) -> sdfrust::Result<String>,
    parse: fn(&str) -> sdfrust::Result<Molecule>,
) {
    // The writer may refuse a molecule the format cannot hold
    let Ok(text) = write(mol) else { return };
    let back = match parse(&text) {
        Ok(back) => back,
        Err(e) => panic!("{format}: sdfrust cannot read its own output: {e}\n{text}"),
    };
    assert_eq!(graph(&back), graph(mol), "{format}: graph changed\n{text}");
    // Implicit hydrogens are part of the molecule too
    assert_eq!(
        back.formula(),
        mol.formula(),
        "{format}: formula changed\n{text}"
    );
    let again = write(&back).unwrap_or_else(|e| panic!("{format}: second write failed: {e}"));
    assert_eq!(again, text, "{format}: output is not stable");
}

fuzz_target!(|data: &[u8]| {
    let text = String::from_utf8_lossy(data);
    let Ok(mol) = sdfrust::parse_sdf_auto_string(&text) else {
        return;
    };
    check(
        "V2000",
        &mol,
        sdfrust::write_sdf_string,
        sdfrust::parse_sdf_string,
    );
    check(
        "V3000",
        &mol,
        sdfrust::write_sdf_v3000_string,
        sdfrust::parse_sdf_v3000_string,
    );
});
