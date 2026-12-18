//! Property-based tests: invariants that must hold for *any* input.
//!
//! 1. No input makes a parser panic: every parser returns `Ok` or `Err`.
//! 2. Whatever a parser accepts, every descriptor, featurizer and writer can
//!    process without panicking.
//! 3. Writing a molecule and reading it back gives the same molecule, and
//!    writing that again gives the same text.
//!
//! Failing cases are saved in `tests/property_tests.proptest-regressions` and
//! replayed first on later runs; commit that file.

use proptest::prelude::*;
use proptest::test_runner::FileFailurePersistence;
use sdfrust::descriptors::{self, chirality, conjugation, hybridization, stereo};
use sdfrust::featurize::ogb;
use sdfrust::fingerprints::ecfp;
use sdfrust::{
    AdjacencyList, Atom, Bond, BondOrder, Molecule, parse_auto_string, parse_auto_string_multi,
    parse_mol2_string, parse_mol2_string_multi, parse_sdf_auto_string, parse_sdf_auto_string_multi,
    parse_sdf_string, parse_sdf_string_multi, parse_sdf_v3000_string, parse_sdf_v3000_string_multi,
    parse_xyz_string, parse_xyz_string_multi, write_mol2_string, write_sdf_auto_string,
    write_sdf_string, write_sdf_v3000_string,
};

// ---------------------------------------------------------------------------
// Inputs
// ---------------------------------------------------------------------------

/// Valid files of every supported format, used as starting points for mutation.
const SEEDS: &[&str] = &[
    include_str!("test_data/aspirin.sdf"),
    include_str!("test_data/caffeine_pubchem.sdf"),
    include_str!("test_data/methionine.sdf"),
    include_str!("test_data/v3000_benzene.sdf"),
    include_str!("test_data/v3000_charged.sdf"),
    include_str!("test_data/v3000_stereo.sdf"),
    include_str!("test_data/methane.mol2"),
    include_str!("test_data/benzene.mol2"),
    include_str!("test_data/water.xyz"),
    include_str!("test_data/multi.xyz"),
    include_str!("test_data/parity/cis_14_dimethylcyclohexane.sdf"),
];

/// Fragments that steer mutated files toward interesting parser states.
const TOKENS: &[&str] = &[
    "999",
    "-1",
    "0",
    "1e400",
    "-0.0",
    "NaN",
    "inf",
    "99999999999999999999",
    "4294967296",
    "é",
    "\u{1F600}",
    "\u{0}",
    "\t",
    "   ",
    "$$$$",
    "M  END",
    "M  V30 ",
    "M  CHG  8",
    "M  ISO  1",
    "M  RAD  1   1   2",
    "M  V30 BEGIN CTAB",
    "M  V30 END ATOM",
    "M  V30 COUNTS 999999999 999999999 0 0 0",
    "M  V30 BEGIN SGROUP",
    "M  V30 BEGIN COLLECTION",
    "ATOMS=(3 1 2",
    "CHG=-200",
    "MASS=70000",
    "@<TRIPOS>MOLECULE",
    "@<TRIPOS>ATOM",
    "@<TRIPOS>BOND",
    "@<TRIPOS>",
    "> <",
    ">  <KEY>",
    "V2000",
    "V3000",
    "  0  0  0  0  0  0  0  0  0  0999 V2000",
    "C.ar",
    "ar",
    "am",
    "du",
    "-",
];

#[derive(Debug, Clone)]
enum Mutation {
    /// Replace the character at this relative position.
    ReplaceChar(f64, char),
    /// Insert a token at this relative position.
    Insert(f64, usize),
    DeleteLine(f64),
    DuplicateLine(f64),
    SwapLines(f64, f64),
    /// Replace one line with a token.
    ReplaceLine(f64, usize),
    Truncate(f64),
}

fn mutation() -> impl Strategy<Value = Mutation> {
    let pos = || 0.0..1.0f64;
    let token = || 0..TOKENS.len();
    prop_oneof![
        (pos(), any::<char>()).prop_map(|(p, c)| Mutation::ReplaceChar(p, c)),
        (pos(), token()).prop_map(|(p, t)| Mutation::Insert(p, t)),
        pos().prop_map(Mutation::DeleteLine),
        pos().prop_map(Mutation::DuplicateLine),
        (pos(), pos()).prop_map(|(a, b)| Mutation::SwapLines(a, b)),
        (pos(), token()).prop_map(|(p, t)| Mutation::ReplaceLine(p, t)),
        pos().prop_map(Mutation::Truncate),
    ]
}

fn at(len: usize, pos: f64) -> usize {
    ((len as f64) * pos) as usize
}

fn apply(text: &str, m: &Mutation) -> String {
    let mut chars: Vec<char> = text.chars().collect();
    let mut lines: Vec<String> = text.lines().map(str::to_string).collect();
    match m {
        Mutation::ReplaceChar(p, c) => {
            if !chars.is_empty() {
                let i = at(chars.len(), *p).min(chars.len() - 1);
                chars[i] = *c;
            }
            return chars.into_iter().collect();
        }
        Mutation::Insert(p, t) => {
            let i = at(chars.len(), *p).min(chars.len());
            let tail = chars.split_off(i);
            chars.extend(TOKENS[*t].chars());
            chars.extend(tail);
            return chars.into_iter().collect();
        }
        Mutation::Truncate(p) => {
            chars.truncate(at(chars.len(), *p));
            return chars.into_iter().collect();
        }
        _ if lines.is_empty() => return text.to_string(),
        Mutation::DeleteLine(p) => {
            lines.remove(at(lines.len(), *p).min(lines.len() - 1));
        }
        Mutation::DuplicateLine(p) => {
            let i = at(lines.len(), *p).min(lines.len() - 1);
            lines.insert(i, lines[i].clone());
        }
        Mutation::SwapLines(a, b) => {
            let (i, j) = (
                at(lines.len(), *a).min(lines.len() - 1),
                at(lines.len(), *b).min(lines.len() - 1),
            );
            lines.swap(i, j);
        }
        Mutation::ReplaceLine(p, t) => {
            let i = at(lines.len(), *p).min(lines.len() - 1);
            lines[i] = TOKENS[*t].to_string();
        }
    }
    lines.join("\n") + "\n"
}

/// A valid file with one to six random edits.
fn mutated_file() -> impl Strategy<Value = String> {
    (0..SEEDS.len(), prop::collection::vec(mutation(), 1..6)).prop_map(|(seed, edits)| {
        edits
            .iter()
            .fold(SEEDS[seed].to_string(), |t, m| apply(&t, m))
    })
}

/// Lines built from file-format vocabulary, numbers and junk.
fn token_soup() -> impl Strategy<Value = String> {
    let word = prop_oneof![
        (0..TOKENS.len()).prop_map(|i| TOKENS[i].to_string()),
        (-1000i64..100000).prop_map(|n| n.to_string()),
        (-1e4..1e4f64).prop_map(|x| format!("{x:10.4}")),
        "[A-Za-z]{1,3}",
        "\\PC{0,4}",
    ];
    let line = prop::collection::vec(word, 0..12).prop_map(|w| w.join(" "));
    prop::collection::vec(line, 0..40).prop_map(|l| l.join("\n"))
}

// ---------------------------------------------------------------------------
// What "does not panic" covers
// ---------------------------------------------------------------------------

/// Run every parser on `text`, then everything else on whatever parsed.
fn parse_everything(text: &str) {
    let singles = [
        parse_sdf_string(text),
        parse_sdf_v3000_string(text),
        parse_sdf_auto_string(text),
        parse_mol2_string(text),
        parse_xyz_string(text),
        parse_auto_string(text),
    ];
    let multis = [
        parse_sdf_string_multi(text),
        parse_sdf_v3000_string_multi(text),
        parse_sdf_auto_string_multi(text),
        parse_mol2_string_multi(text),
        parse_xyz_string_multi(text),
        parse_auto_string_multi(text),
    ];
    let parsed = singles
        .into_iter()
        .flatten()
        .chain(multis.into_iter().flatten().flatten());
    // Perception is quadratic in places; small molecules cover the logic
    for mol in parsed.filter(|m| m.atom_count() <= 200).take(4) {
        use_everything(&mol);
    }
}

/// Call every read-only API on a molecule. Results are ignored: the property
/// is that none of them panics, overflows or loops.
fn use_everything(mol: &Molecule) {
    let n = mol.atom_count();
    let _ = (
        mol.formula(),
        mol.molecular_weight(),
        mol.exact_mass(),
        mol.centroid(),
    );
    let _ = (
        mol.total_charge(),
        mol.heavy_atom_count(),
        mol.element_counts(),
    );
    let _ = (
        mol.ring_count(),
        mol.rotatable_bond_count(),
        mol.needs_v3000(),
    );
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
    let _ = ogb::ogb_graph_features(mol);
    let _ = ecfp::ecfp(mol, 2, 2048);
    let _ = write_sdf_string(mol);
    let _ = write_sdf_v3000_string(mol);
    let _ = write_sdf_auto_string(mol);
    let _ = write_mol2_string(mol);
}

// ---------------------------------------------------------------------------
// Random valid molecules
// ---------------------------------------------------------------------------

const ELEMENTS: &[&str] = &[
    "H", "C", "N", "O", "F", "P", "S", "Cl", "Br", "I", "B", "Si", "Se", "Na", "Fe", "Zn", "Pt",
];

fn coordinate() -> impl Strategy<Value = f64> {
    // Four decimals, as the fixed-width formats store them
    (-9_999_999i64..=9_999_999).prop_map(|v| v as f64 / 10_000.0)
}

fn bond_order() -> impl Strategy<Value = BondOrder> {
    prop_oneof![
        4 => Just(BondOrder::Single),
        2 => Just(BondOrder::Double),
        1 => Just(BondOrder::Triple),
        1 => Just(BondOrder::Aromatic),
    ]
}

/// A molecule with arbitrary elements, coordinates, charges and a random
/// simple graph (no self-loops, no parallel bonds). It need not be chemically
/// sensible: the file formats do not require that.
fn molecule() -> impl Strategy<Value = Molecule> {
    let atom = (
        0..ELEMENTS.len(),
        coordinate(),
        coordinate(),
        coordinate(),
        -3i8..=3,
    );
    (
        "[A-Za-z0-9_][A-Za-z0-9_ .-]{0,30}[A-Za-z0-9_]",
        prop::collection::vec(atom, 1..40),
        prop::collection::vec(
            (
                any::<prop::sample::Index>(),
                any::<prop::sample::Index>(),
                bond_order(),
            ),
            0..60,
        ),
        prop::collection::btree_map(
            "[A-Za-z][A-Za-z0-9_]{0,12}",
            "[A-Za-z0-9_.+-][A-Za-z0-9_ .+-]{0,30}[A-Za-z0-9_.+-]",
            0..4,
        ),
    )
        .prop_map(|(name, atoms, bonds, props)| {
            let mut mol = Molecule::new(&name);
            for (i, (e, x, y, z, charge)) in atoms.iter().enumerate() {
                let mut a = Atom::new(i, ELEMENTS[*e], *x, *y, *z);
                a.formal_charge = *charge;
                // Every other atom carries a partial charge (four decimals)
                a.partial_charge = (i % 2 == 0).then_some(*charge as f64 * 0.1234);
                mol.atoms.push(a);
            }
            let n = mol.atoms.len();
            let mut seen = std::collections::BTreeSet::new();
            for (a, b, order) in bonds {
                let (a, b) = (a.index(n), b.index(n));
                if a != b && seen.insert((a.min(b), a.max(b))) {
                    mol.bonds.push(Bond::new(a, b, order));
                }
            }
            for (k, v) in props {
                mol.set_property(&k, &v);
            }
            mol
        })
}

/// The parts of a molecule every connection-table format preserves.
fn graph(mol: &Molecule) -> (Vec<String>, Vec<(usize, usize, BondOrder)>) {
    (
        mol.atoms.iter().map(|a| a.element.clone()).collect(),
        mol.bonds
            .iter()
            .map(|b| (b.atom1, b.atom2, b.order))
            .collect(),
    )
}

fn assert_same_coordinates(a: &Molecule, b: &Molecule) -> Result<(), TestCaseError> {
    for (p, q) in a.atoms.iter().zip(&b.atoms) {
        prop_assert!(
            (p.x - q.x).abs() < 1e-4 && (p.y - q.y).abs() < 1e-4 && (p.z - q.z).abs() < 1e-4,
            "atom {} moved: {:?} -> {:?}",
            p.index,
            p.coords(),
            q.coords()
        );
    }
    Ok(())
}

fn charges(mol: &Molecule) -> Vec<i8> {
    mol.atoms.iter().map(|a| a.formal_charge).collect()
}

// ---------------------------------------------------------------------------
// Properties
// ---------------------------------------------------------------------------

/// 512 cases per property by default; `PROPTEST_CASES=50000 cargo test --release
/// --test property_tests` for a long run.
fn config() -> ProptestConfig {
    let cases = std::env::var("PROPTEST_CASES")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(512);
    ProptestConfig {
        cases,
        failure_persistence: Some(Box::new(FileFailurePersistence::Direct(
            "tests/property_tests.proptest-regressions",
        ))),
        ..ProptestConfig::default()
    }
}

proptest! {
    #![proptest_config(config())]

    #[test]
    fn parsers_never_panic_on_arbitrary_text(text in "\\PC{0,400}") {
        parse_everything(&text);
    }

    #[test]
    fn parsers_never_panic_on_arbitrary_lines(text in "(\\PC{0,80}\n){0,30}") {
        parse_everything(&text);
    }

    #[test]
    fn parsers_never_panic_on_format_vocabulary(text in token_soup()) {
        parse_everything(&text);
    }

    #[test]
    fn parsers_never_panic_on_mutated_files(text in mutated_file()) {
        parse_everything(&text);
    }

    #[test]
    fn parsers_never_panic_on_arbitrary_bytes(bytes in prop::collection::vec(any::<u8>(), 0..600)) {
        parse_everything(&String::from_utf8_lossy(&bytes));
    }

    #[test]
    fn everything_runs_on_any_molecule(mol in molecule()) {
        use_everything(&mol);
    }

    #[test]
    fn sdf_v2000_round_trip(mol in molecule()) {
        let text = write_sdf_string(&mol).unwrap();
        let back = parse_sdf_string(&text).unwrap();
        prop_assert_eq!(&back.name, &mol.name);
        prop_assert_eq!(graph(&back), graph(&mol));
        prop_assert_eq!(charges(&back), charges(&mol));
        prop_assert_eq!(&back.properties, &mol.properties);
        assert_same_coordinates(&mol, &back)?;
        // Writing what was read changes nothing
        prop_assert_eq!(write_sdf_string(&back).unwrap(), text);
    }

    #[test]
    fn sdf_v3000_round_trip(mol in molecule()) {
        let text = write_sdf_v3000_string(&mol).unwrap();
        let back = parse_sdf_v3000_string(&text).unwrap();
        prop_assert_eq!(&back.name, &mol.name);
        prop_assert_eq!(graph(&back), graph(&mol));
        prop_assert_eq!(charges(&back), charges(&mol));
        prop_assert_eq!(&back.properties, &mol.properties);
        assert_same_coordinates(&mol, &back)?;
        prop_assert_eq!(write_sdf_v3000_string(&back).unwrap(), text);
    }

    #[test]
    fn auto_detection_reads_both_sdf_versions(mol in molecule()) {
        for text in [write_sdf_string(&mol).unwrap(), write_sdf_v3000_string(&mol).unwrap()] {
            let back = parse_auto_string(&text).unwrap();
            prop_assert_eq!(graph(&back), graph(&mol));
            prop_assert_eq!(charges(&back), charges(&mol));
        }
    }

    #[test]
    fn mol2_round_trip(mol in molecule()) {
        let text = write_mol2_string(&mol).unwrap();
        let back = parse_mol2_string(&text).unwrap();
        prop_assert_eq!(graph(&back), graph(&mol));
        assert_same_coordinates(&mol, &back)?;
        for (a, b) in mol.atoms.iter().zip(&back.atoms) {
            let (p, q) = (a.partial_charge.unwrap_or(0.0), b.partial_charge.unwrap_or(0.0));
            prop_assert!((p - q).abs() < 1e-4, "partial charge {p} -> {q}");
        }
        // MOL2 has no formal-charge field, and SYBYL types are inferred partly
        // from formal charge, so the text is stable from the second write on.
        let second = write_mol2_string(&back).unwrap();
        let again = parse_mol2_string(&second).unwrap();
        prop_assert_eq!(write_mol2_string(&again).unwrap(), second);
    }

    #[test]
    fn descriptors_agree_across_formats(mol in molecule()) {
        // The same graph read from V2000 and V3000 must be perceived identically
        let v2 = parse_sdf_string(&write_sdf_string(&mol).unwrap()).unwrap();
        let v3 = parse_sdf_v3000_string(&write_sdf_v3000_string(&mol).unwrap()).unwrap();
        prop_assert_eq!(v2.formula(), v3.formula());
        prop_assert_eq!(v2.ring_count(), v3.ring_count());
        prop_assert_eq!(descriptors::all_aromatic_atoms(&v2), descriptors::all_aromatic_atoms(&v3));
        prop_assert_eq!(hybridization::all_hybridizations(&v2), hybridization::all_hybridizations(&v3));
        prop_assert_eq!(chirality::all_chiralities(&v2), chirality::all_chiralities(&v3));
        prop_assert_eq!(
            ecfp::ecfp(&v2, 2, 2048).on_bits(),
            ecfp::ecfp(&v3, 2, 2048).on_bits()
        );
    }
}
