/// Represents an atom in a molecule.
#[derive(Debug, Clone, PartialEq)]
pub struct Atom {
    /// Atom index (0-based).
    pub index: usize,

    /// Element symbol (e.g., "C", "N", "O").
    pub element: String,

    /// X coordinate in Angstroms.
    pub x: f64,

    /// Y coordinate in Angstroms.
    pub y: f64,

    /// Z coordinate in Angstroms.
    pub z: f64,

    /// Formal charge (-15 to +15, 0 = uncharged).
    pub formal_charge: i8,

    /// V2000 atom-block mass difference (-3 to +4) relative to the element's
    /// standard mass. Preserved for round-tripping; prefer [`Atom::isotope`].
    pub mass_difference: i8,

    /// Absolute isotope mass number (e.g. 13 for ¹³C), from `M  ISO` (V2000) or
    /// `MASS=` (V3000). `None` means natural isotopic abundance.
    pub isotope: Option<u16>,

    /// Partial atomic charge read from the file (e.g. MOL2 charge column).
    /// Not used for formal-charge or valence calculations.
    pub partial_charge: Option<f64>,

    /// If true, no implicit hydrogens are added to this atom: all of its
    /// hydrogens are explicit atoms. Set by the MOL2 and XYZ parsers, whose
    /// formats list every hydrogen (RDKit's `NoImplicit`).
    pub no_implicit: bool,

    /// Stereo parity (0 = not stereo, 1 = odd, 2 = even, 3 = either/unknown).
    pub stereo_parity: Option<u8>,

    /// Hydrogen count (0 = use default, 1 = H0, 2 = H1, etc.).
    pub hydrogen_count: Option<u8>,

    /// Valence (0 = use default, 15 = zero valence).
    pub valence: Option<u8>,

    /// Original V3000 atom ID (for round-trip preservation).
    pub v3000_id: Option<u32>,

    /// Atom-atom mapping number for reactions (V3000).
    pub atom_atom_mapping: Option<u32>,

    /// R-group label (1-32 for R1-R32).
    pub rgroup_label: Option<u8>,

    /// Radical state (0=none, 1=singlet, 2=doublet, 3=triplet).
    pub radical: Option<u8>,
}

/// Whether `symbol` can stand in an atom block: non-empty, printable ASCII,
/// no whitespace. Covers element symbols and query/pseudo atoms (`R#`, `*`,
/// `LP`) while rejecting text that would break the surrounding record.
pub(crate) fn is_atom_symbol(symbol: &str) -> bool {
    !symbol.is_empty() && symbol.chars().all(|c| c.is_ascii_graphic())
}

impl Atom {
    /// Creates a new atom with the given element and coordinates.
    pub fn new(index: usize, element: &str, x: f64, y: f64, z: f64) -> Self {
        Self {
            index,
            element: element.to_string(),
            x,
            y,
            z,
            formal_charge: 0,
            mass_difference: 0,
            isotope: None,
            partial_charge: None,
            no_implicit: false,
            stereo_parity: None,
            hydrogen_count: None,
            valence: None,
            v3000_id: None,
            atom_atom_mapping: None,
            rgroup_label: None,
            radical: None,
        }
    }

    /// Returns the 3D coordinates as a tuple.
    pub fn coords(&self) -> (f64, f64, f64) {
        (self.x, self.y, self.z)
    }

    /// Returns the distance to another atom.
    pub fn distance_to(&self, other: &Atom) -> f64 {
        let dx = self.x - other.x;
        let dy = self.y - other.y;
        let dz = self.z - other.z;
        (dx * dx + dy * dy + dz * dz).sqrt()
    }

    /// Number of unpaired electrons implied by the MDL radical code
    /// (singlet = 2, doublet = 1, triplet = 2), matching RDKit.
    pub fn radical_electrons(&self) -> u8 {
        match self.radical {
            Some(1) | Some(3) => 2,
            Some(2) => 1,
            _ => 0,
        }
    }

    /// Returns true if this atom has a non-zero formal charge.
    pub fn is_charged(&self) -> bool {
        self.formal_charge != 0
    }
}

impl Default for Atom {
    fn default() -> Self {
        Self {
            index: 0,
            element: String::new(),
            x: 0.0,
            y: 0.0,
            z: 0.0,
            formal_charge: 0,
            mass_difference: 0,
            isotope: None,
            partial_charge: None,
            no_implicit: false,
            stereo_parity: None,
            hydrogen_count: None,
            valence: None,
            v3000_id: None,
            atom_atom_mapping: None,
            rgroup_label: None,
            radical: None,
        }
    }
}
