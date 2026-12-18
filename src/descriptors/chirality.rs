//! CIP chirality perception for tetrahedral stereocenters.
//!
//! Detects tetrahedral stereocenters (four substituents with distinct
//! CIP-style ranks) and assigns RDKit-style chirality tags (CW/CCW) from the
//! 3D signed volume or 2D wedge/dash bonds. Atoms with duplicate ranks keep
//! their tag when they carry ring stereochemistry (cis/trans substituents on
//! a ring, cage bridgeheads), as in RDKit. Provides OGB atom feature 1.
//!
//! Note: CW/CCW are *not* R/S. Like RDKit's `ChiralType`, the tag describes
//! the order of the atom's bonds as listed in the molecule (looking from the
//! first neighbour, the others run clockwise or counterclockwise), so it
//! depends on atom/bond ordering, while R/S depends on CIP priorities.
//!
//! # Example
//!
//! ```rust
//! use sdfrust::{Molecule, Atom, Bond, BondOrder, BondStereo};
//! use sdfrust::descriptors::chirality::{ChiralTag, atom_chirality};
//!
//! // Simple achiral molecule: methane (all H neighbors are equivalent)
//! let mut mol = Molecule::new("methane");
//! mol.atoms.push(Atom::new(0, "C", 0.0, 0.0, 0.0));
//! mol.atoms.push(Atom::new(1, "H", 1.0, 0.0, 0.0));
//! mol.atoms.push(Atom::new(2, "H", -1.0, 0.0, 0.0));
//! mol.atoms.push(Atom::new(3, "H", 0.0, 1.0, 0.0));
//! mol.atoms.push(Atom::new(4, "H", 0.0, -1.0, 0.0));
//! mol.bonds.push(Bond::new(0, 1, BondOrder::Single));
//! mol.bonds.push(Bond::new(0, 2, BondOrder::Single));
//! mol.bonds.push(Bond::new(0, 3, BondOrder::Single));
//! mol.bonds.push(Bond::new(0, 4, BondOrder::Single));
//!
//! assert_eq!(atom_chirality(&mol, 0), ChiralTag::Unspecified);
//! ```

use std::cmp::Ordering;
use std::collections::VecDeque;

use crate::bond::{BondOrder, BondStereo};
use crate::descriptors::elements::get_element;
use crate::descriptors::hybridization::{Hybridization, all_hybridizations};
use crate::descriptors::rings::{Ring, sssr};
use crate::descriptors::valence::{all_implicit_hydrogen_counts, implicit_hydrogen_count};
use crate::graph::{AdjacencyList, is_hydrogen};
use crate::molecule::Molecule;

/// Maximum BFS depth for CIP priority assignment.
const MAX_CIP_DEPTH: usize = 64;

/// Threshold for the 2D (wedge/dash) signed volume to distinguish CW/CCW from flat.
const VOLUME_THRESHOLD: f64 = 0.01;

/// Chiral volumes (Å³) within this of zero count as planar in 3D, as in RDKit.
const ZERO_VOLUME_TOLERANCE: f64 = 0.1;

/// Chirality tag for a tetrahedral stereocenter.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ChiralTag {
    /// No chirality specified or not a stereocenter.
    Unspecified,
    /// Neighbours (in bond order) run clockwise viewed from the first one.
    /// This is RDKit's `CHI_TETRAHEDRAL_CW`, not the CIP label R.
    CW,
    /// Neighbours (in bond order) run counterclockwise viewed from the first
    /// one. This is RDKit's `CHI_TETRAHEDRAL_CCW`, not the CIP label S.
    CCW,
    /// Other chirality type.
    Other,
}

impl ChiralTag {
    /// Returns the OGB-compatible integer index.
    ///
    /// - 0 = Unspecified
    /// - 1 = CW
    /// - 2 = CCW
    /// - 3 = Other
    pub fn to_ogb_index(&self) -> u8 {
        match self {
            ChiralTag::Unspecified => 0,
            ChiralTag::CW => 1,
            ChiralTag::CCW => 2,
            ChiralTag::Other => 3,
        }
    }
}

// ============================================================
// CIP Priority
// ============================================================

/// CIP priority represented as layers of sorted atomic numbers from BFS expansion.
///
/// Layer 0 = immediate neighbor's atomic number.
/// Each subsequent layer = sorted (descending) atomic numbers at that BFS distance.
/// Compared lexicographically: first divergent layer decides; higher atomic number = higher priority.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct CipPriority {
    layers: Vec<Vec<u8>>,
}

impl Ord for CipPriority {
    fn cmp(&self, other: &Self) -> Ordering {
        for (a, b) in self.layers.iter().zip(other.layers.iter()) {
            let cmp = a.cmp(b);
            if cmp != Ordering::Equal {
                return cmp;
            }
        }
        self.layers.len().cmp(&other.layers.len())
    }
}

impl PartialOrd for CipPriority {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

/// Get the atomic number for an atom, returning 0 for unknown elements.
fn atomic_number_of(mol: &Molecule, idx: usize) -> u8 {
    get_element(&mol.atoms[idx].element)
        .map(|e| e.atomic_number)
        .unwrap_or(0)
}

/// Get the bond multiplicity for CIP phantom atom generation.
/// Single=1, Double=2, Triple=3, Aromatic=1 (treated as single for CIP).
fn bond_multiplicity(order: BondOrder) -> usize {
    match order {
        BondOrder::Single => 1,
        BondOrder::Double => 2,
        BondOrder::Triple => 3,
        BondOrder::Aromatic => 1,
        _ => 1,
    }
}

/// Per-atom data every CIP ranking of a molecule needs, computed once.
pub(crate) struct CipContext {
    /// Atomic number of each atom (0 for unknown elements).
    atomic_numbers: Vec<u8>,
    /// Implicit hydrogen count of each atom.
    pub(crate) implicit_h: Vec<u8>,
}

impl CipContext {
    /// Collect atomic numbers and implicit hydrogen counts of `mol`.
    pub(crate) fn new(mol: &Molecule) -> Self {
        Self {
            atomic_numbers: (0..mol.atom_count())
                .map(|i| atomic_number_of(mol, i))
                .collect(),
            implicit_h: all_implicit_hydrogen_counts(mol),
        }
    }
}

/// Compute CIP priority for a substituent starting at `start_neighbor` of `center`.
pub(crate) fn compute_cip_priority(
    mol: &Molecule,
    adj: &AdjacencyList,
    ctx: &CipContext,
    center: usize,
    start_neighbor: usize,
) -> CipPriority {
    let n = mol.atom_count();

    // Layer 0: atomic number of the immediate neighbor
    let start_an = if start_neighbor == usize::MAX {
        1 // implicit H
    } else {
        ctx.atomic_numbers[start_neighbor]
    };
    let mut layers = vec![vec![start_an]];

    // If implicit H, no further expansion
    if start_neighbor == usize::MAX {
        return CipPriority { layers };
    }

    // Find the bond between center and start_neighbor for multiplicity
    let start_mult = find_bond_multiplicity(mol, center, start_neighbor);

    // Initialize BFS frontier
    let mut current_real: Vec<usize> = vec![start_neighbor];
    // Track which real atoms we've added phantom copies for at this level
    let mut phantom_ans: Vec<u8> = Vec::new();
    // Add phantom copies for the start bond (multiplicity - 1)
    for _ in 1..start_mult {
        phantom_ans.push(ctx.atomic_numbers[start_neighbor]);
    }

    // Visited set
    let mut visited = vec![false; n];
    visited[center] = true;
    visited[start_neighbor] = true;

    for _depth in 1..MAX_CIP_DEPTH {
        let mut next_real: Vec<usize> = Vec::new();
        let mut layer_ans: Vec<u8> = Vec::new();

        // Add phantom atomic numbers carried from previous expansion
        layer_ans.extend_from_slice(&phantom_ans);
        phantom_ans.clear();

        for &node_idx in &current_real {
            // Expand real atom: add its neighbors
            for &(neighbor, bond_idx) in adj.neighbors(node_idx) {
                let an = ctx.atomic_numbers[neighbor];
                let mult = mol
                    .bonds
                    .get(bond_idx)
                    .map(|b| bond_multiplicity(b.order))
                    .unwrap_or(1);

                if visited[neighbor] {
                    // Visited atom: include its atomic number as phantom (don't expand)
                    // One copy for the bond itself, plus (mult-1) for double/triple bond phantoms
                    for _ in 0..mult {
                        layer_ans.push(an);
                    }
                } else {
                    // New atom: one real copy + (mult-1) phantom copies
                    layer_ans.push(an);
                    next_real.push(neighbor);
                    visited[neighbor] = true;
                    for _ in 1..mult {
                        layer_ans.push(an);
                    }
                }
            }

            // Add implicit hydrogens at this node
            layer_ans.extend(std::iter::repeat_n(1u8, ctx.implicit_h[node_idx] as usize));
        }

        if layer_ans.is_empty() {
            break;
        }

        // Sort descending (higher atomic number = higher priority)
        layer_ans.sort_unstable_by(|a, b| b.cmp(a));
        layers.push(layer_ans);

        current_real = next_real;
        if current_real.is_empty() {
            break;
        }
    }

    CipPriority { layers }
}

/// Find the bond multiplicity between two atoms.
fn find_bond_multiplicity(mol: &Molecule, a: usize, b: usize) -> usize {
    for bond in &mol.bonds {
        if (bond.atom1 == a && bond.atom2 == b) || (bond.atom1 == b && bond.atom2 == a) {
            return bond_multiplicity(bond.order);
        }
    }
    1
}

// ============================================================
// Stereocenter Detection
// ============================================================

/// Normalize element symbol: uppercase first, lowercase rest.
fn normalize_element(element: &str) -> String {
    let elem = element.trim();
    let mut chars = elem.chars();
    match chars.next() {
        None => String::new(),
        Some(first) => first.to_uppercase().collect::<String>() + &chars.as_str().to_lowercase(),
    }
}

/// Check if an atom is a potential tetrahedral stereocenter.
fn is_potential_stereocenter(
    mol: &Molecule,
    idx: usize,
    adj: &AdjacencyList,
    hybridizations: &[Hybridization],
) -> bool {
    // Must be SP3
    if hybridizations[idx] != Hybridization::SP3 {
        return false;
    }

    // Skip hydrogen
    if is_hydrogen(&mol.atoms[idx].element) {
        return false;
    }

    let elem = normalize_element(&mol.atoms[idx].element);

    // Neutral nitrogen inverts; only quaternary/protonated N+ is a center
    if elem == "N" && mol.atoms[idx].formal_charge != 1 {
        return false;
    }

    // A carbon with a double or triple bond cannot be a tetrahedral center
    // (guards against over-valent input that still counts as SP3)
    if elem == "C"
        && adj
            .neighbors(idx)
            .iter()
            .any(|&(_, b)| matches!(mol.bonds[b].order, BondOrder::Double | BondOrder::Triple))
    {
        return false;
    }

    // Must have exactly 4 substituents (explicit + implicit H)
    let explicit = adj.degree(idx);
    let impl_h = implicit_hydrogen_count(mol, idx);
    let total = explicit + impl_h as usize;

    // Sulfoxides/sulfonium (S, Se with three substituents) use their lone
    // pair as the fourth
    let lone_pair_center = total == 3 && matches!(elem.as_str(), "S" | "Se");
    if total != 4 && !lone_pair_center {
        return false;
    }

    // Skip if 2+ implicit H (can't have 4 different substituents)
    if impl_h >= 2 {
        return false;
    }

    // Allow: C, N+, S, P, Se, Si, Ge
    matches!(elem.as_str(), "C" | "N" | "S" | "P" | "Se" | "Si" | "Ge")
}

// ============================================================
// Spatial Arrangement (Signed Volume)
// ============================================================

/// Check if a molecule has 2D coordinates (all z approximately 0).
fn is_2d(mol: &Molecule) -> bool {
    mol.atoms.iter().all(|a| a.z.abs() < 1e-6)
}

/// Get the z-offset for a neighbor based on wedge/dash bonds (2D only).
///
/// In SDF V2000, stereo is from atom1 toward atom2:
/// - Up (wedge, 1): atom2 toward viewer → z = +1
/// - Down (dashed, 6): atom2 away from viewer → z = -1
fn get_z_offset(mol: &Molecule, center: usize, neighbor: usize) -> f64 {
    for bond in &mol.bonds {
        if bond.atom1 == center && bond.atom2 == neighbor {
            return match bond.stereo {
                BondStereo::Up => 1.0,
                BondStereo::Down => -1.0,
                _ => 0.0,
            };
        }
        if bond.atom2 == center && bond.atom1 == neighbor {
            // Reversed bond direction: invert stereo interpretation
            return match bond.stereo {
                BondStereo::Up => -1.0,
                BondStereo::Down => 1.0,
                _ => 0.0,
            };
        }
    }
    0.0
}

/// Check if the stereocenter has any wedge/dash bond information.
fn has_stereo_bonds(mol: &Molecule, center: usize) -> bool {
    mol.bonds.iter().any(|bond| {
        bond.stereo != BondStereo::None && (bond.atom1 == center || bond.atom2 == center)
    })
}

/// Get the position of a substituent, with z-modification for 2D molecules.
fn substituent_position(
    mol: &Molecule,
    center: usize,
    sub_idx: usize,
    mol_is_2d: bool,
) -> (f64, f64, f64) {
    let atom = &mol.atoms[sub_idx];
    let z = if mol_is_2d {
        get_z_offset(mol, center, sub_idx)
    } else {
        atom.z
    };
    (atom.x, atom.y, z)
}

/// Synthesize a position for an implicit hydrogen atom.
///
/// Places the H opposite the centroid of explicit neighbors, ensuring
/// it's on the opposite side of the z-axis from any z-offset neighbors.
fn synthesize_implicit_h_position(
    center_pos: (f64, f64, f64),
    explicit_positions: &[(f64, f64, f64)],
) -> (f64, f64, f64) {
    let (cx, cy, cz) = center_pos;

    if explicit_positions.is_empty() {
        return (cx + 1.0, cy, cz);
    }

    let n = explicit_positions.len() as f64;
    let avg_x: f64 = explicit_positions.iter().map(|p| p.0).sum::<f64>() / n;
    let avg_y: f64 = explicit_positions.iter().map(|p| p.1).sum::<f64>() / n;
    let avg_z: f64 = explicit_positions.iter().map(|p| p.2).sum::<f64>() / n;

    // Place H opposite the centroid through the center
    let dx = cx - avg_x;
    let dy = cy - avg_y;
    let dz = cz - avg_z;
    let len = (dx * dx + dy * dy + dz * dz).sqrt();

    if len < 1e-10 {
        // Neighbors are symmetric around center; place H along z-axis
        return (cx, cy, cz + 1.0);
    }

    let scale = 1.0 / len;
    (cx + dx * scale, cy + dy * scale, cz + dz * scale)
}

/// Compute the signed volume of the tetrahedron formed by 4 substituent positions
/// relative to the center.
///
/// Substituents are ordered by atom index (ascending), with implicit H last.
/// With the 4th neighbor behind the center:
/// negative → CW, positive → CCW, near-zero → Unspecified.
fn signed_volume(subs: &[(f64, f64, f64); 4], center: &(f64, f64, f64)) -> f64 {
    // Vectors from center to each substituent
    let v: [(f64, f64, f64); 4] = [
        (
            subs[0].0 - center.0,
            subs[0].1 - center.1,
            subs[0].2 - center.2,
        ),
        (
            subs[1].0 - center.0,
            subs[1].1 - center.1,
            subs[1].2 - center.2,
        ),
        (
            subs[2].0 - center.0,
            subs[2].1 - center.1,
            subs[2].2 - center.2,
        ),
        (
            subs[3].0 - center.0,
            subs[3].1 - center.1,
            subs[3].2 - center.2,
        ),
    ];

    // a = v[0] - v[3], b = v[1] - v[3], c = v[2] - v[3]
    let a = (v[0].0 - v[3].0, v[0].1 - v[3].1, v[0].2 - v[3].2);
    let b = (v[1].0 - v[3].0, v[1].1 - v[3].1, v[1].2 - v[3].2);
    let c = (v[2].0 - v[3].0, v[2].1 - v[3].1, v[2].2 - v[3].2);

    // Cross product b x c
    let bxc = (
        b.1 * c.2 - b.2 * c.1,
        b.2 * c.0 - b.0 * c.2,
        b.0 * c.1 - b.1 * c.0,
    );

    // Dot product a . (b x c)
    a.0 * bxc.0 + a.1 * bxc.1 + a.2 * bxc.2
}

/// Chiral tag from 3D coordinates, following RDKit's `assignChiralTypesFrom3D`:
/// the triple product of the first three neighbour vectors (in bond order)
/// decides; when those are coplanar with the center, a fourth neighbour does.
fn tag_from_3d(neighbors: &[(f64, f64, f64)], center: &(f64, f64, f64)) -> ChiralTag {
    if neighbors.len() < 3 {
        return ChiralTag::Unspecified;
    }
    let rel = |p: &(f64, f64, f64)| (p.0 - center.0, p.1 - center.1, p.2 - center.2);
    let triple = |a: (f64, f64, f64), b: (f64, f64, f64), c: (f64, f64, f64)| {
        a.0 * (b.1 * c.2 - b.2 * c.1)
            + a.1 * (b.2 * c.0 - b.0 * c.2)
            + a.2 * (b.0 * c.1 - b.1 * c.0)
    };
    let tag = |vol: f64| {
        if vol < -ZERO_VOLUME_TOLERANCE {
            ChiralTag::CW
        } else if vol > ZERO_VOLUME_TOLERANCE {
            ChiralTag::CCW
        } else {
            ChiralTag::Unspecified
        }
    };
    let (v1, v2, v3) = (rel(&neighbors[0]), rel(&neighbors[1]), rel(&neighbors[2]));
    match tag(triple(v1, v2, v3)) {
        // The fourth neighbour points the opposite way to the third
        ChiralTag::Unspecified if neighbors.len() == 4 => tag(-triple(v1, v2, rel(&neighbors[3]))),
        found => found,
    }
}

// ============================================================
// Public API
// ============================================================

/// Determine the chirality of atom `idx`.
///
/// Uses CIP-style ranking to detect stereocenters and the signed volume of
/// the neighbours (in bond order) to assign CW/CCW, matching RDKit's chiral
/// tags. Returns `Unspecified` for non-stereocenters.
///
/// # Example
///
/// ```rust
/// use sdfrust::{Molecule, Atom, Bond, BondOrder};
/// use sdfrust::descriptors::chirality::{ChiralTag, atom_chirality};
///
/// let mut mol = Molecule::new("test");
/// mol.atoms.push(Atom::new(0, "C", 0.0, 0.0, 0.0));
/// mol.atoms.push(Atom::new(1, "F", 1.0, 0.0, 0.0));
/// mol.atoms.push(Atom::new(2, "Cl", 0.0, 1.0, 0.0));
/// mol.atoms.push(Atom::new(3, "Br", 0.0, 0.0, 1.0));
/// mol.atoms.push(Atom::new(4, "H", -1.0, -1.0, -1.0));
/// mol.bonds.push(Bond::new(0, 1, BondOrder::Single));
/// mol.bonds.push(Bond::new(0, 2, BondOrder::Single));
/// mol.bonds.push(Bond::new(0, 3, BondOrder::Single));
/// mol.bonds.push(Bond::new(0, 4, BondOrder::Single));
///
/// let tag = atom_chirality(&mol, 0);
/// assert!(tag == ChiralTag::CW || tag == ChiralTag::CCW);
/// ```
pub fn atom_chirality(mol: &Molecule, idx: usize) -> ChiralTag {
    all_chiralities(mol)
        .get(idx)
        .copied()
        .unwrap_or(ChiralTag::Unspecified)
}

/// Compute chirality for all atoms in the molecule.
///
/// Returns a vector of length `mol.atom_count()`.
///
/// # Example
///
/// ```rust
/// use sdfrust::{Molecule, Atom, Bond, BondOrder};
/// use sdfrust::descriptors::chirality::{ChiralTag, all_chiralities};
///
/// let mut mol = Molecule::new("ethane");
/// mol.atoms.push(Atom::new(0, "C", 0.0, 0.0, 0.0));
/// mol.atoms.push(Atom::new(1, "C", 1.5, 0.0, 0.0));
/// mol.bonds.push(Bond::new(0, 1, BondOrder::Single));
///
/// let chiralities = all_chiralities(&mol);
/// assert_eq!(chiralities[0], ChiralTag::Unspecified);
/// assert_eq!(chiralities[1], ChiralTag::Unspecified);
/// ```
pub fn all_chiralities(mol: &Molecule) -> Vec<ChiralTag> {
    let n = mol.atom_count();
    if n == 0 {
        return Vec::new();
    }

    let adj = AdjacencyList::from_molecule(mol);
    let cip = CipContext::new(mol);
    let hybridizations = all_hybridizations(mol);
    let mol_is_2d = is_2d(mol);

    let mut result = vec![ChiralTag::Unspecified; n];
    // Geometric tags of atoms ruled out only by duplicate neighbour ranks
    let mut ring_candidates = vec![ChiralTag::Unspecified; n];

    for (i, chirality) in result.iter_mut().enumerate() {
        if !is_potential_stereocenter(mol, i, &adj, &hybridizations) {
            continue;
        }

        // For 2D molecules, we need wedge/dash bonds to determine chirality
        if mol_is_2d && !has_stereo_bonds(mol, i) {
            continue;
        }

        // Collect substituents with CIP priorities for stereocenter detection
        // Neighbours in bond order: RDKit's CW/CCW is relative to the order of
        // the atom's bonds in the molecule (for SMILES-derived files this is
        // usually also atom-index order).
        let explicit_neighbors = adj.neighbor_atoms(i);
        let impl_h = implicit_hydrogen_count(mol, i);

        let mut sub_priorities: Vec<(CipPriority, usize)> = Vec::with_capacity(4);
        for &neighbor in &explicit_neighbors {
            let priority = compute_cip_priority(mol, &adj, &cip, i, neighbor);
            sub_priorities.push((priority, neighbor));
        }
        // Add implicit H (lowest real priority) and, for sulfoxide-like
        // centers, the lone pair (lower still); both go last, as in RDKit
        let lone_pairs = usize::from(explicit_neighbors.len() + impl_h as usize == 3);
        for _ in 0..impl_h {
            let priority = CipPriority {
                layers: vec![vec![1]],
            };
            sub_priorities.push((priority, usize::MAX));
        }
        for _ in 0..lone_pairs {
            let priority = CipPriority {
                layers: vec![vec![0]],
            };
            sub_priorities.push((priority, usize::MAX));
        }

        // Check all 4 substituents have different CIP priorities (true stereocenter)
        if sub_priorities.len() != 4 {
            continue;
        }
        // Sort by CIP priority to check for duplicates
        let mut sorted_prios: Vec<&CipPriority> = sub_priorities.iter().map(|(p, _)| p).collect();
        sorted_prios.sort();
        // Duplicate ranks rule out an ordinary stereocenter, but the atom may
        // still carry ring stereochemistry (resolved after this loop).
        // An implicit H next to an explicit one is a CH2, however the explicit
        // H's branch was ranked.
        let two_hydrogens = impl_h > 0
            && explicit_neighbors
                .iter()
                .any(|&nb| is_hydrogen(&mol.atoms[nb].element) && mol.atoms[nb].isotope.is_none());
        let has_duplicates = two_hydrogens
            || sorted_prios[0] == sorted_prios[1]
            || sorted_prios[1] == sorted_prios[2]
            || sorted_prios[2] == sorted_prios[3];

        // Get positions for signed volume calculation.
        // RDKit's CW/CCW is based on bond order (not CIP priority order).
        // Implicit H goes last.
        let center_pos = if mol_is_2d {
            (mol.atoms[i].x, mol.atoms[i].y, 0.0)
        } else {
            (mol.atoms[i].x, mol.atoms[i].y, mol.atoms[i].z)
        };

        // Build ordered neighbor list: explicit (bond order) + implicit H last
        let ordered_neighbors: Vec<usize> = {
            let mut v: Vec<usize> = explicit_neighbors.clone();
            for _ in 0..impl_h as usize + lone_pairs {
                v.push(usize::MAX);
            }
            v
        };

        // Collect explicit neighbor positions (needed for implicit H synthesis)
        let explicit_positions: Vec<(f64, f64, f64)> = ordered_neighbors
            .iter()
            .filter(|idx| **idx != usize::MAX)
            .map(|idx| substituent_position(mol, i, *idx, mol_is_2d))
            .collect();

        let mut positions = [(0.0, 0.0, 0.0); 4];
        for (k, &sub_idx) in ordered_neighbors.iter().enumerate() {
            if sub_idx == usize::MAX {
                // Implicit H: synthesize position
                positions[k] = synthesize_implicit_h_position(center_pos, &explicit_positions);
            } else {
                positions[k] = substituent_position(mol, i, sub_idx, mol_is_2d);
            }
        }

        let tag = if mol_is_2d {
            // Wedge/dash drawing: signed volume of the four substituents, with
            // the 4th neighbor (or implicit H) behind the center.
            let vol = signed_volume(&positions, &center_pos);
            if vol < -VOLUME_THRESHOLD {
                ChiralTag::CW
            } else if vol > VOLUME_THRESHOLD {
                ChiralTag::CCW
            } else {
                ChiralTag::Unspecified
            }
        } else {
            tag_from_3d(&explicit_positions, &center_pos)
        };
        if has_duplicates {
            ring_candidates[i] = tag;
        } else {
            *chirality = tag;
        }
    }

    if ring_candidates.iter().any(|&t| t != ChiralTag::Unspecified) {
        for i in ring_stereo_atoms(mol, &adj, &cip, &ring_candidates) {
            result[i] = ring_candidates[i];
        }
    }

    result
}

// ============================================================
// Ring Stereochemistry
// ============================================================

/// Whether `idx` is a bridgehead: at least three ring bonds, and every SSSR
/// ring through it shares two or more bonds with another ring through it
/// (RDKit's `queryIsAtomBridgehead`).
fn is_bridgehead(adj: &AdjacencyList, rings: &[Ring], ring_bond: &[bool], idx: usize) -> bool {
    let atom_ring_bonds: Vec<usize> = adj
        .neighbors(idx)
        .iter()
        .map(|&(_, b)| b)
        .filter(|&b| ring_bond[b])
        .collect();
    if atom_ring_bonds.len() < 3 {
        return false;
    }
    let through_atom = |r: &Ring| r.bonds.iter().any(|b| atom_ring_bonds.contains(b));
    let mut overlaps = vec![false; rings.len()];
    for (i, ring_i) in rings.iter().enumerate() {
        if !through_atom(ring_i) {
            continue;
        }
        for (j, ring_j) in rings.iter().enumerate().skip(i + 1) {
            let shared = ring_j
                .bonds
                .iter()
                .filter(|b| ring_i.bonds.contains(b))
                .count();
            if shared >= 2 && through_atom(ring_j) {
                overlaps[i] = true;
                overlaps[j] = true;
            }
        }
        if !overlaps[i] {
            return false;
        }
    }
    true
}

/// Whether a ring atom whose neighbours have duplicate ranks can still be a
/// ring stereocenter (RDKit's `atomIsCandidateForRingStereochem`).
fn is_ring_stereo_candidate(
    mol: &Molecule,
    adj: &AdjacencyList,
    cip: &CipContext,
    rings: &[Ring],
    ring_bond: &[bool],
    idx: usize,
) -> bool {
    let neighbors = adj.neighbors(idx);
    if !neighbors.iter().any(|&(_, b)| ring_bond[b]) {
        return false;
    }
    // Three-coordinate N inverts unless it is in a 3-ring or a bridgehead
    if normalize_element(&mol.atoms[idx].element) == "N"
        && neighbors.len() + implicit_hydrogen_count(mol, idx) as usize == 3
        && !rings
            .iter()
            .any(|r| r.size() == 3 && r.atoms.contains(&idx))
        && !is_bridgehead(adj, rings, ring_bond, idx)
    {
        return false;
    }

    let mut ring_ranks: Vec<CipPriority> = Vec::new();
    let mut ring_count = 0;
    let mut chain_ranks: Vec<CipPriority> = Vec::new();
    for &(neighbor, b) in neighbors {
        let rank = compute_cip_priority(mol, adj, cip, idx, neighbor);
        if ring_bond[b] {
            ring_count += 1;
            if !ring_ranks.contains(&rank) {
                ring_ranks.push(rank);
            }
        } else {
            chain_ranks.push(rank);
        }
    }
    match chain_ranks.len() {
        // Two different chain substituents on a ring whose two arms are equivalent
        2 => chain_ranks[0] != chain_ranks[1] && ring_count != ring_ranks.len(),
        1 => ring_count > ring_ranks.len(),
        0 => {
            (ring_count == 4 && ring_ranks.len() == 3) || (ring_count == 3 && ring_ranks.len() == 2)
        }
        _ => false,
    }
}

/// Atoms that keep their tag through ring stereochemistry: candidates with
/// another candidate reachable along ring bonds, as in cis/trans
/// 1,4-disubstituted cyclohexanes (RDKit's `findChiralAtomSpecialCases`).
///
/// `tags` holds the geometric tag of every atom with duplicate neighbour
/// ranks, and `Unspecified` elsewhere.
fn ring_stereo_atoms(
    mol: &Molecule,
    adj: &AdjacencyList,
    cip: &CipContext,
    tags: &[ChiralTag],
) -> Vec<usize> {
    let rings = sssr(mol);
    if rings.is_empty() {
        return Vec::new();
    }
    let mut ring_bond = vec![false; mol.bond_count()];
    for b in rings.iter().flat_map(|r| r.bonds.iter()) {
        ring_bond[*b] = true;
    }
    let n = mol.atom_count();
    let mut candidate_cache: Vec<Option<bool>> = vec![None; n];
    let mut is_candidate = |i: usize| {
        *candidate_cache[i].get_or_insert_with(|| {
            tags[i] != ChiralTag::Unspecified
                && is_ring_stereo_candidate(mol, adj, cip, &rings, &ring_bond, i)
        })
    };

    let mut kept = vec![false; n];
    let mut atoms_seen = vec![false; n];
    let mut atoms_used = vec![false; n];
    let mut bonds_seen = vec![false; mol.bond_count()];
    for start in 0..n {
        if atoms_seen[start] || !is_candidate(start) {
            continue;
        }
        // Breadth-first walk along ring bonds, looking for partner candidates
        let mut queue: VecDeque<usize> = VecDeque::new();
        let mut expand = |atom: usize,
                          queue: &mut VecDeque<usize>,
                          atoms_seen: &[bool],
                          atoms_used: &mut [bool],
                          require_unused: bool| {
            for &(other, b) in adj.neighbors(atom) {
                if bonds_seen[b] {
                    continue;
                }
                bonds_seen[b] = true;
                if ring_bond[b] && !atoms_seen[other] && !(require_unused && atoms_used[other]) {
                    queue.push_back(other);
                    atoms_used[other] = true;
                }
            }
        };
        expand(start, &mut queue, &atoms_seen, &mut atoms_used, false);
        while let Some(atom) = queue.pop_front() {
            atoms_seen[atom] = true;
            if is_candidate(atom) {
                kept[atom] = true;
                kept[start] = true;
            }
            expand(atom, &mut queue, &atoms_seen, &mut atoms_used, true);
        }
        atoms_seen[start] = true;
    }
    (0..n).filter(|&i| kept[i]).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::atom::Atom;
    use crate::bond::{Bond, BondOrder, BondStereo};

    #[test]
    fn test_tag_from_3d_matches_rdkit_volume_rule() {
        let center = (0.0, 0.0, 0.0);
        let tetrahedron = [
            (1.0, 1.0, 1.0),
            (1.0, -1.0, -1.0),
            (-1.0, 1.0, -1.0),
            (-1.0, -1.0, 1.0),
        ];
        let tag = tag_from_3d(&tetrahedron, &center);
        assert_ne!(tag, ChiralTag::Unspecified);
        // Three neighbours are enough, and swapping two inverts the tag
        assert_eq!(tag_from_3d(&tetrahedron[..3], &center), tag);
        let swapped = [
            tetrahedron[1],
            tetrahedron[0],
            tetrahedron[2],
            tetrahedron[3],
        ];
        assert_ne!(tag_from_3d(&swapped, &center), tag);
        assert_ne!(tag_from_3d(&swapped, &center), ChiralTag::Unspecified);

        // First three coplanar with the center: the fourth neighbour decides
        let flat_first_three = [
            (1.0, 0.0, 0.0),
            (-0.5, 0.87, 0.0),
            (-0.5, -0.87, 0.0),
            (0.0, 0.0, 1.0),
        ];
        assert_eq!(
            tag_from_3d(&flat_first_three[..3], &center),
            ChiralTag::Unspecified
        );
        assert_ne!(
            tag_from_3d(&flat_first_three, &center),
            ChiralTag::Unspecified
        );

        // Volumes inside RDKit's 0.1 tolerance are planar
        let nearly_flat = [(1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (-1.0, -1.0, 0.05)];
        assert_eq!(tag_from_3d(&nearly_flat, &center), ChiralTag::Unspecified);
    }

    #[test]
    fn test_achiral_methane() {
        let mut mol = Molecule::new("methane");
        mol.atoms.push(Atom::new(0, "C", 0.0, 0.0, 0.0));
        mol.atoms.push(Atom::new(1, "H", 1.0, 0.0, 0.0));
        mol.atoms.push(Atom::new(2, "H", -1.0, 0.0, 0.0));
        mol.atoms.push(Atom::new(3, "H", 0.0, 1.0, 0.0));
        mol.atoms.push(Atom::new(4, "H", 0.0, -1.0, 0.0));
        mol.bonds.push(Bond::new(0, 1, BondOrder::Single));
        mol.bonds.push(Bond::new(0, 2, BondOrder::Single));
        mol.bonds.push(Bond::new(0, 3, BondOrder::Single));
        mol.bonds.push(Bond::new(0, 4, BondOrder::Single));

        assert_eq!(atom_chirality(&mol, 0), ChiralTag::Unspecified);
    }

    #[test]
    fn test_sp2_not_stereocenter() {
        let mut mol = Molecule::new("ethylene");
        mol.atoms.push(Atom::new(0, "C", 0.0, 0.0, 0.0));
        mol.atoms.push(Atom::new(1, "C", 1.3, 0.0, 0.0));
        mol.bonds.push(Bond::new(0, 1, BondOrder::Double));

        assert_eq!(atom_chirality(&mol, 0), ChiralTag::Unspecified);
    }

    #[test]
    fn test_nitrogen_not_stereocenter() {
        // Nitrogen is always Unspecified (invertible pyramid)
        let mut mol = Molecule::new("amine");
        mol.atoms.push(Atom::new(0, "N", 0.0, 0.0, 0.0));
        mol.atoms.push(Atom::new(1, "C", 1.0, 0.0, 0.0));
        mol.atoms.push(Atom::new(2, "C", 0.0, 1.0, 0.0));
        mol.atoms.push(Atom::new(3, "C", 0.0, 0.0, 1.0));
        mol.bonds.push(Bond::new(0, 1, BondOrder::Single));
        mol.bonds.push(Bond::new(0, 2, BondOrder::Single));
        mol.bonds.push(Bond::new(0, 3, BondOrder::Single));

        assert_eq!(atom_chirality(&mol, 0), ChiralTag::Unspecified);
    }

    #[test]
    fn test_chiral_3d_r() {
        // C with F, Cl, Br, H in 3D → R configuration
        // Arrange so signed volume is negative → CW
        let mut mol = Molecule::new("r_chiral");
        mol.atoms.push(Atom::new(0, "C", 0.0, 0.0, 0.0));
        mol.atoms.push(Atom::new(1, "Br", -1.0, -1.0, 1.0));
        mol.atoms.push(Atom::new(2, "Cl", -1.0, 1.0, -1.0));
        mol.atoms.push(Atom::new(3, "F", 1.0, -1.0, -1.0));
        mol.atoms.push(Atom::new(4, "H", 1.0, 1.0, 1.0));
        mol.bonds.push(Bond::new(0, 1, BondOrder::Single));
        mol.bonds.push(Bond::new(0, 2, BondOrder::Single));
        mol.bonds.push(Bond::new(0, 3, BondOrder::Single));
        mol.bonds.push(Bond::new(0, 4, BondOrder::Single));

        let tag = atom_chirality(&mol, 0);
        assert!(
            tag == ChiralTag::CW || tag == ChiralTag::CCW,
            "Expected CW or CCW, got {:?}",
            tag
        );
    }

    #[test]
    fn test_chiral_3d_cw_ccw_differ() {
        // Two enantiomers should give opposite chirality tags
        let mut mol_r = Molecule::new("r");
        mol_r.atoms.push(Atom::new(0, "C", 0.0, 0.0, 0.0));
        mol_r.atoms.push(Atom::new(1, "Br", 1.0, 0.0, 0.0));
        mol_r.atoms.push(Atom::new(2, "Cl", 0.0, 1.0, 0.0));
        mol_r.atoms.push(Atom::new(3, "F", 0.0, 0.0, 1.0));
        mol_r.atoms.push(Atom::new(4, "H", -1.0, -1.0, -1.0));
        mol_r.bonds.push(Bond::new(0, 1, BondOrder::Single));
        mol_r.bonds.push(Bond::new(0, 2, BondOrder::Single));
        mol_r.bonds.push(Bond::new(0, 3, BondOrder::Single));
        mol_r.bonds.push(Bond::new(0, 4, BondOrder::Single));

        // Mirror image: reflect F across z-axis
        let mut mol_s = Molecule::new("s");
        mol_s.atoms.push(Atom::new(0, "C", 0.0, 0.0, 0.0));
        mol_s.atoms.push(Atom::new(1, "Br", 1.0, 0.0, 0.0));
        mol_s.atoms.push(Atom::new(2, "Cl", 0.0, 1.0, 0.0));
        mol_s.atoms.push(Atom::new(3, "F", 0.0, 0.0, -1.0));
        mol_s.atoms.push(Atom::new(4, "H", -1.0, -1.0, 1.0));
        mol_s.bonds.push(Bond::new(0, 1, BondOrder::Single));
        mol_s.bonds.push(Bond::new(0, 2, BondOrder::Single));
        mol_s.bonds.push(Bond::new(0, 3, BondOrder::Single));
        mol_s.bonds.push(Bond::new(0, 4, BondOrder::Single));

        let tag_r = atom_chirality(&mol_r, 0);
        let tag_s = atom_chirality(&mol_s, 0);

        assert_ne!(tag_r, ChiralTag::Unspecified, "R should be chiral");
        assert_ne!(tag_s, ChiralTag::Unspecified, "S should be chiral");
        assert_ne!(
            tag_r, tag_s,
            "Enantiomers should have different chirality tags"
        );
    }

    #[test]
    fn test_2d_with_wedge() {
        // 2D molecule with wedge bond (Up) on one neighbor
        let mut mol = Molecule::new("chiral_2d");
        mol.atoms.push(Atom::new(0, "C", 0.0, 0.0, 0.0));
        mol.atoms.push(Atom::new(1, "F", 1.0, 0.0, 0.0));
        mol.atoms.push(Atom::new(2, "Cl", -1.0, 0.0, 0.0));
        mol.atoms.push(Atom::new(3, "Br", 0.0, 1.0, 0.0));
        mol.atoms.push(Atom::new(4, "H", 0.0, -1.0, 0.0));
        mol.bonds
            .push(Bond::with_stereo(0, 1, BondOrder::Single, BondStereo::Up));
        mol.bonds.push(Bond::new(0, 2, BondOrder::Single));
        mol.bonds.push(Bond::new(0, 3, BondOrder::Single));
        mol.bonds.push(Bond::new(0, 4, BondOrder::Single));

        let tag = atom_chirality(&mol, 0);
        assert!(
            tag == ChiralTag::CW || tag == ChiralTag::CCW,
            "Expected CW or CCW for 2D chiral center with wedge bond, got {:?}",
            tag
        );
    }

    #[test]
    fn test_2d_no_wedge_unspecified() {
        // 2D molecule without any wedge/dash bonds → can't determine chirality
        let mut mol = Molecule::new("flat");
        mol.atoms.push(Atom::new(0, "C", 0.0, 0.0, 0.0));
        mol.atoms.push(Atom::new(1, "F", 1.0, 0.0, 0.0));
        mol.atoms.push(Atom::new(2, "Cl", -1.0, 0.0, 0.0));
        mol.atoms.push(Atom::new(3, "Br", 0.0, 1.0, 0.0));
        mol.atoms.push(Atom::new(4, "H", 0.0, -1.0, 0.0));
        mol.bonds.push(Bond::new(0, 1, BondOrder::Single));
        mol.bonds.push(Bond::new(0, 2, BondOrder::Single));
        mol.bonds.push(Bond::new(0, 3, BondOrder::Single));
        mol.bonds.push(Bond::new(0, 4, BondOrder::Single));

        assert_eq!(atom_chirality(&mol, 0), ChiralTag::Unspecified);
    }

    #[test]
    fn test_symmetric_substituents_not_stereocenter() {
        // C with two identical substituents (two methyl groups)
        // C bonded to: CH3, CH3, F, H → not a stereocenter
        let mut mol = Molecule::new("symmetric");
        mol.atoms.push(Atom::new(0, "C", 0.0, 0.0, 0.0));
        mol.atoms.push(Atom::new(1, "C", 1.0, 0.0, 0.0)); // methyl 1
        mol.atoms.push(Atom::new(2, "C", -1.0, 0.0, 0.0)); // methyl 2
        mol.atoms.push(Atom::new(3, "F", 0.0, 1.0, 0.0));
        mol.atoms.push(Atom::new(4, "H", 0.0, 0.0, 1.0));
        mol.bonds.push(Bond::new(0, 1, BondOrder::Single));
        mol.bonds.push(Bond::new(0, 2, BondOrder::Single));
        mol.bonds.push(Bond::new(0, 3, BondOrder::Single));
        mol.bonds.push(Bond::new(0, 4, BondOrder::Single));

        assert_eq!(atom_chirality(&mol, 0), ChiralTag::Unspecified);
    }

    #[test]
    fn test_ogb_index() {
        assert_eq!(ChiralTag::Unspecified.to_ogb_index(), 0);
        assert_eq!(ChiralTag::CW.to_ogb_index(), 1);
        assert_eq!(ChiralTag::CCW.to_ogb_index(), 2);
        assert_eq!(ChiralTag::Other.to_ogb_index(), 3);
    }

    #[test]
    fn test_empty_molecule() {
        let mol = Molecule::new("empty");
        assert!(all_chiralities(&mol).is_empty());
    }

    #[test]
    fn test_all_chiralities_length() {
        let mut mol = Molecule::new("test");
        mol.atoms.push(Atom::new(0, "C", 0.0, 0.0, 0.0));
        mol.atoms.push(Atom::new(1, "H", 1.0, 0.0, 0.0));
        mol.bonds.push(Bond::new(0, 1, BondOrder::Single));

        let chiralities = all_chiralities(&mol);
        assert_eq!(chiralities.len(), 2);
    }

    #[test]
    fn test_cip_double_bond_phantom() {
        // C bonded to: O (double bond, i.e., C=O), OH, NH2, H
        // CIP priorities: O(=) > OH > NH2 > H
        // The double bond phantom makes the C=O oxygen rank higher than O-H
        let mut mol = Molecule::new("cip_test");
        mol.atoms.push(Atom::new(0, "C", 0.0, 0.0, 0.0)); // center
        mol.atoms.push(Atom::new(1, "O", 1.0, 0.0, 1.0)); // carbonyl O
        mol.atoms.push(Atom::new(2, "O", -1.0, 0.0, 0.0)); // hydroxyl O
        mol.atoms.push(Atom::new(3, "N", 0.0, 1.0, 0.0)); // amino N
        mol.atoms.push(Atom::new(4, "H", 0.0, -1.0, -1.0));

        // C=O double bond, C-OH single, C-NH2 single, C-H single
        mol.bonds.push(Bond::new(0, 1, BondOrder::Double));
        mol.bonds.push(Bond::new(0, 2, BondOrder::Single));
        mol.bonds.push(Bond::new(0, 3, BondOrder::Single));
        mol.bonds.push(Bond::new(0, 4, BondOrder::Single));

        // This is not SP3 (it has a double bond → SP2), so it won't be detected as a stereocenter
        // That's correct behavior - only SP3 centers are tetrahedral stereocenters
        assert_eq!(atom_chirality(&mol, 0), ChiralTag::Unspecified);
    }

    #[test]
    fn test_aspirin_no_stereocenters() {
        // Parse aspirin - should have no stereocenters
        let path = std::path::Path::new("tests/test_data/aspirin.sdf");
        if path.exists() {
            let mol = crate::parse_sdf_file(path).unwrap();
            let chiralities = all_chiralities(&mol);
            assert!(
                chiralities.iter().all(|c| *c == ChiralTag::Unspecified),
                "Aspirin should have no stereocenters"
            );
        }
    }

    #[test]
    fn test_methionine_has_stereocenter() {
        let path = std::path::Path::new("tests/test_data/methionine.sdf");
        if path.exists() {
            let mol = crate::parse_sdf_file(path).unwrap();
            let chiralities = all_chiralities(&mol);
            let chiral_count = chiralities
                .iter()
                .filter(|c| **c != ChiralTag::Unspecified)
                .count();
            assert_eq!(
                chiral_count, 1,
                "Methionine should have exactly 1 stereocenter, got {}",
                chiral_count
            );
        }
    }

    #[test]
    fn test_caffeine_no_stereocenters() {
        let path = std::path::Path::new("tests/test_data/caffeine_pubchem.sdf");
        if path.exists() {
            let mol = crate::parse_sdf_file(path).unwrap();
            let chiralities = all_chiralities(&mol);
            assert!(
                chiralities.iter().all(|c| *c == ChiralTag::Unspecified),
                "Caffeine should have no stereocenters"
            );
        }
    }

    #[test]
    fn test_glucose_multiple_stereocenters() {
        let path = std::path::Path::new("tests/test_data/glucose.sdf");
        if path.exists() {
            let mol = crate::parse_sdf_file(path).unwrap();
            let chiralities = all_chiralities(&mol);
            let chiral_count = chiralities
                .iter()
                .filter(|c| **c != ChiralTag::Unspecified)
                .count();
            // Glucose (sucrose in test_data) has 9 stereocenters
            assert!(
                chiral_count >= 5,
                "Glucose should have multiple stereocenters, got {}",
                chiral_count
            );
        }
    }

    #[test]
    fn test_2d_down_bond_stereocenter() {
        // A 2D stereocenter with a Down (dashed) bond
        // Center C bonded to: Br(dash=away), Cl, F, H
        // CIP: Br(35) > Cl(17) > F(9) > H(1)
        let mut mol = Molecule::new("down_stereo");
        mol.atoms.push(Atom::new(0, "C", 0.0, 0.0, 0.0));
        mol.atoms.push(Atom::new(1, "Br", 1.0, 0.0, 0.0));
        mol.atoms.push(Atom::new(2, "Cl", 0.0, 1.0, 0.0));
        mol.atoms.push(Atom::new(3, "F", -1.0, 0.0, 0.0));
        mol.atoms.push(Atom::new(4, "H", 0.0, -1.0, 0.0));

        mol.bonds
            .push(Bond::with_stereo(0, 1, BondOrder::Single, BondStereo::Down));
        mol.bonds.push(Bond::new(0, 2, BondOrder::Single));
        mol.bonds.push(Bond::new(0, 3, BondOrder::Single));
        mol.bonds.push(Bond::new(0, 4, BondOrder::Single));

        let tag = atom_chirality(&mol, 0);
        assert_ne!(
            tag,
            ChiralTag::Unspecified,
            "Should detect chirality from Down bond"
        );
    }
}
