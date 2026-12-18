use std::collections::HashMap;
use std::io::BufRead;

use crate::atom::Atom;
use crate::bond::{Bond, BondOrder, BondStereo};
use crate::error::{Result, SdfError};
use crate::molecule::{Molecule, SdfFormat};

/// Detected file format for molecular structure files.
///
/// This enum represents all supported file formats for automatic detection
/// and parsing. It is used by [`detect_format`] and the `parse_auto_*` functions.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FileFormat {
    /// SDF V2000 format (traditional SDF, up to 999 atoms/bonds)
    SdfV2000,
    /// SDF V3000 format (extended format, no atom/bond limits)
    SdfV3000,
    /// TRIPOS MOL2 format
    Mol2,
    /// XYZ format (coordinates only, no bonds)
    Xyz,
}

impl std::fmt::Display for FileFormat {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            FileFormat::SdfV2000 => write!(f, "sdf_v2000"),
            FileFormat::SdfV3000 => write!(f, "sdf_v3000"),
            FileFormat::Mol2 => write!(f, "mol2"),
            FileFormat::Xyz => write!(f, "xyz"),
        }
    }
}

/// Upper bound on pre-allocated capacity derived from untrusted counts.
pub(crate) const MAX_PREALLOC: usize = 1 << 16;

/// SDF V2000 format parser.
///
/// Records whose counts line declares `V3000` are transparently handed to the
/// V3000 parser, so mixed V2000/V3000 files are parsed record by record.
pub struct SdfParser<R> {
    reader: R,
    line_number: usize,
    /// True once the `$$$$` terminator of the current record has been consumed.
    record_ended: bool,
    raw: Vec<u8>,
}

impl<R: BufRead> SdfParser<R> {
    /// Creates a new parser from a buffered reader.
    pub fn new(reader: R) -> Self {
        Self {
            reader,
            line_number: 0,
            record_ended: false,
            raw: Vec::new(),
        }
    }

    /// Reads the next line from the input. Invalid UTF-8 is replaced with U+FFFD
    /// rather than aborting the file (vendor SDFs often carry Latin-1 data).
    fn read_line(&mut self, buf: &mut String) -> Result<bool> {
        buf.clear();
        self.raw.clear();
        let bytes_read = self.reader.read_until(b'\n', &mut self.raw)?;
        if bytes_read == 0 {
            return Ok(false);
        }
        self.line_number += 1;
        if self.raw.ends_with(b"\n") {
            self.raw.pop();
        }
        if self.raw.ends_with(b"\r") {
            self.raw.pop();
        }
        buf.push_str(&String::from_utf8_lossy(&self.raw));
        Ok(true)
    }

    /// Skips the rest of the current record (up to and including `$$$$`).
    ///
    /// Used by [`SdfIterator`] to resynchronize after a malformed record.
    /// Returns `false` if the end of input was reached.
    pub fn skip_to_record_end(&mut self) -> Result<bool> {
        if self.record_ended {
            return Ok(true);
        }
        let mut line = String::new();
        while self.read_line(&mut line)? {
            if line.starts_with("$$$$") {
                self.record_ended = true;
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Parses a single molecule from the input.
    /// Returns None if end of file is reached.
    pub fn parse_molecule(&mut self) -> Result<Option<Molecule>> {
        self.record_ended = false;
        let mut line = String::new();

        // Line 1: Molecule name
        if !self.read_line(&mut line)? {
            return Ok(None);
        }
        let name = line.trim().to_string();
        // Trailing whitespace-only lines at the end of a file are not a record.
        let mut only_blank = name.is_empty();

        // Line 2: Program/timestamp line
        if !self.read_line(&mut line)? {
            return if only_blank {
                Ok(None)
            } else {
                Err(SdfError::MissingSection("header".to_string()))
            };
        }
        only_blank &= line.trim().is_empty();
        let program_line = if line.trim().is_empty() {
            None
        } else {
            Some(line.clone())
        };

        // Line 3: Comment
        if !self.read_line(&mut line)? {
            return if only_blank {
                Ok(None)
            } else {
                Err(SdfError::MissingSection("header".to_string()))
            };
        }
        only_blank &= line.trim().is_empty();
        let comment = if line.trim().is_empty() {
            None
        } else {
            Some(line.clone())
        };

        // Line 4: Counts line
        if !self.read_line(&mut line)? {
            return if only_blank {
                Ok(None)
            } else {
                Err(SdfError::MissingSection("counts line".to_string()))
            };
        }
        if only_blank && line.trim().is_empty() {
            // Four blank lines in a row: either trailing whitespace or garbage.
            // Consume blank lines; if only whitespace remains, the file is done.
            loop {
                if !self.read_line(&mut line)? {
                    return Ok(None);
                }
                if !line.trim().is_empty() {
                    return Err(SdfError::InvalidCountsLine(line.clone()));
                }
            }
        }

        if line.contains("V3000") {
            return self
                .parse_v3000_record(&name, program_line, comment, &line)
                .map(Some);
        }

        let (atom_count, bond_count) = self.parse_counts_line(&line)?;

        // Parse atoms
        let mut atoms = Vec::with_capacity(atom_count);
        for i in 0..atom_count {
            if !self.read_line(&mut line)? {
                return Err(SdfError::AtomCountMismatch {
                    expected: atom_count,
                    found: i,
                });
            }
            let atom = self.parse_atom_line(&line, i)?;
            atoms.push(atom);
        }

        // Parse bonds
        let mut bonds = Vec::with_capacity(bond_count);
        for i in 0..bond_count {
            if !self.read_line(&mut line)? {
                return Err(SdfError::BondCountMismatch {
                    expected: bond_count,
                    found: i,
                });
            }
            let bond = self.parse_bond_line(&line, atom_count)?;
            bonds.push(bond);
        }

        // Parse property block until M  END. Per the CTfile spec, the presence of
        // any M  CHG or M  RAD line supersedes all charges and radicals given in
        // the atom block.
        let mut properties = HashMap::new();
        let mut atom_block_reset = false;
        loop {
            if !self.read_line(&mut line)? {
                break;
            }
            if line.starts_with("M  END") {
                break;
            }
            if line.starts_with("$$$$") {
                // Missing M  END: the record is over, don't swallow the next one.
                self.record_ended = true;
                break;
            }
            let is_chg = line.starts_with("M  CHG");
            let is_rad = line.starts_with("M  RAD");
            if (is_chg || is_rad) && !atom_block_reset {
                for atom in atoms.iter_mut() {
                    atom.formal_charge = 0;
                    atom.radical = None;
                }
                atom_block_reset = true;
            }
            if is_chg {
                for (idx, value) in self.parse_property_pairs(&line, atoms.len())? {
                    atoms[idx].formal_charge =
                        i8::try_from(value).map_err(|_| SdfError::Parse {
                            line: self.line_number,
                            message: format!("Charge out of range: {}", value),
                        })?;
                }
            } else if is_rad {
                for (idx, value) in self.parse_property_pairs(&line, atoms.len())? {
                    atoms[idx].radical = match value {
                        1..=3 => Some(value as u8),
                        _ => None,
                    };
                }
            } else if line.starts_with("M  ISO") {
                for (idx, value) in self.parse_property_pairs(&line, atoms.len())? {
                    atoms[idx].isotope = u16::try_from(value).ok().filter(|&m| m > 0);
                }
            }
        }

        // Parse data block until $$$$ or EOF
        if !self.record_ended {
            properties = self.parse_data_block()?;
        }

        Ok(Some(Molecule {
            name,
            program_line,
            comment,
            atoms,
            bonds,
            properties,
            format_version: SdfFormat::V2000,
            stereogroups: Vec::new(),
            sgroups: Vec::new(),
            collections: Vec::new(),
        }))
    }

    /// Parses the `> <name>` data items following `M  END`, up to `$$$$`.
    fn parse_data_block(&mut self) -> Result<HashMap<String, String>> {
        let mut properties = HashMap::new();
        let mut line = String::new();
        let mut current_property_name: Option<String> = None;
        let mut current_property_value = String::new();

        loop {
            if !self.read_line(&mut line)? {
                break;
            }
            if line.starts_with("$$$$") {
                self.record_ended = true;
                break;
            }
            if line.starts_with('>') && line.contains('<') {
                // Save previous property if exists
                if let Some(prop_name) = current_property_name.take() {
                    properties.insert(prop_name, current_property_value.trim().to_string());
                }
                current_property_value.clear();

                // Extract property name from angle brackets
                if let Some(start) = line.find('<') {
                    if let Some(end) = line[start + 1..].find('>') {
                        let prop_name = line[start + 1..start + 1 + end].to_string();
                        current_property_name = Some(prop_name);
                    }
                }
            } else if line.is_empty() {
                // A blank line terminates the current data item.
                if let Some(prop_name) = current_property_name.take() {
                    properties.insert(prop_name, current_property_value.trim().to_string());
                }
                current_property_value.clear();
            } else if current_property_name.is_some() {
                if !current_property_value.is_empty() {
                    current_property_value.push('\n');
                }
                current_property_value.push_str(&line);
            }
        }
        if let Some(prop_name) = current_property_name.take() {
            properties.insert(prop_name, current_property_value.trim().to_string());
        }
        Ok(properties)
    }

    /// Collects a V3000 record (whose header and counts line were already read)
    /// and parses it with the V3000 parser.
    fn parse_v3000_record(
        &mut self,
        name: &str,
        program_line: Option<String>,
        comment: Option<String>,
        counts_line: &str,
    ) -> Result<Molecule> {
        let mut record = String::new();
        record.push_str(name);
        record.push('\n');
        record.push_str(program_line.as_deref().unwrap_or(""));
        record.push('\n');
        record.push_str(comment.as_deref().unwrap_or(""));
        record.push('\n');
        record.push_str(counts_line);
        record.push('\n');

        let mut line = String::new();
        while self.read_line(&mut line)? {
            record.push_str(&line);
            record.push('\n');
            if line.starts_with("$$$$") {
                self.record_ended = true;
                break;
            }
        }

        let mut mol = super::sdf_v3000::parse_sdf_v3000_string(&record)?;
        mol.program_line = program_line;
        mol.comment = comment;
        Ok(mol)
    }

    /// Returns an error for fixed-width lines containing non-ASCII characters,
    /// which would otherwise break column slicing.
    fn require_ascii(&self, line: &str, what: &str) -> Result<()> {
        if line.is_ascii() {
            Ok(())
        } else {
            Err(SdfError::Parse {
                line: self.line_number,
                message: format!("Non-ASCII characters in {}: {}", what, line),
            })
        }
    }

    /// Parses `M  CHG/ISO/RAD  n  aaa vvv ...` into 0-based (atom index, value) pairs.
    fn parse_property_pairs(&self, line: &str, atom_count: usize) -> Result<Vec<(usize, i32)>> {
        let bad = |message: String| SdfError::Parse {
            line: self.line_number,
            message,
        };
        let mut tokens = line.get(6..).unwrap_or("").split_whitespace();
        let count: usize = tokens
            .next()
            .and_then(|t| t.parse().ok())
            .ok_or_else(|| bad(format!("Invalid property line: {}", line)))?;
        let mut pairs = Vec::with_capacity(count.min(8));
        for _ in 0..count {
            let (Some(a), Some(v)) = (tokens.next(), tokens.next()) else {
                return Err(bad(format!("Truncated property line: {}", line)));
            };
            let atom: usize = a
                .parse()
                .map_err(|_| bad(format!("Invalid atom number '{}' in: {}", a, line)))?;
            let value: i32 = v
                .parse()
                .map_err(|_| bad(format!("Invalid value '{}' in: {}", v, line)))?;
            if atom == 0 || atom > atom_count {
                return Err(SdfError::InvalidAtomIndex {
                    index: atom,
                    atom_count,
                });
            }
            pairs.push((atom - 1, value));
        }
        Ok(pairs)
    }

    /// Parses the counts line (line 4 of the molfile).
    fn parse_counts_line(&self, line: &str) -> Result<(usize, usize)> {
        // V2000 format: aaabbblllfffcccsssxxxrrrpppiiimmmvvvvvv
        // Positions: 0-2 = atom count, 3-5 = bond count
        if line.len() < 6 || !line.is_ascii() {
            return Err(SdfError::InvalidCountsLine(line.to_string()));
        }

        let atom_count: usize = line[0..3]
            .trim()
            .parse()
            .map_err(|_| SdfError::InvalidCountsLine(line.to_string()))?;

        let bond_count: usize = line[3..6]
            .trim()
            .parse()
            .map_err(|_| SdfError::InvalidCountsLine(line.to_string()))?;

        Ok((atom_count, bond_count))
    }

    /// Parses an atom line.
    fn parse_atom_line(&self, line: &str, index: usize) -> Result<Atom> {
        // V2000 atom line format:
        // xxxxx.xxxxyyyyy.yyyyzzzzz.zzzz aaaddcccssshhhbbbvvvHHHrrriiimmmnnneee
        // Positions: 0-9 x, 10-19 y, 20-29 z, 31-33 symbol, 34-35 mass diff, 36-38 charge
        self.require_ascii(line, "atom line")?;

        // Writers that strip trailing spaces may leave a one-letter symbol at col 31
        if line.len() < 32 {
            return Err(SdfError::Parse {
                line: self.line_number,
                message: format!("Atom line too short: {}", line),
            });
        }
        let field = |a: usize, b: usize| line.get(a..b.min(line.len())).unwrap_or("").trim();

        let x: f64 = field(0, 10)
            .parse()
            .map_err(|_| SdfError::InvalidCoordinate(line[0..10].to_string()))?;

        let y: f64 = field(10, 20)
            .parse()
            .map_err(|_| SdfError::InvalidCoordinate(line[10..20].to_string()))?;

        let z: f64 = field(20, 30)
            .parse()
            .map_err(|_| SdfError::InvalidCoordinate(line[20..30].to_string()))?;

        let element = field(31, 34).to_string();
        if !crate::atom::is_atom_symbol(&element) {
            return Err(SdfError::Parse {
                line: self.line_number,
                message: format!("Invalid atom symbol {:?}", element),
            });
        }

        // Parse optional fields
        let mass_difference: i8 = field(34, 36).parse().unwrap_or(0);

        // Charge mapping in V2000: 0=uncharged, 1=+3, 2=+2, 3=+1, 4=doublet radical, 5=-1, 6=-2, 7=-3
        let charge_code: u8 = field(36, 39).parse().unwrap_or(0);
        let formal_charge: i8 = match charge_code {
            1 => 3,
            2 => 2,
            3 => 1,
            5 => -1,
            6 => -2,
            7 => -3,
            _ => 0,
        };
        let radical = if charge_code == 4 { Some(2) } else { None };

        // Stereo parity
        let stereo_parity: Option<u8> = field(39, 42).parse().ok().filter(|&p: &u8| p > 0);

        // Hydrogen count
        // hhh is 1 for H0 up to 5 for H4; anything else is not a hydrogen count
        let hydrogen_count: Option<u8> = field(42, 45)
            .parse()
            .ok()
            .filter(|h: &u8| (1..=5).contains(h));

        // Valence
        let valence: Option<u8> = field(48, 51).parse().ok().filter(|&v: &u8| v > 0);

        Ok(Atom {
            index,
            element,
            x,
            y,
            z,
            formal_charge,
            mass_difference,
            isotope: None,
            partial_charge: None,
            no_implicit: false,
            stereo_parity,
            hydrogen_count,
            valence,
            v3000_id: None,
            atom_atom_mapping: None,
            rgroup_label: None,
            radical,
        })
    }

    /// Parses a bond line.
    fn parse_bond_line(&self, line: &str, atom_count: usize) -> Result<Bond> {
        // V2000 bond line format:
        // 111222tttsssxxxrrrccc
        // Positions: 0-2 = first atom, 3-5 = second atom, 6-8 = bond type, 9-11 = stereo
        self.require_ascii(line, "bond line")?;

        if line.len() < 9 {
            return Err(SdfError::Parse {
                line: self.line_number,
                message: format!("Bond line too short: {}", line),
            });
        }

        let atom1: usize = line[0..3]
            .trim()
            .parse::<usize>()
            .map_err(|_| SdfError::Parse {
                line: self.line_number,
                message: "Invalid atom1 index".to_string(),
            })?;

        let atom2: usize = line[3..6]
            .trim()
            .parse::<usize>()
            .map_err(|_| SdfError::Parse {
                line: self.line_number,
                message: "Invalid atom2 index".to_string(),
            })?;

        // Convert from 1-based to 0-based indices
        let atom1 = atom1.checked_sub(1).ok_or(SdfError::InvalidAtomIndex {
            index: atom1,
            atom_count,
        })?;

        let atom2 = atom2.checked_sub(1).ok_or(SdfError::InvalidAtomIndex {
            index: atom2,
            atom_count,
        })?;

        // Validate atom indices
        if atom1 >= atom_count {
            return Err(SdfError::InvalidAtomIndex {
                index: atom1 + 1,
                atom_count,
            });
        }
        if atom2 >= atom_count {
            return Err(SdfError::InvalidAtomIndex {
                index: atom2 + 1,
                atom_count,
            });
        }

        let bond_type: u8 = line[6..9].trim().parse().map_err(|_| SdfError::Parse {
            line: self.line_number,
            message: "Invalid bond type".to_string(),
        })?;

        let order = BondOrder::from_sdf(bond_type).ok_or(SdfError::InvalidBondOrder(bond_type))?;

        let stereo = if line.len() >= 12 {
            let stereo_code: u8 = line[9..12].trim().parse().unwrap_or(0);
            if order == BondOrder::Double && stereo_code == 3 {
                BondStereo::Either // cis/trans unknown
            } else {
                BondStereo::from_sdf(stereo_code)
            }
        } else {
            BondStereo::None
        };

        let topology = if line.len() >= 18 {
            let topo: u8 = line[15..18].trim().parse().unwrap_or(0);
            if topo > 0 { Some(topo) } else { None }
        } else {
            None
        };

        Ok(Bond {
            atom1,
            atom2,
            order,
            stereo,
            topology,
            v3000_id: None,
            reacting_center: None,
        })
    }
}

/// Iterator over molecules in an SDF file.
///
/// A malformed record yields `Some(Err(_))`; iteration then resumes at the next
/// record (after the following `$$$$`), so callers can skip bad entries.
pub struct SdfIterator<R> {
    parser: SdfParser<R>,
    finished: bool,
}

impl<R: BufRead> SdfIterator<R> {
    /// Creates a new iterator from a buffered reader.
    pub fn new(reader: R) -> Self {
        Self {
            parser: SdfParser::new(reader),
            finished: false,
        }
    }
}

impl<R: BufRead> Iterator for SdfIterator<R> {
    type Item = Result<Molecule>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.finished {
            return None;
        }

        match self.parser.parse_molecule() {
            Ok(Some(mol)) => Some(Ok(mol)),
            Ok(None) => {
                self.finished = true;
                None
            }
            Err(e) => {
                // I/O errors are not recoverable; parse errors skip to the next record.
                let recovered = !matches!(e, SdfError::Io(_))
                    && matches!(self.parser.skip_to_record_end(), Ok(true));
                if !recovered {
                    self.finished = true;
                }
                Some(Err(e))
            }
        }
    }
}

/// Parses a single molecule from an SDF string.
pub fn parse_sdf_string(content: &str) -> Result<Molecule> {
    let cursor = std::io::Cursor::new(content);
    let reader = std::io::BufReader::new(cursor);
    let mut parser = SdfParser::new(reader);

    parser.parse_molecule()?.ok_or(SdfError::EmptyFile)
}

/// Parses all molecules from an SDF string.
pub fn parse_sdf_string_multi(content: &str) -> Result<Vec<Molecule>> {
    let cursor = std::io::Cursor::new(content);
    let reader = std::io::BufReader::new(cursor);
    let iter = SdfIterator::new(reader);

    iter.collect()
}

/// Parses a single molecule from an SDF file.
///
/// When the `gzip` feature is enabled, files ending in `.gz` are automatically
/// decompressed.
pub fn parse_sdf_file<P: AsRef<std::path::Path>>(path: P) -> Result<Molecule> {
    #[cfg(feature = "gzip")]
    {
        let reader = super::compression::open_maybe_gz(&path)?;
        let mut parser = SdfParser::new(reader);
        parser.parse_molecule()?.ok_or(SdfError::EmptyFile)
    }

    #[cfg(not(feature = "gzip"))]
    {
        if path
            .as_ref()
            .extension()
            .is_some_and(|ext| ext.eq_ignore_ascii_case("gz"))
        {
            return Err(SdfError::GzipNotEnabled);
        }
        let file = std::fs::File::open(path)?;
        let reader = std::io::BufReader::new(file);
        let mut parser = SdfParser::new(reader);
        parser.parse_molecule()?.ok_or(SdfError::EmptyFile)
    }
}

/// Parses all molecules from an SDF file.
///
/// When the `gzip` feature is enabled, files ending in `.gz` are automatically
/// decompressed.
pub fn parse_sdf_file_multi<P: AsRef<std::path::Path>>(path: P) -> Result<Vec<Molecule>> {
    #[cfg(feature = "gzip")]
    {
        let reader = super::compression::open_maybe_gz(&path)?;
        let iter = SdfIterator::new(reader);
        iter.collect()
    }

    #[cfg(not(feature = "gzip"))]
    {
        if path
            .as_ref()
            .extension()
            .is_some_and(|ext| ext.eq_ignore_ascii_case("gz"))
        {
            return Err(SdfError::GzipNotEnabled);
        }
        let file = std::fs::File::open(path)?;
        let reader = std::io::BufReader::new(file);
        let iter = SdfIterator::new(reader);
        iter.collect()
    }
}

/// Returns an iterator over molecules in an SDF file.
///
/// When the `gzip` feature is enabled, files ending in `.gz` are automatically
/// decompressed. Note that the return type differs based on the feature flag.
#[cfg(feature = "gzip")]
pub fn iter_sdf_file<P: AsRef<std::path::Path>>(
    path: P,
) -> Result<SdfIterator<super::compression::MaybeGzReader>> {
    let reader = super::compression::open_maybe_gz(&path)?;
    Ok(SdfIterator::new(reader))
}

/// Returns an iterator over molecules in an SDF file.
#[cfg(not(feature = "gzip"))]
pub fn iter_sdf_file<P: AsRef<std::path::Path>>(
    path: P,
) -> Result<SdfIterator<std::io::BufReader<std::fs::File>>> {
    if path
        .as_ref()
        .extension()
        .is_some_and(|ext| ext.eq_ignore_ascii_case("gz"))
    {
        return Err(SdfError::GzipNotEnabled);
    }
    let file = std::fs::File::open(path)?;
    let reader = std::io::BufReader::new(file);
    Ok(SdfIterator::new(reader))
}

/// Detects the SDF format version from file content.
///
/// Reads the first few lines to check for V3000 indicators.
pub fn detect_sdf_format(content: &str) -> SdfFormat {
    // V3000 files have "V3000" in the counts line (line 4)
    let lines: Vec<&str> = content.lines().take(5).collect();
    if lines.len() >= 4 && lines[3].contains("V3000") {
        SdfFormat::V3000
    } else {
        SdfFormat::V2000
    }
}

/// Parses an SDF string with automatic format detection.
///
/// This function automatically detects whether the content is V2000 or V3000
/// format and uses the appropriate parser.
pub fn parse_sdf_auto_string(content: &str) -> Result<Molecule> {
    match detect_sdf_format(content) {
        SdfFormat::V2000 => parse_sdf_string(content),
        SdfFormat::V3000 => super::sdf_v3000::parse_sdf_v3000_string(content),
    }
}

/// Parses multiple molecules from an SDF string with automatic format detection.
pub fn parse_sdf_auto_string_multi(content: &str) -> Result<Vec<Molecule>> {
    match detect_sdf_format(content) {
        SdfFormat::V2000 => parse_sdf_string_multi(content),
        SdfFormat::V3000 => super::sdf_v3000::parse_sdf_v3000_string_multi(content),
    }
}

/// Parses an SDF file with automatic format detection.
///
/// When the `gzip` feature is enabled, files ending in `.gz` are automatically
/// decompressed.
pub fn parse_sdf_auto_file<P: AsRef<std::path::Path>>(path: P) -> Result<Molecule> {
    #[cfg(feature = "gzip")]
    let content = super::compression::read_maybe_gz_to_string(&path)?;

    #[cfg(not(feature = "gzip"))]
    let content = {
        if path
            .as_ref()
            .extension()
            .is_some_and(|ext| ext.eq_ignore_ascii_case("gz"))
        {
            return Err(SdfError::GzipNotEnabled);
        }
        std::fs::read_to_string(&path)?
    };

    match detect_sdf_format(&content) {
        SdfFormat::V2000 => {
            let cursor = std::io::Cursor::new(content);
            let reader = std::io::BufReader::new(cursor);
            let mut parser = SdfParser::new(reader);
            parser.parse_molecule()?.ok_or(SdfError::EmptyFile)
        }
        SdfFormat::V3000 => {
            // For V3000, parse from the content we already read
            let cursor = std::io::Cursor::new(content);
            let reader = std::io::BufReader::new(cursor);
            let mut iter = super::sdf_v3000::SdfV3000Iterator::new(reader);
            iter.next().ok_or(SdfError::EmptyFile)?
        }
    }
}

/// Parses all molecules from an SDF file with automatic format detection.
///
/// When the `gzip` feature is enabled, files ending in `.gz` are automatically
/// decompressed.
pub fn parse_sdf_auto_file_multi<P: AsRef<std::path::Path>>(path: P) -> Result<Vec<Molecule>> {
    #[cfg(feature = "gzip")]
    let content = super::compression::read_maybe_gz_to_string(&path)?;

    #[cfg(not(feature = "gzip"))]
    let content = {
        if path
            .as_ref()
            .extension()
            .is_some_and(|ext| ext.eq_ignore_ascii_case("gz"))
        {
            return Err(SdfError::GzipNotEnabled);
        }
        std::fs::read_to_string(&path)?
    };

    match detect_sdf_format(&content) {
        SdfFormat::V2000 => {
            let cursor = std::io::Cursor::new(content);
            let reader = std::io::BufReader::new(cursor);
            let iter = SdfIterator::new(reader);
            iter.collect()
        }
        SdfFormat::V3000 => {
            let cursor = std::io::Cursor::new(content);
            let reader = std::io::BufReader::new(cursor);
            let iter = super::sdf_v3000::SdfV3000Iterator::new(reader);
            iter.collect()
        }
    }
}

// ============================================================================
// Unified Auto-Detection (SDF V2000, V3000, MOL2)
// ============================================================================

/// Detects the format of a molecular structure file from its content.
///
/// This function examines the content to determine whether it is:
/// - MOL2 format (contains `@<TRIPOS>` marker)
/// - XYZ format (first line is integer, third line has element + 3 floats)
/// - SDF V3000 format (contains `V3000` on the counts line)
/// - SDF V2000 format (default)
///
/// Detection order: MOL2 → XYZ → V3000 → V2000 (default)
///
/// # Example
///
/// ```rust
/// use sdfrust::detect_format;
/// use sdfrust::FileFormat;
///
/// let mol2_content = "@<TRIPOS>MOLECULE\ntest\n";
/// assert_eq!(detect_format(mol2_content), FileFormat::Mol2);
///
/// let xyz_content = "3\nwater\nO 0.0 0.0 0.0\nH 1.0 0.0 0.0\nH -1.0 0.0 0.0\n";
/// assert_eq!(detect_format(xyz_content), FileFormat::Xyz);
///
/// let v2000_content = "test\n\n\n  5  4  0  0  0  0  0  0  0  0999 V2000\n";
/// assert_eq!(detect_format(v2000_content), FileFormat::SdfV2000);
/// ```
pub fn detect_format(content: &str) -> FileFormat {
    // Check first ~100 lines for @<TRIPOS> marker (MOL2)
    for line in content.lines().take(100) {
        if line.starts_with("@<TRIPOS>") {
            return FileFormat::Mol2;
        }
    }

    // Check for XYZ format:
    // - First line should be an integer (atom count)
    // - Third line should be: element x y z (element + 3 floats)
    let lines: Vec<&str> = content.lines().take(5).collect();
    if lines.len() >= 3 {
        let first_line_is_int = lines[0].trim().parse::<usize>().is_ok();
        if first_line_is_int {
            // Check if line 3 looks like an XYZ atom line
            let parts: Vec<&str> = lines[2].split_whitespace().collect();
            if parts.len() >= 4 {
                // First part should be element (letters or small number)
                // Next three should be parseable as floats
                let looks_like_element =
                    parts[0].chars().all(|c| c.is_alphabetic()) || parts[0].parse::<u8>().is_ok();
                let has_three_coords = parts[1].parse::<f64>().is_ok()
                    && parts[2].parse::<f64>().is_ok()
                    && parts[3].parse::<f64>().is_ok();

                if looks_like_element && has_three_coords {
                    return FileFormat::Xyz;
                }
            }
        }
    }

    // Check line 4 for V3000 marker
    if lines.len() >= 4 && lines[3].contains("V3000") {
        return FileFormat::SdfV3000;
    }

    // Default to V2000
    FileFormat::SdfV2000
}

/// Parses a single molecule from a string with automatic format detection.
///
/// This function automatically detects whether the content is SDF V2000, V3000,
/// MOL2, or XYZ format and uses the appropriate parser.
///
/// # Example
///
/// ```rust,ignore
/// use sdfrust::parse_auto_string;
///
/// let mol = parse_auto_string(sdf_content).unwrap();
/// assert_eq!(mol.name, "methane");
/// ```
pub fn parse_auto_string(content: &str) -> Result<Molecule> {
    match detect_format(content) {
        FileFormat::SdfV2000 => parse_sdf_string(content),
        FileFormat::SdfV3000 => super::sdf_v3000::parse_sdf_v3000_string(content),
        FileFormat::Mol2 => super::mol2::parse_mol2_string(content),
        FileFormat::Xyz => super::xyz::parse_xyz_string(content),
    }
}

/// Parses multiple molecules from a string with automatic format detection.
///
/// This function automatically detects whether the content is SDF V2000, V3000,
/// MOL2, or XYZ format and uses the appropriate parser.
pub fn parse_auto_string_multi(content: &str) -> Result<Vec<Molecule>> {
    match detect_format(content) {
        FileFormat::SdfV2000 => parse_sdf_string_multi(content),
        FileFormat::SdfV3000 => super::sdf_v3000::parse_sdf_v3000_string_multi(content),
        FileFormat::Mol2 => super::mol2::parse_mol2_string_multi(content),
        FileFormat::Xyz => super::xyz::parse_xyz_string_multi(content),
    }
}

/// Parses a single molecule from a file with automatic format detection.
///
/// This function reads the file, detects whether it is SDF V2000, V3000,
/// MOL2, or XYZ format, and uses the appropriate parser.
///
/// When the `gzip` feature is enabled, files ending in `.gz` are automatically
/// decompressed.
///
/// # Example
///
/// ```rust,ignore
/// use sdfrust::parse_auto_file;
///
/// // Works with any supported format
/// let mol = parse_auto_file("molecule.sdf")?;  // SDF V2000 or V3000
/// let mol = parse_auto_file("molecule.mol2")?; // MOL2
/// let mol = parse_auto_file("molecule.xyz")?;  // XYZ
/// let mol = parse_auto_file("molecule.sdf.gz")?;  // Gzipped (requires gzip feature)
/// ```
pub fn parse_auto_file<P: AsRef<std::path::Path>>(path: P) -> Result<Molecule> {
    #[cfg(feature = "gzip")]
    let content = super::compression::read_maybe_gz_to_string(&path)?;

    #[cfg(not(feature = "gzip"))]
    let content = {
        if path
            .as_ref()
            .extension()
            .is_some_and(|ext| ext.eq_ignore_ascii_case("gz"))
        {
            return Err(SdfError::GzipNotEnabled);
        }
        std::fs::read_to_string(&path)?
    };

    match detect_format(&content) {
        FileFormat::SdfV2000 => {
            let cursor = std::io::Cursor::new(content);
            let reader = std::io::BufReader::new(cursor);
            let mut parser = SdfParser::new(reader);
            parser.parse_molecule()?.ok_or(SdfError::EmptyFile)
        }
        FileFormat::SdfV3000 => {
            let cursor = std::io::Cursor::new(content);
            let reader = std::io::BufReader::new(cursor);
            let mut iter = super::sdf_v3000::SdfV3000Iterator::new(reader);
            iter.next().ok_or(SdfError::EmptyFile)?
        }
        FileFormat::Mol2 => {
            let cursor = std::io::Cursor::new(content);
            let reader = std::io::BufReader::new(cursor);
            let mut parser = super::mol2::Mol2Parser::new(reader);
            parser.parse_molecule()?.ok_or(SdfError::EmptyFile)
        }
        FileFormat::Xyz => {
            let cursor = std::io::Cursor::new(content);
            let reader = std::io::BufReader::new(cursor);
            let mut parser = super::xyz::XyzParser::new(reader);
            parser.parse_molecule()?.ok_or(SdfError::EmptyFile)
        }
    }
}

/// Parses multiple molecules from a file with automatic format detection.
///
/// This function reads the file, detects whether it is SDF V2000, V3000,
/// MOL2, or XYZ format, and uses the appropriate parser.
///
/// When the `gzip` feature is enabled, files ending in `.gz` are automatically
/// decompressed.
pub fn parse_auto_file_multi<P: AsRef<std::path::Path>>(path: P) -> Result<Vec<Molecule>> {
    #[cfg(feature = "gzip")]
    let content = super::compression::read_maybe_gz_to_string(&path)?;

    #[cfg(not(feature = "gzip"))]
    let content = {
        if path
            .as_ref()
            .extension()
            .is_some_and(|ext| ext.eq_ignore_ascii_case("gz"))
        {
            return Err(SdfError::GzipNotEnabled);
        }
        std::fs::read_to_string(&path)?
    };

    match detect_format(&content) {
        FileFormat::SdfV2000 => {
            let cursor = std::io::Cursor::new(content);
            let reader = std::io::BufReader::new(cursor);
            let iter = SdfIterator::new(reader);
            iter.collect()
        }
        FileFormat::SdfV3000 => {
            let cursor = std::io::Cursor::new(content);
            let reader = std::io::BufReader::new(cursor);
            let iter = super::sdf_v3000::SdfV3000Iterator::new(reader);
            iter.collect()
        }
        FileFormat::Mol2 => {
            let cursor = std::io::Cursor::new(content);
            let reader = std::io::BufReader::new(cursor);
            let iter = super::mol2::Mol2Iterator::new(reader);
            iter.collect()
        }
        FileFormat::Xyz => {
            let cursor = std::io::Cursor::new(content);
            let reader = std::io::BufReader::new(cursor);
            let iter = super::xyz::XyzIterator::new(reader);
            iter.collect()
        }
    }
}

/// A boxed iterator over molecules that works with any supported format.
pub type AutoIterator = Box<dyn Iterator<Item = Result<Molecule>>>;

/// Returns an iterator over molecules in a file with automatic format detection.
///
/// This function reads the file, detects whether it is SDF V2000, V3000,
/// MOL2, or XYZ format, and returns an appropriate iterator.
///
/// When the `gzip` feature is enabled, files ending in `.gz` are automatically
/// decompressed.
///
/// # Example
///
/// ```rust,ignore
/// use sdfrust::iter_auto_file;
///
/// // Iterate over any supported format
/// for result in iter_auto_file("large_database.mol2")? {
///     let mol = result?;
///     process(mol);
/// }
/// ```
pub fn iter_auto_file<P: AsRef<std::path::Path>>(path: P) -> Result<AutoIterator> {
    #[cfg(feature = "gzip")]
    let content = super::compression::read_maybe_gz_to_string(&path)?;

    #[cfg(not(feature = "gzip"))]
    let content = {
        if path
            .as_ref()
            .extension()
            .is_some_and(|ext| ext.eq_ignore_ascii_case("gz"))
        {
            return Err(SdfError::GzipNotEnabled);
        }
        std::fs::read_to_string(&path)?
    };

    let format = detect_format(&content);

    match format {
        FileFormat::SdfV2000 => {
            let cursor = std::io::Cursor::new(content);
            let reader = std::io::BufReader::new(cursor);
            Ok(Box::new(SdfIterator::new(reader)))
        }
        FileFormat::SdfV3000 => {
            let cursor = std::io::Cursor::new(content);
            let reader = std::io::BufReader::new(cursor);
            Ok(Box::new(super::sdf_v3000::SdfV3000Iterator::new(reader)))
        }
        FileFormat::Mol2 => {
            let cursor = std::io::Cursor::new(content);
            let reader = std::io::BufReader::new(cursor);
            Ok(Box::new(super::mol2::Mol2Iterator::new(reader)))
        }
        FileFormat::Xyz => {
            let cursor = std::io::Cursor::new(content);
            let reader = std::io::BufReader::new(cursor);
            Ok(Box::new(super::xyz::XyzIterator::new(reader)))
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const SIMPLE_MOL: &str = r#"methane
  test    3D

  5  4  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.6289    0.6289    0.6289 H   0  0  0  0  0  0  0  0  0  0  0  0
   -0.6289   -0.6289    0.6289 H   0  0  0  0  0  0  0  0  0  0  0  0
   -0.6289    0.6289   -0.6289 H   0  0  0  0  0  0  0  0  0  0  0  0
    0.6289   -0.6289   -0.6289 H   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0  0  0  0
  1  3  1  0  0  0  0
  1  4  1  0  0  0  0
  1  5  1  0  0  0  0
M  END
$$$$
"#;

    #[test]
    fn test_parse_simple_molecule() {
        let mol = parse_sdf_string(SIMPLE_MOL).unwrap();

        assert_eq!(mol.name, "methane");
        assert_eq!(mol.atom_count(), 5);
        assert_eq!(mol.bond_count(), 4);
        assert_eq!(mol.formula(), "CH4");

        // Check first atom (carbon)
        let carbon = &mol.atoms[0];
        assert_eq!(carbon.element, "C");
        assert_eq!(carbon.x, 0.0);
        assert_eq!(carbon.y, 0.0);
        assert_eq!(carbon.z, 0.0);

        // Check all bonds are single bonds
        for bond in &mol.bonds {
            assert_eq!(bond.order, BondOrder::Single);
        }
    }

    #[test]
    fn test_parse_with_properties() {
        let mol_with_props = r#"aspirin
  test    3D

  2  1  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.5000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  2  0  0  0  0
M  END
> <MW>
180.16

> <SMILES>
CC(=O)OC1=CC=CC=C1C(=O)O

$$$$
"#;
        let mol = parse_sdf_string(mol_with_props).unwrap();

        assert_eq!(mol.name, "aspirin");
        assert_eq!(mol.get_property("MW"), Some("180.16"));
        assert_eq!(mol.get_property("SMILES"), Some("CC(=O)OC1=CC=CC=C1C(=O)O"));
    }

    #[test]
    fn test_multi_molecule_parsing() {
        let multi_mol = format!("{}{}", SIMPLE_MOL, SIMPLE_MOL);
        let mols = parse_sdf_string_multi(&multi_mol).unwrap();

        assert_eq!(mols.len(), 2);
        assert_eq!(mols[0].name, "methane");
        assert_eq!(mols[1].name, "methane");
    }
}
