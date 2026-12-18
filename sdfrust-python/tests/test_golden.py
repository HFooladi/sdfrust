"""The Python bindings must give exactly what the Rust library gives.

``tests/golden/features.txt`` (written by the Rust test ``golden_tests``) holds
every descriptor and feature of every test molecule. This test rebuilds the
same text through the Python API and compares, so a binding that returns
something different from the Rust function it wraps fails here.
"""

import math
from pathlib import Path

import pytest

import sdfrust

ROOT = Path(__file__).resolve().parents[2]
GOLDEN = ROOT / "tests" / "golden" / "features.txt"
# Same directories, in the same order, as DIRS in tests/golden_tests.rs
DIRS = ["tests/test_data", "tests/test_data/parity", "sdfrust-python/examples/data"]

pytestmark = pytest.mark.skipif(
    not GOLDEN.exists(), reason="golden file only exists in a repository checkout"
)


def bits(flags):
    return "".join("1" if f else "0" for f in flags)


def number(x):
    return "nan" if math.isnan(x) else f"{x:.4f}"


def mass(x):
    return "-" if x is None else number(x)


def rows(matrix):
    return ";".join(",".join(str(v) for v in row) for row in matrix)


def describe(path, index, mol):
    """Mirror of ``describe`` in tests/golden_tests.rs."""
    n = mol.num_atoms
    sizes = sorted(len(ring) for ring in mol.sssr())
    return "\n".join(
        [
            f"## {path}#{index}",
            f"counts {n} {mol.num_bonds}",
            f"formula {mol.formula()}",
            f"mass {mass(mol.molecular_weight())} {mass(mol.exact_mass())}",
            f"rings {mol.ring_count()} rotatable {mol.rotatable_bond_count()} "
            f"sssr {','.join(str(s) for s in sizes)}",
            "implicit_h " + " ".join(str(mol.implicit_hydrogen_count(i)) for i in range(n)),
            f"aromatic_atoms {bits(mol.all_aromatic_atoms())}",
            f"aromatic_bonds {bits(mol.all_aromatic_bonds())}",
            f"conjugated {bits(mol.all_conjugated_bonds())}",
            "hybridization " + " ".join(mol.all_hybridizations()),
            "chirality " + " ".join(mol.all_chiralities()),
            "gasteiger " + " ".join(number(q) for q in mol.gasteiger_charges()),
            "ecfp4 " + ",".join(str(b) for b in mol.ecfp_on_bits(2, 2048)),
            f"ogb_atoms {rows(mol.ogb_atom_features())}",
            f"ogb_bonds {rows(mol.ogb_bond_features())}",
        ]
    )


def golden_blocks():
    """Map each '## file#index' header to its block of lines."""
    blocks = {}
    for block in GOLDEN.read_text().replace("\r\n", "\n").split("\n\n")[1:]:
        block = block.strip("\n")
        blocks[block.split("\n", 1)[0]] = block
    return blocks


def molecule_files():
    files = []
    for d in DIRS:
        files += sorted(
            p for p in (ROOT / d).iterdir() if p.suffix in (".sdf", ".mol2", ".xyz")
        )
    return files


def test_golden_file_covers_the_same_molecules():
    headers = [
        f"## {path.relative_to(ROOT).as_posix()}#{i}"
        for path in molecule_files()
        for i in range(len(sdfrust.parse_auto_file_multi(str(path))))
    ]
    assert headers == list(golden_blocks())


@pytest.mark.parametrize("path", molecule_files(), ids=lambda p: p.name)
def test_python_matches_rust(path):
    expected = golden_blocks()
    rel = path.relative_to(ROOT).as_posix()
    for i, mol in enumerate(sdfrust.parse_auto_file_multi(str(path))):
        block = describe(rel, i, mol)
        assert block == expected[block.split("\n", 1)[0]]
