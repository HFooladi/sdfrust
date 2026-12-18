#!/usr/bin/env python
"""Time sdfrust against RDKit (and ogb) on the same molecules.

Each row runs the same task through both toolkits on the same SDF text and
reports molecules per second (best of ``--repeat`` runs). Agreement of the
results is measured separately by ``compare_tools.py``; this script only times.

Usage:
    python benchmarks/speed_vs_rdkit.py [--pdbbind N] [--repeat 5]

Without ``--pdbbind`` (which needs ``PDBBIND_2024_DIR``) it uses the EGFR and
CDK2 ligand sets bundled with RDKit.
"""

from __future__ import annotations

import argparse
import os
import platform
import time
from pathlib import Path

import sdfrust
from rdkit import Chem, RDConfig, RDLogger
from rdkit.Chem import AllChem, rdFingerprintGenerator

RDLogger.DisableLog("rdApp.*")

try:
    from ogb.utils.features import atom_to_feature_vector, bond_to_feature_vector
except ImportError:  # pragma: no cover
    atom_to_feature_vector = bond_to_feature_vector = None


def load_text(pdbbind_n: int) -> tuple[str, str]:
    """One SDF text holding every benchmark molecule, and a description of it."""
    if pdbbind_n:
        root = Path(os.environ["PDBBIND_2024_DIR"])
        files = sorted(root.rglob("*_ligand.sdf"))[:pdbbind_n]
        records = []
        for f in files:
            record = f.read_text(errors="replace").rstrip("\n") + "\n"
            records.append(record if record.endswith("$$$$\n") else record + "$$$$\n")
        return "".join(records), f"{len(files)} PDBbind 2024 ligands"
    files = [Path(RDConfig.RDContribDir) / "PBF" / "testData" / "egfr.sdf",
             Path(RDConfig.RDContribDir) / "Fastcluster" / "testdata" / "cdk2.sdf"]
    return "".join(f.read_text() for f in files), "RDKit's EGFR and CDK2 ligand sets"


def best(fn, repeat: int) -> float:
    """Shortest wall time of ``repeat`` calls, in seconds."""
    times = []
    for _ in range(repeat):
        start = time.perf_counter()
        fn()
        times.append(time.perf_counter() - start)
    return min(times)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pdbbind", type=int, default=0)
    ap.add_argument("--repeat", type=int, default=5)
    args = ap.parse_args()

    text, what = load_text(args.pdbbind)

    def rd_supplier(sanitize):
        supplier = Chem.SDMolSupplier()
        supplier.SetData(text, sanitize=sanitize, removeHs=False)
        return [m for m in supplier if m is not None]

    ours = sdfrust.parse_sdf_string_multi(text)
    rd = rd_supplier(True)
    n = len(rd)
    # Time only molecules both toolkits accept
    if len(ours) != n:
        print(f"note: sdfrust parsed {len(ours)} molecules, RDKit sanitized {n}")
    morgan = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)

    def ours_perception():
        for m in sdfrust.parse_sdf_string_multi(text):
            m.all_aromatic_atoms(), m.all_hybridizations(), m.all_conjugated_bonds(), m.sssr()

    def rd_gasteiger():
        for m in rd:
            AllChem.ComputeGasteigerCharges(m)

    def rd_ogb():
        for m in rd:
            [atom_to_feature_vector(a) for a in m.GetAtoms()]
            [bond_to_feature_vector(b) for b in m.GetBonds()]

    tasks = [
        ("Parse only", lambda: sdfrust.parse_sdf_string_multi(text), lambda: rd_supplier(False),
         "RDKit with `sanitize=False`"),
        ("Parse + rings, aromaticity, hybridization, conjugation", ours_perception, lambda: rd_supplier(True),
         "RDKit with `sanitize=True`"),
        ("Gasteiger charges", lambda: [m.gasteiger_charges() for m in ours], rd_gasteiger, ""),
        ("ECFP4 / Morgan, 2048 bits", lambda: [m.ecfp(2, 2048) for m in ours],
         lambda: [morgan.GetFingerprint(m) for m in rd], ""),
    ]
    if atom_to_feature_vector is not None:
        tasks.append(("OGB atom + bond features",
                      lambda: [(m.ogb_atom_features(), m.ogb_bond_features()) for m in ours], rd_ogb,
                      "`ogb.utils.features` on RDKit molecules"))

    print(f"Molecules: {n} ({what}) · sdfrust {sdfrust.__version__} · RDKit {Chem.rdBase.rdkitVersion} · "
          f"Python {platform.python_version()} · {platform.processor() or platform.machine()} · "
          f"single thread, best of {args.repeat}\n")
    print("| Task | sdfrust (mol/s) | RDKit (mol/s) | Speed-up | Reference setting |")
    print("|---|---|---|---|---|")
    for name, ours_fn, rd_fn, note in tasks:
        t_ours, t_rd = best(ours_fn, args.repeat), best(rd_fn, args.repeat)
        print(f"| {name} | {n / t_ours:,.0f} | {n / t_rd:,.0f} | {t_rd / t_ours:.1f}x | {note} |")


if __name__ == "__main__":
    main()
