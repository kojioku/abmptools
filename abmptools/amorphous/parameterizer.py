# -*- coding: utf-8 -*-
"""
abmptools.amorphous.parameterizer
-----------------------------------
Parameterize a multi-component system with OpenFF and export GROMACS files
using OpenFF Interchange.

All OpenFF / OpenMM imports are lazy.
"""
from __future__ import annotations

import logging
import os
from pathlib import Path
from typing import Any, Dict, List, Optional

logger = logging.getLogger(__name__)


def _check_interchange_available() -> None:
    """Raise RuntimeError if openff-interchange is not installed."""
    try:
        import openff.interchange  # noqa: F401
    except ImportError:
        raise RuntimeError(
            "openff-interchange is required for GROMACS parameterization.\n"
            "Install: conda install -c conda-forge openff-interchange"
        )


def _check_openmm_available() -> None:
    """Raise RuntimeError if OpenMM is not installed."""
    try:
        import openmm  # noqa: F401
    except ImportError:
        raise RuntimeError(
            "OpenMM is required for parameterization.\n"
            "Install: conda install -c conda-forge openmm"
        )


def create_interchange(
    molecules: List[Any],
    counts: List[int],
    box_size_nm: float,
    mixture_pdb: str,
    forcefield_name: Any = "openff_unconstrained-2.1.0.offxml",
    use_precomputed_charges: bool = False,
) -> Any:
    """Build an OpenFF Interchange for a packed mixture.

    Parameters
    ----------
    molecules : list of openff.toolkit.Molecule
        One OpenFF Molecule per component (with conformer, optionally
        with pre-assigned partial charges -- see *use_precomputed_charges*).
    counts : list of int
        Number of molecules for each component.
    box_size_nm : float
        Cubic box edge length [nm].
    mixture_pdb : str
        Path to the Packmol-generated mixture PDB.
    forcefield_name : str or sequence of str
        OpenFF force field OFFXML name(s). When a sequence is passed,
        OpenFF combines them in order -- typical use case is overriding
        water with a specific model, e.g.
        ``["openff_unconstrained-2.1.0.offxml", "tip3p.offxml"]``.
        The first FF defines defaults; subsequent FFs override matching
        SMIRKS patterns. With ``tip3p.offxml``/``tip3p_fb.offxml``/
        ``spce.offxml`` GAFF water's repulsive σ/ε is replaced with a
        properly parameterized water model.
    use_precomputed_charges : bool
        When ``True``, pass *molecules* as ``charge_from_molecules`` to
        :meth:`Interchange.from_smirnoff`, telling Interchange to reuse
        the pre-assigned ``partial_charges`` on each Molecule instead of
        invoking AM1-BCC via ``sqm``. Required for the
        ``charge_method='nagl'`` / ``'gasteiger'`` path (Windows-native
        support, since AmberTools' ``sqm`` has no Windows build).

    Returns
    -------
    openff.interchange.Interchange
        The parameterized system.
    """
    _check_interchange_available()
    _check_openmm_available()

    from openff.toolkit import ForceField, Topology, Molecule
    from openff.interchange import Interchange
    from openff.units import unit as off_unit
    import numpy as np

    # Normalize: accept str or sequence of str
    if isinstance(forcefield_name, (list, tuple)):
        ff_names = list(forcefield_name)
    else:
        ff_names = [forcefield_name]
    if not ff_names:
        raise ValueError("forcefield_name must be a non-empty str or sequence")

    ff = ForceField(*ff_names)

    # Build OpenFF Topology. Packmol writes the molecules in the order and
    # atom order of the templates, so the topology is the templates repeated
    # *counts* times with the PDB coordinates. ``Topology.from_pdb`` matches
    # every residue to the templates by graph isomorphism instead, which did
    # not finish in 10 min for a perfluorosulfonic acid chain (347 atoms; the
    # same system took 6 s this way). Fall back to it when the PDB does not
    # follow the template order.
    topology = _topology_from_packed_pdb(mixture_pdb, molecules, counts)
    if topology is None:
        logger.info("PDB order differs from the templates; matching with Topology.from_pdb")
        topology = Topology.from_pdb(
            mixture_pdb,
            unique_molecules=molecules,
        )

    # Set box vectors
    box_nm = box_size_nm
    box_vectors = np.eye(3) * box_nm * off_unit.nanometer
    topology.box_vectors = box_vectors

    if len(ff_names) == 1:
        logger.info("Creating Interchange with %s (precomputed charges=%s) ...",
                    ff_names[0], use_precomputed_charges)
    else:
        logger.info(
            "Creating Interchange with stacked FFs %s "
            "(later entries override earlier SMIRKS, precomputed charges=%s) ...",
            ff_names, use_precomputed_charges,
        )
    kwargs = {"force_field": ff, "topology": topology}
    if use_precomputed_charges:
        kwargs["charge_from_molecules"] = molecules
    interchange = Interchange.from_smirnoff(**kwargs)

    _restore_residue_names(interchange.topology, molecules)
    return interchange


def _read_pdb_atoms(pdb_path: str):
    """(element, xyz in angstrom) for every ATOM/HETATM record of *pdb_path*."""
    atoms = []
    with open(pdb_path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line.startswith(("ATOM", "HETATM")):
                continue
            el = line[76:78].strip()
            if not el:
                name = line[12:16].strip()
                el = "".join(c for c in name if c.isalpha())[:1]
            atoms.append((el.capitalize(),
                          (float(line[30:38]), float(line[38:46]), float(line[46:54]))))
    return atoms


def _topology_from_packed_pdb(mixture_pdb: str, molecules: List[Any],
                              counts: List[int]) -> Any:
    """Topology of the templates repeated *counts* times, with the PDB positions.

    Returns ``None`` when the PDB's atoms do not follow that order (count or
    element mismatch), so the caller can match residues instead.
    """
    from openff.toolkit import Topology
    from openff.units import unit as off_unit
    import numpy as np

    try:
        atoms = _read_pdb_atoms(mixture_pdb)
    except (OSError, ValueError):
        return None
    expected = []
    for mol, n in zip(molecules, counts):
        expected += [a.symbol for a in mol.atoms] * int(n)
    if len(atoms) != len(expected):
        return None
    if any(el != exp for (el, _), exp in zip(atoms, expected)):
        return None
    copies = []
    for mol, n in zip(molecules, counts):
        copies += [mol] * int(n)
    topology = Topology.from_molecules(copies)
    xyz = np.array([p for _, p in atoms], dtype=float)
    topology.set_positions(xyz * off_unit.angstrom)
    return topology


def _restore_residue_names(topology: Any, source_molecules: Any) -> None:
    """Write meaningful GROMACS residue names onto the exported topology.

    ``Topology.from_pdb`` matches the Packmol PDB (residue name 'UNL') to the
    supplied templates, so the exported .gro/.top would otherwise label every
    molecule 'UNL'. Match each topology molecule back to its source molecule to
    recover its name (IMC/PVP/…) and write it as the residue name, so downstream
    per-species analysis of a mixture can tell components
    apart by ``mol_name``. Done here (not at molecule prep) because a non-'UNL'
    resname in the intermediate PDB breaks ``from_pdb`` residue matching.
    """
    from .molecule_prep import apply_residue_name
    by_natoms = {}   # n_atoms -> source molecule (fast pre-filter for matching)
    for src in source_molecules:
        by_natoms.setdefault(src.n_atoms, []).append(src)
    for tmol in topology.molecules:
        match = None
        for src in by_natoms.get(tmol.n_atoms, []):
            try:
                if tmol.is_isomorphic_with(src):
                    match = src
                    break
            except Exception:
                continue
        # apply_residue_name reads .name; set it from the matched source (or keep
        # the topology molecule's own name / default).
        if match is not None and getattr(match, "name", ""):
            tmol.name = match.name
        apply_residue_name(tmol)


def export_gromacs(
    interchange: Any,
    gro_path: str,
    top_path: str,
) -> Dict[str, str]:
    """Export Interchange to GROMACS .gro and .top files.

    Parameters
    ----------
    interchange : openff.interchange.Interchange
        The parameterized system.
    gro_path : str
        Output path for the .gro file.
    top_path : str
        Output path for the .top file.

    Returns
    -------
    dict
        {"gro": abs_path, "top": abs_path}
    """
    os.makedirs(os.path.dirname(gro_path) or ".", exist_ok=True)
    os.makedirs(os.path.dirname(top_path) or ".", exist_ok=True)

    interchange.to_gro(gro_path)
    interchange.to_top(top_path)

    # Interchange は SMIRNOFF に atom type の概念が無いので **原子 1 個に
    # つき 1 型** を書く (MOL0_0 … MOL0_74)。中身が同じでも別名になるため、
    # 受け取る側 (``.top`` を読む外部ツール、gro2udf) が壊れる。
    # パラメータが完全一致する型だけを畳む。畳めない形 (型名で引く
    # セクションがある top) なら触らない。
    from ..core.top_atomtypes import fold_atomtypes_in_file
    mapping = fold_atomtypes_in_file(top_path)
    if mapping:
        logger.info("Folded %d atomtypes into %d in %s",
                    len(mapping), len(set(mapping.values())), top_path)

    logger.info("Wrote GROMACS files: %s, %s", gro_path, top_path)
    return {
        "gro": str(Path(gro_path).resolve()),
        "top": str(Path(top_path).resolve()),
    }
