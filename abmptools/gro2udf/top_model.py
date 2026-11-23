# -*- coding: utf-8 -*-
"""
top_model.py
------------
Intermediate representation for GROMACS TOP/ITP + GRO → UDF conversion.

All data needed to write a COGNAC UDF is gathered into :class:`TopModel`
before any UDFManager calls are made.  This cleanly separates the parsing
stage from the writing stage.

Reuses CellGeometry from abmptools.core.system_model.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

# ---------------------------------------------------------------------------
# Physical constants
# ---------------------------------------------------------------------------

#: Boltzmann constant in COGNAC internal units [amu * A^2 / (ps^2 * K)]
#: k_B = R / N_A  converted from (kg*m^2/s^2/K) → (amu*A^2/ps^2/K)
#: = 1.38064852e-23 J/K / (1.66053906660e-23 J / (amu*A^2/ps^2))
#: = 0.83144626
KB_AMU_A2_PS2_K: float = 0.83144626

#: Fallback Ewald R_cutoff [A] used only when GRO frames are unavailable.
#: Under normal circumstances, R_cutoff is computed by the Deserno & Holm
#: (JCP 1998) formula: R_cutoff = sqrt(11.5) / (sqrt(pi)*(5.5N/V^2)^(1/6))
#: (result converted nm → A by ×10).
EWALD_R_CUTOFF_DEFAULT: float = 10.0

from ..core.system_model import CellGeometry


# ---------------------------------------------------------------------------
# Built-in atomic-mass → element-symbol map (avoids external conf/mass.conf)
# ---------------------------------------------------------------------------
# Each entry corresponds to round(atomic_mass) for the dominant natural-abundance
# isotope of that element, as it appears in common GROMACS / AMBER force fields.
# Earlier versions of this map carried entries for mass 3/4/5/6 that mapped to
# Li/Be/B, which were physically incorrect: 3 amu is tritium / He-3,
# 4 amu is He-4 (Be is ~9 amu), 5 amu has no stable element (B is ~11 amu).
# Those entries are removed so that an unexpected mass yields the explicit
# fallback ``"X"`` rather than a misleading symbol.
_MASS_TO_ELEMENT: Dict[int, str] = {
    1: "H",                                   # H-1 (1.008)
    4: "He",                                  # He-4 (4.0026)
    7: "Li",                                  # Li (6.94 → round=7)
    9: "Be",                                  # Be-9 (9.012)
    11: "B",                                  # B (10.81 → round=11)
    12: "C",                                  # C (12.011)
    14: "N",                                  # N (14.007)
    16: "O",                                  # O (15.999)
    19: "F",                                  # F (18.998)
    20: "Ne",                                 # Ne (20.180)
    23: "Na", 24: "Mg", 27: "Al", 28: "Si", 31: "P",
    32: "S",  35: "Cl", 36: "Ar", 39: "K",  40: "Ca",
    45: "Sc", 48: "Ti", 51: "V",  52: "Cr", 55: "Mn",
    56: "Fe", 59: "Co", 58: "Ni", 64: "Cu", 65: "Zn",
    80: "Br",
    108: "Ag",
    127: "I",
}


def mass_to_element(mass: float) -> str:
    """Return the element symbol for *mass* [amu], or ``"X"`` if unknown."""
    m = round(mass)
    return _MASS_TO_ELEMENT.get(m, "X")


# ---------------------------------------------------------------------------
# comb-rule 1: c6 / c12 -> sigma / epsilon
# ---------------------------------------------------------------------------

def lj_c6c12_writable(c6: float, c12: float) -> bool:
    """True when ``(c6, c12)`` can be written as a Lennard-Jones sigma/epsilon.

    Both positive is an ordinary LJ; both zero is "no LJ" (what Martini puts
    in ``[ atomtypes ]``). Anything else -- a purely repulsive ``c6 = 0,
    c12 > 0``, or a negative coefficient -- has no sigma/epsilon form.
    """
    return (c6 == 0.0 and c12 == 0.0) or (c6 > 0.0 and c12 > 0.0)


def lj_c6c12_to_sigma_epsilon(c6: float, c12: float) -> Tuple[float, float]:
    """``V = c12/r^12 - c6/r^6`` written as ``4 eps [(s/r)^12 - (s/r)^6]``.

    ``sigma = (c12/c6)^(1/6)`` [nm], ``epsilon = c6^2 / (4 c12)`` [kJ/mol];
    the conversion is exact. ``c6 = c12 = 0`` gives ``(0.0, 0.0)``, which the
    exporter reads as "no LJ for this pair". Raises :class:`ValueError` for a
    pair :func:`lj_c6c12_writable` refuses.
    """
    c6 = float(c6)
    c12 = float(c12)
    if c6 == 0.0 and c12 == 0.0:
        return 0.0, 0.0
    if not lj_c6c12_writable(c6, c12):
        raise ValueError(
            "c6 = {!r}, c12 = {!r} has no Lennard-Jones sigma/epsilon form"
            .format(c6, c12))
    return (c12 / c6) ** (1.0 / 6.0), c6 * c6 / (4.0 * c12)


# ---------------------------------------------------------------------------
# Type-level data (global potential definitions)
# ---------------------------------------------------------------------------

@dataclass
class AtomTypeSpec:
    """One entry from ``[ atomtypes ]``."""
    name: str       # e.g. "ca"
    mass: float     # [amu]
    sigma: float    # [nm]
    epsilon: float  # [kJ/mol]


#: Bond potentials whose name starts with this are not bonds: they carry an
#: explicit ``[ exclusions ]`` pair, with no force constant, because the
#: engine drops the non-bonded interaction of a bonded pair. Never put one in
#: a constraint (RATTLE) list.
EXCLUSION_BOND_PREFIX = "excl_"


@dataclass
class BondTypeSpec:
    """One unique Harmonic bond potential type."""
    name: str       # e.g. "ca-ca-0"  (getBondName + "-" + type_index)
    name1: str      # atom type 1
    name2: str      # atom type 2
    funct: int      # 1 = Harmonic
    r0: float       # [nm]
    kb: float       # [kJ/mol/nm^2]


@dataclass
class AngleTypeSpec:
    """One unique angle potential type."""
    name: str       # e.g. "ca-ca-ca-0"
    name1: str
    name2: str
    name3: str
    funct: int      # 1 = Theta
    theta0: float   # [deg] (raw value from TOP file)
    k: float        # [kJ/mol/rad^2]


@dataclass
class TorsionTypeSpec:
    """One unique torsion potential type (may be Amber multi-term)."""
    name: str           # base name, e.g. "ca-ca-ca-ca-0" or "ca-ca-ca-ha-4-oopa"
    name1: str
    name2: str
    name3: str
    name4: str
    funct: int          # 1, 3, 4, or 9
    improper: bool
    params: List[float] # raw flat list from TOP
    # Index into the *unexpanded* TopRawData.torsion_types_from_mol that this
    # spec came from.  An Amber multi-term torsion is expanded into several
    # TorsionTypeSpec entries that all share the same src_index, so the two
    # lists are no longer index-aligned; molecule torsion records reference the
    # unexpanded index and must be mapped through this field.
    src_index: int = -1


# ---------------------------------------------------------------------------
# Per-molecule topology
# ---------------------------------------------------------------------------

@dataclass
class MolAtomSpec:
    """One atom in a molecule topology."""
    index_1based: int   # 1-based index within the molecule
    atom_name: str      # original GROMACS atom name from [ atoms ], e.g. "ca1"
    element: str        # element symbol from mass mapping, e.g. "C"
    type_name: str      # force-field type, e.g. "ca"
    charge: float       # partial charge [e]
    global_atom_id: int # 0-based sequential global atom ID (assigned by adapter)


@dataclass
class MolBondSpec:
    """Bond entry in a molecule topology."""
    atom1: int          # 1-based within molecule
    atom2: int
    type_index: int     # index into TopModel.bond_type_specs
    potential_name: str # e.g. "ca-ca-0"


@dataclass
class MolAngleSpec:
    """Angle entry in a molecule topology."""
    atom1: int
    atom2: int
    atom3: int
    type_index: int
    potential_name: str


@dataclass
class MolTorsionSpec:
    """Torsion entry in a molecule topology (one row per potential term)."""
    atom1: int
    atom2: int
    atom3: int
    atom4: int
    funct: int
    improper: bool
    n_params: int           # number of params in the type (used for multi-term)
    potential_name: str     # full name, e.g. "ca-ca-ca-ca-0" or "ca-ca-ca-ca-0:1"


@dataclass
class MolSpec:
    """Topology for one unique molecule type."""
    name: str
    atoms: List[MolAtomSpec] = field(default_factory=list)
    bonds: List[MolBondSpec] = field(default_factory=list)
    angles: List[MolAngleSpec] = field(default_factory=list)
    torsions: List[MolTorsionSpec] = field(default_factory=list)


# ---------------------------------------------------------------------------
# GRO frame
# ---------------------------------------------------------------------------

@dataclass
class GROFrameData:
    """One snapshot read from a .gro file."""
    step: int
    time: float             # [ps]
    coord_list: List[List[float]]   # [[x,y,z], ...] in [nm], one per atom
    cell: List[float]               # 3 values [nm] (orthogonal box)
    # True when the source box was not rectangular (a .gro box line with
    # non-zero off-diagonal terms, or cell angles away from 90 deg). ``cell``
    # keeps only the diagonal, so anything that moves atoms by box vectors
    # (--make-whole) must refuse such a frame instead of using the wrong box.
    triclinic: bool = False


#: Off-diagonal box terms [nm] / angle deviation [deg] below which a box is
#: taken as rectangular (gro writes 5 decimals; xtc stores single precision).
TRICLINIC_TOL_NM = 1e-6
TRICLINIC_TOL_DEG = 1e-3


def gro_box_is_triclinic(box_vals) -> bool:
    """A .gro box line: 3 values, or 9 with the 6 off-diagonal terms last."""
    return len(box_vals) >= 9 and any(
        abs(float(v)) > TRICLINIC_TOL_NM for v in box_vals[3:9])


def angles_are_triclinic(alpha, beta, gamma) -> bool:
    return any(abs(float(a) - 90.0) > TRICLINIC_TOL_DEG
               for a in (alpha, beta, gamma))


# ---------------------------------------------------------------------------
# Top-level intermediate representation
# ---------------------------------------------------------------------------

@dataclass
class TopModel:
    """
    Complete intermediate representation for GROMACS TOP+GRO → UDF conversion.

    Produced by :class:`~abmptools.gro2udf.top_adapter.TopAdapter`.
    Consumed by :class:`~abmptools.gro2udf.top_exporter.TopExporter`.
    """

    # --- force-field defaults ---
    #: 2 = Lorentz-Berthelot, 3 = geometric (OPLS). 1 (c6/c12 in the .top)
    #: arrives here already converted to sigma/epsilon, and its geometric
    #: mean of c6 and c12 is the geometric mean of sigma and of epsilon.
    comb_rule: int
    fudge_lj: float
    fudge_qq: float

    # --- global type definitions ---
    atom_type_specs: List[AtomTypeSpec]
    bond_type_specs: List[BondTypeSpec]
    angle_type_specs: List[AngleTypeSpec]
    torsion_type_specs: List[TorsionTypeSpec]
    mass_dict: Dict[str, float]             # type_name -> mass [amu]

    # --- topology ---
    mol_type_names: List[str]               # unique mol type names in order
    mol_specs: List[MolSpec]               # one MolSpec per unique type
    mol_instance_list: List[str]           # flat list of all instances

    # --- structure frames from GRO ---
    frames: List[GROFrameData] = field(default_factory=list)

    # --- simulation parameters (populated from .mdp when available) ---
    #: Total number of atoms in the system (sum over all molecule instances)
    n_atoms_total: int = 0
    #: Reference temperature [K]  (from mdp: ref_t)
    ref_t: float = 300.0
    #: Nose-Hoover relaxation time [ps]  (from mdp: tau_t)
    tau_t: float = 0.1
    #: Ewald real-space cutoff [A]  (Deserno & Holm formula from GRO box, or default)
    ewald_r_cutoff: float = EWALD_R_CUTOFF_DEFAULT
    #: Integration step [ps]  (from mdp: dt)
    dt_ps: float = 0.001
    #: Total integration steps  (from mdp: nsteps)
    nsteps: int = 0
    #: Trajectory output interval, steps  (from mdp: nstxout-compressed)
    nstxout_compressed: int = 0
    #: Energy output interval, steps  (from mdp: nstenergy)
    nstenergy: int = 0
    #: ``[ nonbond_params ]``: ``{(type1, type2): (sigma, epsilon)}`` with the
    #: names sorted (converted from c6/c12 when the .top uses comb-rule 1). An explicit pair wins over the combination rule, which is
    #: the only way a coarse-grained field's LJ survives: it keeps every pair
    #: here and leaves ``[ atomtypes ]`` at zero.
    nonbond_params: Dict = field(default_factory=dict)
    #: LJ cutoff [nm] from the ``.mdp`` (``rvdw``). ``None`` keeps the old
    #: per-pair ``2.5 * sigma``.
    vdw_cutoff: Optional[float] = None
    #: ``{molecule: nrexcl}`` for the molecules in the system. It decides how
    #: far along the bonds the non-bonded interaction is switched off, and
    #: differs between force fields (all-atom fields use 3, coarse-grained
    #: ones often 1), so it cannot be a constant.
    nrexcl: Dict = field(default_factory=dict)
    #: ``coulombtype`` from the ``.mdp``, lower-cased. Empty when unknown.
    coulombtype: str = ""
    #: ``epsilon_r`` (inside the cutoff) and ``rcoulomb`` [nm].
    epsilon_r: float = 1.0
    coulomb_cutoff: Optional[float] = None
    #: ``epsilon_rf``; 0 means the medium outside the cutoff is a conductor.
    epsilon_rf: float = 0.0
    #: ``{section: line count}`` as parsed; used to tell whether the topology
    #: re-adds its 1-4 pairs with ``[ pairs ]``.
    sections: Dict = field(default_factory=dict)
    #: ``DispCorr`` from the ``.mdp``; ``None`` when no .mdp was given, which
    #: leaves the template's tail-correction flag alone.
    dispcorr: Optional[str] = None
    #: True when the file is written to be looked at, not run.
    for_viewing: bool = False
    #: What such a file does not reproduce, in plain words.
    viewing_notes: List = field(default_factory=list)

