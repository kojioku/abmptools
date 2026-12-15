# -*- coding: utf-8 -*-
"""
system_model.py
---------------
Intermediate representation (pure data) for UDF → Gromacs conversion.

Design rule: No Gromacs-specific string syntax here.
All formatting is handled by the Writer layer.
"""
from __future__ import annotations
from dataclasses import dataclass, field
from typing import List, Optional, Dict, Tuple


__all__ = [
    "AtomType",
    "AtomRecord",
    "BondRecord",
    "PairRecord",
    "AngleRecord",
    "DihedralRecord",
    "MoleculeTopology",
    "AtomPosition",
    "CellGeometry",
    "NdxData",
    "SimulationParams",
    "AnnealProtocol",
    "ClusterData",
    "FixedLabel",
    "SystemModel",
    "COGNAC_ONLY_ALGOS",
    "classify_ensemble",
]


# ---------------------------------------------------------------------------
# Ensemble / algorithm classification
# ---------------------------------------------------------------------------

#: Algorithms that exist only in COGNAC and have no GROMACS equivalent.
#: A SystemModel carrying any of these in ``sim_params.algorithm`` cannot
#: be serialised as .gro/.top/.mdp; only UDF output is valid.
COGNAC_ONLY_ALGOS = frozenset({
    "NPT_Andersen_Kremer_Grest",
    "NPT_Andersen_Nose_Hoover",
})


def classify_ensemble(algorithm: str) -> str:
    """Return ``"cognac_only"`` or ``"gromacs_ok"`` for an algorithm name.

    The classification is purely string-based: if the algorithm appears
    in :data:`COGNAC_ONLY_ALGOS` it is COGNAC-specific, otherwise it is
    assumed to be representable in GROMACS.
    """
    if algorithm in COGNAC_ONLY_ALGOS:
        return "cognac_only"
    return "gromacs_ok"


# ---------------------------------------------------------------------------
# Atom-type level
# ---------------------------------------------------------------------------

@dataclass
class AtomType:
    """One row in [ atomtypes ]."""
    name: str           # e.g. "ca", "ha"
    mass: float         # [amu]
    sigma: float        # [nm]  (0.0 if self-interaction not found)
    epsilon: float      # [kJ/mol]  (0.0 if not found)


# ---------------------------------------------------------------------------
# Per-molecule topology
# ---------------------------------------------------------------------------

@dataclass
class AtomRecord:
    """One row in [ atoms ]."""
    index: int          # 1-based serial number within molecule
    type_name: str      # force-field atom type (e.g. "ca")
    gro_name: str       # name in gro/top atom column (first2 chars + hex index)
    charge: float       # [e]
    #: Residue of the atom, when the source has residues (a protein). None
    #: keeps the old [ atoms ] columns: residue 1, named after the molecule.
    resnr: Optional[int] = None
    resname: Optional[str] = None


@dataclass
class BondRecord:
    """One row in [ bonds ]."""
    atom1: int          # 1-based
    atom2: int          # 1-based
    funct: str          # "1" (Harmonic) or "7" (FENE_LJ)
    r0: float           # [nm]
    kb: float           # [kJ/mol/nm^2]


@dataclass
class PairRecord:
    """One row in [ pairs ]."""
    atom1: int          # 1-based
    atom2: int          # 1-based


@dataclass
class AngleRecord:
    """One row in [ angles ]."""
    atom1: int
    atom2: int
    atom3: int
    theta0: float       # [deg] (already converted: 180 - theta0_udf)
    k: float            # [kJ/mol/rad^2] for funct 1; [kJ/mol] for funct 2 (GROMOS-96 cosine)
    funct: int = 1      # GROMACS angle function: 1 = harmonic in theta (COGNAC Theta), 2 = Cosine


@dataclass
class DihedralRecord:
    """One row in [ dihedrals ].

    funct values:
      "1"  Proper Dih. (single)
      "3"  Ryckaert-Bellemans (C0..C5)
      "4"  Improper Dih. (periodic)
      "9"  Proper Dih. (multiple, Amber)
    params is interpreted by funct:
      funct "1","4","9": [phi_s, k, mult]
      funct "3":         [C0, C1, C2, C3, C4, C5]
    """
    atom1: int
    atom2: int
    atom3: int
    atom4: int
    funct: str
    params: List[float]


@dataclass
class MoleculeTopology:
    """Topology for one molecule species."""
    udf_name: str           # original Mol_Name in UDF
    gro_name: str           # Gromacs name, e.g. "M0000"
    nrexcl: int             # exclusion distance (always 3)
    atoms: List[AtomRecord] = field(default_factory=list)
    bonds: List[BondRecord] = field(default_factory=list)
    pairs: List[PairRecord] = field(default_factory=list)
    angles: List[AngleRecord] = field(default_factory=list)
    dihedrals: List[DihedralRecord] = field(default_factory=list)
    #: Rigid 3-site water: ``(d_OH, d_HH)`` [nm] for [ settles ]. The first
    #: atom must be the oxygen. The writer then also excludes the three
    #: atoms from each other ([ exclusions ]).
    settles: Optional[Tuple[float, float]] = None


# ---------------------------------------------------------------------------
# Per-atom positions (for .gro)
# ---------------------------------------------------------------------------

@dataclass
class AtomPosition:
    """One atom entry in the .gro body."""
    mol_id: int             # 1-based (capped at 99999)
    mol_name_short: str     # <=5 chars Gromacs mol name
    atom_gro_name: str      # atomname_in_gro (<=5 chars)
    atom_id: int            # 1-based Atom_ID (capped at 99999)
    x: float                # [nm]
    y: float                # [nm]
    z: float                # [nm]
    vx: float               # [nm/ps]
    vy: float               # [nm/ps]
    vz: float               # [nm/ps]


# ---------------------------------------------------------------------------
# Cell geometry
# ---------------------------------------------------------------------------

@dataclass
class CellGeometry:
    """Unit cell.  a,b,c in nm; alpha,beta,gamma in degrees."""
    a: float
    b: float
    c: float
    alpha: float = 90.0
    beta: float  = 90.0
    gamma: float = 90.0

    def is_rectangular(self, thres: float = 1e-5) -> bool:
        """セルが直方体かどうかを判定する。

        Args:
            thres: 90度からの許容誤差。
        """
        return (abs(self.alpha - 90.0) < thres and
                abs(self.beta  - 90.0) < thres and
                abs(self.gamma - 90.0) < thres)


# ---------------------------------------------------------------------------
# NDX data (constraint index file, optional)
# ---------------------------------------------------------------------------

@dataclass
class NdxData:
    """Data needed to write the .ndx file (only when constraints exist)."""
    atom_id_max: int
    mol_groups: Dict[str, List[int]]        # gro_molname -> sorted atom_id list
    constraint_atom_ids: List[int]
    constr_axis: Optional[List[str]]        # e.g. ["YES","YES","NO"]


# ---------------------------------------------------------------------------
# Simulation parameters (for .mdp)
# ---------------------------------------------------------------------------

@dataclass
class SimulationParams:
    """All data needed to produce the .mdp file."""
    title: str
    algorithm: str          # raw UDF value, e.g. "NPT_Andersen_Nose_Hoover"

    # --- time ---
    nsteps: int
    dt: float               # [ps]
    outputinterval: int     # Output_Interval_Steps
    outputinterval2: int    # = outputinterval // 10 if >= 10000 else same

    # --- integrator (derived) ---
    integrator: str         # "md-vv", "md", "sd", etc.
    ld_seed: Optional[int] = None   # for Kremer_Grest (sd)

    # --- velocity ---
    vel_gen: bool = False
    gen_temp: Optional[float] = None   # [K], only if vel_gen

    # --- constraints ---
    rattle_bond: bool = False
    rattle_angle: bool = False

    # --- electrostatics ---
    calcQQ: int = 0
    qq_algorithm: str = ""   # "Ewald", "Cutoff_Coulomb", ...

    # --- cutoffs ---
    lj_cutoff: float = 0.0     # [nm] max LJ cutoff (set by adapter)
    coulomb_cutoff: float = 0.0  # [nm]

    # --- temperature ---
    t_coupl: str = "no"        # "nose-hoover", "berendsen", "no"
    tau_t: float = 0.1         # [ps]
    ref_t: float = 300.0       # [K]

    # --- pressure ---
    p_coupl: str = "no"        # "MTTK", "Parrinello-Rahman", "berendsen", "no"
    pcoupltype: str = "isotropic"
    tau_p: float = 2.0         # [ps]
    ref_p: float = 1.0         # [bar]  (scalar for isotropic)
    ref_p_tensor: Optional[List[float]] = None  # 6-component for anisotropic
    compressibility: float = 4.5e-5
    compressibility_tensor: Optional[List[float]] = None  # 6-comp for anisotropic

    # --- tail correction / vdw ---
    tail_correction: int = 0

    # --- pbc ---
    pbc: str = "xyz"           # "xyz" or "no"
    periodic_mol: bool = False

    # --- deformation (optional) ---
    deform_vel: Optional[List[float]] = None   # 6-component [nm/ps]

    # --- constraint freeze (optional) ---
    freeze_grps: Optional[str] = None
    freeze_dim: Optional[str] = None


# ---------------------------------------------------------------------------
# COGNAC-specific: cluster placement and per-atom fix labels
# ---------------------------------------------------------------------------

@dataclass
class ClusterData:
    """Cluster-placement information carried alongside the system topology.

    Used when a specific group of molecules needs to be placed as a pre-built
    cluster (e.g. a water tetramer) rather than distributed by Packmol.
    Consumed by the COGNAC UDF writer only -- ignored by GROMACS writers.

    Attributes
    ----------
    xyz : list of (x, y, z) tuples
        Atom positions of one cluster template (Angstrom).
    n_per_cluster : int
        Number of molecules contained in one cluster unit.
    cluster_file : str
        Source filename, kept for reproducibility / debugging.
    """
    xyz: List[Tuple[float, float, float]] = field(default_factory=list)
    n_per_cluster: int = 1
    cluster_file: str = ""


@dataclass
class FixedLabel:
    """Atoms that should be kept fixed during COGNAC MD.

    Attributes
    ----------
    atom_indices : list of int
        0-based atom indices (within the full topology) to constrain.
    label : str
        COGNAC fix label (e.g. ``"fixed"``). Written into the UDF by the
        COGNAC writer; ignored by GROMACS writers.
    """
    atom_indices: List[int] = field(default_factory=list)
    label: str = "fixed"


# ---------------------------------------------------------------------------
# Annealing protocol (for amorphous builder)
# ---------------------------------------------------------------------------

@dataclass
class AnnealProtocol:
    """Parameters for multi-stage annealing MD (amorphous builder)."""
    T_high: float = 600.0              # [K]
    T_low: float = 300.0               # [K]
    P_ref: float = 1.0                 # [bar]
    em_steps: int = 50000
    em_tol: float = 1000.0             # [kJ/mol/nm]
    nvt_high_nsteps: int = 100000
    npt_high_nsteps: int = 200000
    anneal_nsteps: int = 500000
    npt_low_nsteps: int = 500000
    dt: float = 0.001                  # [ps]
    tau_t: float = 0.1                 # [ps]
    #: 圧力浴の時定数 [ps]。 箱の応答は tau_p に比例し、 収束は減衰の
    #: 3〜5 回分 (減衰 ≒ 0.19 * tau_p、 水で実測)。 2 ps なら 1〜2 ps で
    #: 収束するので、 詰め込み・平衡化のどの段階でも律速にならない。
    #: **律速はバロスタットと材料自身の構造緩和の遅い方。** ポリマー融体の
    #: 緩和は ns〜us なので、 そちらが効く。 詳細は docs/udf2gro.md。
    tau_p: float = 2.0                 # [ps]
    #: 圧力浴。 "C-rescale" (既定) / "Parrinello-Rahman" / "Berendsen" / "no"。
    #:
    #: **C-rescale を既定にしている理由。** GROMACS 2021 で入った確率的セル
    #: スケーリングで、 Berendsen と同じ安定性を持ちながら**正しい NPT
    #: アンサンブル**を与える。 Parrinello-Rahman は初期応力が大きいと箱が
    #: 振動するため平衡化に向かず、 MTTK は拘束 (LINCS / SETTLE) と併用でき
    #: ない。 非晶質の作成は初期構造が悪い状態から詰める工程なので C-rescale
    #: が素直。
    #:
    #: **C-rescale は GROMACS 2021 以降。** 2020 系に渡すと grompp が
    #: `Invalid enum 'C-rescale' for variable pcoupl` で止まる。 古い gmx で
    #: 流すなら "Parrinello-Rahman" か "Berendsen" を指定する。
    barostat: str = "C-rescale"
    #: 熱浴。 "V-rescale" (既定) / "Nose-Hoover" / "Berendsen" / "no"。
    #:
    #: **V-rescale を既定にしている理由。** 速度スケーリングにノイズ項を
    #: 足したもので、 Berendsen と同じ安定性を持ちながら**正しい正準分布**を
    #: 与える。 Nose-Hoover は正しいが振動的で、 初期構造が悪いと温度が
    #: 行き過ぎる。 昇温・急冷を含む anneal の全工程を 1 つで通せるのが
    #: V-rescale なので、 ここでは既定にしている。
    #:
    #: なお **``tau_t`` の意味は熱浴で変わる**。 V-rescale / Berendsen では
    #: 緩和時間だが、 **Nose-Hoover では振動の周期** (= 2*pi * 緩和時間) に
    #: なる。 Nose-Hoover に替えるときは ``tau_t`` も見直すこと。
    #: 詳細は ``docs/udf2gro.md``。
    thermostat: str = "V-rescale"
    nstxout_compressed: int = 5000
    nstenergy: int = 1000
    gen_seed: Optional[int] = None


# ---------------------------------------------------------------------------
# Top-level system model
# ---------------------------------------------------------------------------

@dataclass
class SystemModel:
    """Complete intermediate representation of a UDF system."""

    # --- metadata ---
    title: str                  # e.g. "test.udf"
    udf_path: str               # full path to input UDF

    # --- force field defaults ---
    comb_rule: int              # 2=Lorentz-Berthelot, 3=geometric (OPLS)
    flags14: int                # 0 or 1
    fudgeLJ: float
    fudgeQQ: float
    calcQQ: int                 # 1=electrostatics ON

    # --- atom types ---
    atom_types: List[AtomType] = field(default_factory=list)

    # --- topology per molecule species ---
    mol_topologies: List[MoleculeTopology] = field(default_factory=list)

    # --- molecule sequence for [ molecules ] section ---
    # List of (gro_name, count) pairs in order of appearance
    mol_sequence: List[Tuple[str, int]] = field(default_factory=list)

    # --- structure (for .gro) ---
    atom_positions: List[AtomPosition] = field(default_factory=list)
    cell: Optional[CellGeometry] = None

    # --- simulation parameters (for .mdp) ---
    sim_params: Optional[SimulationParams] = None

    # --- constraint index (for .ndx, None if no constraints) ---
    ndx_data: Optional[NdxData] = None

    # --- COGNAC-specific extensions (ignored by GROMACS writers) ---
    cluster_data: Optional[ClusterData] = None
    fixed_labels: List[FixedLabel] = field(default_factory=list)

    # --- ensemble family flag -------------------------------------------
    # ``"gromacs_ok"`` : the algorithm in ``sim_params.algorithm`` has a
    #   GROMACS equivalent → .gro/.top/.mdp can be emitted.
    # ``"cognac_only"``: COGNAC-specific algorithm (see
    #   :data:`COGNAC_ONLY_ALGOS`) → GROMACS writers will raise ValueError.
    # The writer layer checks this; adapters set it via
    # :func:`classify_ensemble` when building the SystemModel.
    ensemble_family: str = "gromacs_ok"

    # --- non-bonded rows beyond the combination rule ----------------------
    #: ``(type1, type2, sigma [nm], epsilon [kJ/mol])`` for a pair the
    #: combination rule does not reproduce ([ nonbond_params ]).
    nonbond_params: List[Tuple[str, str, float, float]] = field(default_factory=list)
    #: ``(type1, type2, sigma [nm], epsilon [kJ/mol])`` for a 1-4 pair whose
    #: scale differs from ``fudgeLJ``; epsilon is already scaled
    #: ([ pairtypes ]).
    pair_types: List[Tuple[str, str, float, float]] = field(default_factory=list)
