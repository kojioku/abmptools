# -*- coding: utf-8 -*-
"""
top_adapter.py
--------------
Converts raw parsed data (:class:`TopRawData`) into the typed intermediate
representation (:class:`TopModel`).

Responsibilities:
- Apply mass-based element-name mapping (mass_to_element).
- Build BondTypeSpec / AngleTypeSpec / TorsionTypeSpec from raw lists.
- Assign global_atom_id to each atom across all molecule instances.
- Read GRO frames and map them to the flat coord_list / cell structure
  that TopExporter expects.
"""
from __future__ import annotations

import logging
import math
from typing import Dict, List, Optional, Tuple

from .gro_parser import GROParser
from .mdp_parser import MdpParams, load_mdp
from .top_model import (
    EXCLUSION_BOND_PREFIX,
    gro_box_is_triclinic,
    EWALD_R_CUTOFF_DEFAULT,
    AtomTypeSpec,
    BondTypeSpec,
    AngleTypeSpec,
    GROFrameData,
    MolAngleSpec,
    MolAtomSpec,
    MolBondSpec,
    MolSpec,
    MolTorsionSpec,
    TopModel,
    TorsionTypeSpec,
    lj_c6c12_to_sigma_epsilon,
    lj_c6c12_writable,
    mass_to_element,
)
from .top_parser import TopRawData, get_bond_name, get_angle_name, get_torsion_name

logger = logging.getLogger(__name__)


def _lj_as_sigma_epsilon(raw: TopRawData) -> Tuple[List, Dict]:
    """``[ atomtypes ]`` LJ and ``[ nonbond_params ]`` as sigma/epsilon.

    With comb-rule 2 or 3 the .top already holds sigma/epsilon and nothing is
    touched. With comb-rule 1 (Martini 2, among others) both sections hold
    ``c6, c12``; they are converted exactly, so the rest of the exporter --
    which writes COGNAC's ``Lennard_Jones.sigma / epsilon`` -- needs no
    second code path. Returns ``(atomtypes, nonbond_params)`` in the raw
    layout (``[name, mass, charge, sigma, epsilon]`` and
    ``{(t1, t2): (sigma, epsilon)}``).

    A pair with no sigma/epsilon form (``c6 = 0`` with ``c12 > 0``, or a
    negative coefficient) is refused by the guard; it only arrives here
    under ``--allow-unsupported``, and is then written as "no LJ".
    """
    atomtypes = list(raw.atomtypes)
    nonbond = dict(getattr(raw, "nonbond_params", {}) or {})
    if raw.comb_rule != 1:
        return atomtypes, nonbond

    def _conv(c6, c12, what):
        if not lj_c6c12_writable(c6, c12):
            logger.warning("%s: c6 = %g, c12 = %g has no sigma/epsilon form; "
                           "written with no LJ", what, c6, c12)
            return 0.0, 0.0
        return lj_c6c12_to_sigma_epsilon(c6, c12)

    out_at = []
    for at in atomtypes:
        sigma, epsilon = _conv(at[3], at[4], "atomtype " + at[0])
        out_at.append([at[0], at[1], at[2], sigma, epsilon])
    out_nb = {key: _conv(v[0], v[1], "nonbond_params %s %s" % key)
              for key, v in nonbond.items()}
    logger.info("comb-rule 1: %d atomtype(s) and %d [ nonbond_params ] "
                "pair(s) converted from c6/c12 to sigma/epsilon",
                len(out_at), len(out_nb))
    return out_at, out_nb


def _unique(base: str, used: dict) -> str:
    """``base`` を返す。 既に使われていれば ``base-<n>`` で重複を避ける。

    以前は index を無条件に付けて ``c3-hc-0`` のようにしていた。 UDF の中では
    表と参照が揃うので解決はできるが、 **下流は正規形の ``c3-hc`` を期待する**
    (「力場を取得しなおす」と、 名前がこの形に書き直される)。 型の組み合わせが
    同じポテンシャルが複数あるときだけ、 従来どおり連番で区別する。
    """
    if base not in used:
        used[base] = 0
        return base
    used[base] += 1
    return "%s-%d" % (base, used[base])


class TopAdapter:
    """Build a :class:`TopModel` from a :class:`TopRawData` and a GRO path."""

    def build(
        self,
        raw: TopRawData,
        gro_path: str,
        mdp_path: Optional[str] = None,
    ) -> TopModel:
        """
        Convert *raw* (from TopParser) + GRO frames into a TopModel.

        Parameters
        ----------
        raw       : TopRawData returned by TopParser.parse()
        gro_path  : path to the GROMACS .gro file
        mdp_path  : optional path to GROMACS .mdp file; when provided,
                    simulation parameters (ref_t, tau_t) are extracted
                    and stored in the returned TopModel.
                    Ewald R_cutoff is always computed from the Deserno &
                    Holm formula using the GRO box, not from rcoulomb.
        """
        # --- mass dictionary: type_name -> mass ---
        mass_dict = self._build_mass_dict(raw)

        # --- atom type specs ---
        # comb-rule 1 holds c6/c12 in both LJ sections; from here on
        # everything is sigma/epsilon.
        lj_atomtypes, lj_nonbond = _lj_as_sigma_epsilon(raw)
        atom_type_specs = [
            AtomTypeSpec(
                name=at[0],
                mass=at[1],
                sigma=at[3],
                epsilon=at[4],
            )
            for at in lj_atomtypes
        ]

        # --- bond / angle / torsion type specs (from inline mol params) ---
        bond_type_specs = self._build_bond_type_specs(raw.bond_types_from_mol)
        angle_type_specs = self._build_angle_type_specs(raw.angle_types_from_mol)
        torsion_type_specs = self._build_torsion_type_specs(
            raw.torsion_types_from_mol)

        # --- molecule specs (one per unique type) ---
        mol_type_names = list(raw.mol_types)
        mol_specs = self._build_mol_specs(
            raw, mass_dict, bond_type_specs, angle_type_specs,
            torsion_type_specs)

        # --- assign global_atom_id across all instances ---
        self._assign_global_ids(mol_specs, mol_type_names,
                                raw.mol_instance_list)

        # --- GRO frames ---
        frames = self._read_gro_frames(gro_path)

        # --- total atom count (sum over all molecule instances) ---
        n_atoms_total = sum(
            len(mol_specs[mol_type_names.index(m)].atoms)
            for m in raw.mol_instance_list
        )

        # --- simulation parameters from MDP (optional) ---
        mdp: Optional[MdpParams] = load_mdp(mdp_path)
        ref_t = mdp.ref_t if mdp is not None else 300.0
        tau_t = mdp.tau_t if mdp is not None else 0.1
        dt_ps = mdp.dt if mdp is not None else 0.001
        nsteps = mdp.nsteps if mdp is not None else 0
        nstxout_compressed = mdp.nstxout_compressed if mdp is not None else 0
        nstenergy = mdp.nstenergy if mdp is not None else 0
        vdw_cutoff = mdp.rvdw if mdp is not None else None
        coulombtype = (mdp.coulombtype or "").lower() if mdp is not None else ""
        epsilon_r = mdp.epsilon_r if mdp is not None else 1.0
        coulomb_cutoff = mdp.rcoulomb if mdp is not None else None
        epsilon_rf = mdp.epsilon_rf if mdp is not None else 0.0
        dispcorr = mdp.dispcorr if mdp is not None else None

        # --- Ewald R_cutoff: Deserno & Holm (JCP 1998) optimal formula ---
        # R_cutoff = sqrt(11.5) / alpha
        # alpha    = sqrt(pi) * (5.5 * N / V^2)^(1/6)
        # N = total atoms, V = box volume [nm^3] from first GRO frame
        ewald_r_cutoff = self._compute_ewald_r_cutoff(n_atoms_total, frames)

        return TopModel(
            comb_rule=raw.comb_rule,
            nonbond_params=lj_nonbond,
            vdw_cutoff=vdw_cutoff,
            nrexcl={k: v for k, v in (getattr(raw, "nrexcl", {}) or {}).items()
                    if k in set(raw.mol_instance_list)},
            coulombtype=coulombtype,
            epsilon_r=epsilon_r,
            coulomb_cutoff=coulomb_cutoff,
            epsilon_rf=epsilon_rf,
            sections=dict(getattr(raw, "sections", {}) or {}),
            dispcorr=dispcorr,
            fudge_lj=raw.fudge_lj,
            fudge_qq=raw.fudge_qq,
            atom_type_specs=atom_type_specs,
            bond_type_specs=bond_type_specs,
            angle_type_specs=angle_type_specs,
            torsion_type_specs=torsion_type_specs,
            mass_dict=mass_dict,
            mol_type_names=mol_type_names,
            mol_specs=mol_specs,
            mol_instance_list=list(raw.mol_instance_list),
            frames=frames,
            n_atoms_total=n_atoms_total,
            ref_t=ref_t,
            tau_t=tau_t,
            ewald_r_cutoff=ewald_r_cutoff,
            dt_ps=dt_ps,
            nsteps=nsteps,
            nstxout_compressed=nstxout_compressed,
            nstenergy=nstenergy,
        )

    # ------------------------------------------------------------------
    # Internal helpers
    # ------------------------------------------------------------------

    @staticmethod
    def _build_mass_dict(raw: TopRawData):
        """Build type_name → mass dict, filling gaps from atomlist."""
        mass_dict = {}
        for at in raw.atomtypes:
            mass_dict[at[0]] = at[1]
        # Fill missing entries from per-molecule atom data
        for atomlist_mol in raw.atomlist:
            for atom in atomlist_mol:
                atype = atom[1]
                if atype not in mass_dict or mass_dict[atype] == 0.0:
                    m = atom[3]
                    if m > 0.0:
                        mass_dict[atype] = m
        return mass_dict

    @staticmethod
    def _build_bond_type_specs(bond_types_from_mol: list) -> List[BondTypeSpec]:
        specs, used = [], {}
        for j, bt in enumerate(bond_types_from_mol):
            a1, a2, funct, params = bt
            # A bond with no force constant is not a bond: it is how an
            # explicit exclusion is carried. Name it so, so that it can be
            # counted in the summary and kept out of the constraint list --
            # RATTLE would otherwise fix two atoms at a length that was
            # never a bond length.
            base = get_bond_name(a1, a2)
            if params[1] == 0.0:
                base = EXCLUSION_BOND_PREFIX + base
            name = _unique(base, used)
            specs.append(BondTypeSpec(
                name=name,
                name1=a1,
                name2=a2,
                funct=funct,
                r0=params[0],
                kb=params[1],
            ))
        return specs

    @staticmethod
    def _build_angle_type_specs(angle_types_from_mol: list) -> List[AngleTypeSpec]:
        specs, used = [], {}
        for j, at in enumerate(angle_types_from_mol):
            a1, a2, a3, funct, params = at
            name = _unique(get_angle_name(a1, a2, a3), used)
            specs.append(AngleTypeSpec(
                name=name,
                name1=a1,
                name2=a2,
                name3=a3,
                funct=funct,
                theta0=params[0],
                k=params[1],
            ))
        return specs

    @staticmethod
    def _build_torsion_type_specs(torsion_types_from_mol: list) -> List[TorsionTypeSpec]:
        specs, used = [], {}
        for jj, tt in enumerate(torsion_types_from_mol):
            a1, a2, a3, a4, funct, improper, params = tt
            basename = _unique(get_torsion_name(a1, a2, a3, a4), used)
            if funct in (2, 4):
                improper = True
                basename += "-oopa"
            elif improper:
                basename += "-oopa"

            if funct in (1, 9, 4):
                # Amber: params = [phase, k, mult, phase2, k2, mult2, ...]
                # Store one triplet per TorsionTypeSpec entry.
                nmulti = len(params) // 3
                for k in range(nmulti):
                    name = basename if nmulti == 1 else basename + ":" + str(k)
                    specs.append(TorsionTypeSpec(
                        name=name,
                        name1=a1, name2=a2, name3=a3, name4=a4,
                        funct=funct,
                        improper=improper,
                        params=params[k * 3:(k + 1) * 3],  # one [phase, PK, PN] slice
                        src_index=jj,
                    ))
            else:
                specs.append(TorsionTypeSpec(
                    name=basename,
                    name1=a1, name2=a2, name3=a3, name4=a4,
                    funct=funct,
                    improper=improper,
                    params=params,
                    src_index=jj,
                ))
        return specs

    def _build_mol_specs(
        self,
        raw: TopRawData,
        mass_dict: dict,
        bond_type_specs: List[BondTypeSpec],
        angle_type_specs: List[AngleTypeSpec],
        torsion_type_specs: List[TorsionTypeSpec],
    ) -> List[MolSpec]:
        specs = []
        for i, mol_name in enumerate(raw.mol_types):
            atomlist_mol = raw.atomlist[i]
            bondlist_mol = raw.bondlist[i]
            anglelist_mol = raw.anglelist[i]
            torsionlist_mol = raw.torsionlist[i]

            # atoms
            atoms: List[MolAtomSpec] = []
            for idx, atom in enumerate(atomlist_mol):
                atom_name, atype, charge, atom_mass = atom
                mass = mass_dict.get(atype, atom_mass)
                element = mass_to_element(mass)
                atoms.append(MolAtomSpec(
                    index_1based=idx + 1,
                    atom_name=atom_name,
                    element=element,
                    type_name=atype,
                    charge=charge,
                    global_atom_id=0,  # filled in _assign_global_ids
                ))

            # bonds
            bonds: List[MolBondSpec] = []
            for bd in bondlist_mol:
                a1, a2, tidx = bd
                pot_name = bond_type_specs[tidx].name if tidx < len(bond_type_specs) else "bond-{}".format(tidx)
                bonds.append(MolBondSpec(
                    atom1=a1,
                    atom2=a2,
                    type_index=tidx,
                    potential_name=pot_name,
                ))

            # angles
            angles: List[MolAngleSpec] = []
            for ag in anglelist_mol:
                a1, a2, a3, tidx = ag
                pot_name = angle_type_specs[tidx].name if tidx < len(angle_type_specs) else "angle-{}".format(tidx)
                angles.append(MolAngleSpec(
                    atom1=a1,
                    atom2=a2,
                    atom3=a3,
                    type_index=tidx,
                    potential_name=pot_name,
                ))

            # torsions → expand multi-term Amber
            #
            # torsion_type_specs is the *expanded* list (one entry per Fourier
            # term), while td[4] indexes the *unexpanded* torsion_types_from_mol.
            # Map through src_index: using td[4] directly drifts by one position
            # per multi-term torsion already seen and silently attaches the wrong
            # parameters to every later dihedral.
            tspec_start = {}
            for pos, ts in enumerate(torsion_type_specs):
                if ts.src_index >= 0 and ts.src_index not in tspec_start:
                    tspec_start[ts.src_index] = pos

            torsions: List[MolTorsionSpec] = []
            for td in torsionlist_mol:
                if len(td) < 6:
                    # type-reference only (no inline params)
                    a1, a2, a3, a4, ptype = td
                    pot_name = "torsion-{}".format(ptype)
                    torsions.append(MolTorsionSpec(
                        atom1=a1, atom2=a2, atom3=a3, atom4=a4,
                        funct=1, improper=False, n_params=3,
                        potential_name=pot_name,
                    ))
                    continue

                a1, a2, a3, a4, tidx, tfunc, timp, nparams = td
                start = tspec_start.get(tidx)

                def _spec_name(offset):
                    """Name of the offset-th term of torsion type tidx."""
                    if start is None or start + offset >= len(torsion_type_specs):
                        return "torsion-{}".format(tidx)
                    return torsion_type_specs[start + offset].name

                if tfunc in (1, 9, 4):
                    nmulti = nparams // 3
                    for k in range(nmulti):
                        torsions.append(MolTorsionSpec(
                            atom1=a1, atom2=a2, atom3=a3, atom4=a4,
                            funct=tfunc, improper=timp, n_params=nparams,
                            potential_name=_spec_name(k),
                        ))
                else:
                    torsions.append(MolTorsionSpec(
                        atom1=a1, atom2=a2, atom3=a3, atom4=a4,
                        funct=tfunc, improper=timp, n_params=nparams,
                        potential_name=_spec_name(0),
                    ))

            specs.append(MolSpec(
                name=mol_name,
                atoms=atoms,
                bonds=bonds,
                angles=angles,
                torsions=torsions,
            ))
        return specs

    @staticmethod
    def _assign_global_ids(
        mol_specs: List[MolSpec],
        mol_type_names: List[str],
        mol_instance_list: List[str],
    ) -> None:
        """Assign sequential 0-based global_atom_id to each atom entry."""
        gid = 0
        for mol_name in mol_instance_list:
            idx = mol_type_names.index(mol_name)
            for atom in mol_specs[idx].atoms:
                atom.global_atom_id = gid
                gid += 1

    @staticmethod
    def _read_gro_frames(gro_path: str) -> List[GROFrameData]:
        """Read all frames from *gro_path* using GROParser."""
        parser = GROParser()
        frames: List[GROFrameData] = []
        for frame in parser.parse_frames(gro_path):
            coord_list = [[a.x, a.y, a.z] for a in frame.atoms]
            cell = frame.box_vals[:3]  # use only first 3 (x,y,z lengths)
            frames.append(GROFrameData(
                step=frame.step,
                time=frame.time,
                coord_list=coord_list,
                cell=cell,
                triclinic=gro_box_is_triclinic(frame.box_vals),
            ))
        return frames

    @staticmethod
    def _compute_ewald_r_cutoff(
        n_atoms: int,
        frames: List[GROFrameData],
    ) -> float:
        """
        Compute the optimal Ewald real-space cutoff [A] using the
        Deserno & Holm (J. Chem. Phys. 109, 7678, 1998) formula that
        equalises real-space and reciprocal-space errors:

        .. math::

            R_{\\text{cutoff}} = \\frac{\\sqrt{11.5}}{\\alpha}

            \\alpha = \\sqrt{\\pi}\\left(\\frac{5.5 N}{V^2}\\right)^{1/6}

        where N is the number of atoms and V [nm^3] is the box volume
        taken from the first GRO frame.

        Falls back to :data:`EWALD_R_CUTOFF_DEFAULT` when the box
        volume cannot be determined (empty frame list or zero volume).

        Returns
        -------
        float
            R_cutoff in [A] (COGNAC internal length unit).
        """
        if not frames or n_atoms <= 0:
            return EWALD_R_CUTOFF_DEFAULT

        cell = frames[0].cell   # [a, b, c] in nm
        V = cell[0] * cell[1] * cell[2]
        if V <= 0.0:
            return EWALD_R_CUTOFF_DEFAULT

        alpha = math.sqrt(math.pi) * (5.5 * n_atoms / V ** 2) ** (1.0 / 6.0)
        return (math.sqrt(11.5) / alpha) * 10.0  # nm → A
