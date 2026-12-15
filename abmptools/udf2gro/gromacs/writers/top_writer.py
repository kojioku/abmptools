# -*- coding: utf-8 -*-
"""
top_writer.py
-------------
Writes the GROMACS .top topology file from a SystemModel.

All Gromacs-specific string formatting (column widths, section headers)
is contained here.
"""
from __future__ import annotations
import os
from dataclasses import replace
from ....core.system_model import SystemModel, MoleculeTopology, DihedralRecord
from ._validator import raise_if_cognac_only


# ---------------------------------------------------------------------------
# Low-level formatting helpers  (ported from original udf2gro.py)
# ---------------------------------------------------------------------------

def _strl(total: str, data: str, n: int) -> str:
    """Append left-justified data padded/truncated to n chars, then a space."""
    return total + data.ljust(n)[:n] + " "


def _strr(total: str, data: str, n: int) -> str:
    """Append right-justified data padded/truncated to n chars, then a space."""
    return total + data.rjust(n)[:n] + " "


def _f2s(value: float, ndigit: int) -> str:
    """Fixed-precision float string (same as float2str in original)."""
    return "{:.15f}".format(value)[:ndigit]


def _dedup_angles(angles):
    """Remove self-angles (ai == ak) and duplicate angle tuples.

    Two angles are equivalent if they share atom2 (vertex) and the
    end-atom pair {atom1, atom3} matches. We canonicalize by sorting
    (atom1, atom3) and key on (atom2, sorted-pair). Self-angles where
    atom1 == atom3 are silently dropped -- they are never physically
    meaningful.

    Some COGNAC UDFs (notably for molecules with sp2/double-bond
    centers like the C=O in acetone) contain such invalid entries due
    to an upstream gen_udf quirk; passing them to gmx grompp triggers
    "Duplicate atom index in angles". This helper guarantees the
    written topology is grompp-clean regardless of UDF input.
    """
    seen = set()
    out = []
    for ang in angles:
        a1, a2, a3 = ang.atom1, ang.atom2, ang.atom3
        if a1 == a3:
            continue
        key = (a2, tuple(sorted((a1, a3))))
        if key in seen:
            continue
        seen.add(key)
        out.append(ang)
    return out


#: GROMACS dihedral functions whose entries may legitimately repeat on the
#: same quadruple.  9 is "proper dihedral (multiple)" and 4 is the periodic
#: improper; both are summed term by term.  Function 1 has the same functional
#: form as 9 but GROMACS accepts only one entry per quadruple.
_MULTI_TERM_FUNCTS = frozenset({"4", "9"})


def _dedup_dihedrals(dihedrals):
    """Drop self-dihedrals and genuinely duplicated entries.

    A dihedral i-j-k-l is invariant under reversal (l-k-j-i defines the
    same torsion), so entries are keyed on the canonical form
    ``min((i,j,k,l), (l,k,j,i))``.  Any tuple with a repeated atom is a
    structural impossibility and is dropped, the same rationale as
    :func:`_dedup_angles`: some COGNAC UDFs carry such entries and
    ``gmx grompp`` rejects them.

    Two entries are duplicates only when the function type and the
    parameters match as well.  **A quadruple carrying several entries
    that differ in their parameters is an AMBER/GAFF multi-term torsion,
    not a duplicate** -- one Fourier term per entry, summed by GROMACS.
    Keying on the atoms alone silently deleted every term after the
    first, flattening a multi-term torsion into whichever term happened
    to come first (measured on aripiprazole: 39 of 268 terms lost).

    Entries that survive with function 1 but share a quadruple are
    promoted to function 9.  The two have the same functional form, but
    GROMACS accepts only one function-1 entry per quadruple, so the
    promotion is what lets the remaining terms all be written.
    """
    seen = set()
    kept = []
    for dih in dihedrals:
        atoms = (dih.atom1, dih.atom2, dih.atom3, dih.atom4)
        if len(set(atoms)) < 4:
            continue
        canonical = min(atoms, atoms[::-1])
        key = (canonical, dih.funct, tuple(dih.params))
        if key in seen:
            continue
        seen.add(key)
        kept.append((canonical, dih))

    # A quadruple left with more than one proper term needs function 9.
    n_proper = {}
    for canonical, dih in kept:
        if dih.funct not in _MULTI_TERM_FUNCTS:
            n_proper[canonical] = n_proper.get(canonical, 0) + 1

    out = []
    for canonical, dih in kept:
        if dih.funct == "1" and n_proper.get(canonical, 0) > 1:
            dih = replace(dih, funct="9")
        out.append(dih)
    return out


# ---------------------------------------------------------------------------
# TopWriter
# ---------------------------------------------------------------------------

#: Standard atomic weights, for recovering the element from a mass.
#: The topology has no element column of its own -- the UDF carries force
#: field type names ("c3", "os", "hc"), which say nothing about the element
#: to anyone outside that force field -- so the mass is the only thing left
#: to go on. GROMACS itself does not need the atomic number, but importers
#: do: without it a reader has no way to tell carbon from a coarse-grained
#: bead, and the importer on the other side takes an all-atom system for a
#: CG one (2026-09-15, reported from the field).
_MASS_TO_Z = {
    1.008: 1, 4.003: 2, 6.941: 3, 9.012: 4, 10.811: 5, 12.011: 6,
    14.007: 7, 15.999: 8, 18.998: 9, 20.180: 10, 22.990: 11, 24.305: 12,
    26.982: 13, 28.086: 14, 30.974: 15, 32.065: 16, 35.453: 17, 39.948: 18,
    39.098: 19, 40.078: 20, 55.845: 26, 63.546: 29, 65.38: 30, 79.904: 35,
    126.904: 53,
}


def _atomic_number(mass: float) -> int:
    """Nearest element for *mass* [amu]; 0 when nothing is close enough.

    0 is what GROMACS writes for "unknown", so an unrecognised mass stays
    honest rather than guessing. The tolerance is loose enough for the
    rounded masses force fields ship (16.0 for oxygen, 12.01 for carbon)
    and tight enough not to confuse neighbouring elements.
    """
    best, best_d = 0, 1e9
    for m, z in _MASS_TO_Z.items():
        d = abs(mass - m)
        if d < best_d:
            best, best_d = z, d
    return best if best_d <= 0.4 else 0


class TopWriter:
    """Generates the content of a .top file and writes it."""

    def write(self, model: SystemModel, filepath: str, split_itp: bool = False) -> None:
        """SystemModelから .top トポロジファイルを書き出す。

        Args:
            model: 中間表現のシステムモデル。
            filepath: 出力先ファイルパス。
            split_itp: True なら分子種ごとに ``<moleculetype>.itp`` を .top と
                同じディレクトリに書き、 .top からは ``#include`` する。

        Raises:
            ValueError: ``model.ensemble_family == 'cognac_only'`` のとき。
        """
        raise_if_cognac_only(model, kind="top")
        with open(filepath, "w", encoding="utf-8") as f:
            f.write(self._build_header(model))
            for topo in model.mol_topologies:
                if split_itp:
                    name = topo.gro_name + ".itp"
                    itp = os.path.join(os.path.dirname(os.path.abspath(filepath)), name)
                    with open(itp, "w", encoding="utf-8") as g:
                        self._write_moleculetype(g, model, topo)
                    f.write('#include "%s"\n\n' % name)
                else:
                    self._write_moleculetype(f, model, topo)
            f.write(self._build_system_molecules(model))

    # ------------------------------------------------------------------

    # Header: defaults + atomtypes
    # ------------------------------------------------------------------

    def _build_header(self, model: SystemModel) -> str:
        s = "; Generated by using ABMPTools\n; input: " + model.udf_path + "\n\n"

        # [ defaults ]
        s += "[ defaults ]\n"
        s = _strl(s, ";nbfunc",    10)
        s = _strl(s, "comb-rule",  10)
        s = _strl(s, "gen-pairs",  10)
        s = _strl(s, "fudgeLJ",    10)
        s = _strl(s, "fudgeQQ",    10)
        s += "\n"

        s = _strl(s, str(1),                  10)
        s = _strl(s, str(model.comb_rule),    10)
        s = _strl(s, "yes",                   10)
        if model.flags14 == 0:
            s = _strl(s, str(0.0), 10)
            s = _strl(s, str(0.0), 10)
        else:
            s = _strl(s, str(model.fudgeLJ), 10)
            s = _strl(s, str(model.fudgeQQ), 10)
        s += "\n\n"

        # [ atomtypes ]
        s += "[ atomtypes ]\n"
        s += ";"
        s = _strr(s, "atom type",         11)
        s = _strr(s, "at.num",             7)
        s = _strr(s, "mass",              12)
        s = _strr(s, "q",                 12)
        s = _strr(s, "particle_type",     13)
        s = _strr(s, "sigma[nm]",         12)
        s = _strr(s, "epsion[kJ mol^-1]", 17)
        s += "\n"

        for at in model.atom_types:
            s = _strr(s, at.name,         12)
            s = _strr(s, str(_atomic_number(at.mass)), 7)
            s = _strr(s, str(at.mass),    12)
            s = _strr(s, "0.0",           12)
            s = _strr(s, "A",             12)
            if at.sigma != 0.0 or at.epsilon != 0.0:
                s = _strr(s, _f2s(at.sigma,   12), 12)
                s = _strr(s, _f2s(at.epsilon, 12), 12)
            else:
                s = _strr(s, "0.0", 12)
                s = _strr(s, "0.0", 12)
            s += "\n"
        s += "\n"

        # [ nonbond_params ]: only the pairs the combination rule does not
        # reproduce (the adapter compares every pair of the UDF with it).
        if model.nonbond_params:
            s += "[ nonbond_params ]\n"
            s += "; i        j        func  sigma[nm]     epsilon[kJ mol^-1]\n"
            for t1, t2, sig, eps in model.nonbond_params:
                s += "%-8s %-8s 1  %s  %s\n" % (t1, t2, _f2s(sig, 12), _f2s(eps, 12))
            s += "\n"
        # [ pairtypes ]: 1-4 pairs whose scale is not fudgeLJ (epsilon is
        # already scaled; gen-pairs fills in every other pair).
        if model.pair_types:
            s += "[ pairtypes ]\n"
            s += "; i        j        func  sigma[nm]     epsilon[kJ mol^-1]\n"
            for t1, t2, sig, eps in model.pair_types:
                s += "%-8s %-8s 1  %s  %s\n" % (t1, t2, _f2s(sig, 12), _f2s(eps, 12))
            s += "\n"
        # [ bondtypes ] etc. are disabled (flg_bondpots = False)

        s += "; And here is the topology.\n"
        return s

    # ------------------------------------------------------------------
    # Per-molecule sections
    # ------------------------------------------------------------------

    def _write_moleculetype(
        self, f, model: SystemModel, topo: MoleculeTopology
    ) -> None:

        # [ moleculetype ]
        s = "[ moleculetype ]\n"
        s += ";"
        s = _strl(s, "Name",   11)
        s = _strl(s, "nrexcl", 6)
        s += "\n"
        s = _strl(s, topo.gro_name, 12)
        s = _strl(s, str(topo.nrexcl), 5)
        s += "\n\n"

        # [ atoms ]
        s += "[ atoms ]\n"
        s += ";"
        s = _strr(s, "nr",     11)
        s = _strr(s, "type",   12)
        s = _strr(s, "resnr",  12)
        s = _strr(s, "residu", 12)
        s = _strr(s, "atom",   12)
        s = _strr(s, "cgnr",   12)
        s = _strr(s, "charge", 12)
        s = _strr(s, "mass",   12)
        s += "\n"
        f.write(s)

        # The mass column is optional in GROMACS -- left out, it is looked
        # up in [ atomtypes ]. The importer on the other side does not do
        # that lookup: it decides the element from this column alone, and
        # falls back to the force field type name ("hc1") when the column is
        # absent, which leaves an all-atom system looking coarse-grained.
        # Writing it costs nothing and is the only thing that importer reads
        # -- checked against two of its releases, which both key on
        # len(stmp) > 7 while the at.num column in [ atomtypes ] is commented
        # out in their parser.
        mass_of = {a.name: a.mass for a in model.atom_types}
        for atom in topo.atoms:
            s = ""
            s = _strr(s, str(atom.index),     11)
            s = _strr(s, atom.type_name,      12)
            s = _strr(s, str(atom.resnr if atom.resnr is not None else 1), 12)
            s = _strr(s, atom.resname or topo.gro_name, 12)
            s = _strr(s, atom.gro_name,       12)
            s = _strr(s, str(atom.index),     12)
            s = _strr(s, _f2s(atom.charge, 12), 12)
            s = _strr(s, str(mass_of.get(atom.type_name, 0.0)), 12)
            s += "\n"
            f.write(s)

        f.write("\n\n")

        # [ bonds ]
        s = "[ bonds ]\n"
        s += ";"
        s = _strr(s, "ai",                  11)
        s = _strr(s, "aj",                  12)
        s = _strr(s, "funct ",              12)
        s = _strr(s, "b0[nm]",             12)
        s = _strr(s, "kb[kJ mol^-1 nm^-2]", 19)
        s += "\n"
        f.write(s)

        for bond in topo.bonds:
            s = ""
            s = _strr(s, str(bond.atom1), 12)
            s = _strr(s, str(bond.atom2), 12)
            s = _strr(s, bond.funct,      12)
            s = _strr(s, _f2s(bond.r0, 12), 12)
            s = _strr(s, _f2s(bond.kb, 12), 12)
            s += "\n"
            f.write(s)

        f.write("\n\n")

        # [ pairs ]
        s = "[ pairs ]\n"
        s += ";"
        s = _strr(s, "ai",               11)
        s = _strr(s, "aj",               12)
        s = _strr(s, "funct ",           12)
        s = _strr(s, "sigma[nm]",        12)
        s = _strr(s, "epsion[kJ mol^-1]", 17)
        s += "\n"
        f.write(s)

        for pair in topo.pairs:
            s = ""
            s = _strr(s, str(pair.atom1), 12)
            s = _strr(s, str(pair.atom2), 12)
            s = _strr(s, "1",             12)
            s += "\n"
            f.write(s)

        f.write("\n\n")

        # [ angles ]
        s = "[ angles ]\n"
        s += ";"
        s = _strr(s, "ai",                       11)
        s = _strr(s, "aj",                       12)
        s = _strr(s, "ak",                       12)
        s = _strr(s, "funct ",                   12)
        s = _strr(s, "th0[deg]",                12)
        s = _strr(s, "cth[kJ mol^-1 rad^-2]",   21)
        s += "\n"
        f.write(s)

        for ang in _dedup_angles(topo.angles):
            s = ""
            s = _strr(s, str(ang.atom1),         11)
            s = _strr(s, str(ang.atom2),         11)
            s = _strr(s, str(ang.atom3),         11)
            s = _strr(s, str(getattr(ang, "funct", 1)), 11)
            s = _strr(s, _f2s(ang.theta0, 12),  12)
            s = _strr(s, _f2s(ang.k, 12),       12)
            s += "\n"
            f.write(s)

        f.write("\n\n")

        # [ dihedrals ]
        s = "[ dihedrals ]\n"
        s += ";"
        s = _strr(s, "ai",  11)
        s = _strr(s, "aj",  12)
        s = _strr(s, "ak",  12)
        s = _strr(s, "al",  12)

        # determine header style (Amber vs Cosine_Polynomial)
        use_amber_header = any(
            d.funct in ("1", "9") and len(d.params) == 3
            for d in topo.dihedrals
            if d.funct not in ("3",)
        )
        # Actually match original: if any Amber type present -> phi/k/mult header
        # We check by looking at whether there is any funct-1/9 with 3 params
        # (which is how Amber dihedrals are stored)
        has_amber = any(d.funct in ("1", "9") for d in topo.dihedrals)
        has_rb    = any(d.funct == "3"         for d in topo.dihedrals)

        # Original code: if "Amber" in tors_pot_type_list -> use phi_s header
        # We stored this implicitly: funct=1 with 3 params could be Amber or RB-derived
        # We need to use the same header the original chose.
        # Original logic: check tors_pot_type_list (all torsion potential types in UDF)
        # We'll use the presence of funct "3" (Ryckaert-Bell) to decide:
        # if no "3" funct -> Amber header
        if not has_rb:
            # Amber header
            s = _strr(s, "phi_s[deg]", 12)
            s = _strr(s, "k[kJ mol^-1]", 12)
            s = _strr(s, "mult", 12)
        else:
            s = _strr(s, "C0", 12)
            s = _strr(s, "C1", 12)
            s = _strr(s, "C2", 12)
            s = _strr(s, "C3", 12)
            s = _strr(s, "C4", 12)
            s = _strr(s, "C5", 12)
        s += "\n"
        f.write(s)

        for dih in _dedup_dihedrals(topo.dihedrals):
            s = ""
            s = _strr(s, str(dih.atom1), 12)
            s = _strr(s, str(dih.atom2), 12)
            s = _strr(s, str(dih.atom3), 12)
            s = _strr(s, str(dih.atom4), 12)
            s = _strr(s, dih.funct,      12)

            if dih.funct in ("1", "4", "9"):
                # params = [phi_s, k, mult]
                s = _strr(s, _f2s(dih.params[0], 12), 12)
                s = _strr(s, _f2s(dih.params[1], 12), 12)
                s = _strr(s, str(int(dih.params[2])), 12)
            elif dih.funct == "3":
                # params = [C0, C1, C2, C3, C4, C5]
                for c in dih.params:
                    s = _strr(s, _f2s(c, 12), 12)
            s += "\n"
            f.write(s)

        f.write("\n\n")

        # [ settles ] + [ exclusions ]: rigid 3-site water, oxygen first.
        if topo.settles is not None:
            doh, dhh = topo.settles
            f.write("[ settles ]\n; OW  funct  doh[nm]  dhh[nm]\n")
            f.write("1  1  %s  %s\n\n" % (_f2s(doh, 12), _f2s(dhh, 12)))
            f.write("[ exclusions ]\n1  2  3\n2  1  3\n3  1  2\n\n")

    # ------------------------------------------------------------------
    # [ system ] and [ molecules ]
    # ------------------------------------------------------------------

    def _build_system_molecules(self, model: SystemModel) -> str:
        s = "\n\n"
        s += "[ system ]\n"
        s += ";"
        s = _strl(s, "Name", 11)
        s += "\n"
        s = _strl(s, model.title, len(model.title))
        s += "\n\n"

        s += "[ molecules ]\n"
        for gro_name, count in model.mol_sequence:
            s = _strr(s, gro_name, 11)
            s += str(count)
            s += "\n"
        s += "\n\n"
        return s
