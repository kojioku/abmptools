# -*- coding: utf-8 -*-
"""udf2gro: the COGNAC ``Cosine`` angle (coarse-grained fields, Martini) is written as
GROMACS angle function 2 (GROMOS-96 cosine), the reverse of what gro2udf writes.

U = K/2 (cos t - cos t0)^2 in both programs: the same 1/2, K in energy units, and
theta0 the supplement as for ``Theta`` (cos(180 - t) = -cos t flips both terms of
the squared difference). Before this, a Cosine angle stopped the conversion.
"""
from __future__ import annotations

import pathlib

import pytest

from abmptools.core.system_model import AngleRecord, AtomRecord, AtomType, MoleculeTopology, SystemModel
from abmptools.udf2gro import udf_adapter as U
from abmptools.udf2gro.gromacs.writers.top_writer import TopWriter


class FakeUDF:
    """Just the locations _build_angles reads, one molecule with two angles."""

    def __init__(self, pots):
        self.pots = pots                       # [(name, type, theta0_udf, K)]
        self.angles = [(0, 1, 2, "A1"), (1, 2, 3, "A2")]

    def rlocation(self, loc, idx):
        return loc

    def size(self, loc):
        return len(self.angles)

    def getArray(self, loc, idx):
        if loc.startswith("Set_of_Molecules.molecule[].angle[]."):
            a = self.angles[idx[1]]
            key = loc.rsplit(".", 1)[1]
            return {"atom1": a[0], "atom2": a[1], "atom3": a[2], "Potential_Name": a[3]}[key]
        if loc == "Molecular_Attributes.Angle_Potential[].Name":
            return self.pots[idx[0]][0]
        raise KeyError(loc)

    def get(self, loc, idx, unit=None):
        p = self.pots[idx[0]]
        if loc.endswith(".Potential_Type"):
            return p[1]
        if loc.endswith(".theta0"):
            return p[2]
        if loc.endswith("Cosine.K"):
            assert unit == "[kJ/mol]" and p[1] == "Cosine"
            return p[3]
        if loc.endswith("Theta.K"):
            assert unit == "[kJ/mol/rad^2]" and p[1] == "Theta"
            return p[3]
        raise KeyError(loc)


def test_cosine_and_theta_are_both_read_with_their_own_function():
    a = U.UdfAdapter.__new__(U.UdfAdapter)
    a._udf = FakeUDF([("A1", "Cosine", 60.0, 25.0), ("A2", "Theta", 70.0, 300.0)])
    got = a._build_angles(0, 2)
    assert [(x.funct, x.theta0, x.k) for x in got] == [(2, 120.0, 25.0), (1, 110.0, 300.0)]
    assert "Cosine" in U.SUPPORTED_ANGLE_TYPES and "Theta" in U.SUPPORTED_ANGLE_TYPES


def test_the_writer_puts_the_function_of_each_angle(tmp_path):
    mol = MoleculeTopology("M", "M", 1, atoms=[AtomRecord(i, "C1", "B%d" % i, 0.0) for i in (1, 2, 3)],
                           angles=[AngleRecord(1, 2, 3, 120.0, 25.0, funct=2), AngleRecord(1, 2, 3, 110.0, 300.0)])
    model = SystemModel(title="t", udf_path="t", comb_rule=2, flags14=1, fudgeLJ=0.5, fudgeQQ=0.8333, calcQQ=1,
                        atom_types=[AtomType("C1", 72.0, 0.47, 3.5)], mol_topologies=[mol], mol_sequence=[("M", 1)])
    out = tmp_path / "t.top"
    TopWriter().write(model, str(out))
    block = out.read_text().split("[ angles ]")[1].split("[ dihedrals ]")[0]
    rows = [ln.split() for ln in block.splitlines() if ln.strip() and not ln.lstrip().startswith(";")]
    assert [r[:4] for r in rows] == [["1", "2", "3", "2"]]        # the duplicate triple is dropped as before
    assert float(rows[0][4]) == 120.0 and float(rows[0][5]) == 25.0


CG_TOP = """\
[ defaults ]
1 2
[ atomtypes ]
  C1   72.0 0.000 A 0.0 0.0
  N4a  72.0 0.000 A 0.0 0.0
[ nonbond_params ]
  C1  C1  1 0.47 3.50
  C1  N4a 1 0.47 2.50
  N4a N4a 1 0.47 3.00
[ moleculetype ]
  POL  1
[ atoms ]
  1 N4a 1 POL A 1 0.0 72.0
  2 C1  1 POL B 2 0.0 72.0
  3 C1  1 POL C 3 0.0 72.0
  4 N4a 1 POL D 4 0.0 72.0
[ bonds ]
  1 2 1 0.40 7000
  2 3 1 0.42 1350
  3 4 1 0.38 5000
[ angles ]
  1 2 3 2 120.0 25.0
  2 3 4 1 110.0 300.0
[ system ]
x
[ molecules ]
POL 1
"""


def test_a_gro2udf_cg_topology_comes_back_with_the_same_angles(tmp_path):
    """gro2udf -> UDF -> udf2gro keeps the function, theta0 and k of each angle."""
    pytest.importorskip("UDFManager")
    from UDFManager import UDFManager
    from abmptools.gro2udf.top_exporter import TopExporter
    top, gro, udf = tmp_path / "c.top", tmp_path / "c.gro", tmp_path / "c.udf"
    top.write_text(CG_TOP, encoding="utf-8")
    gro.write_text("c\n    4\n"
                   "    1POL      A    1   2.000   2.000   2.000\n"
                   "    1POL      B    2   2.400   2.000   2.000\n"
                   "    1POL      C    3   2.600   2.360   2.000\n"
                   "    1POL      D    4   2.980   2.360   2.000\n"
                   "   6.00000   6.00000   6.00000\n", encoding="utf-8")
    tpl = pathlib.Path(__file__).resolve().parents[1] / "abmptools" / "gro2udf" / "default_template.udf"
    TopExporter().export(str(top), str(gro), str(tpl), str(udf))
    model = U.UdfAdapter(UDFManager(str(udf))).build()
    got = sorted((a.atom1, a.atom2, a.atom3, a.funct, round(a.theta0, 4), round(float(a.k), 4))
                 for a in model.mol_topologies[0].angles)
    assert got == [(1, 2, 3, 2, 120.0, 25.0), (2, 3, 4, 1, 110.0, 300.0)]


def test_a_restricted_bending_table_comes_back_as_function_10(tmp_path):
    """gro2udf writes funct 10 as a table; udf2gro gives back its k, and stops on any other table."""
    from abmptools.gro2udf.angle_table import write_angle_table
    path = write_angle_table(tmp_path / "a.udf", "A", 35.0, 130.0)
    assert U.restricted_bending_from_table(path, 130.0) == pytest.approx(35.0, rel=1e-6)
    with pytest.raises(ValueError, match="not restricted bending"):
        U.restricted_bending_from_table(path, 120.0)
    assert "Table_Angle" in U.SUPPORTED_ANGLE_TYPES


def test_gro2udf_restricted_bending_round_trip(tmp_path):
    pytest.importorskip("UDFManager")
    from UDFManager import UDFManager
    from abmptools.gro2udf.top_exporter import TopExporter
    top, gro, udf = tmp_path / "c.top", tmp_path / "c.gro", tmp_path / "c.udf"
    top.write_text(CG_TOP.replace("  2 3 4 1 110.0 300.0", "  2 3 4 10 130.0 35.0"), encoding="utf-8")
    gro.write_text("c\n    4\n"
                   "    1POL      A    1   2.000   2.000   2.000\n"
                   "    1POL      B    2   2.400   2.000   2.000\n"
                   "    1POL      C    3   2.600   2.360   2.000\n"
                   "    1POL      D    4   2.980   2.360   2.000\n"
                   "   6.00000   6.00000   6.00000\n", encoding="utf-8")
    tpl = pathlib.Path(__file__).resolve().parents[1] / "abmptools" / "gro2udf" / "default_template.udf"
    TopExporter().export(str(top), str(gro), str(tpl), str(udf))
    model = U.UdfAdapter(UDFManager(str(udf))).build()
    got = sorted((a.atom1, a.funct, round(a.theta0, 4), round(float(a.k), 4)) for a in model.mol_topologies[0].angles)
    assert got == [(1, 2, 120.0, 25.0), (2, 10, 130.0, 35.0)]
