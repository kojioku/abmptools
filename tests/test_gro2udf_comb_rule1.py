# -*- coding: utf-8 -*-
"""
gro2udf: comb-rule 1 (c6/c12) の .top を sigma/epsilon に換算して書く。

Martini 2 は ``[ defaults ]`` が comb-rule 1 で、``[ atomtypes ]`` は 0、
LJ は全部 ``[ nonbond_params ]`` に c6, c12 で置かれる。以前の gro2udf は
c6/c12 を sigma/epsilon として読むので、guard が comb-rule 1 を止めていた。

いまは ``sigma = (c12/c6)^(1/6)``, ``epsilon = c6^2 / (4 c12)`` で厳密に
換算する (c6 = c12 = 0 は「LJ なし」)。組み合わせ則 1 は c6 と c12 の
幾何平均で、これは sigma と epsilon それぞれの幾何平均と同じ。

検証は UDF に書かれた値を式と照合する (口でなく効果を見る)。
"""
import math

import pytest

from abmptools.gro2udf.guard import check_top
from abmptools.gro2udf.top_adapter import TopAdapter
from abmptools.gro2udf.top_model import (
    lj_c6c12_to_sigma_epsilon,
    lj_c6c12_writable,
)
from abmptools.gro2udf.top_parser import DEFAULT_CONSTRAINT_K, TopParser


def _c6c12(sigma, epsilon):
    return 4.0 * epsilon * sigma ** 6, 4.0 * epsilon * sigma ** 12


#: Martini 2 の書き方: comb-rule 1、[ atomtypes ] は 0、LJ は [ nonbond_params ]。
#: 数値は 5 桁に丸めて書いてある (実ファイルと同じく丸めた c6/c12 が入力)。
#: C1-Qd は明示的に 0 0 (= その組に LJ なし)。
NB = {
    ("C1", "C1"): ("1.5091E-01", "1.6267E-03"),
    ("C1", "P4"): ("8.6233E-02", "9.2953E-04"),
    ("P4", "P4"): ("2.1558E-01", "2.3238E-03"),
    ("P4", "Qd"): ("2.4145E-01", "2.6027E-03"),
    ("Qd", "Qd"): ("1.5091E-01", "1.6267E-03"),
    ("C1", "Qd"): ("0.0", "0.0"),
}

TOP = """\
[ defaults ]
1  1

[ atomtypes ]
  P4  72.0 0.000 A 0.0 0.0
  C1  72.0 0.000 A 0.0 0.0
  Qd  72.0 0.000 A 0.0 0.0

[ nonbond_params ]
""" + "".join("  {}  {}  1  {}  {}\n".format(a, b, c6, c12)
              for (a, b), (c6, c12) in NB.items()) + """
[ moleculetype ]
  CHN  1

[ atoms ]
  1 P4 1 CHN B1 1  0.0 72.0
  2 C1 1 CHN B2 2  0.0 72.0
  3 C1 1 CHN B3 3  0.0 72.0
  4 Qd 1 CHN B4 4  1.0 72.0

[ bonds ]
  1 2 1 0.47 1250
  3 4 1 0.47 1250

[ constraints ]
  2 3 1 0.27

[ angles ]
  1 2 3 2 180.0 25.0
  2 3 4 2 120.0 25.0

[ dihedrals ]
  1 2 3 4 1 0.0 10.0 1
  1 2 3 4 2 0.0 50.0

[ moleculetype ]
  W  1

[ atoms ]
  1 P4 1 W W 1 0.0 72.0

[ system ]
  test

[ molecules ]
  CHN  2
  W    3
"""


def _gro():
    atoms = [(1, "CHN", "B1", 1.0, 1.0, 1.0), (1, "CHN", "B2", 1.47, 1.0, 1.0),
             (1, "CHN", "B3", 1.74, 1.0, 1.0), (1, "CHN", "B4", 2.0, 1.4, 1.0),
             (2, "CHN", "B1", 1.0, 3.0, 3.0), (2, "CHN", "B2", 1.47, 3.0, 3.0),
             (2, "CHN", "B3", 1.74, 3.0, 3.0), (2, "CHN", "B4", 2.0, 3.4, 3.0),
             (3, "W", "W", 4.0, 4.0, 4.0), (4, "W", "W", 4.5, 1.0, 4.0),
             (5, "W", "W", 1.0, 4.5, 2.0)]
    lines = ["test", "%5d" % len(atoms)]
    for n, (res, rname, aname, x, y, z) in enumerate(atoms, start=1):
        lines.append("%5d%-5s%5s%5d%8.3f%8.3f%8.3f" % (res, rname, aname, n, x, y, z))
    lines.append("%10.5f%10.5f%10.5f" % (6.0, 6.0, 6.0))
    return "\n".join(lines) + "\n"


def _expected(pair):
    c6, c12 = (float(x) for x in NB[pair])
    if c6 == 0.0 and c12 == 0.0:
        return 0.0, 0.0
    return (c12 / c6) ** (1.0 / 6.0), c6 * c6 / (4.0 * c12)


@pytest.fixture
def files(tmp_path):
    top = tmp_path / "m.top"
    top.write_text(TOP)
    gro = tmp_path / "m.gro"
    gro.write_text(_gro())
    return top, gro


# --- 換算そのもの -------------------------------------------------------------

class TestConversion:
    @pytest.mark.parametrize("sigma,epsilon", [(0.47, 5.0), (0.43, 2.625),
                                               (0.264, 0.0657), (0.62, 0.8)])
    def test_round_trip_is_exact(self, sigma, epsilon):
        s, e = lj_c6c12_to_sigma_epsilon(*_c6c12(sigma, epsilon))
        assert s == pytest.approx(sigma, rel=1e-12)
        assert e == pytest.approx(epsilon, rel=1e-12)

    def test_the_formula(self):
        c6, c12 = 0.21558, 0.0023238
        s, e = lj_c6c12_to_sigma_epsilon(c6, c12)
        assert s == pytest.approx((c12 / c6) ** (1 / 6), rel=1e-15)
        assert e == pytest.approx(c6 * c6 / (4 * c12), rel=1e-15)
        assert s == pytest.approx(0.47, abs=5e-5)
        assert e == pytest.approx(5.0, abs=5e-4)

    def test_zero_means_no_lj(self):
        assert lj_c6c12_to_sigma_epsilon(0.0, 0.0) == (0.0, 0.0)

    @pytest.mark.parametrize("c6,c12", [(0.0, 1e-3), (1e-1, 0.0), (-1e-1, 1e-3)])
    def test_no_sigma_epsilon_form_is_refused(self, c6, c12):
        assert not lj_c6c12_writable(c6, c12)
        with pytest.raises(ValueError):
            lj_c6c12_to_sigma_epsilon(c6, c12)


# --- guard ---------------------------------------------------------------------

class TestGuard:
    def test_only_the_constraints_stop_it(self, files):
        """comb-rule 1 はもう止めない。拘束の扱いは今までどおり。"""
        raw = TopParser().parse(str(files[0]))
        fatal, _ = check_top(raw, raw.sections, raw.dihedral_functs)
        assert len(fatal) == 1, fatal
        assert "[ constraints ]" in fatal[0]
        assert "--constraints-as-bonds" in fatal[0]

    def test_with_constraints_as_bonds_nothing_is_fatal(self, files):
        raw = TopParser(constraints_as_bonds=DEFAULT_CONSTRAINT_K).parse(str(files[0]))
        fatal, warnings = check_top(raw, raw.sections, raw.dihedral_functs)
        assert fatal == []
        assert len(warnings) == 1, warnings
        assert "dihedral funct 2" in warnings[0]

    def test_the_improper_message_says_why(self, files):
        """funct 2 は「型 2 への参照として読む」ではなく、COGNAC に無いから落とす。"""
        raw = TopParser(constraints_as_bonds=DEFAULT_CONSTRAINT_K).parse(str(files[0]))
        _, warnings = check_top(raw, raw.sections, raw.dihedral_functs)
        assert "harmonic improper" in warnings[0]
        assert "reference to torsion type" not in warnings[0]


# --- 中間表現 ------------------------------------------------------------------

class TestModel:
    def test_explicit_pairs_are_sigma_epsilon(self, files):
        raw = TopParser(constraints_as_bonds=DEFAULT_CONSTRAINT_K).parse(str(files[0]))
        # 生データは c6/c12 のまま (guard はこちらで判断する)
        assert raw.nonbond_params[("P4", "P4")] == (0.21558, 0.0023238)
        model = TopAdapter().build(raw, str(files[1]))
        assert model.comb_rule == 1
        for pair in NB:
            s, e = model.nonbond_params[pair]
            es, ee = _expected(pair)
            assert s == pytest.approx(es, rel=1e-12), pair
            assert e == pytest.approx(ee, rel=1e-12), pair
        assert model.nonbond_params[("P4", "P4")] == pytest.approx((0.47, 5.0), abs=5e-4)

    def test_the_improper_is_not_written_and_the_proper_before_it_is(self, files):
        """funct 2 の行は落とす。その直前の funct 1 は取りこぼさない。

        以前は funct 2 の行が「torsion-2」という存在しないポテンシャルを指す
        torsion として書かれ、直前の funct 1 (次の行を見るまで保留される) は
        行の形が変わったところで消えていた。
        """
        raw = TopParser(constraints_as_bonds=DEFAULT_CONSTRAINT_K).parse(str(files[0]))
        model = TopAdapter().build(raw, str(files[1]))
        chn = model.mol_specs[model.mol_type_names.index("CHN")]
        assert [(t.atom1, t.atom2, t.atom3, t.atom4, t.funct) for t in chn.torsions] \
            == [(1, 2, 3, 4, 1)]
        assert all(not t.potential_name.startswith("torsion-") for t in chn.torsions)


# --- UDF で効果を見る ----------------------------------------------------------

def _pairs_in_udf(u):
    loc = "Interactions.Pair_Interaction[]"
    s1 = u.get(loc + ".Site1_Name")
    s2 = u.get(loc + ".Site2_Name")
    out = {}
    for j, (a, b) in enumerate(zip(s1, s2)):
        sig = u.get(loc + ".Lennard_Jones.sigma", [j], "[nm]")
        eps = u.get(loc + ".Lennard_Jones.epsilon", [j], "[kJ/mol]")
        out[tuple(sorted((a, b)))] = (sig, eps)
    return out


def test_the_udf_carries_the_lj_of_every_pair(files, tmp_path):
    pytest.importorskip("UDFManager")
    from UDFManager import UDFManager

    from abmptools.gro2udf.cli import _BUILTIN_TEMPLATE
    from abmptools.gro2udf.top_exporter import TopExporter

    out = tmp_path / "m.udf"
    TopExporter().export(str(files[0]), str(files[1]), _BUILTIN_TEMPLATE, str(out),
                         force_field="", constraints_as_bonds=DEFAULT_CONSTRAINT_K)
    u = UDFManager(str(out))
    got = _pairs_in_udf(u)
    # 0 0 の組 (C1-Qd) は書かない = LJ なし。それ以外の 5 組は全部ある。
    assert set(got) == {p for p in NB if p != ("C1", "Qd")}
    for pair, (sig, eps) in got.items():
        es, ee = _expected(pair)
        assert sig == pytest.approx(es, rel=1e-9), pair
        assert eps == pytest.approx(ee, rel=1e-9), pair

    # Range は自分自身の組の sigma から (atomtypes の 0 からではない)
    names = u.get("Molecular_Attributes.Interaction_Site_Type[].Name")
    rng = {n: u.get("Molecular_Attributes.Interaction_Site_Type[].Range", [i], "[nm]")
           for i, n in enumerate(names)}
    for t in ("P4", "C1", "Qd"):
        assert rng[t] == pytest.approx(1.5 * _expected((t, t))[0], rel=1e-9)

    # 拘束は同じ長さの結合、funct 2 の improper は書かれない
    a1 = u.get("Set_of_Molecules.molecule[].bond[].atom1")
    assert [len(x) for x in a1] == [3, 3, 0, 0, 0]
    tors = u.get("Set_of_Molecules.molecule[].torsion[].Potential_Name")
    assert [len(x) for x in tors] == [1, 1, 0, 0, 0]
    defined = set(u.get("Molecular_Attributes.Torsion_Potential[].Name"))
    assert set(tors[0]) <= defined


def test_the_combination_rule_is_geometric_in_c6_and_c12(tmp_path):
    """[ nonbond_params ] に無い組は c6, c12 の幾何平均 (GROMACS comb-rule 1)。"""
    pytest.importorskip("UDFManager")
    from UDFManager import UDFManager

    from abmptools.gro2udf.cli import _BUILTIN_TEMPLATE
    from abmptools.gro2udf.top_exporter import TopExporter

    ca = (2.0e-01, 2.0e-03)       # c6, c12 of type A
    cb = (9.0e-02, 1.0e-03)
    text = (TOP.replace("  P4  72.0 0.000 A 0.0 0.0",
                        "  P4  72.0 0.000 A {} {}".format(*ca))
               .replace("  C1  72.0 0.000 A 0.0 0.0",
                        "  C1  72.0 0.000 A {} {}".format(*cb)))
    # P4-C1 を明示の組から外して、組み合わせ則に任せる
    text = "\n".join(l for l in text.splitlines() if not l.startswith("  C1  P4")) + "\n"
    top = tmp_path / "g.top"
    top.write_text(text)
    gro = tmp_path / "g.gro"
    gro.write_text(_gro())
    out = tmp_path / "g.udf"
    TopExporter().export(str(top), str(gro), _BUILTIN_TEMPLATE, str(out),
                         force_field="", constraints_as_bonds=DEFAULT_CONSTRAINT_K)
    got = _pairs_in_udf(UDFManager(str(out)))
    c6 = math.sqrt(ca[0] * cb[0])
    c12 = math.sqrt(ca[1] * cb[1])
    es, ee = (c12 / c6) ** (1 / 6), c6 * c6 / (4 * c12)
    assert got[("C1", "P4")][0] == pytest.approx(es, rel=1e-9)
    assert got[("C1", "P4")][1] == pytest.approx(ee, rel=1e-9)
    # 明示の組は組み合わせ則より優先される
    assert got[("P4", "P4")][0] == pytest.approx(_expected(("P4", "P4"))[0], rel=1e-9)
