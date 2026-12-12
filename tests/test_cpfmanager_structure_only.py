"""CPF の原子とフラグメントの節だけを読む (structure_only)、Ver.4.2 は構造の部分だけ、切断の無い系。

ABINIT-MP の CAFI の 1 段目 (CPFVER=4.2) と、分子ごとのフラグメント (切断なし) の rev23.1 は、
2026-12-12 まで読めなかった (4.2 は Unknown CPF version で止まり、切断なしは結合の行を探して
次の節の距離を整数で読んでいた)。中身は自前の小さい系 (水 2 分子)。
"""
import pytest

from abmptools.cpfmanager import CPFManager, CPFVersionError

ATOMS_42 = """CPF Ver.4.2 
    6    2
    1 O   O1  WAT    1    1   -1.0000000   0.0000000   0.0000000  -0.9000000   0.0000000  -1.0000000   0.0000000   0.0000000   0.0000000
    2 H   H1  WAT    1    1   -0.0400000   0.0000000   0.0000000   0.4500000   0.0000000   0.5000000   0.0000000   0.0000000   0.0000000
    3 H   H2  WAT    1    1   -1.2400000   0.9300000   0.0000000   0.4500000   0.0000000   0.5000000   0.0000000   0.0000000   0.0000000
    4 O   O1  WAT    2    2    2.0000000   0.0000000   0.0000000  -0.9000000   0.0000000  -1.0000000   0.0000000   0.0000000   0.0000000
    5 H   H1  WAT    2    2    2.2400000   0.9300000   0.0000000   0.4500000   0.0000000   0.5000000   0.0000000   0.0000000   0.0000000
    6 H   H2  WAT    2    2    2.2400000  -0.4600000   0.8000000   0.4500000   0.0000000   0.5000000   0.0000000   0.0000000   0.0000000
      10      10
       0       0
           2           1   2.04000000000000
"""

REV23_NO_CUT = """CPF Open1.0 rev23.1 w2
         6         2
MUL-HF NPA-HF
DPM-HF-X DPM-HF-Y DPM-HF-Z
NR HF MP2
NR HF ES MP2 PR-MP2 SCS-MP2(Grimme) EX CT DQ
         1 O   O1               0          1        -1.0000000000        0.0000000000        0.0000000000             -0.9000000000       -0.9000000000
         2 H   H1               0          1        -0.0400000000        0.0000000000        0.0000000000              0.4500000000        0.4500000000
         3 H   H2               0          1        -1.2400000000        0.9300000000        0.0000000000              0.4500000000        0.4500000000
         4 O   O1               1          2         2.0000000000        0.0000000000        0.0000000000             -0.9000000000       -0.9000000000
         5 H   H1               1          2         2.2400000000        0.9300000000        0.0000000000              0.4500000000        0.4500000000
         6 H   H2               1          2         2.2400000000       -0.4600000000        0.8000000000              0.4500000000        0.4500000000
      10      10
       0       0
           2           1   2.04000000000000
"""


def _parse(tmp_path, text, name):
    p = tmp_path / name
    p.write_text(text)
    return CPFManager().parse(str(p), structure_only=True)


def test_ver42_reads_the_structure_only(tmp_path):
    """4.2 (CAFI の 1 段目など) は、原子・フラグメント・切断までは 4.201 と同じ並び。structure_only で読める。"""
    c = _parse(tmp_path, ATOMS_42, "w2_42.cpf")
    assert c.cpfver == 4.2 and len(c.atominfo) == 6
    assert list(c.atominfo["fragids"]) == [1, 1, 1, 2, 2, 2]
    assert c.atominfo["xcoords"].iloc[3] == 2.0
    assert c.fraginfo["connects"] == []


def test_ver42_full_parse_stops_with_the_reason(tmp_path):
    """IFIE・PIEDA の節は並びが違う (PIEDA の項も無い)。全部の parse は理由を言って止める (SystemExit でなく例外)。"""
    p = tmp_path / "w2_42.cpf"
    p.write_text(ATOMS_42)
    with pytest.raises(CPFVersionError, match="構造の部分"):
        CPFManager().parse(str(p))


def test_no_bond_detached_fragments_do_not_read_the_next_section_as_bonds(tmp_path):
    c = _parse(tmp_path, REV23_NO_CUT, "w2_23.cpf")
    assert list(c.atominfo["fragids"]) == [1, 1, 1, 2, 2, 2]
    assert c.fraginfo["connects"] == []
