# -*- coding: utf-8 -*-
"""A blank line inside a section does not end it.

martinize2 separates the groups of ``[ bonds ]`` (backbone, elastic network,
side chains) with blank lines. Everything after the first one used to be
dropped without a word, so a protein lost its elastic network and side chains.
"""
from abmptools.gro2udf.top_parser import TopParser

TOP = """\
[ defaults ]
1  2  no  1.0  1.0

[ atomtypes ]
  RA   72.0 0.000 A 0.47 2.0

[ moleculetype ]
; name nrexcl

  PROT  1

[ atoms ]
  1 RA 1 ALA BB  1 0.0 72.0
  2 RA 1 ALA SC1 2 0.0 72.0

  3 RA 2 ALA BB  3 0.0 72.0
  4 RA 2 ALA SC1 4 0.0 72.0
  5 RA 3 ALA BB  5 0.0 72.0

[ bonds ]
; Backbone bonds
  1 3 1 0.35 4000
  3 5 1 0.35 4000

; Rubber band
  1 5 1 0.70 700

#ifdef FLEXIBLE
; Side chain bonds
  1 2 1 0.31 1000000
#endif

[ constraints ]

#ifndef FLEXIBLE
  1 2 1 0.31
#endif

  3 4 1 0.31

[ angles ]
  1 3 5 2 127 20

  2 1 3 2 100 25

[ dihedrals ]
  2 1 3 5 1 180 10 1

  1 3 5 4 1 0 5 2
%s
[ moleculetype ]
  W 1

[ atoms ]
  1 RA 1 W W 1 0.0 72.0

[ system ]
x

[ molecules ]

PROT 2

W 3
%s"""


def parse(tmp_path, before="", after="", **kw):
    top = tmp_path / "t.top"
    top.write_text(TOP % (before, after), encoding="utf-8")
    return TopParser(**kw).parse(str(top))


def pairs(raw):
    return sorted(tuple(sorted(b[:2])) for b in raw.bondlist[0])


def test_rows_after_a_blank_line_are_read(tmp_path):
    raw = parse(tmp_path)
    assert [len(a) for a in raw.atomlist] == [5, 1]
    assert pairs(raw) == [(1, 2), (1, 3), (1, 5), (3, 5)]
    assert len(raw.anglelist[0]) == 2
    assert [t[:4] for t in raw.torsionlist[0]] == [[2, 1, 3, 5], [1, 3, 5, 4]]
    assert raw.mol_instance_list == ["PROT"] * 2 + ["W"] * 3


def test_a_pair_that_is_bond_and_constraint_becomes_one_bond(tmp_path):
    raw = parse(tmp_path, constraints_as_bonds=50000.0)
    assert pairs(raw) == [(1, 2), (1, 3), (1, 5), (3, 4), (3, 5)]
    assert raw.n_constraints_as_bonds == 1
    # connectivity still knows every constraint
    assert raw.constraint_pairs["PROT"] == [(1, 2), (3, 4)]


def test_the_last_dihedral_survives_any_following_section(tmp_path):
    raw = parse(tmp_path, before="[ exclusions ]\n1 4\n")
    assert [t[:4] for t in raw.torsionlist[0]] == [[2, 1, 3, 5], [1, 3, 5, 4]]


def test_a_section_after_molecules_ends_it(tmp_path):
    raw = parse(tmp_path, after="[ intermolecular_interactions ]\n1 2 6 0.5 100\n")
    assert raw.mol_instance_list == ["PROT"] * 2 + ["W"] * 3
