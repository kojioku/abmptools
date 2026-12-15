# -*- coding: utf-8 -*-
"""gro2udf CLI: the first positional decides the mode.

Without ``--from-top`` the first argument is read as a UDF (the old
``gro2udf <input.udf> <input.gro>``). A .top given there used to reach
UDFManager, which stopped with only "It is not a UDF data file", while the
same files convert with ``--from-top`` and through the API. A .top is now
taken as --from-top (saying so), and anything else that is not an existing
.udf / .bdf stops before UDFManager with both usages.
"""
from __future__ import annotations

import os
import pathlib
import subprocess
import sys

import pytest

from abmptools.gro2udf import cli

ROOT = pathlib.Path(__file__).resolve().parents[1]


def test_a_gro_first_stops_with_both_usages(tmp_path, capsys):
    gro = tmp_path / "a.gro"
    gro.write_text("x\n0\n 1 1 1\n", encoding="utf-8")
    with pytest.raises(SystemExit) as e:
        cli.main(["gro2udf", str(gro), str(gro)])
    assert e.value.code == 2
    err = capsys.readouterr().err
    assert "--from-top system.top system.gro" in err and "input.udf input.gro" in err


def test_a_missing_udf_stops_before_udfmanager(tmp_path, capsys):
    with pytest.raises(SystemExit) as e:
        cli.main(["gro2udf", str(tmp_path / "none.udf"), str(tmp_path / "a.gro")])
    assert e.value.code == 2 and "not found" in capsys.readouterr().err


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
GRO = ("c\n    4\n"
       "    1POL      A    1   2.000   2.000   2.000\n"
       "    1POL      B    2   2.400   2.000   2.000\n"
       "    1POL      C    3   2.600   2.360   2.000\n"
       "    1POL      D    4   2.980   2.360   2.000\n"
       "   6.00000   6.00000   6.00000\n")


@pytest.mark.parametrize("with_flag", [False, True])
def test_the_cli_round_trip_from_a_top(tmp_path, with_flag):
    """.top + .gro -> CLI -> UDF -> udf2gro: the angles come back with their function and values."""
    pytest.importorskip("UDFManager")
    from UDFManager import UDFManager
    from abmptools.udf2gro import udf_adapter as U
    (tmp_path / "c.top").write_text(CG_TOP, encoding="utf-8")
    (tmp_path / "c.gro").write_text(GRO, encoding="utf-8")
    cmd = [sys.executable, "-m", "abmptools.gro2udf"] + (["--from-top"] if with_flag else []) + \
        ["c.top", "c.gro", "--out", "c.udf"]
    env = dict(os.environ, PYTHONPATH=str(ROOT) + os.pathsep + os.environ.get("PYTHONPATH", ""))
    r = subprocess.run(cmd, cwd=tmp_path, env=env, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-800:]
    assert ("converting it as --from-top" in r.stderr) != with_flag
    model = U.UdfAdapter(UDFManager(str(tmp_path / "c.udf"))).build()
    got = sorted((a.atom1, a.funct, round(a.theta0, 4), round(float(a.k), 4)) for a in model.mol_topologies[0].angles)
    assert got == [(1, 2, 120.0, 25.0), (2, 1, 110.0, 300.0)]
