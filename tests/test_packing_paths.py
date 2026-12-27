"""Packmol cuts a file name at the first space: its input names files relative to the build folder."""
import shutil

import pytest

from abmptools.amorphous.packing import run_packmol

WATER = ("HETATM    1  O   HOH A   1       0.000   0.000   0.000  1.00  0.00           O\n"
         "HETATM    2  H1  HOH A   1       0.957   0.000   0.000  1.00  0.00           H\n"
         "HETATM    3  H2  HOH A   1      -0.240   0.927   0.000  1.00  0.00           H\nEND\n")


@pytest.mark.skipif(shutil.which("packmol") is None, reason="packmol is not installed")
@pytest.mark.parametrize("name", ["plain", "my work"])
def test_run_packmol_in_a_folder_with_a_space(tmp_path, name):
    build = tmp_path / name / "build"
    (build / "input").mkdir(parents=True)
    pdb = build / "input" / "water.pdb"
    pdb.write_text(WATER, encoding="utf-8")
    out = run_packmol([str(pdb)], [5], 1.5, str(build / "mix.pdb"), str(build), seed=1, cluster_pdb=str(pdb))
    assert sum(ln.startswith(("ATOM", "HETATM")) for ln in open(out, encoding="utf-8")) == 18
    text = (build / "packmol.inp").read_text(encoding="utf-8")
    assert str(tmp_path) not in text and "output mix.pdb" in text
