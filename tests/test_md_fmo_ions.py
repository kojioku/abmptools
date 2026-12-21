# -*- coding: utf-8 -*-
"""`2_optmask-frame.sh --ions` と、イオンを残した系の最小化の mdp (判断 213)。

- near (既定): 溶質から --strip 以内のイオンだけを残す。イオンを autoimage の
  mobile に入れないと周期像の選び直しから外れるので、無ければ足す
- image: 全部のイオンを autoimage の fixed として溶質に最も近い像へ寄せて残す
- none: 全部除く
- prmtop にイオンがあり --mdp を渡していなければ、PME の mdp を使う

ここでは gmx も cpptraj も使わず、`--status` が出す解決後の設定で確かめる。
`check_contact.py` がイオンを水和殻の判定に入れないことも確かめる。
"""
from __future__ import annotations

import os
import shutil
import subprocess
import sys

import pytest

HERE = os.path.join(os.path.dirname(__file__), os.pardir,
                    "tips", "md", "gmx", "md-fmo")
SCRIPT = os.path.join(HERE, "2_optmask-frame.sh")
CHECKER = os.path.join(HERE, "check_contact.py")

pytestmark = pytest.mark.skipif(
    shutil.which("bash") is None, reason="bash が無い")


def _prmtop(path, labels):
    """POINTERS (NRES は 12 番目) と RESIDUE_LABEL だけの prmtop。"""
    ptr = [0] * 31
    ptr[11] = len(labels)
    lines = ["%VERSION  toy", "%FLAG POINTERS", "%FORMAT(10I8)"]
    for i in range(0, len(ptr), 10):
        lines.append("".join("%8d" % v for v in ptr[i:i + 10]))
    lines += ["%FLAG RESIDUE_LABEL", "%FORMAT(20a4)"]
    for i in range(0, len(labels), 20):
        lines.append("".join("%-4s" % v for v in labels[i:i + 20]))
    lines.append("%FLAG RESIDUE_POINTER")
    path.write_text("\n".join(lines) + "\n")


SOLUTE = ["ALA"] * 323 + ["HYZ"]


def _status(tmp_path, labels, *opts):
    if labels is not None:
        _prmtop(tmp_path / "system.prmtop", labels)
    p = subprocess.run(
        ["bash", SCRIPT, "-n", "index.ndx", "-p", "system.top",
         "-f", "traj.xtc", "--status", *opts],
        cwd=str(tmp_path), capture_output=True, text=True)
    return p


def _setting(out, key):
    for line in out.splitlines():
        if line.strip().startswith(key + " "):
            return line.split(":", 1)[1].strip()
    raise AssertionError(f"{key} の行が無い:\n{out}")


def test_near_is_the_default_and_adds_the_ions_to_mobile(tmp_path):
    p = _status(tmp_path, SOLUTE + ["NA"] * 7 + ["WAT"] * 5)
    assert p.returncode == 0, p.stderr
    assert _setting(p.stdout, "mobile") == ":WAT,NA"
    assert _setting(p.stdout, "ions").startswith("near  (prmtop のイオン: NA:7")
    assert "[auto] mobile に NA を足した" in p.stdout
    assert _setting(p.stdout, "mdp").endswith("min_aftermd_pme.mdp")


def test_near_keeps_a_mobile_that_already_has_the_ions(tmp_path):
    p = _status(tmp_path, SOLUTE + ["NA", "CL"] + ["WAT"] * 5,
                "--mobile", ":WAT,NA,CL")
    assert _setting(p.stdout, "mobile") == ":WAT,NA,CL"
    assert "[auto]" not in p.stdout


def test_image_moves_the_ions_to_fixed(tmp_path):
    p = _status(tmp_path, SOLUTE + ["NA", "CL"] + ["WAT"] * 5,
                "--ions", "image", "--mobile", ":WAT,NA")
    assert p.returncode == 0, p.stderr
    assert _setting(p.stdout, "mobile") == ":WAT"
    assert "autoimage の fixed: :324|:NA,CL" in p.stdout
    assert "[auto] mobile から NA を外した" in p.stdout


def test_none_leaves_mobile_alone(tmp_path):
    p = _status(tmp_path, SOLUTE + ["NA"] + ["WAT"] * 5, "--ions", "none")
    assert _setting(p.stdout, "mobile") == ":WAT"
    assert _setting(p.stdout, "ions").startswith("none")
    # 最小化はイオンを残した系なので PME
    assert _setting(p.stdout, "mdp").endswith("min_aftermd_pme.mdp")


def test_without_ions_nothing_changes(tmp_path):
    p = _status(tmp_path, SOLUTE + ["WAT"] * 5)
    assert _setting(p.stdout, "mobile") == ":WAT"
    assert "prmtop のイオン: なし" in p.stdout
    assert _setting(p.stdout, "mdp") == "min_aftermd.mdp"


def test_a_given_mdp_is_kept_with_ions(tmp_path):
    p = _status(tmp_path, SOLUTE + ["NA"] + ["WAT"] * 5, "--mdp", "my.mdp")
    assert _setting(p.stdout, "mdp") == "my.mdp"


def test_ion_names_are_matched_whole(tmp_path):
    # NAG (糖) は NA ではない
    p = _status(tmp_path, SOLUTE + ["NAG"] + ["WAT"] * 5)
    assert "prmtop のイオン: なし" in p.stdout


def test_status_without_a_prmtop_still_works(tmp_path):
    p = _status(tmp_path, None)
    assert p.returncode == 0, p.stderr
    assert "prmtop のイオン: なし" in p.stdout


def test_bad_ions_value(tmp_path):
    p = _status(tmp_path, SOLUTE, "--ions", "all")
    assert p.returncode != 0
    assert "--ions は near / image / none" in p.stderr


def test_pme_mdp_is_shipped_next_to_the_script():
    with open(os.path.join(HERE, "min_aftermd_pme.mdp")) as fh:
        mdp = fh.read()
    assert "coulombtype  = PME" in mdp
    assert "-DPOSRES_FC=1255" in mdp          # min_aftermd.mdp と同じ拘束


# ---- check_contact.py ---------------------------------------------------

def _atom(serial, name, res, resseq, x, y, z):
    return ("ATOM  %5d %-4s %-3s  %4d    %8.3f%8.3f%8.3f  1.00  0.00\n"
            % (serial, name, res, resseq, x, y, z))


def _droplet(path, far_ion):
    lines, n = [], 0
    # 溶質: 3x3x3 の格子、水: その外側の殻
    for i in range(3):
        for j in range(3):
            for k in range(3):
                n += 1
                lines.append(_atom(n, "C", "ALA", 1, i * 1.5, j * 1.5, k * 1.5))
    r = 2
    for i in range(-1, 4):
        for j in range(-1, 4):
            for k in range(-1, 4):
                if 0 <= i <= 2 and 0 <= j <= 2 and 0 <= k <= 2:
                    continue
                n += 1
                lines.append(_atom(n, "O", "WAT", r, i * 1.5, j * 1.5, k * 1.5))
                r += 1
    n += 1
    lines.append(_atom(n, "NA", "NA", r, far_ion, 0.0, 0.0))
    path.write_text("".join(lines) + "END\n")


def test_check_contact_leaves_far_ions_out_of_the_hydration_gap(tmp_path):
    pdb = tmp_path / "x_fmo_mask.pdb"
    _droplet(pdb, far_ion=30.0)
    p = subprocess.run([sys.executable, CHECKER, str(pdb)],
                       capture_output=True, text=True)
    assert p.returncode == 0, p.stdout + p.stderr
    assert "ions=  1 ion_far= 27.0" in p.stdout   # 溶質の端 (x=3) から 27 A
    assert "1/1 OK" in p.stdout


def test_check_contact_counts_ions_at_the_droplet_edge(tmp_path):
    # 溶質の端 (x=3) から 4 A の Na+: 4 + 3.2 > 6 で端、2 A なら殻は液滴の中
    for x, edge in ((7.0, 1), (5.0, 0)):
        pdb = tmp_path / "x_fmo_mask.pdb"
        _droplet(pdb, far_ion=x)
        p = subprocess.run([sys.executable, CHECKER, "--strip", "6.0", str(pdb)],
                           capture_output=True, text=True)
        assert "ion_edge= %d" % edge in p.stdout, p.stdout
    p = subprocess.run([sys.executable, CHECKER, str(pdb)],
                       capture_output=True, text=True)
    assert "ion_edge" not in p.stdout          # --strip が無ければ出さない


def test_check_contact_writes_the_ions_tsv(tmp_path):
    a, b = tmp_path / "a_fmo_mask.pdb", tmp_path / "b_fmo_mask.pdb"
    _droplet(a, far_ion=7.0)          # 溶質の端から 4 A: 端のイオン
    _droplet(b, far_ion=5.0)          # 2 A: 殻は液滴の中
    tsv = tmp_path / "ions.tsv"
    p = subprocess.run([sys.executable, CHECKER, "--strip", "6.0",
                        "--ions-tsv", str(tsv), str(a), str(b)],
                       capture_output=True, text=True)
    assert p.returncode == 0, p.stdout + p.stderr
    assert tsv.read_text().splitlines() == [
        "droplet\tions\tion_far_A\tion_edge",
        "a_fmo_mask.pdb\t1\t4.0\t1",
        "b_fmo_mask.pdb\t1\t2.0\t0"]
    # イオンの無い液滴だけなら書かない
    c = tmp_path / "c_fmo_mask.pdb"
    c.write_text("".join(l for l in a.read_text().splitlines(True)
                         if " NA " not in l))
    tsv2 = tmp_path / "none.tsv"
    subprocess.run([sys.executable, CHECKER, "--strip", "6.0",
                    "--ions-tsv", str(tsv2), str(c)], capture_output=True, text=True)
    assert not tsv2.exists()


def test_image_mode_warns_that_it_is_for_comparison(tmp_path):
    p = _status(tmp_path, SOLUTE + ["NA"] * 2 + ["WAT"] * 5, "--ions", "image")
    assert p.returncode == 0, p.stderr
    assert "--ions image は比較用" in p.stderr
    p = _status(tmp_path, SOLUTE + ["NA"] * 2 + ["WAT"] * 5)
    assert "比較用" not in p.stderr


# ---- nearest_image_ions.py ----------------------------------------------

HELPER = os.path.join(HERE, "nearest_image_ions.py")


def test_nearest_image_moves_an_ion_across_the_box(tmp_path):
    src = tmp_path / "in.pdb"
    src.write_text(
        "CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1           1\n"
        + _atom(1, "C", "ALA", 1, 1.0, 1.0, 1.0)
        + _atom(2, "C", "ALA", 1, 2.0, 1.0, 1.0)
        # 番号が 4 桁で回り込んだ水 (溶質と同じ番号) は溶質に数えない
        + _atom(3, "O", "WAT", 1, 15.0, 15.0, 15.0)
        + _atom(4, "NA", "NA", 2, 28.0, 1.0, 1.0)     # 像 (-2, 1, 1) が 3 A
        + _atom(5, "NA", "NA", 3, 5.0, 1.0, 1.0)      # すでに最も近い
        + "END\n")
    out = tmp_path / "out.pdb"
    p = subprocess.run([sys.executable, HELPER, str(src), str(out),
                        "--solute", "1-1", "--ions", "NA"],
                       capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    assert "2 個のイオンのうち 1 個" in p.stdout
    lines = out.read_text().splitlines()
    assert lines[4][30:54] == "  -2.000   1.000   1.000"
    assert lines[5][30:54] == "   5.000   1.000   1.000"
    assert lines[3] == src.read_text().splitlines()[3]   # 水はそのまま


def test_nearest_image_refuses_a_non_rectangular_box(tmp_path):
    src = tmp_path / "in.pdb"
    src.write_text(
        "CRYST1   30.000   30.000   30.000  60.00  90.00  90.00 P 1           1\n"
        + _atom(1, "C", "ALA", 1, 1.0, 1.0, 1.0) + "END\n")
    p = subprocess.run([sys.executable, HELPER, str(src), str(tmp_path / "o.pdb"),
                        "--solute", "1", "--ions", "NA"],
                       capture_output=True, text=True)
    assert p.returncode != 0
    assert "直方体でない" in p.stderr
