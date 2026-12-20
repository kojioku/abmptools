# -*- coding: utf-8 -*-
"""`1_trajsep.sh` と `3_fmosetup.sh` の引数が冒頭の値より優先されること。

どちらも冒頭のブロックが配布物の系 (EGFR) の値を持つ。別の系で流すときに
冒頭を書き換えずに済むよう、引数で上書きできる。ここで確かめるのは
gmx も abmptools の下流も呼ばずに済む所だけ:

- `--show` が解決後の値を出して、何もせずに終わる
- 群の名前・液滴の欠け・値の形の誤りで、実行の前に止まる
- 液滴の名前の型が当たらないとき、カレントの頭が 1 つなら読み替える
"""
from __future__ import annotations

import os
import shutil
import subprocess

import pytest

HERE = os.path.join(os.path.dirname(__file__), os.pardir,
                    "tips", "md", "gmx", "md-fmo")
TRAJSEP = os.path.join(HERE, "1_trajsep.sh")
FMOSETUP = os.path.join(HERE, "3_fmosetup.sh")

pytestmark = pytest.mark.skipif(
    shutil.which("bash") is None, reason="bash が無い")


def _run(script, args, cwd):
    return subprocess.run(["bash", script, *args], cwd=str(cwd),
                          capture_output=True, text=True)


def _ndx(path, groups):
    with open(path, "w") as fh:
        for g in groups:
            fh.write(f"[ {g} ]\n   1   2\n")


def _droplets(root, head, frames):
    for i in frames:
        (root / f"{head}_{i}_fmo_mask.pdb").write_text(
            "ATOM      1  OW  WAT     1      10.000  10.000  10.000\nEND\n")


# ---- 1_trajsep.sh -------------------------------------------------------

def test_trajsep_show_resolves_options_over_the_header(tmp_path):
    p = _run(TRAJSEP, ["-f", "t.xtc", "-s", "s.gro", "--group", "System",
                       "--skip", "50", "--begin", "100", "--end", "500",
                       "-n", "my.ndx", "--out", "frames", "--show"], tmp_path)
    assert p.returncode == 0, p.stderr
    assert '群 "System"' in p.stdout
    assert "my.ndx" in p.stdout
    assert "skip  : 50  (-b 100 -e 500)" in p.stdout
    assert "out   : frames" in p.stdout
    assert not (tmp_path / "frames").exists()


def test_trajsep_header_default_is_kept(tmp_path):
    p = _run(TRAJSEP, ["-f", "t.xtc", "-s", "s.gro", "--show"], tmp_path)
    assert p.returncode == 0, p.stderr
    assert '群 "!Ion"' in p.stdout and "skip  : 100" in p.stdout


def test_trajsep_stops_on_a_group_the_index_lacks(tmp_path):
    _ndx(tmp_path / "index.ndx", ["System", "Other", "IMC"])
    (tmp_path / "t.xtc").write_text("")
    (tmp_path / "s.gro").write_text("")
    p = _run(TRAJSEP, ["-f", "t.xtc", "-s", "s.gro"], tmp_path)
    assert p.returncode == 1
    assert '群 "!Ion" が index.ndx に無い' in p.stderr
    assert "IMC" in p.stderr            # ある群を並べる
    assert not (tmp_path / "gmxpdbs-foropt").exists()


def test_trajsep_group_name_is_matched_whole(tmp_path):
    # "Ion" は "!Ion" や "Water_and_ions" の一部でなく、群として要る
    _ndx(tmp_path / "index.ndx", ["System", "!Ion", "Water_and_ions"])
    (tmp_path / "t.xtc").write_text("")
    (tmp_path / "s.gro").write_text("")
    p = _run(TRAJSEP, ["-f", "t.xtc", "-s", "s.gro", "--group", "Ion"],
             tmp_path)
    assert p.returncode == 1 and '群 "Ion"' in p.stderr


@pytest.mark.parametrize("args, msg", [
    (["--skip", "0"], "--skip は 1 以上"),
    (["--skip", "x"], "--skip は 1 以上"),
    (["--begin", "1ns"], "--begin は ps の数"),
    (["--bogus"], "unknown option"),
])
def test_trajsep_rejects_malformed_values(tmp_path, args, msg):
    p = _run(TRAJSEP, ["-f", "t.xtc", "-s", "s.gro", *args, "--show"],
             tmp_path)
    assert p.returncode == 1 and msg in p.stderr


# ---- 3_fmosetup.sh ------------------------------------------------------

def test_fmosetup_show_resolves_options_over_the_header(tmp_path):
    _droplets(tmp_path, "sys", range(0, 7, 3))
    p = _run(FMOSETUP, ["--template", "sys_xxx_fmo_mask.pdb",
                        "--frames", "0:6:3", "--method", "HF",
                        "--basis", "STO-3G", "--memory", "3000", "--np", "4",
                        "--no-fugaku", "--ligcharge", "LIG", "-1", "--show"],
             tmp_path)
    assert p.returncode == 0, p.stderr
    out = p.stdout
    assert "template : sys_xxx_fmo_mask.pdb" in out
    assert "0..6 step 3  (3 構造" in out
    assert "HF/STO-3G  memory 3000 MB  np 4" in out
    assert "4_batchrun.sh  runsh runabfmogw.sh" in out
    assert "ligcharge: LIG = -1" in out
    assert not (tmp_path / "orig").exists()


def test_fmosetup_no_fugaku_alone_switches_the_job_script(tmp_path):
    # 冒頭の runsh は富岳の台本の名前。--no-fugaku だけで fmogw の名前になる
    _droplets(tmp_path, "egfr-HYZ_pr", range(5))
    p = _run(FMOSETUP, ["--no-fugaku", "--show"], tmp_path)
    assert p.returncode == 0, p.stderr
    assert "runsh runabfmogw.sh" in p.stdout
    p = _run(FMOSETUP, ["--show"], tmp_path)
    assert "富岳 (バルクジョブ)  runsh setupv1dd2024-bulk.sh" in p.stdout


def test_fmosetup_reads_the_template_from_the_droplets(tmp_path):
    _droplets(tmp_path, "toy-sys", range(3))
    p = _run(FMOSETUP, ["--frames", "0:2", "--show"], tmp_path)
    assert p.returncode == 0, p.stderr
    assert "[auto] templatepdb を toy-sys_xxx_fmo_mask.pdb に読み替えた" \
        in p.stdout


def test_fmosetup_does_not_guess_between_two_heads(tmp_path):
    _droplets(tmp_path, "a", range(2))
    _droplets(tmp_path, "b", range(2))
    p = _run(FMOSETUP, ["--frames", "0:1", "--show"], tmp_path)
    assert p.returncode == 1
    assert "[auto]" not in p.stdout
    assert "液滴が無いフレームがある" in p.stderr


def test_fmosetup_stops_when_a_frame_droplet_is_missing(tmp_path):
    _droplets(tmp_path, "sys", [0, 1, 2])
    p = _run(FMOSETUP, ["--template", "sys_xxx_fmo_mask.pdb",
                        "--frames", "0:4"], tmp_path)
    assert p.returncode == 1
    assert "sys_3_fmo_mask.pdb" in p.stderr
    assert "sys_4_fmo_mask.pdb" in p.stderr
    assert not (tmp_path / "orig").exists()     # 何も動かしていない


def test_fmosetup_zero_padded_names(tmp_path):
    for i in (0, 10, 20):
        (tmp_path / f"sys_{i:03d}_fmo_mask.pdb").write_text("END\n")
    p = _run(FMOSETUP, ["--template", "sys_xxx_fmo_mask.pdb",
                        "--frames", "0:20:10", "--ndigits", "3", "--show"],
             tmp_path)
    assert p.returncode == 0, p.stderr


@pytest.mark.parametrize("args, msg", [
    (["--np", "x"], "--np は 1 以上"),
    (["--memory", "0"], "--memory は 1 以上"),
    (["--frames", "0-4"], "--frames は s:e[:i]"),
    (["--frames", "0:4:0"], "間隔は 1 以上"),
    (["--template", "sys.pdb"], "xxx を入れる"),
    (["--bogus"], "unknown option"),
])
def test_fmosetup_rejects_malformed_values(tmp_path, args, msg):
    p = _run(FMOSETUP, [*args, "--show"], tmp_path)
    assert p.returncode == 1 and msg in p.stderr


def _run_py(script, args, cwd):
    # the script calls `python -m abmptools.ajf2inp`: use this tree's abmptools
    root = os.path.abspath(os.path.join(os.path.dirname(__file__), os.pardir))
    env = dict(os.environ, PYTHONPATH=root)
    return subprocess.run(["bash", script, *args], cwd=str(cwd),
                          capture_output=True, text=True, env=env)


@pytest.mark.skipif(shutil.which("python") is None, reason="python が無い")
def test_fmosetup_target_and_pointcharge_are_shown(tmp_path):
    _droplets(tmp_path, "sys", range(2))
    p = _run_py(FMOSETUP, ["--frames", "0:1", "--no-fugaku", "--target",
                           "v1dd2026", "--pointcharge", "NA", "1",
                           "--pointcharge", "CL", "-1", "--show"], tmp_path)
    assert p.returncode == 0, p.stderr
    assert "target   : v1dd2026" in p.stdout
    assert "pointcharge: NA 1 CL -1" in p.stdout


@pytest.mark.skipif(shutil.which("python") is None, reason="python が無い")
def test_fmosetup_unknown_target_stops(tmp_path):
    _droplets(tmp_path, "sys", range(2))
    p = _run_py(FMOSETUP, ["--frames", "0:1", "--target", "rev99", "--show"],
                tmp_path)
    assert p.returncode == 1
    assert "rev99" in p.stderr and "v1dd2026" in p.stderr


def test_fmosetup_pointcharge_needs_a_target(tmp_path):
    _droplets(tmp_path, "sys", range(2))
    p = _run(FMOSETUP, ["--frames", "0:1", "--pointcharge", "NA", "1",
                        "--show"], tmp_path)
    assert p.returncode == 1
    assert "--target" in p.stderr
