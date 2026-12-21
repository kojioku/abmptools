# -*- coding: utf-8 -*-
"""abmptools.ajf2inp: ABINIT-MP .inp files for one program version.

ABINIT-MP reads its namelist groups one by one in a fixed, version-dependent
order. A missing or out-of-order group makes it stop reading there and end
with exit status 0 and "ABINIT-MP DONE" but no energy. So every group of the
target must be written, in the target's order, and nothing with content may
be dropped on the way.
"""
from __future__ import annotations

import os
import subprocess
import sys

import pytest

from abmptools import ajf2inp
from abmptools.ajf2inp import Ajf2InpError, TARGETS, convert

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

AJF = """&CNTRL
Method='HF'
Memory=3000   ! MB
ReadGeom='x.pdb'
/

&FMOCNTRL
FMO='ON'
NF= 0
/
&BASIS
BasisSet='STO-3G'
/
&ANALYSIS
/

&COUPLING
/
&XYZ
/
&FRAGMENT
       2       3
       1       2
/
&TYPEFRAG
/"""


def groups_of(inp):
    return [l[1:] for l in inp.splitlines() if l.startswith('&')]


@pytest.mark.parametrize('target', list(TARGETS))
def test_every_group_of_the_target_in_order(target):
    inp = convert(AJF, target)
    assert groups_of(inp) == TARGETS[target]['groups']
    # every group is closed
    assert inp.count('\n/\n') == len(TARGETS[target]['groups'])


def test_key_lines_are_normalised_and_data_lines_kept():
    inp = convert(AJF, 'rev23')
    assert "  Method='HF'\n" in inp
    assert '  Memory=3000\n' in inp          # trailing comment removed
    assert '  NF=0\n' in inp
    assert '&FRAGMENT\n       2       3\n       1       2\n/\n' in inp


def test_quoted_value_keeps_its_text_and_drops_the_comment():
    ajf = AJF.replace("FMO='ON'", "PointCharge='CU2=2'   ! res=charge")
    inp = convert(ajf, 'v1dd2026')
    assert "  PointCharge='CU2=2'\n" in inp


def test_typefrag_is_written_as_typfrag():
    notes = []
    inp = convert(AJF, 'v1dd2024', notes)
    assert '&TYPEFRAG' not in inp
    assert inp.endswith('&TYPFRAG\n/\n')
    assert any('TYPFRAG' in n for n in notes)


def test_empty_group_the_target_lacks_is_left_out():
    # &COUPLING is empty: rev23 does not read it, nothing is lost
    assert '&COUPLING' not in convert(AJF, 'rev23')
    assert '&COUPLING' in convert(AJF, 'v2rev8')


@pytest.mark.parametrize('group,target', [
    ('RELPOT', 'rev23'), ('RELPOT', 'v1dd2024'), ('RELPOT', 'v2rev8'),
    ('EXPROP', 'v1dd2026'), ('COUPLING', 'rev22'), ('FOOBAR', 'v2rev8'),
])
def test_group_with_content_the_target_lacks_stops(group, target):
    ajf = AJF + '\n&%s\n  X=1\n/\n' % group
    with pytest.raises(Ajf2InpError, match=group):
        convert(ajf, target)


def test_stop_message_names_the_targets_that_read_it():
    ajf = AJF + "\n&RELPOT\n  CHKRPOT='NO'\n/\n"
    with pytest.raises(Ajf2InpError, match='v1dd2026'):
        convert(ajf, 'rev23')
    assert "  CHKRPOT='NO'\n" in convert(ajf, 'v1dd2026')


def test_mcp_copied_to_relpot_for_v1dd2026_only():
    ajf = AJF + "\n&MCP\n  MCPFILE='x.mcp'\n/\n"
    notes = []
    inp = convert(ajf, 'v1dd2026', notes)
    assert "&MCP\n  MCPFILE='x.mcp'\n/\n&RELPOT\n  MCPFILE='x.mcp'\n/\n" in inp
    assert any('RELPOT' in n for n in notes)
    assert '&RELPOT' not in convert(ajf, 'v1dd2024')


@pytest.mark.parametrize('target', [t for t, s in TARGETS.items()
                                    if not s['pointcharge']])
def test_pointcharge_stops_on_targets_without_it(target):
    ajf = AJF.replace("FMO='ON'", "FMO='ON'\nPointCharge='NA1=1'")
    with pytest.raises(Ajf2InpError, match='PointCharge'):
        convert(ajf, target)


@pytest.mark.parametrize('target', [t for t, s in TARGETS.items()
                                    if s['pointcharge']])
def test_pointcharge_kept_on_targets_with_it(target):
    ajf = AJF.replace("FMO='ON'", "FMO='ON'\nPointCharge='NA1=1'")
    assert "  PointCharge='NA1=1'\n" in convert(ajf, target)


def _pc_notes(value):
    notes = []
    convert(AJF.replace("FMO='ON'", "FMO='ON'\nPointCharge='%s'" % value),
            'v1dd2026', notes)
    return [n for n in notes if 'PointCharge lists' in n]


def test_pointcharge_two_residues_of_one_sign_do_not_warn():
    assert _pc_notes('NA=1') == []
    assert _pc_notes('NA1=1,NA2=1') == []
    assert _pc_notes('CL1=-1,CL2=-1') == []


def test_pointcharge_charges_of_both_signs_warn():
    n = _pc_notes('NA=1,CL=-1')
    assert len(n) == 1 and 'both signs' in n[0] and 'NA=1,CL=-1' in n[0]


def test_pointcharge_three_residues_warn():
    n = _pc_notes('NA=1,K=1,CA=2')
    assert len(n) == 1 and 'three residues' in n[0]


def test_duplicate_group_stops():
    with pytest.raises(Ajf2InpError, match='twice'):
        convert(AJF + '\n&BASIS\n/\n', 'rev23')


def test_unclosed_data_group_stops():
    bad = AJF.replace('       1       2\n/', '       1       2\n')
    with pytest.raises(Ajf2InpError):
        convert(bad, 'rev23')


def test_stray_typefrag_in_fragpair_from_old_mkinp_is_left_out():
    ajf = AJF + '\n&FRAGPAIR\n  &TYPEFRAG\n/\n'
    notes = []
    inp = convert(ajf, 'rev23', notes)
    assert '&FRAGPAIR\n/\n' in inp
    assert any('stray' in n for n in notes)


def test_already_converted_input_converts_to_itself():
    once = convert(AJF, 'v1dd2026')
    assert convert(once, 'v1dd2026') == once


def test_unknown_target():
    with pytest.raises(Ajf2InpError, match='unknown target'):
        convert(AJF, 'rev99')


LOG_V1DD2024 = ''.join('     ## READ NAMELIST "%s" : IOSTAT =    0\n' % g for g in
                       'CNTRL FMOCNTRL SCF BASIS MCP CAFI CCPT MDCNTRL'.split())


@pytest.mark.parametrize('log,first', [
    (LOG_V1DD2024, 'rev23'),
    (LOG_V1DD2024.replace('"MCP"', '"RELPOT"'), 'v1dd2026'),
    (LOG_V1DD2024.replace('"MCP"', '"COUPLING"'), 'v2rev8'),
    # a run that stopped at RELPOT still tells which version read it
    (LOG_V1DD2024.replace('"MCP" : IOSTAT =    0', '"RELPOT" : IOSTAT =   -1')
     .split('"CAFI"')[0], 'v1dd2026'),
])
def test_target_from_log(tmp_path, log, first):
    p = tmp_path / 'run.log'
    p.write_text('header\n' + log)
    assert ajf2inp.targets_for_log(str(p))[0] == first


def test_cli_writes_inp_next_to_ajf(tmp_path):
    a = tmp_path / 'x.ajf'
    a.write_text(AJF)
    r = subprocess.run([sys.executable, '-m', 'abmptools.ajf2inp', '-t',
                        'v1dd2026', str(a)], capture_output=True, text=True,
                       cwd=ROOT)
    assert r.returncode == 0, r.stderr
    assert (tmp_path / 'x.inp').read_text() == convert(AJF, 'v1dd2026')


def test_cli_stop_is_exit_1_and_writes_nothing(tmp_path):
    a = tmp_path / 'x.ajf'
    a.write_text(AJF + '\n&RELPOT\n  X=1\n/\n')
    r = subprocess.run([sys.executable, '-m', 'abmptools.ajf2inp', '-t',
                        'rev23', str(a)], capture_output=True, text=True,
                       cwd=ROOT)
    assert r.returncode == 1
    assert 'RELPOT' in r.stderr
    assert not (tmp_path / 'x.inp').exists()


# ---- generateajf --target / -pc -------------------------------------------

GLY = """ATOM      1  N   GLY A   1       0.000   0.000   0.000  1.00  0.00           N
ATOM      2  CA  GLY A   1       1.458   0.000   0.000  1.00  0.00           C
ATOM      3  C   GLY A   1       2.009   1.420   0.000  1.00  0.00           C
ATOM      4  O   GLY A   1       1.251   2.390   0.000  1.00  0.00           O
END
"""


def _gen(tmp_path, *opts):
    (tmp_path / 'g.pdb').write_text(GLY)
    env = dict(os.environ, PYTHONPATH=ROOT)
    return subprocess.run([sys.executable, '-m', 'abmptools.generateajf',
                           '-i', 'g.pdb', '-m', 'HF', '-basis', 'STO-3G']
                          + list(opts), capture_output=True, text=True,
                          cwd=str(tmp_path), env=env)


def test_generateajf_without_target_writes_only_the_ajf(tmp_path):
    r = _gen(tmp_path)
    assert r.returncode == 0, r.stderr
    assert 'ajfversion = rev23' in r.stdout
    assert not list(tmp_path.glob('*.inp'))


def test_generateajf_target_writes_inp(tmp_path):
    r = _gen(tmp_path, '--target', 'v1dd2026')
    assert r.returncode == 0, r.stderr
    (inp,) = tmp_path.glob('*.inp')
    assert groups_of(inp.read_text()) == TARGETS['v1dd2026']['groups']


def test_generateajf_target_sets_ajfv_and_refuses_a_conflict(tmp_path):
    r = _gen(tmp_path, '-t', 'v2rev8')
    assert 'ajfversion = v2rev8' in r.stdout
    r = _gen(tmp_path, '-t', 'v2rev8', '-ajfv', 'rev23')
    assert r.returncode != 0 and 'does not fit' in r.stderr


def test_generateajf_pointcharge(tmp_path):
    r = _gen(tmp_path, '-t', 'v1dd2026', '-pc', 'NA1', '1', '-pc', 'CL1', '-1')
    assert r.returncode == 0, r.stderr
    (inp,) = tmp_path.glob('*.inp')
    t = inp.read_text()
    assert "  PointCharge='NA1=1,CL1=-1'\n" in t
    assert "  RSolv='NA1=0.0,CL1=0.0'\n" in t


def test_generateajf_pointcharge_keeps_a_given_rsolv(tmp_path):
    r = _gen(tmp_path, '-t', 'v1dd2026', '-pc', 'NA1', '1', '-rs', 'NA1', '2.0')
    assert r.returncode == 0, r.stderr
    (inp,) = tmp_path.glob('*.inp')
    assert "  RSolv='NA1=2.0'\n" in inp.read_text()


def test_generateajf_pointcharge_refused_for_target_without_it(tmp_path):
    r = _gen(tmp_path, '-t', 'rev23', '-pc', 'NA1', '1')
    assert r.returncode != 0 and 'point-charge' in r.stderr
