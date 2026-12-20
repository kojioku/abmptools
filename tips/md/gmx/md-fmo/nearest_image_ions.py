#!/usr/bin/env python3
"""イオンを、溶質に最も近い周期像へ動かす (2_optmask-frame.sh --ions image)。

cpptraj の autoimage は fixed の分子を **anchor の重心に** 最も近い像へ寄せる。
溶質が大きいと、それは溶質の原子に最も近い像とは限らない (EGFR の液滴で、
溶質から 30.5 A に置かれた Na+ に 13.3 A の像があった)。ここではイオンの
残基ごとに、箱のベクトルの整数倍のずらし (各方向 -2〜2) のうち、溶質の原子
までの最短距離が最も小さいものを選ぶ。

入力は cpptraj の autoimage の後の PDB (CRYST1 に箱がある、向き揃えの前)。
箱は直方体だけを扱う (角が 90 度でなければ止まる)。座標の欄だけを書き換え、
ほかの行はそのまま写す。

使い方:
    python nearest_image_ions.py in.pdb out.pdb --solute 1-324 --ions NA,CL
"""
import argparse
import itertools
import sys

import numpy as np
from scipy.spatial import cKDTree

#: check_contact.py と同じ。PDB の残基番号は 4 桁で回り込む (EGFR の 22,222 残基
#: の系では水が 0, 1, 2, ... と溶質と同じ番号になる) ので、溶質は番号だけで選ばない
WATER_RESNAMES = ('WAT', 'HOH', 'SOL', 'TIP3', 'T3P')


def read(path):
    lines = open(path).read().splitlines(True)
    box = None
    for l in lines:
        if l.startswith('CRYST1'):
            a, b, c = float(l[6:15]), float(l[15:24]), float(l[24:33])
            ang = (float(l[33:40]), float(l[40:47]), float(l[47:54]))
            if any(abs(x - 90.0) > 1e-3 for x in ang):
                sys.exit('nearest_image_ions: 箱が直方体でない (CRYST1 の角 %s)。'
                         '--ions image はこの箱を扱えない' % (ang,))
            box = np.array([a, b, c])
            break
    if box is None:
        sys.exit('nearest_image_ions: %s に CRYST1 (箱) が無い' % path)
    return lines, box


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('inp')
    ap.add_argument('out')
    ap.add_argument('--solute', required=True, help='溶質の残基番号の範囲 (例 1-324)')
    ap.add_argument('--ions', required=True, help='イオンの残基名 (例 NA,CL)')
    a = ap.parse_args()
    lo, _, hi = a.solute.partition('-')
    lo, hi = int(lo), int(hi or lo)
    ionnames = set(a.ions.split(','))

    lines, box = read(a.inp)
    sol, ions = [], {}          # ions: (resseq, chain) -> [line index]
    for k, l in enumerate(lines):
        if not l.startswith(('ATOM', 'HETATM')):
            continue
        rn = l[17:21].strip()
        rs = int(l[22:26])
        if rn in ionnames:
            ions.setdefault((rs, l[21]), []).append(k)
        elif lo <= rs <= hi and rn not in WATER_RESNAMES:
            sol.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    if not sol:
        sys.exit('nearest_image_ions: 溶質 %s の原子が無い' % a.solute)
    tree = cKDTree(np.array(sol))
    shifts = np.array(list(itertools.product(range(-2, 3), repeat=3))) * box

    moved = 0
    for key, idx in ions.items():
        xyz = np.array([[float(lines[k][30:38]), float(lines[k][38:46]),
                         float(lines[k][46:54])] for k in idx])
        best = min(shifts, key=lambda s: tree.query(xyz + s)[0].min())
        if np.any(best != 0):
            moved += 1
            for k, p in zip(idx, xyz + best):
                l = lines[k]
                lines[k] = l[:30] + '%8.3f%8.3f%8.3f' % tuple(p) + l[54:]
    with open(a.out, 'w') as f:
        f.writelines(lines)
    print('nearest_image_ions: %d 個のイオンのうち %d 個を溶質に近い像へ動かした'
          % (len(ions), moved))


if __name__ == '__main__':
    main()
