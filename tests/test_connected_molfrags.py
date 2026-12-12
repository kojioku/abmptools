"""connected_molfrags (union-find) は、前の getallmolfrags (表を絞り直す幅優先) と同じ分子を返す。"""
import random

import pandas as pd

from abmptools.anlfmo import anlfmo, connected_molfrags


def _bfs(df, nf):
    """前の作りをそのまま (getmolfrags をフラグメント 1 から順に)。"""
    a = anlfmo()
    seen, out = set(), []
    for i in range(1, nf + 1):
        if i in seen:
            continue
        m = a.getmolfrags(i, df)
        out.append(m)
        seen.update(m)
    return out


def _table(nf, bonds, extra=30, seed=0):
    rng = random.Random(seed)
    rows = [(i, j, 0.0) for i, j in bonds]
    for _ in range(extra):
        i, j = rng.sample(range(1, nf + 1), 2)
        rows.append((i, j, round(rng.uniform(2, 20), 3)))
    return pd.DataFrame(rows, columns=["I", "J", "DIST"])


def test_chains_branches_rings_and_singletons_match_the_old_search():
    # 鎖 1-5、枝 (3-6、6-7)、環 8-9-10-8、ひとり 11・12、逆向きの組 (14, 13)
    bonds = [(1, 2), (2, 3), (3, 4), (4, 5), (3, 6), (6, 7), (8, 9), (9, 10), (10, 8), (14, 13)]
    df = _table(14, bonds)
    got = connected_molfrags(df, 14)
    assert got == _bfs(df, 14)
    assert got == [[1, 2, 3, 4, 5, 6, 7], [8, 9, 10], [11], [12], [13, 14]]


def test_random_systems_match_the_old_search():
    rng = random.Random(1)
    for seed in range(20):
        nf = rng.randint(5, 60)
        bonds = [(i, i + 1) for i in range(1, nf) if rng.random() < 0.6]
        bonds += [tuple(rng.sample(range(1, nf + 1), 2)) for _ in range(rng.randint(0, 4))]
        df = _table(nf, bonds, seed=seed)
        assert connected_molfrags(df, nf) == _bfs(df, nf), seed


def test_getallmolfrags_uses_it():
    df = _table(6, [(1, 2), (4, 5)])
    assert anlfmo().getallmolfrags("unused.log", df, 6) == [[1, 2], [3], [4, 5], [6]]
