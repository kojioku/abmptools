"""fraginmol (分子の中の局所フラグメントどうしの IFIE/PIEDA) の選び方と和。合成の小さな表で確かめる。"""
import pandas as pd
import pytest

from abmptools.anlfmo import anlfmo, parse_local_frags, _lofrag_label

# 分子 1・2 は "LIP" (局所フラグメント 3 つ)、分子 3・4 は "WAT" (1 つ)
MOLFRAGS = [[1, 2, 3], [4, 5, 6], [7], [8]]
RNAMES = [["LIP"] * 3, ["LIP"] * 3, ["WAT"], ["WAT"]]


def _table(pairs):
    """pairs: (I, J, DIST, HF, MP2)。PIEDA は ES = HF にしておく。"""
    df = pd.DataFrame(pairs, columns=["I", "J", "DIST", "HF-IFIE", "MP2-IFIE"])
    pidf = df[["I", "J"]].copy()
    pidf["ES"] = df["HF-IFIE"]
    return df, pidf


PAIRS = [
    (1, 2, 0.0, 99.0, 1.0),     # 同じ分子の隣り合う組 (DIST 0、拾わない)
    (1, 4, 3.0, -1.0, -0.1),    # 分子 1 の局所 1 と分子 2 の局所 1
    (2, 5, 3.5, -2.0, -0.2),    # 局所 2 どうし
    (3, 6, 4.0, -4.0, -0.4),    # 局所 3 どうし
    (1, 7, 2.5, -8.0, -0.8),    # 分子 1 の局所 1 と水 (分子 3)
    (2, 7, 2.8, -16.0, -1.6),   # 分子 1 の局所 2 と水 (分子 3)
    (1, 8, 9.0, -32.0, -3.2),   # 分子 1 の局所 1 と水 (分子 4)、遠い
    (4, 7, 2.6, -64.0, -6.4),   # 分子 2 の局所 1 と水 (分子 3)
]


def _run(**kw):
    df, pidf = _table(PAIRS)
    args = dict(dist=1000.0)
    args.update(kw)
    return anlfmo().fraginmol_select(df, pidf, MOLFRAGS, RNAMES, **args)


def test_parse_local_frags():
    assert parse_local_frags(2) == [2] and parse_local_frags("2") == [2]
    assert parse_local_frags("1-3,5") == [1, 2, 3, 5] and parse_local_frags([4, 6]) == [4, 6]
    assert _lofrag_label("1-3") == "1-3" and _lofrag_label([1, 3]) == "1_3" and _lofrag_label(2) == "2"
    with pytest.raises(ValueError):
        parse_local_frags("")


def test_one_local_fragment_against_every_water():
    rows, sums = _run(tgtmolids=[1, 2], lofrag1=1, lofrag2=1, partner_name="WAT")
    assert sums.loc["mol1", "HF-IFIE"] == pytest.approx(-8.0 - 32.0)
    assert sums.loc["mol2", "HF-IFIE"] == pytest.approx(-64.0)
    assert sums.loc["mol1", "ES"] == pytest.approx(-40.0)          # PIEDA も同じ組で足す


def test_a_range_of_local_fragments_and_the_distance_cut():
    rows, sums = _run(tgtmolids=[1], lofrag1="1-2", lofrag2=1, partner_name="WAT", dist=5.0)
    assert sums.loc["mol1", "HF-IFIE"] == pytest.approx(-8.0 - 16.0)   # 遠い (1, 8) は切る


def test_molecule_to_molecule_one_to_one():
    rows, sums = _run(tgtmolids=[1], lofrag1="1-3", lofrag2="1-3", partner_molids=[2])
    assert sums.loc["mol1", "HF-IFIE"] == pytest.approx(-1.0 - 2.0 - 4.0)
    assert len(rows) == 3


def test_same_name_same_local_does_not_take_every_partner():
    """前の作りは、相手の条件が対象の側の端でも満たされ、局所 1 の相手を全部 (水も) 拾っていた。"""
    rows, sums = _run(tgtmolids=[1], lofrag1=1, lofrag2=1, partner_name="LIP")
    assert set(zip(rows["I"], rows["J"])) == {(1, 4)}
    assert sums.loc["mol1", "HF-IFIE"] == pytest.approx(-1.0)


def test_a_pair_is_counted_once_and_bonded_pairs_are_left_out():
    rows, sums = _run(tgtmolids=[1], lofrag1="1-2", lofrag2="1-2", partner_name="LIP")
    pairs = list(zip(rows["I"], rows["J"]))
    assert len(pairs) == len(set(pairs)) and (1, 2) not in pairs      # 隣り合う組 (DIST 0) は拾わない


def test_partner_is_one_of_name_or_ids_and_local_numbers_exist():
    with pytest.raises(ValueError):
        _run(tgtmolids=[1], lofrag1=1, lofrag2=1)
    with pytest.raises(ValueError, match="局所番号"):
        _run(tgtmolids=[3], lofrag1=2, lofrag2=1, partner_name="LIP")
