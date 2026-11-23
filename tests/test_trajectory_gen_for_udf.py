"""``abmptools.trajectory.gen_for_udf`` -- stage 検出と 2 点セット出力。

gmx は呼ばない (monkeypatch)。 ここで守りたいのは
「amorphous の 05_npt_final 決め打ちではない」という 1 点なので、
検証も stage の決まり方と、 決まらない時に黙って進まないこと。
"""

import pytest

from abmptools.trajectory import postprocess as pp


def _stage_files(d, stage, exts=("tpr", "edr", "xtc")):
    for ext in exts:
        (d / f"{stage}.{ext}").write_text("")


# ---------------------------------------------------------------------------
# find_stage
# ---------------------------------------------------------------------------

def test_find_stage_single(tmp_path):
    """stage が 1 つなら名前が何であれそれを使う (amorphous 以外も通る)。"""
    _stage_files(tmp_path, "prod")
    assert pp.find_stage(tmp_path) == "prod"


def test_find_stage_arbitrary_name(tmp_path):
    """Tg 計算のような任意名 1 つでも検出できる。"""
    _stage_files(tmp_path, "tg_cool_300K")
    assert pp.find_stage(tmp_path) == "tg_cool_300K"


def test_find_stage_prefers_amorphous_production(tmp_path):
    """amorphous 5-stage が並ぶときは production stage を選ぶ。"""
    for stage in ("01_em", "02_nvt_highT", "03_npt_highT",
                  "04_anneal", "05_npt_final"):
        _stage_files(tmp_path, stage, exts=("tpr", "edr"))
    assert pp.find_stage(tmp_path) == "05_npt_final"


def test_find_stage_ambiguous_raises_and_lists(tmp_path):
    """決められない時は黙って 1 つ選ばず、 候補を挙げて止まる。"""
    _stage_files(tmp_path, "runA", exts=("tpr", "edr"))
    _stage_files(tmp_path, "runB", exts=("tpr", "edr"))
    with pytest.raises(ValueError) as exc:
        pp.find_stage(tmp_path)
    assert "runA" in str(exc.value) and "runB" in str(exc.value)


def test_find_stage_ignores_lone_tpr(tmp_path):
    """.tpr だけの stage は後処理対象にならない。"""
    (tmp_path / "grompp_only.tpr").write_text("")
    with pytest.raises(FileNotFoundError):
        pp.find_stage(tmp_path)


# ---------------------------------------------------------------------------
# find_ndx
# ---------------------------------------------------------------------------

def test_find_ndx_from_amorphous_build_dir(tmp_path):
    md = tmp_path / "md"
    md.mkdir()
    build = tmp_path / "build"
    build.mkdir()
    (build / "system.ndx").write_text("")
    assert pp.find_ndx(md) == (build / "system.ndx").resolve()


def test_find_ndx_absent_is_none(tmp_path):
    """index の無い run (Tg 等) でも None が返るだけで例外にしない。"""
    assert pp.find_ndx(tmp_path) is None


# ---------------------------------------------------------------------------
# gen_for_udf
# ---------------------------------------------------------------------------

@pytest.fixture
def fake_gmx(monkeypatch):
    """gmx_energy / nojump を呼び出し記録に差し替える。"""
    calls = {}

    def _energy(*, edr, output, terms, gmx="gmx"):
        calls["energy"] = dict(edr=str(edr), output=str(output),
                               terms=list(terms))
        return output

    def _nojump(*, trajectory, tpr, output, group="System", ndx=None,
                gmx="gmx"):
        calls["nojump"] = dict(trajectory=str(trajectory), tpr=str(tpr),
                               output=str(output), group=group,
                               ndx=None if ndx is None else str(ndx))
        return output

    monkeypatch.setattr(pp, "gmx_energy", _energy)
    monkeypatch.setattr(pp, "nojump", _nojump)
    return calls


def test_gen_for_udf_autodetects_stage(tmp_path, fake_gmx):
    _stage_files(tmp_path, "prod")
    res = pp.gen_for_udf(directory=tmp_path)
    assert res["stage"] == "prod"
    assert res["energy"].name == "prod_energy.xvg"
    assert res["trajectory"].name == "prod_nojump.gro"


def test_gen_for_udf_explicit_stage_wins(tmp_path, fake_gmx):
    _stage_files(tmp_path, "05_npt_final")
    _stage_files(tmp_path, "04_anneal")
    res = pp.gen_for_udf(stage="04_anneal", directory=tmp_path)
    assert res["stage"] == "04_anneal"


def test_gen_for_udf_prefers_trr_over_xtc(tmp_path, fake_gmx):
    """.trr は速度も持つので、 両方あれば .trr。"""
    _stage_files(tmp_path, "prod", exts=("tpr", "edr", "xtc", "trr"))
    pp.gen_for_udf(directory=tmp_path)
    assert fake_gmx["nojump"]["trajectory"].endswith("prod.trr")


def test_gen_for_udf_energy_only_when_no_trajectory(tmp_path, fake_gmx):
    """.edr だけの stage は energy を出し、 trajectory は None。"""
    _stage_files(tmp_path, "npt", exts=("tpr", "edr"))
    res = pp.gen_for_udf(directory=tmp_path)
    assert res["energy"] is not None
    assert res["trajectory"] is None
    assert "nojump" not in fake_gmx


def test_gen_for_udf_nothing_to_do_raises(tmp_path, fake_gmx):
    """何も作れない時に RC 0 で「完了」と言わない。"""
    (tmp_path / "prod.tpr").write_text("")
    with pytest.raises(FileNotFoundError):
        pp.gen_for_udf(stage="prod", directory=tmp_path)


def test_gen_for_udf_does_not_pick_up_a_neighbouring_ndx(tmp_path, fake_gmx):
    """隣に system.ndx があっても勝手に使わない。

    index を渡すと group 0 の意味が「tpr の System」から「その index の
    最初の group」に変わる。 別の系の .ndx を拾うと、 原子の一部だけの
    .gro が無警告で出る。 build/system.ndx は grompp の tc-grps 用。
    """
    md = tmp_path / "md"
    md.mkdir()
    build = tmp_path / "build"
    build.mkdir()
    (build / "system.ndx").write_text("")
    _stage_files(md, "05_npt_final")
    res = pp.gen_for_udf(directory=md)
    assert res["ndx"] is None
    assert fake_gmx["nojump"]["ndx"] is None


def test_gen_for_udf_explicit_ndx_is_passed_through(tmp_path, fake_gmx):
    """部分系を出したいときは明示する -- そのときだけ trjconv に渡る。"""
    md = tmp_path / "md"
    md.mkdir()
    ndx = tmp_path / "solute.ndx"
    ndx.write_text("")
    _stage_files(md, "05_npt_final")
    res = pp.gen_for_udf(directory=md, ndx=ndx, group="Solute")
    assert res["ndx"] == ndx
    assert fake_gmx["nojump"]["ndx"].endswith("solute.ndx")
    assert fake_gmx["nojump"]["group"] == "Solute"


def test_gen_for_udf_terms_range(tmp_path, fake_gmx):
    _stage_files(tmp_path, "prod", exts=("tpr", "edr"))
    pp.gen_for_udf(directory=tmp_path, n_energy_terms=80)
    assert fake_gmx["energy"]["terms"] == list(range(1, 81))


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def test_cli_gen_for_udf_reports_stage(tmp_path, monkeypatch, capsys):
    from abmptools.trajectory import cli

    _stage_files(tmp_path, "prod")

    def _fake(**kwargs):
        return {"stage": "prod", "energy": tmp_path / "prod_energy.xvg",
                "trajectory": None, "ndx": None}

    (tmp_path / "prod_energy.xvg").write_text("")
    monkeypatch.setattr(cli, "gen_for_udf", _fake)
    rc = cli.main(["gen_for_udf", "--dir", str(tmp_path)])
    out = capsys.readouterr().out
    assert rc == 0
    assert "stage: prod" in out
    assert "skipped" in out          # trajectory が無いことを黙らない


def test_cli_gen_for_udf_ambiguous_is_message_not_traceback(tmp_path, capsys):
    from abmptools.trajectory import cli

    _stage_files(tmp_path, "runA", exts=("tpr", "edr"))
    _stage_files(tmp_path, "runB", exts=("tpr", "edr"))
    rc = cli.main(["gen_for_udf", "--dir", str(tmp_path)])
    err = capsys.readouterr().err
    assert rc == 1
    assert "runA" in err and "--stage" in err


class TestNojumpFormatAndReference:
    """入れ物の選択と、 古い gmx が tpr を読めないときの退避。"""

    def test_nojump_format_picks_the_extension(self, tmp_path, fake_gmx):
        _stage_files(tmp_path, "prod")
        res = pp.gen_for_udf(directory=tmp_path, nojump_format="xtc")
        assert res["trajectory"].name == "prod_nojump.xtc"

    def test_nojump_format_defaults_to_gro(self, tmp_path, fake_gmx):
        _stage_files(tmp_path, "prod")
        assert pp.gen_for_udf(directory=tmp_path)["trajectory"].name == \
            "prod_nojump.gro"

    def test_bad_nojump_format_is_rejected(self, tmp_path, fake_gmx):
        _stage_files(tmp_path, "prod")
        with pytest.raises(ValueError):
            pp.gen_for_udf(directory=tmp_path, nojump_format="pdb")

    def test_explicit_reference_is_used(self, tmp_path, fake_gmx):
        _stage_files(tmp_path, "prod")
        ref = tmp_path / "start.gro"
        ref.write_text("")
        pp.gen_for_udf(directory=tmp_path, reference=ref)
        assert fake_gmx["nojump"]["tpr"].endswith("start.gro")


class TestTpxVersionFallback:
    """新しい tpr を読めない gmx では .gro に退避する。

    MD 環境に付属する古い gmx (GROMACS 2020.x = tpx v119) は、
    GROMACS 2026 が書いた v138 の tpr を読めない。 入力が壊れているわけでは
    ないので、 ``-pbc nojump`` の reference を ``.gro`` に差し替えれば通る
    (nojump は結合情報を使わない)。
    """

    TPX_ERR = ("Fatal error:\n"
               "reading tpx file (prod.tpr) version 138 with version 119 program")

    def test_detects_the_tpx_message(self):
        err = pp.GmxError(cmd=["gmx"], returncode=1, stdout="",
                          stderr=self.TPX_ERR)
        assert pp._is_tpx_version_error(err)

    def test_detects_the_message_when_gmx_wraps_it(self):
        """gmx はエラー文を幅で折り返す。 パスの長さによっては "with" と "version"
        の間に改行が入る (GROMACS 2021.3 に 2025.2 の tpr を渡したときの実際の出力。
        ファイル名が 31〜35 文字でこうなった)。 長いパスでは "reading tpx file" の
        直後で折り返す。"""
        for wrapped in (
                "Fatal error:\n"
                "reading tpx file (aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa.tpr) version 137 with\n"
                "version 122 program\n",
                "Fatal error:\n"
                "reading tpx file\n"
                "(/data/project/simulation/production_run_0001/prod.tpr)\n"
                "version 137 with version 122 program\n"):
            err = pp.GmxError(cmd=["gmx"], returncode=1, stdout="", stderr=wrapped)
            assert pp._is_tpx_version_error(err), wrapped

    def test_other_failures_are_not_mistaken_for_it(self):
        err = pp.GmxError(cmd=["gmx"], returncode=1, stdout="",
                          stderr="Fatal error:\nAtom C not found in residue")
        assert not pp._is_tpx_version_error(err)

    @pytest.fixture
    def gmx_that_refuses_tpr(self, monkeypatch):
        """tpr を渡されたときだけ tpx エラーを出す nojump。"""
        calls = []

        def _nojump(*, trajectory, tpr, output, group="System", ndx=None,
                    gmx="gmx"):
            calls.append(str(tpr))
            if str(tpr).endswith(".tpr"):
                raise pp.GmxError(cmd=["gmx", "trjconv"], returncode=1,
                                  stdout="",
                                  stderr=TestTpxVersionFallback.TPX_ERR)
            return output

        monkeypatch.setattr(pp, "nojump", _nojump)
        monkeypatch.setattr(pp, "gmx_energy",
                            lambda **kw: kw["output"])
        return calls

    def test_falls_back_to_the_gro(self, tmp_path, gmx_that_refuses_tpr):
        _stage_files(tmp_path, "prod")
        (tmp_path / "prod.gro").write_text("")
        res = pp.gen_for_udf(directory=tmp_path)
        assert [c.rsplit("/", 1)[-1] for c in gmx_that_refuses_tpr] == \
            ["prod.tpr", "prod.gro"]
        assert res["reference_fallback"].name == "prod.gro"
        assert res["trajectory"] is not None

    def test_no_gro_means_the_error_still_surfaces(self, tmp_path,
                                                   gmx_that_refuses_tpr):
        """退避先が無ければ黙って成功にしない。"""
        _stage_files(tmp_path, "prod", exts=("tpr", "edr", "xtc"))
        with pytest.raises(pp.GmxError):
            pp.gen_for_udf(directory=tmp_path)

    def test_explicit_reference_is_not_second_guessed(self, tmp_path,
                                                      gmx_that_refuses_tpr):
        """--ref で明示されたものが失敗したら、 勝手に別のものを使わない。"""
        _stage_files(tmp_path, "prod")
        (tmp_path / "prod.gro").write_text("")
        ref = tmp_path / "chosen.tpr"
        ref.write_text("")
        with pytest.raises(pp.GmxError):
            pp.gen_for_udf(directory=tmp_path, reference=ref)


class TestGmxFailureHints:
    """gmx の失敗に、 直し方が分かる一言を添える。"""

    def test_residuetypes_failure_names_gmxlib(self):
        err = pp.GmxError(
            cmd=["gmx", "trjconv"], returncode=1, stdout="",
            stderr="Library file 'residuetypes.dat' not found in current dir")
        text = str(err)
        assert "GMXLIB" in text
        # cmd と sh の両方の書き方を出す (受け取る側がどちらか分からない)
        assert "set \"GMXLIB=" in text and "export GMXLIB=" in text

    def test_unrelated_failure_gets_no_hint(self):
        err = pp.GmxError(cmd=["gmx"], returncode=1, stdout="",
                          stderr="Fatal error:\nAtom C not found in residue")
        assert "--- hint ---" not in str(err)

    def test_gmx_not_found_names_the_cli_flag_not_an_env_name(self):
        """開発機の conda env 名を出さない。 CLI の書き方を出す。"""
        with pytest.raises(FileNotFoundError) as exc:
            pp._resolve_gmx("definitely-not-gmx")
        text = str(exc.value)
        assert "--gmx" in text
        assert "gmxcudaenv" not in text


class TestNojumpWithFallbackHelper:
    """`nojump_with_fallback` —— 退避の判断を 1 か所に持つ。

    `gen_for_udf` と `gro2udf --trajectory` の両方がこれを使う。
    2 か所に書くと、 片方だけ直して**古い gmx で片方だけ詰む**ことになる。
    """

    TPX = ("Fatal error:\n"
           "reading tpx file (x.tpr) version 138 with version 119 program")

    @pytest.fixture
    def refusing_gmx(self, monkeypatch):
        seen = []

        def _nojump(*, trajectory, tpr, output=None, group="System", ndx=None,
                    gmx="gmx"):
            seen.append((str(tpr), gmx))
            if str(tpr).endswith(".tpr"):
                raise pp.GmxError(cmd=["gmx"], returncode=1, stdout="",
                                  stderr=TestNojumpWithFallbackHelper.TPX)
            return output or "out.xtc"

        monkeypatch.setattr(pp, "nojump", _nojump)
        return seen

    def test_falls_back_and_reports_it(self, tmp_path, refusing_gmx):
        gro = tmp_path / "x.gro"
        gro.write_text("")
        out, used = pp.nojump_with_fallback(
            trajectory="t.xtc", reference=tmp_path / "x.tpr", fallback=gro)
        assert used == gro
        assert [r.rsplit("/", 1)[-1] for r, _ in refusing_gmx] == \
            ["x.tpr", "x.gro"]

    def test_no_fallback_offered_means_the_error_stands(self, tmp_path,
                                                        refusing_gmx):
        with pytest.raises(pp.GmxError):
            pp.nojump_with_fallback(trajectory="t.xtc",
                                    reference=tmp_path / "x.tpr")

    def test_other_errors_are_not_swallowed(self, tmp_path, monkeypatch):
        """退避条件は tpx の版違いだけ。 壊れた入力を成功にしない。"""
        def _nojump(**kw):
            raise pp.GmxError(cmd=["gmx"], returncode=1, stdout="",
                              stderr="Fatal error:\nAtom C not found")
        monkeypatch.setattr(pp, "nojump", _nojump)
        gro = tmp_path / "x.gro"
        gro.write_text("")
        with pytest.raises(pp.GmxError):
            pp.nojump_with_fallback(trajectory="t.xtc",
                                    reference=tmp_path / "x.tpr", fallback=gro)

    def test_gmx_path_is_passed_through(self, tmp_path, refusing_gmx):
        gro = tmp_path / "x.gro"
        gro.write_text("")
        pp.nojump_with_fallback(trajectory="t.xtc", reference=gro,
                                gmx="/opt/gmx")
        assert refusing_gmx[0][1] == "/opt/gmx"


class TestGro2udfPrepareNojumpOptions:
    def test_gmx_option_exists_and_defaults(self):
        """gmx を PATH に出せない環境のために --gmx が要る。"""
        from abmptools.gro2udf.cli import _from_top_parser

        args = _from_top_parser().parse_args(["a.top", "b.gro"])
        assert args.gmx == "gmx"
        args = _from_top_parser().parse_args(
            ["a.top", "b.gro", "--gmx", "/opt/gmx"])
        assert args.gmx == "/opt/gmx"

    def test_tpr_is_optional(self):
        """--tpr 無しでも通る (位置引数の .gro を reference にする)。"""
        from abmptools.gro2udf.cli import _from_top_parser

        args = _from_top_parser().parse_args(["a.top", "b.gro"])
        assert args.tpr_path is None

    def test_the_flag_names_the_action_not_the_input(self):
        """フラグは 1 本 `--skip-nojump` だけ。 既定は「走らせる」。

        ここは 2 度名前を変えている。 残す名前の条件は
        **どの場面で打っても嘘にならないこと**:

        - `--no-prepare-nojump`: 既定 ON だと実際に打たれるのは否定形で、
          「nojump の準備をしないで」は回りくどい
        - `--already-nojump`: 「入力はもう nojump 済みだ」と**入力の性質を
          主張**してしまう。 **済んでいなくても意図して飛ばすこと**は
          ある (gmx が無い / 別の後処理で通す / 割れたままを見たい)。
          そのときこれを書かせるのは嘘を書かせることになる
        - `--skip-nojump`: **動作だけ**を述べるので、 どちらの場合も正しい

        いずれも未リリースのまま置き換えたので alias は残していない。
        3 つとも受け付けないことをここで固定する —— 残っていると
        「通ったのに効いていない」という一番たちの悪い形になる。
        """
        from abmptools.gro2udf.cli import _from_top_parser

        parser = _from_top_parser()
        assert parser.parse_args(["a.top", "b.gro"]).skip_nojump is False
        assert parser.parse_args(
            ["a.top", "b.gro", "--skip-nojump"]).skip_nojump is True

        for gone in ("--prepare-nojump", "--no-prepare-nojump",
                     "--already-nojump"):
            with pytest.raises(SystemExit):
                _from_top_parser().parse_args(["a.top", "b.gro", gone])


class TestGro2udfRunsNojumpByDefault:
    """`--trajectory` を渡したら、 既定で `-pbc nojump` を通す。

    **生の `.xtc` をそのまま渡した人が、何も指定せずに正しい UDF を得る**
    ためのもの。 割れた分子は OCTA viewer で開いて初めて分かるので、
    既定が OFF だと「気付ける人しか気付けない」形になっていた。

    既定 ON にできるのは **nojump が冪等**だから —— 既に nojump 済みの
    軌跡に掛け直しても座標は変わらない (PVA 30 分子 2250 原子 x 6 frame で
    実測、 max |dr| = 0.0000 A)。 `gen_for_udf` の出力を渡す既存の流れは
    壊れない。

    引き換えに **`--trajectory` を使うと gmx が要る**ようになった。
    gro2udf はそれまで gmx を一切呼ばない変換器だったので、 前提が変わる。
    `--trajectory` が無いときは今までどおり gmx に触れない。
    """

    @pytest.fixture
    def spy(self, tmp_path, monkeypatch):
        """nojump と書き出しを差し替えて、 呼ばれ方だけを見る。"""
        from abmptools.gro2udf import top_exporter

        calls = {"nojump": [], "export": []}

        def _nojump_with_fallback(*, trajectory, reference, fallback=None,
                                  gmx="gmx", **kw):
            calls["nojump"].append({"trajectory": str(trajectory),
                                    "reference": str(reference),
                                    "gmx": gmx})
            return tmp_path / "nojump.xtc", None

        class _Exporter:
            def export(self, top_path, gro_path, template_path, out_path, **kw):
                calls["export"].append(kw)

        monkeypatch.setattr(pp, "nojump_with_fallback", _nojump_with_fallback)
        monkeypatch.setattr(top_exporter, "TopExporter", _Exporter)
        monkeypatch.chdir(tmp_path)
        return calls

    @staticmethod
    def _run(*extra):
        from abmptools.gro2udf.cli import _run_from_top

        _run_from_top(["gro2udf", "--from-top", "a.top", "b.gro", *extra])

    def test_a_trajectory_goes_through_nojump_without_being_asked(self, spy):
        self._run("--trajectory", "md.xtc")
        assert len(spy["nojump"]) == 1
        assert spy["nojump"][0]["trajectory"] == "md.xtc"
        # --tpr 省略時の reference は位置引数の .gro。
        assert spy["nojump"][0]["reference"] == "b.gro"
        # 変換に渡るのは nojump 後の軌跡であること。
        assert spy["export"][0]["trajectory_path"].endswith("nojump.xtc")

    def test_skip_nojump_skips_it(self, spy):
        """飛ばすと言われたら飛ばす。 gmx を要求しない。"""
        self._run("--trajectory", "md.xtc", "--skip-nojump")
        assert spy["nojump"] == []
        assert spy["export"][0]["trajectory_path"] == "md.xtc"

    def test_without_a_trajectory_gmx_is_never_touched(self, spy):
        """topology だけの変換に gmx を要求しない。"""
        self._run()
        assert spy["nojump"] == []
        assert spy["export"][0]["trajectory_path"] is None

    def test_skip_nojump_without_a_trajectory_stops(self, spy):
        """`--trajectory` に対する指定なので、 軌跡が無いのは書き間違い。

        黙って通すと、 **`--trajectory` を書き忘れた人に topology だけの
        UDF が出て**、 しかも成功して見える。
        """
        with pytest.raises(RuntimeError, match="--skip-nojump"):
            self._run("--skip-nojump")
        assert spy["nojump"] == []

    def test_gmx_option_reaches_the_default_run(self, spy):
        self._run("--trajectory", "md.xtc", "--gmx", "/opt/gmx")
        assert spy["nojump"][0]["gmx"] == "/opt/gmx"

    def test_a_missing_gmx_says_which_flag_turns_it_off(self, tmp_path,
                                                        monkeypatch):
        """gmx が無い機で、 **何を止めれば通るのか**を言うこと。

        既定で走るようになった段なので、 「gro2udf は gmx を呼ばない
        変換器」という以前の理解のままだと、 エラーを読んでも次の手が
        分からない。
        """
        from abmptools.gro2udf import top_exporter

        def _boom(**kw):
            raise FileNotFoundError("gmx executable not found: gmx")

        class _Exporter:
            def export(self, *a, **kw):                     # pragma: no cover
                raise AssertionError("変換まで進んではいけない")

        monkeypatch.setattr(pp, "nojump_with_fallback", _boom)
        monkeypatch.setattr(top_exporter, "TopExporter", _Exporter)
        monkeypatch.chdir(tmp_path)

        with pytest.raises(RuntimeError) as exc:
            self._run("--trajectory", "md.xtc")
        text = str(exc.value)
        assert "--skip-nojump" in text
        assert "--gmx" in text
        assert "gmx executable not found" in text       # 元の理由も残す


def test_the_public_surface_matches_what_the_docs_send_people_to():
    """`docs/gro2udf.md` が案内する名前は `abmptools.trajectory` から入ること。

    `gro2udf` の CLI は `--edr` と `-pbc nojump` を
    `abmptools.trajectory` に委譲している。API から同じことをしたい人には
    docs がその 2 つを案内するので、**`.postprocess` を直に触らせない**。
    `nojump_with_fallback` は「tpr の退避をどう判断するか」を 1 か所に
    置いた関数で、そこへ案内しておきながら import できない状態だった。
    """
    import abmptools.trajectory as tr

    for name in ("gmx_energy", "nojump", "nojump_with_fallback",
                 "count_frames", "skip_for_max_frames", "gen_for_udf"):
        assert name in tr.__all__, f"{name} が __all__ に無い"
        assert hasattr(tr, name), f"{name} を import していない"

    missing = [n for n in tr.__all__ if not hasattr(tr, n)]
    assert not missing, f"__all__ にあるのに存在しない: {missing}"


class TestGro2udfNojumpGoesNextToTheOutput:
    """`-pbc nojump` の書き出しは UDF の隣。 入力の軌跡の隣には書かない。

    以前は ``<input>_nojump.xtc`` を入力の隣に書いていて、 出力先を別に
    指定していても、 共有のデータ置き場 (書いてほしくない場所) に
    ファイルができた。 偽の gmx で ``trjconv`` を本当に走らせ、 入力の
    フォルダを読み取り専用にしたうえで中身が変わらないことを見る。
    """

    @pytest.fixture
    def fake_gmx(self, tmp_path):
        """``trjconv -f A -o B`` を A -> B のコピーとして演じる偽の gmx。"""
        import stat
        import sys

        bindir = tmp_path / "bin"
        bindir.mkdir()
        exe = bindir / "gmx"
        exe.write_text(
            "#!{}\n"
            "import shutil, sys\n"
            "a = sys.argv[1:]\n"
            "shutil.copyfile(a[a.index('-f') + 1], a[a.index('-o') + 1])\n"
            .format(sys.executable))
        exe.chmod(exe.stat().st_mode | stat.S_IXUSR)
        return str(exe)

    def test_the_input_folder_is_not_written_to(self, tmp_path, fake_gmx,
                                                monkeypatch, capsys):
        import os
        import stat

        from abmptools.gro2udf import top_exporter
        from abmptools.gro2udf.cli import _run_from_top

        seen = {}

        class _Exporter:
            def export(self, top_path, gro_path, template_path, out_path, **kw):
                seen["trajectory_path"] = kw["trajectory_path"]

        monkeypatch.setattr(top_exporter, "TopExporter", _Exporter)

        data = tmp_path / "shared_data"
        data.mkdir()
        for name in ("a.top", "b.gro", "md.xtc"):
            (data / name).write_text("x\n")
        outdir = tmp_path / "out"
        outdir.mkdir()
        before = sorted(os.listdir(data))
        data.chmod(stat.S_IRUSR | stat.S_IXUSR)       # 読み取り専用
        try:
            _run_from_top(["gro2udf", "--from-top", str(data / "a.top"),
                           str(data / "b.gro"),
                           "--trajectory", str(data / "md.xtc"),
                           "--gmx", fake_gmx, "--ff", "",
                           "--out", str(outdir / "sys.udf")])
        finally:
            data.chmod(stat.S_IRWXU)
        assert sorted(os.listdir(data)) == before
        prepared = outdir / "md_nojump.xtc"
        assert prepared.is_file()
        assert seen["trajectory_path"] == str(prepared.resolve())
        out = capsys.readouterr().out
        assert "Prepared (-pbc nojump): {}".format(prepared.resolve()) in out
