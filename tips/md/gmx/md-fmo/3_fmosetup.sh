#!/bin/bash

### setting ###
templatepdb='egfr-HYZ_pr_xxx_fmo_mask.pdb'
method='MP2'
basis='6-31G*'

ndigits=1
memory=7000
np=1

fgkflag=true
runsh='setupv1dd2024-bulk.sh' # fmogw なら runabfmogw.sh

starttime=0
endtime=4
interval=1

sortflag=false
sortlig='1H8'
sortsolv='SOL'

Ligchargeflag=false
ligand='1H8'
chgval=1

target=''        # ABINIT-MP の版。付けると各フレームの .inp も書く (例 rev23, v1dd2026)
pointcharge=''   # 点電荷にする残基と電荷 (例 'NA 1'、複数は 'NA 1 CL -1')
################

# 冒頭の値が既定。コマンドラインで渡した値が優先される (2_optmask-frame.sh と同じ)。
usage() {
    cat >&2 <<'USAGE'
usage: 3_fmosetup.sh [options]     (<head>-optedpdb/ の中で流す)

系ごとの指定 (スクリプトを書き換えず、ここで渡せる):
  --template <pdb>    液滴の名前の型。フレーム番号の所を xxx に
                      (例 egfr-HYZ_pr_xxx_fmo_mask.pdb)。冒頭の型に当たる
                      液滴が無く、カレントの *_<番号>_fmo_mask.pdb の頭が
                      1 つに決まるときは、それを使う
  --frames <s:e[:i]>  ajf を作るフレーム番号 (例 0:4:1)
  --ndigits <n>       番号の桁数 (0 埋め。既定 1 = 埋めない)
  --method <name>     既定 MP2
  --basis  <name>     既定 6-31G*
  --memory <MB>       1 プロセスあたり (既定 7000)
  --np <n>            ajf の NP (既定 1)
  --fugaku            富岳のバルクジョブの台本を作る (fgkflag=true)
  --no-fugaku         4_batchrun.sh を作る (fgkflag=false。fmogw・計算サーバ)
  --runsh <file>      投入の台本 (既定は --fugaku なら *bulk.sh、他は runabfmogw.sh)
  --sort <lig> <solv> 溶媒の間に入ったリガンドを並べ替える (sortflag=true)
  --ligcharge <name> <charge>  リガンドの電荷 (Ligchargeflag=true)
  --target <版>       各フレームの ajf の隣に、その版の ABINIT-MP にそのまま渡せる
                      .inp も書く (python -m abmptools.ajf2inp --list で一覧)
  --pointcharge <res> <charge>  残基を点電荷にする (PointCharge と Rsolv res=0.0)。
                      繰り返し可。点電荷を読む版の --target と組で使う
  --show              何もせず、解決後の設定と使う液滴だけを表示する
USAGE
    exit 1
}

mode="run"
_runsh_given=false
while [ $# -gt 0 ]
do
    case $1 in
        --template) templatepdb=${2:-}; _template_given=true; shift 2;;
        --frames)
            IFS=: read -r starttime endtime interval <<<"${2:-}"
            interval=${interval:-1}
            case "${starttime}${endtime}${interval}" in
                *[!0-9]*|'') echo "--frames は s:e[:i] の形で。" >&2; usage;;
            esac
            shift 2;;
        --ndigits) ndigits=${2:-}; shift 2;;
        --method)  method=${2:-};  shift 2;;
        --basis)   basis=${2:-};   shift 2;;
        --memory)  memory=${2:-};  shift 2;;
        --np)      np=${2:-};      shift 2;;
        --fugaku)    fgkflag=true;  shift;;
        --no-fugaku) fgkflag=false; shift;;
        --runsh)   runsh=${2:-}; _runsh_given=true; shift 2;;
        --sort)    sortflag=true; sortlig=${2:-}; sortsolv=${3:-}; shift 3;;
        --ligcharge) Ligchargeflag=true; ligand=${2:-}; chgval=${3:-}; shift 3;;
        --target)  target=${2:-}; shift 2;;
        --pointcharge) pointcharge="${pointcharge} ${2:-} ${3:-}"; shift 3;;
        --show) mode="show"; shift;;
        -h|--help) usage;;
        *) echo "unknown option: $1" >&2; usage;;
    esac
done

for v in ndigits memory np; do
    case "${!v}" in
        *[!0-9]*|''|0) echo "--${v} は 1 以上の整数で (今: '${!v}')。" >&2; exit 1;;
    esac
done
if [ "${interval}" = 0 ]; then
    echo "--frames の間隔は 1 以上で。" >&2; exit 1
fi

# --no-fugaku / --fugaku だけを渡したときは、投入の台本の既定もそちらに合わせる。
# 冒頭の runsh は富岳の名前なので、そのままだと fmogw の流れで富岳の台本を探す。
if ! ${_runsh_given}; then
    if "${fgkflag}"; then
        case "${runsh}" in *bulk.sh) ;; *) runsh='setupv1dd2024-bulk.sh';; esac
    else
        case "${runsh}" in *bulk.sh) runsh='runabfmogw.sh';; esac
    fi
fi

case "${templatepdb}" in
    *xxx*) ;;
    *) echo "--template には番号の所に xxx を入れる (今: '${templatepdb}')。" >&2; exit 1;;
esac

# 液滴の名前の型の自動。冒頭の型は配布物の系 (EGFR) の名前なので、別の系の
# -optedpdb で流すと、どの液滴にも当たらないまま generateajf が落ちる。
# 当たらず、カレントの液滴の頭が 1 つに決まるときだけ、それに読み替える。
_frame_name() {  # $1 = 番号
    printf "%s%0${ndigits}d%s" "${templatepdb%xxx*}" "$1" "${templatepdb##*xxx}"
}
if [ ! -f "$(_frame_name ${starttime})" ] && [ -z "${_template_given:-}" ]; then
    _heads=$(ls -1 *_fmo_mask.pdb 2>/dev/null | sed -n 's/^\(.*_\)[0-9][0-9]*\(_fmo_mask\.pdb\)$/\1xxx\2/p' | sort -u)
    if [ "$(printf '%s\n' "${_heads}" | grep -c .)" = 1 ]; then
        echo "[auto] templatepdb を ${_heads} に読み替えた (冒頭は ${templatepdb})"
        templatepdb=${_heads}
    fi
fi

# 作るフレームの液滴が全部あるか。無いフレームがあっても ajfserial は名前を
# 書き換えるだけなので、液滴の無い ajf が出来て投入の後で落ちる。
_missing=""
_n=0
for i in $(seq ${starttime} ${interval} ${endtime}); do
    _n=$((_n + 1))
    f=$(_frame_name $i)
    [ -f "$f" ] || _missing="${_missing} ${f}"
done

echo "--- 設定 ---"
echo "  template : ${templatepdb}"
echo "  frames   : ${starttime}..${endtime} step ${interval}  (${_n} 構造、番号の桁 ${ndigits})"
echo "  method   : ${method}/${basis}  memory ${memory} MB  np ${np}"
echo "  job      : $(${fgkflag} && echo '富岳 (バルクジョブ)' || echo '4_batchrun.sh')  runsh ${runsh}"
${sortflag} && echo "  sort     : ${sortlig} を ${sortsolv} の前へ"
${Ligchargeflag} && echo "  ligcharge: ${ligand} = ${chgval}"
[ -n "${target}" ] && echo "  target   : ${target} (各フレームの .inp も書く)"
[ -n "${pointcharge# }" ] && echo "  pointcharge: ${pointcharge# }"
if [ -n "${pointcharge# }" ] && [ -z "${target}" ]; then
    echo "Error: --pointcharge は点電荷を読む版の --target と組で使う" >&2
    exit 1
fi
if [ -n "${target}" ]; then
    python -m abmptools.ajf2inp --list | awk '{print $1}' | grep -qx -- "${target}" || {
        echo "Error: --target ${target} は無い版。ある版:" >&2
        python -m abmptools.ajf2inp --list | sed 's/^/    /' >&2
        exit 1; }
fi

if [ -n "${_missing}" ]; then
    echo "Error: 液滴が無いフレームがある:" >&2
    for f in ${_missing}; do echo "    ${f}" >&2; done
    echo "       --template / --frames / --ndigits を確かめる。ある液滴:" >&2
    ls -1 *_fmo_mask.pdb 2>/dev/null | head -5 | sed 's/^/    /' >&2
    exit 1
fi

if [ "${mode}" = "show" ]; then
    exit 0
fi

namehead=${templatepdb%.pdb}

# ジョブ投入スクリプトを探して手元へ持ってくる。
#
# 以前はカレントに置いてあることを要求し、無ければ即座に落ちていた。
# 実際には 3_fmosetup.sh を流すのは -optedpdb の中で、投入スクリプトは
# 配布物の一式と一緒に上の階層にある。手で cp させる手順が 1 つ増えるだけで、
# 忘れると理由の分かりにくいエラーになる。
#
# 探す順: カレント -> このスクリプトと同じ場所 -> 上へ 3 階層。
# 見つかったらカレントへ複製する (元は動かさない)。
if [ ! -f "${runsh}" ]; then
  _here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
  for _d in "${_here}" .. ../.. ../../..; do
    if [ -f "${_d}/${runsh}" ]; then
      cp "${_d}/${runsh}" .
      echo "[copy] ${_d}/${runsh} を持ってきた"
      break
    fi
  done
fi

# 名前が違うだけのことがある (setupv1dd2024-bulk.sh / setupbindsv1-*.sh 等)。
# 富岳は *bulk.sh、fmogw は runabfmogw.sh を使うので、fgkflag で候補を絞る。
if [ ! -f "${runsh}" ]; then
  _here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
  if "${fgkflag}"; then _pat='*bulk.sh'; else _pat='runabfmogw.sh'; fi
  _cand=$(ls -1 ${_pat} "${_here}"/${_pat} ../${_pat} ../../${_pat} 2>/dev/null | head -1)
  if [ -n "${_cand}" ]; then
    cp "${_cand}" .
    runsh=$(basename "${_cand}")
    echo "[copy] ${_cand} を使う (runsh を ${runsh} に読み替えた)"
  fi
fi

if [ ! -f "${runsh}" ]; then
  echo "Error: ${runsh} が見つからない。" >&2
  echo "       カレント・スクリプトと同じ場所・上位 3 階層を ${_pat} で探した。" >&2
  echo "       投入スクリプトを置くか、冒頭の runsh= を実名に直すこと。" >&2
  exit 1
fi
echo "runsh = ${runsh}"

# step1 rename CYX to CYS
python -m abmptools.pdbmodify -mode rename -str 'CYX' 'CYS' -i *.pdb
mkdir orig
mv *mask.pdb orig

# step2 sort Res and trivial modify
if "${sortflag}"; then
    python -m abmptools.pdbmodify -i *renamed.pdb -s ${sortlig} ${sortsolv}
else
    python -m abmptools.pdbmodify -i *renamed.pdb
fi
mkdir renamed
mv *renamed.pdb renamed

# step3 generate ajftemplate
genopts=()
"${Ligchargeflag}" && genopts+=(-lc ${ligand} ${chgval})
set -- ${pointcharge}
while [ $# -ge 2 ]; do genopts+=(-pc "$1" "$2"); shift 2; done
if [ -n "${target}" ]; then
    _ajfv=$(python -c "from abmptools import ajf2inp; print(ajf2inp.TARGETS['${target}']['ajfv'])")
    genopts+=(-ajfv ${_ajfv})
fi
python -m abmptools.generateajf -i ${namehead}-renamed-mod.pdb -cmm -mem ${memory} -np ${np} "${genopts[@]}" -basis ${basis} --method ${method} -cpfv 23

# step4 generate serial ajfs
if [ "${basis}" = '6-31G*' ]; then
    basisstr='6-31Gd'
else
    basisstr=${basis}
fi

python -m abmptools.ajfserial -i ${namehead}-renamed-mod-${method}-${basisstr}-nbo.ajf -t ${starttime} ${endtime} ${interval} -str xxx

mkdir ${namehead}-${method}-${basisstr}-fmoset
mv *pdb *ajf ${namehead}-${method}-${basisstr}-fmoset

# step4b .inp for one ABINIT-MP version (the frame ajfs, not the xxx template)
if [ -n "${target}" ]; then
    _tmpl=${namehead}-renamed-mod-${method}-${basisstr}-nbo.ajf
    _frames=$(cd ${namehead}-${method}-${basisstr}-fmoset && ls *.ajf | grep -vx "${_tmpl}")
    (cd ${namehead}-${method}-${basisstr}-fmoset && python -m abmptools.ajf2inp --target ${target} ${_frames}) || {
        echo "Error: .inp を書けなかった (上の ajf2inp の理由を見る)" >&2; exit 1; }
fi

# step5 generate createbachrun.sh
cd ${namehead}-${method}-${basisstr}-fmoset

if "$fgkflag"; then
    bash ../${runsh} ${namehead}-renamed-mod-${method}-${basisstr}-nbo.ajf

else
    echo "#!/bin/bash
    ########
    script=\$1

    stime=\$2
    etime=\$3
    interval=${interval}
    zeropad=${ndigits}
    temp='${namehead}-renamed-mod-${method}-${basisstr}-nbo.ajf'
    ########

    fhead=\${temp%xxx*}
    ftail=\${temp##*xxx}

    for i in \`seq \${stime} \${interval} \${etime}\`
    do
        num=\`printf \"%0\${zeropad}d\" \${i}\`
        bash \${script} \${fhead}\${num}\${ftail}
    done
    " > 4_batchrun.sh
    echo "4_batchrun.sh is generated"
    echo "Next: start calc e.g) bash 4_batchrun.sh ../runabfmogw.sh 0 100"
fi

