#!/bin/bash
#
# トラジェクトリから等間隔にフレームを切り出し、gmxpdbs-foropt/ に .gro で置く。
#
# 実行例:
#   bash 1_trajsep.sh -f traj.xtc -s system.gro
#   bash 1_trajsep.sh -f traj.xtc -s system.gro --group System --skip 50
#   bash 1_trajsep.sh -f traj.xtc -s system.gro --show    # 設定だけ見る
#
# 系ごとの値は冒頭のブロックが既定。コマンドラインで渡した値が優先される
# (2_optmask-frame.sh と同じ)。使える引数は -h で出る。

##################
sepindexname="!Ion" #!Ion, System
skipinterval=100
################

indexfile='index.ndx'
dir='gmxpdbs-foropt'
begintime=''
endtime=''

usage() {
    cat >&2 <<'USAGE'
usage: 1_trajsep.sh -f <traj> -s <gro> [options]

  -f <traj>           切り出すトラジェクトリ (.xtc / .trr)
  -s <gro>            構造 (原子の並びと名前に使う)

系ごとの指定 (スクリプトを書き換えず、ここで渡せる):
  -n <index.ndx>      群の定義 (既定 index.ndx)
  --group <name>      切り出す群の名前 (既定 "!Ion"。イオンを残すなら System)
  --skip  <n>         n フレームごとに 1 枚 (既定 100。10 ps 保存なら 1 ns ごと)
  --begin <ps>        この時刻より前を使わない (gmx trjconv -b)
  --end   <ps>        この時刻より後を使わない (gmx trjconv -e)
  --out   <dir>       置き先 (既定 gmxpdbs-foropt。あれば <dir>.bak.<日時> に移す)
  --show              何もせず、解決後の設定だけを表示する

切り出した .gro の番号は時刻ではなく、間引いた後の通し番号 (0, 1, 2, ...)。
USAGE
    exit 1
}

if [ $# = 0 ]; then
    echo "error! please input argument -f and -s" >&2
    usage
fi

traj=""; inigro=""; mode="run"
while [ $# -gt 0 ]
do
    case $1 in
        -f) traj=${2:-};   shift 2;;
        -s) inigro=${2:-}; shift 2;;
        -n) indexfile=${2:-}; shift 2;;
        --group) sepindexname=${2:-}; shift 2;;
        --skip)  skipinterval=${2:-}; shift 2;;
        --begin) begintime=${2:-}; shift 2;;
        --end)   endtime=${2:-};   shift 2;;
        --out)   dir=${2:-};       shift 2;;
        --show)  mode="show"; shift;;
        -h|--help) usage;;
        *) echo "unknown option: $1" >&2; usage;;
    esac
done

if [ -z "$traj" ];then
    echo "option f was NOT given, exit." >&2
    exit 1
fi

if [ -z "$inigro" ];then
    echo "option s was NOT given, exit." >&2
    exit 1
fi

case "${skipinterval}" in
    *[!0-9]*|''|0) echo "--skip は 1 以上の整数で (今: '${skipinterval}')。" >&2; exit 1;;
esac
for v in begintime endtime; do
    case "${!v}" in
        '') ;;
        *[!0-9.]*) echo "--${v%time} は ps の数で (今: '${!v}')。" >&2; exit 1;;
    esac
done
if [ -z "${sepindexname}" ]; then
    echo "--group が空。" >&2
    exit 1
fi

trange=""
[ -n "${begintime}" ] && trange="${trange} -b ${begintime}"
[ -n "${endtime}" ]   && trange="${trange} -e ${endtime}"

echo "--- 設定 ---"
echo "  traj  : ${traj}"
echo "  gro   : ${inigro}"
echo "  index : ${indexfile}  (群 \"${sepindexname}\")"
echo "  skip  : ${skipinterval}${trange:+  (${trange# })}"
echo "  out   : ${dir}"

if [ "${mode}" = "show" ]; then
    exit 0
fi

# 群の名前が index に無いと、trjconv は対話の入力を読み切って落ちるか、
# 名前の一部が当たる別の群を選ぶ。先に名前で照合する。
if [ ! -f "${indexfile}" ]; then
    echo "Error: ${indexfile} が無い (gmx make_ndx で作る)。" >&2
    exit 1
fi
case "${sepindexname}" in
    *[!0-9]*) _bynum=false;;
    *) _bynum=true;;      # 番号で渡したときは照合しない
esac
if ! ${_bynum} && ! awk -v g="${sepindexname}" '
        /^\[/ { s=$0; sub(/^\[ */, "", s); sub(/ *\] *$/, "", s); if (s == g) f=1 }
        END { exit !f }' "${indexfile}"; then
    echo "Error: 群 \"${sepindexname}\" が ${indexfile} に無い。ある群:" >&2
    grep '^\[' "${indexfile}" | tr -d '[]' | sed 's/^ */    /' >&2
    exit 1
fi
for f in "${traj}" "${inigro}"; do
    if [ ! -f "${f}" ]; then
        echo "Error: ${f} が無い。" >&2
        exit 1
    fi
done

# セパレート
function separate() {
#step0 create .gro for each step
curtime=$(date "+%Y%m%d-%H%M")
if [ -d $dir ]; then
    echo "Backoff! old $dir is renamed to ${dir}.bak.${curtime}"
    mv $dir $dir.bak.${curtime}
    sleep 1
fi

# 作業用ディレクトリの作成
mkdir -p $dir

gmx trjconv -f ${traj} -o ${traj%.*}_.gro -s ${inigro} -skip ${skipinterval} ${trange} -sep -n ${indexfile} << EOF
${sepindexname}
EOF
rc=$?
if [ $rc -ne 0 ]; then
    echo "Error: gmx trjconv が終了コード ${rc} で止まった。" >&2
    exit $rc
fi

# 各種ファイルの移動とコピー (次の段で使うもの。無いものは飛ばす)
mv ${traj%.*}_*.gro $dir
for pat in '*.prmtop' '*.itp' '*.top' '*.mdp'; do
    for f in $pat; do
        [ -f "$f" ] && cp "$f" $dir
    done
done
n=$(ls -1 $dir/*.gro 2>/dev/null | wc -l)
for pat in prmtop mdp; do
    ls $dir/*.${pat} >/dev/null 2>&1 || echo "[note] *.${pat} が無い (次の 2_optmask-frame.sh で要る)"
done

echo "$dir/*.gro was generated (${n} 枚)."
}

separate
