#!/usr/bin/env bash
# 以固定 commit 的 PyEEPAS 重跑義大利流程；輸出與 log 留在 data/cache/experiments/（不進版控）。
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
SRC=${PYEEPAS_SRC:-$ROOT/data/cache/upstream/PyEEPAS_3bc8b258}
OUT=${1:-$ROOT/data/cache/experiments/pyeepas_italy_3bc8b258}
PY=$ROOT/data/cache/research_env/venv_pyeepas/bin/python  # Python 3.10 + numba 0.60：3.12／3.13 會在 fit_aftershock_params 觸發 numba 平行化編譯錯誤
C=config_italy_reproduce.json
mkdir -p "$OUT"; cd "$SRC"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=${NUMBA_NUM_THREADS:-10} MPLBACKEND=Agg
{ date; git rev-parse HEAD; sha256sum $C data/*.mat; "$PY" -V; "$PY" -c "import numba,numpy,scipy;print(numba.__version__,numpy.__version__,scipy.__version__)"; } > "$OUT/provenance.txt"; cp $C "$OUT/"
step(){ local n=$1; shift; echo "=== $n $(date +%T)"; /usr/bin/time -f "$n %es maxrss=%MKB" "$PY" "$@"; }
{
 step ppe_learning ppe_learning.py --config $C --ppe-ref-mag mT
 step aftershock fit_aftershock_params.py --config $C --ppe-ref-mag mT --target-mag mT
 step eepas_learning eepas_learning_auto_boundary.py --config $C --three-stage --ppe-ref-mag mT --max-rounds 1
 step ppe_forecast ppe_make_forecast.py --config $C --ppe-ref-mag mT
 step eepas_forecast eepas_make_forecast.py --config $C --ppe-ref-mag mT
 echo "=== DONE $(date +%T)"
} > "$OUT/run.log" 2>&1
cp -r results_italy_reproduce "$OUT/"
