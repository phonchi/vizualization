#!/usr/bin/env bash
# 重負載指令一律經這裡：全域排隊（一次一件）、總記憶體上限 4 GB、不用 swap、低優先權。
# 用法：scripts/heavy.sh <指令...>；上限可用 HEAVY_MEM=6G 調整。已在排隊內的巢狀呼叫直接執行。
set -u
if [ -n "${IN_HEAVY:-}" ]; then exec "$@"; fi
exec 9>/tmp/vizualization-heavy.lock; flock 9
free_mb=$(awk '/MemAvailable/{print int($2/1024)}' /proc/meminfo)
if [ "$free_mb" -lt 5000 ]; then echo "可用記憶體只剩 ${free_mb} MB，不執行" >&2; exit 75; fi
export IN_HEAVY=1 OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 NUMBA_NUM_THREADS=4
systemd-run --user --scope -q -p MemoryMax="${HEAVY_MEM:-4G}" -p MemorySwapMax=0 nice -n 10 "$@" 9>&-
