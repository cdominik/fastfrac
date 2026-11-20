#!/bin/sh
# FastFrac: build and check one very large aggregate (N up to ~2e9) on a large-memory machine.
# Usage (from the repository):  tools/big_run.sh N OUTDIR [fastfrac options ...]
#   e.g.  nohup tools/big_run.sh 1000000000 /scratch/ff_1e9 --df=1.8 --kf=1.3 --seed=7 &
# Steps: make; check free memory and disk against estimates; build (progress, wall time and
# peak memory in OUTDIR.build.log); bin/fastfrac-check with 1000 centres (OUTDIR/check/check.txt,
# full output in OUTDIR.check.log). N must be written as an integer (1000000000, not 1e9).
# Estimates: builder ~120 bytes/monomer on Linux (measure: run N = 1e8 first, peak RSS x 10),
# checker ~75, files 32 bytes/monomer. Time at D_f 1.8 grows ~N^1.6-2: N = 1e8 about 70 min, 1e9 two to
# five days (run 1e8 first to measure the exponent on your machine).
# FORCE=1 skips the memory and disk checks.
set -e
N="$1"; OUT="$2"
[ -n "$N" ] && [ -n "$OUT" ] || { sed -n '2,11p' "$0"; exit 1; }
shift 2
case "$N" in *[!0-9]*) echo "N must be an integer, e.g. 1000000000"; exit 1;; esac
[ -e "$OUT" ] && { echo "$OUT exists: choose a new directory"; exit 1; }

make
mkdir -p "$(dirname "$OUT")"
need_mem=$(( N * 120 / 1000000000 + 1 ))                    # GB
need_disk=$(( N * 32 / 1000000000 + 1 ))
if [ -r /proc/meminfo ]; then
  avail=$(awk '/MemAvailable/ {print int($2 / 1048576)}' /proc/meminfo)
else
  avail=$(( $(sysctl -n hw.memsize) / 1073741824 ))
fi
disk=$(df -Pk "$(dirname "$OUT")" | awk 'NR == 2 {print int($4 / 1048576)}')
echo "memory: need ~${need_mem} GB, available ${avail} GB;  disk: need ~${need_disk} GB, free ${disk} GB"
if [ "${FORCE:-0}" != 1 ]; then
  [ "$avail" -ge "$need_mem" ] || { echo "not enough memory (FORCE=1 to try anyway)"; exit 1; }
  [ "$disk" -ge "$need_disk" ] || { echo "not enough disk space (FORCE=1 to try anyway)"; exit 1; }
fi

# GNU time (Linux) reports peak memory with -v, BSD time (macOS) with -l
if /usr/bin/time -v true >/dev/null 2>&1; then TIME="/usr/bin/time -v"; else TIME="/usr/bin/time -l"; fi
echo "build: $(date)  bin/fastfrac --n=$N --out=$OUT $*   (log: $OUT.build.log)"
$TIME bin/fastfrac --n="$N" --out="$OUT" --text=no "$@" > "$OUT.build.log" 2>&1
echo "build done: $(date)"
grep -E 'Maximum resident|maximum resident|Elapsed|real' "$OUT.build.log" || true

echo "check: $(date)   (log: $OUT.check.log)"
$TIME bin/fastfrac-check "$OUT" --centres=1000 > "$OUT.check.log" 2>&1
echo "check done: $(date)"
grep -E 'FAIL' "$OUT/check/check.txt" && echo "SOME CHECKS FAILED" || echo "all checks OK"
echo "results: $OUT/check/check.txt"
