#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# 20_finish_mvmr.sh
#   Wait for the 250-site outcome cache to finish, then run the multivariable
#   layer, merge the chunks, recompute multiplicity, and run the sensitivity
#   analyses. Logs go to logs/.
# ---------------------------------------------------------------------------
set -uo pipefail
cd "$(dirname "$0")/.."
WORK=$(pwd)
RS="C:/Program Files/R/R-4.5.1/bin/Rscript.exe"
CACHE="output/uvmr_cache_mvmr_250"
NEED=827

echo "[$(date +%H:%M:%S)] waiting for $CACHE to reach $NEED files ..."
while true; do
  n=$(ls "$CACHE"/*.instr.tsv 2>/dev/null | wc -l)
  if [ "$n" -ge "$NEED" ]; then echo "[$(date +%H:%M:%S)] cache complete ($n)"; break; fi
  sleep 120
done

echo "[$(date +%H:%M:%S)] running 03_run_mvmr.R (6 chunks)"
for i in 1 2 3 4 5 6; do
  "$RS" --vanilla scripts/03_run_mvmr.R "" "" "$i" 6 > "logs/mvmr_$i.log" 2>&1 &
done
wait
echo "[$(date +%H:%M:%S)] chunks done"
ls -la output/MVMR_primary_part*.csv 2>/dev/null

echo "[$(date +%H:%M:%S)] merging chunks (03b)"
"$RS" --vanilla scripts/03b_merge_parts.R > logs/mvmr_merge.log 2>&1
echo "exit=$?"

echo "[$(date +%H:%M:%S)] UVMR summary + cross-layer comparison (08)"
"$RS" --vanilla scripts/08_uvmr_summary.R > logs/uvmr_summary.log 2>&1
echo "exit=$?"

echo "[$(date +%H:%M:%S)] sensitivity (05)"
"$RS" --vanilla scripts/05_sensitivity.R > logs/sensitivity.log 2>&1
echo "exit=$?"

echo "[$(date +%H:%M:%S)] manuscript numbers (09)"
"$RS" --vanilla scripts/09_manuscript_numbers.R > logs/numbers.txt 2>&1
echo "exit=$?"

echo "[$(date +%H:%M:%S)] ALL DONE"
