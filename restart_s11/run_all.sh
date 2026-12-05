#!/bin/sh
export LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8
# run from the repository root: sh restart_s11/run_all.sh
mkdir -p restart_s11/results
for f in 02_direction_ladder 03_volatility_ladder 09_vol_classifier 10_vol_regime 20_vol_f1 21_vol_gaps 22_return_hybrid 24s_eval; do
  echo "START $f $(date +%H:%M:%S)" >> restart_s11/results/progress.txt
  Rscript restart_s11/$f.R > restart_s11/results/${f}_log.txt 2>&1
  echo "END $f exit=$? $(date +%H:%M:%S)" >> restart_s11/results/progress.txt
done
echo ALLDONE >> restart_s11/results/progress.txt
