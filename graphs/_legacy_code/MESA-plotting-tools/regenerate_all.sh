#!/usr/bin/env bash
set -u
cd "$(dirname "$0")"
echo "=== batch: 12 ours/default/suite runs ==="
bash run_all_plots.sh
echo "=== density-inversion variant: M100 ==="
julia --project=. --startup-file=no microphysics/density_inversion_variant/plot_m100_density_inversions.jl > run_logs/density_inversion_M100.log 2>&1
rc=$?
if [ $rc -eq 0 ]; then
  echo "OK   density_inversion M100"
else
  echo "FAIL density_inversion M100 (see run_logs/density_inversion_M100.log)"
  tail -10 run_logs/density_inversion_M100.log
fi
exit $rc
