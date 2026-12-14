#!/usr/bin/env bash
set -u
cd "$(dirname "$0")"
mkdir -p run_logs
runs=(
  "10m-ours_reduction 10"
  "20m-ours_reduction 20"
  "30m-ours_reduction 30"
  "40m-ours_reduction 40"
  "50m-ours_reduction 50"
  "60m-ours_reduction 60"
  "70m-ours_reduction 70"
  "80m-ours_reduction 80"
  "90m-ours_reduction 90"
  "100m-ours_reduction 100"
  "30m-ours_reduction_default 30"
  "20m-ours_reduction_suite 20"
)
fail=0
for entry in "${runs[@]}"; do
  set -- $entry
  r=$1; m=$2
  echo "=== $r (M$m) ==="
  if julia --project=. --startup-file=no plot_run_hdf5.jl "$r" "$m" > "run_logs/$r.log" 2>&1; then
    echo "OK   $r"
  else
    echo "FAIL $r (see run_logs/$r.log)"
    tail -5 "run_logs/$r.log"
    fail=$((fail+1))
  fi
done
echo "done: $fail failures"
exit $fail
