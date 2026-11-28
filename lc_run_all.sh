#!/usr/bin/env bash
# Run from the repo root (the folder containing v3_thermo_hess/ and results/).
# Long-running: start with  nohup bash lc_run_all.sh > lc_run.log 2>&1 &   then  tail -f lc_run.log
set -euo pipefail
ulimit -s unlimited 2>/dev/null || true
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}
export OMP_STACKSIZE=${OMP_STACKSIZE:-1G}
command -v xtb >/dev/null || { echo "xtb not on PATH"; exit 1; }
for s in DME Mg_DME3; do [ -f "v3_thermo_hess/$s/geom.xyz" ] || { echo "missing v3_thermo_hess/$s/geom.xyz"; exit 1; }; done
python3 lc_01_multistart.py --n "${N_STARTS:-6}"
python3 lc_02_counterion.py
python3 lc_03_table.py
