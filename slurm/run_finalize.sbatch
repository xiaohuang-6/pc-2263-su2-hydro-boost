#!/bin/bash
#SBATCH -A m5446
#SBATCH -C cpu
#SBATCH -q shared
#SBATCH -t 00:08:00
#SBATCH -n 1
#SBATCH -c 1
#SBATCH --mem=4G
#SBATCH -J pc2263-fin
#SBATCH -o /pscratch/sd/x/xhuang6/physics-commons/gradeC_200/PC-2263/repo/slurm/run_fin.%j.out
#SBATCH -e /pscratch/sd/x/xhuang6/physics-commons/gradeC_200/PC-2263/repo/slurm/run_fin.%j.err

set -euo pipefail
source /pscratch/sd/x/xhuang6/physics-commons/repairs/round8/env.sh
export PYTHONDONTWRITEBYTECODE=1

REPO=/pscratch/sd/x/xhuang6/physics-commons/gradeC_200/PC-2263/repo
cd "$REPO"

echo "=== [1/4] Run Python SymPy / 80-dps Arb theorem scripts ==="
python3 -B scripts/prove_t1.py
python3 -B scripts/prove_t2.py
python3 -B scripts/prove_t3.py
python3 -B scripts/prove_t4.py
python3 -B scripts/prove_t5_audit.py

echo "=== [2/4] Cross-check & fast C++17 double-run determinism ==="
python3 -B scripts/verify_cross_checks.py
TMPD=$(mktemp -d)
./bin/t1_ll_quad "$TMPD/cpp_quad_t1_t3.json"
./bin/t2_q11_boost "$TMPD/q11_boost.json" 11
./bin/t4_lindblad_ed "$TMPD/lindblad_t4.json" 7
./bin/t5_classical_heis "$TMPD/classical_t5.json" 192 3600
for f in cpp_quad_t1_t3.json q11_boost.json lindblad_t4.json classical_t5.json; do
  cmp -s "data/$f" "$TMPD/$f" && echo "DETERMINISTIC $f"
done
rm -rf "$TMPD"

echo "=== [3/4] Build manifest + run 34-test tamper suite ==="
python3 -B scripts/manifest_tool.py build
python3 -B scripts/manifest_tool.py verify
python3 -B tests/test_tamper.py
python3 -B scripts/manifest_tool.py build
python3 -B scripts/manifest_tool.py verify

echo "=== [4/4] Done ==="
date -u
