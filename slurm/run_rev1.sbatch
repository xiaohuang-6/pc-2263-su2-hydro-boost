#!/bin/bash
#SBATCH -A m5446
#SBATCH -C cpu
#SBATCH -q shared
#SBATCH -t 00:08:00
#SBATCH -n 1
#SBATCH -c 1
#SBATCH --mem=4G
#SBATCH -J pc2263-rev1
#SBATCH -o /pscratch/sd/x/xhuang6/physics-commons/gradeC_200/PC-2263/repo/slurm/run_rev1.%j.out
#SBATCH -e /pscratch/sd/x/xhuang6/physics-commons/gradeC_200/PC-2263/repo/slurm/run_rev1.%j.err

set -euo pipefail
source /pscratch/sd/x/xhuang6/physics-commons/repairs/round8/env.sh
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 FLINT_NUM_THREADS=1

REPO=/pscratch/sd/x/xhuang6/physics-commons/gradeC_200/PC-2263/repo
cd "$REPO"

echo "=== [1/3] Re-run updated prove_t3.py (general 5-mode lam_e, lam_e2 + DB checks) ==="
python3 -B scripts/prove_t3.py

echo "=== [2/3] Re-run cross-check + manifest + 34-test tamper suite ==="
python3 -B scripts/verify_cross_checks.py
python3 -B scripts/manifest_tool.py build
python3 -B scripts/manifest_tool.py verify
python3 -B tests/test_tamper.py
python3 -B scripts/manifest_tool.py build
python3 -B scripts/manifest_tool.py verify

echo "=== [3/3] Done ==="
date -u
