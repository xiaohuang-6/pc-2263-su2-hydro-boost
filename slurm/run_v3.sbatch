#!/bin/bash
#SBATCH -A m5446
#SBATCH -C cpu
#SBATCH -q shared
#SBATCH -t 00:08:00
#SBATCH -n 1
#SBATCH -c 1
#SBATCH --mem=4G
#SBATCH -J pc2263-v3
#SBATCH -o /pscratch/sd/x/xhuang6/physics-commons/gradeC_200/PC-2263/repo/slurm/run_v3.%j.out
#SBATCH -e /pscratch/sd/x/xhuang6/physics-commons/gradeC_200/PC-2263/repo/slurm/run_v3.%j.err

set -euo pipefail
source /pscratch/sd/x/xhuang6/physics-commons/repairs/round8/env.sh
export PYTHONDONTWRITEBYTECODE=1

REPO=/pscratch/sd/x/xhuang6/physics-commons/gradeC_200/PC-2263/repo
cd "$REPO"

echo "=== [1/6] Compile ISO C++17 engines (-std=c++17 -O2 -Wall -Wextra -Werror) ==="
mkdir -p bin data results
g++ -std=c++17 -O2 -Wall -Wextra -Werror -o bin/t1_ll_quad src/t1_ll_quad.cpp
g++ -std=c++17 -O2 -Wall -Wextra -Werror -o bin/t2_q11_boost src/t2_q11_boost.cpp
g++ -std=c++17 -O2 -Wall -Wextra -Werror -o bin/t3_mct_spde src/t3_mct_spde.cpp
g++ -std=c++17 -O2 -Wall -Wextra -Werror -o bin/t4_lindblad_ed src/t4_lindblad_ed.cpp
g++ -std=c++17 -O2 -Wall -Wextra -Werror -o bin/t5_classical_heis src/t5_classical_heis.cpp

echo "=== [2/6] Run C++17 benchmarks ==="
./bin/t1_ll_quad data/cpp_quad_t1_t3.json
./bin/t2_q11_boost data/q11_boost.json 11
./bin/t3_mct_spde data/spde_t3.json 96 600
./bin/t4_lindblad_ed data/lindblad_t4.json 7
./bin/t5_classical_heis data/classical_t5.json 192 3600

echo "=== [3/6] Run Python SymPy / 80-dps Arb theorem scripts ==="
python3 -B scripts/prove_t1.py
python3 -B scripts/prove_t2.py
python3 -B scripts/prove_t3.py
python3 -B scripts/prove_t4.py
python3 -B scripts/prove_t5_audit.py

echo "=== [4/6] Cross-check & double-run determinism ==="
python3 -B scripts/verify_cross_checks.py
TMPD=$(mktemp -d)
./bin/t1_ll_quad "$TMPD/cpp_quad_t1_t3.json"
./bin/t2_q11_boost "$TMPD/q11_boost.json" 11
./bin/t3_mct_spde "$TMPD/spde_t3.json" 96 600
./bin/t4_lindblad_ed "$TMPD/lindblad_t4.json" 7
./bin/t5_classical_heis "$TMPD/classical_t5.json" 192 3600
for f in cpp_quad_t1_t3.json q11_boost.json spde_t3.json lindblad_t4.json classical_t5.json; do
  cmp -s "data/$f" "$TMPD/$f" && echo "DETERMINISTIC $f"
done
rm -rf "$TMPD"

echo "=== [5/6] Build manifest + run 34-test tamper suite ==="
python3 -B scripts/manifest_tool.py build
python3 -B scripts/manifest_tool.py verify
python3 -B tests/test_tamper.py
python3 -B scripts/manifest_tool.py build
python3 -B scripts/manifest_tool.py verify

echo "=== [6/6] Done ==="
date -u
