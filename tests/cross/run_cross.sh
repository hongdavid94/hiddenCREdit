#!/bin/bash -l
# run_cross.sh <out_dir> [n_windows] [seed] [seeds] -- the cross-language test end to end (needs R with susieR, and the
# Python package). Writes fixtures, runs R and Python, compares every table. Outputs stay under <out_dir> (never commit).
# BU SCC: qsub -P cepinet -pe omp 2 -l h_rt=02:00:00 -j y -o <log> tests/cross/run_cross.sh <out_dir>
set -e
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); [ -f "$HERE/gen_fixtures.R" ] || HERE=${CROSS_HERE:?set CROSS_HERE when the script is copied by qsub}; ROOT=$(cd "$HERE/../.." && pwd)
OUT=${1:?out dir}; N=${2:-300}; SEED=${3:-7}; SEEDS=${4:-1,3}
type module >/dev/null 2>&1 || source /usr/local/lmod/8.7.12/init/bash
module load gcc/12.2.0 R/4.5.2 2>/dev/null || true
export LD_PRELOAD="$(g++ -print-file-name=libstdc++.so.6 2>/dev/null || true)"
export R_LIBS_USER=${CROSS_R_LIBS:-/projectnb/cepinet/users/shong852/env/env_R_4.5.2}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NSLOTS=1
PY=${PY:-/projectnb/cepinet/users/shong852/env/env_py_hiddencredit/bin/python}
mkdir -p $OUT
Rscript $ROOT/tools/sync_shared.R --check
Rscript $HERE/gen_fixtures.R $OUT $N $SEED 3
Rscript $HERE/run_r.R $OUT/r $HERE/cross_config.yaml $OUT/windows $SEEDS > $OUT/r.log 2>&1
$PY $HERE/run_py.py $OUT/py $HERE/cross_config.yaml $OUT/windows $SEEDS > $OUT/py.log 2>&1
$PY $HERE/compare.py $OUT/r $OUT/py $OUT/report.json | tee $OUT/compare.txt
# the real-data code path (window build from genotypes + hits_map) on simulated real-format inputs, in both languages
Rscript $HERE/realformat_r.R $OUT/realformat > $OUT/realformat_r.log 2>&1
$PY $HERE/realformat_py.py $OUT/realformat | tee -a $OUT/compare.txt
# SuSiE: pure Python vs the optional rpy2 backend (susieR itself); rpy2 needs R's own library path
export LD_LIBRARY_PATH=$(Rscript -e 'cat(Sys.getenv("LD_LIBRARY_PATH"))')
$PY $HERE/susie_backends.py $OUT/windows 60 | tee -a $OUT/compare.txt
