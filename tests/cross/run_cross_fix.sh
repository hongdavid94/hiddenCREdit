#!/bin/bash -l
# run_cross_fix.sh <out_dir> -- R vs Python for the 2026-11-25 engine fix, on a SCRATCH COPY of the repository
# ($TMPDIR; the live r/ and config/ are not touched): fixtures once; the default cross config 3 times (determinism and
# the SuSiE PIP check); the fix cases (bound, shared, tied, seeded) once. Outputs under <out_dir>.
LIVE=${CROSS_LIVE:?set CROSS_LIVE to the live repository}; OUT=${1:?out dir}
S=${CROSS_SCRATCH:-${TMPDIR:-/tmp}/hc_scratch_$$}; mkdir -p $S $OUT
[ -n "$CROSS_SCRATCH" ] || rsync -a --exclude output --exclude .git --exclude local --exclude __pycache__ $LIVE/ $S/
source /usr/local/lmod/8.7.12/init/bash; module load gcc/12.2.0 R/4.5.2
export LD_PRELOAD="$(g++ -print-file-name=libstdc++.so.6)" R_LIBS_USER=/projectnb/cepinet/users/shong852/env/env_R_4.5.2
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NSLOTS=1 PYTHONPATH=$S/python/src
PY=/projectnb/cepinet/users/shong852/env/env_py_hiddencredit/bin/python; H=$S/tests/cross
Rscript $S/tools/sync_shared.R && Rscript $S/tools/sync_shared.R --check
$PY -c "import hiddencredit, sys; print('python package from', hiddencredit.__file__)"
Rscript $H/gen_fixtures.R $OUT 300 7 3
for i in 1 2 3; do
  Rscript $H/run_r.R $OUT/rep$i/r $H/cross_config.yaml $OUT/windows 1,3 > $OUT/rep$i.r.log 2>&1; echo "R exit $?"
  $PY -X faulthandler $H/run_py.py $OUT/rep$i/py $H/cross_config.yaml $OUT/windows 1,3 > $OUT/rep$i.py.log 2>&1; echo "python exit $?"
  $PY $H/compare.py $OUT/rep$i/r $OUT/rep$i/py $OUT/rep$i.report.json > $OUT/rep$i.compare.txt
  echo "== rep $i"; tail -14 $OUT/rep$i.compare.txt; grep -c "^OK" $OUT/rep$i.compare.txt; grep "^BAD" $OUT/rep$i.compare.txt | cut -c1-300 || true
done
echo "== determinism: R rep1 vs R rep2, Python rep1 vs Python rep2"
$PY $H/compare.py $OUT/rep1/r $OUT/rep2/r $OUT/det_r.json | tail -14
$PY $H/compare.py $OUT/rep1/py $OUT/rep2/py $OUT/det_py.json | tail -14
echo "== fix cases"
Rscript $H/run_r.R $OUT/fix/r $H/cross_config_fix.yaml $OUT/windows 1,3 > $OUT/fix.r.log 2>&1; echo "R exit $?"
$PY -X faulthandler $H/run_py.py $OUT/fix/py $H/cross_config_fix.yaml $OUT/windows 1,3 > $OUT/fix.py.log 2>&1; echo "python exit $?"
$PY $H/compare.py $OUT/fix/r $OUT/fix/py $OUT/fix.report.json > $OUT/fix.compare.txt
tail -14 $OUT/fix.compare.txt; grep -c "^OK" $OUT/fix.compare.txt; grep "^BAD" $OUT/fix.compare.txt | cut -c1-300 || true
grep -h "WARNING" $OUT/fix.r.log | sort | uniq -c; grep -h "WARNING" $OUT/fix.py.log | sort | uniq -c
[ -n "$CROSS_SCRATCH" ] || rm -rf $S
