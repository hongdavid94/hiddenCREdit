#!/bin/bash -l
# real_chr22.sh <out_dir> -- code-path / equivalence check on a few real chr22 windows (outputs stay in <out_dir>; never commit).
set -e
HERE=${CROSS_HERE:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}; ROOT=$(cd "$HERE/../.." && pwd); OUT=${1:?out dir}
source /usr/local/lmod/8.7.12/init/bash; module load gcc/12.2.0 R/4.5.2
export LD_PRELOAD="$(g++ -print-file-name=libstdc++.so.6)" R_LIBS_USER=/projectnb/cepinet/users/shong852/env/env_R_4.5.2
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NSLOTS=1
PY=${PY:-/projectnb/cepinet/users/shong852/env/env_py_hiddencredit/bin/python}; PATHS=$ROOT/config/paths_scc_example.yaml
mkdir -p $OUT
Rscript $HERE/real_chr22_r.R $OUT $PATHS
$PY $HERE/real_chr22_py.py $OUT $PATHS
# the three models + finemap + held-out (chr22 only has no held-out split: use the cross config's fit/outputs) on these windows
sed -e '/^label_sources:/d' -e '/kosoy: {table: cres/d' -e 's/fit: {max_iter: 15}/fit: {max_iter: 3}/' -e 's/heldout: {chrs: \[chr2, chr3\], B: 200}/heldout: {chrs: [chr22], B: 50}/' $HERE/cross_config.yaml > $OUT/real_cfg.yaml
CUT=$($PY -c "import pandas as pd; c = pd.read_csv('$OUT/windows_r/cre.tsv', sep='\t'); print(int(c.centre.quantile(0.7)))")
printf 'split:\n  primary: {test_chr: [], test_ranges: ["chr22:%s-60000000"]}\n' $CUT >> $OUT/real_cfg.yaml
printf 'tf_group\tfamily\n' > $OUT/windows_r/family_map.tsv
Rscript -e "pkgload::load_all('$ROOT/r', quiet = TRUE); ov <- list(paths = list(root = '$OUT/r', output = 'output', window_exchange = '$OUT/windows_r'), states = list(theta_family_map = '$OUT/windows_r/family_map.tsv')); run_models('$OUT/real_cfg.yaml', overrides = ov, paths_file = '$PATHS')" > $OUT/r_fit.log 2>&1
$PY -c "import hiddencredit as hc; ov = {'paths': {'root': '$OUT/py', 'output': 'output', 'window_exchange': '$OUT/windows_r'}, 'states': {'theta_family_map': '$OUT/windows_r/family_map.tsv'}}; hc.run_models('$OUT/real_cfg.yaml', overrides=ov, paths_file='$PATHS')" > $OUT/py_fit.log 2>&1
$PY $HERE/compare.py $OUT/r $OUT/py $OUT/report.json | tee $OUT/compare.txt
