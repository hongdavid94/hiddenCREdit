#!/bin/bash
# run_main.sh -- EXAMPLE for the BU SCC: the whole main run of config/run_main_models.yaml as SGE jobs, in dependency order.
# Every output the project uses comes out of this one launcher (docs/running.md, "Reproduce the main run"):
#   1 windows    the shared window file (z, borrowed LD, classes, delta)                    run_models.qsub STEPS=windows
#   2 fit        one fit per model x held-out fold x seed (semisup6 waits for encode of its fold: it starts from that fit)
#   3 susie      SuSiE-RSS "finemap" (no TF prior); one fit serves every fold (no shared parameters)
#   4 outputs    the module-6 tables of each fold: <table>/<run>/ho_<chr>/ (docs/outputs.md)
#   5 heldout    heldout_results.tsv (held-out log-likelihood of every model vs none)
#   6 handover   one SNP x peak file over all folds: <table>/<run>/<outputs.handover.dir>/ (for WTC11)
# Usage:   bash r/inst/scc/run_main.sh                      submit everything
#          DRY=1 bash r/inst/scc/run_main.sh                print the qsub commands only (check this first)
#          STAGES=outputs,heldout,handover bash r/inst/scc/run_main.sh     tables only, from the fits already on disk
# Settings (environment):
#   CONFIG, PATHS  default config/run_main_models.yaml, config/paths_scc_example.yaml
#   STAGES         default windows,fit,susie,outputs,heldout,handover
#   FOLDS          default chr22,chr16,chr11,chr6,chr1 (must be heldout.chrs of the config, first = outputs.handover.base_split)
#   MODELS         default none,encode,kosoy,semisup6 (hidden6 is left out: it needs the start screen first; see docs/running.md)
#   SEEDS_<model>  seeds of that model, colon-separated (default 1; SEEDS_semisup6 default 1:2)
#   FOLDS_<model>  folds of that model, colon-separated, or "all" (default all; FOLDS_semisup6 default chr22:chr16)
#   DEPENDS        model:prerequisite pairs, colon / comma separated (default semisup6:encode = states.init_from of semisup6)
#   TAG, ENG       job-name parts (default main, modelv1): fits are <TAG>_<ENG>_CRE-<model>_fold-<chr>_s<seed>
#   AFTER          job id(s) every first-stage job waits for (e.g. a window job already running), colon-separated
# Job ids are appended to output/log/<TAG>_run_jobs.txt. The defaults reproduce the main run (2026-11-30): none / encode /
# kosoy on all five folds, semisup6 on chr22 and chr16 (seeds 1, 2; FOLDS_semisup6=all for every fold), SuSiE once.
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); REPO=${REPO:-$(cd "$HERE/../../.." && pwd)}; cd "$REPO"
CONFIG=${CONFIG:-$REPO/config/run_main_models.yaml}; PATHS=${PATHS:-$REPO/config/paths_scc_example.yaml}
STAGES=${STAGES:-windows,fit,susie,outputs,heldout,handover}
FOLDS=${FOLDS:-chr22,chr16,chr11,chr6,chr1}; MODELS=${MODELS:-none,encode,kosoy,semisup6}
DEPENDS=${DEPENDS:-semisup6:encode}; SEEDS_semisup6=${SEEDS_semisup6:-1:2}; FOLDS_semisup6=${FOLDS_semisup6:-chr22:chr16}
TAG=${TAG:-main}; ENG=${ENG:-modelv1}; AFTER=${AFTER:-}; DRY=${DRY:-}
LOG=$REPO/output/log/${TAG}_run_jobs.txt; mkdir -p "$REPO/output/log"
Q=$REPO/r/inst/scc; IFS=, read -ra F <<< "$FOLDS"; IFS=, read -ra M <<< "$MODELS"
has() { [[ ",$STAGES," == *",$1,"* ]]; }
sub() {                                    # sub <name> <hold ids, colon-separated or empty> <qsub args...>
  local name=$1 hold=$2; shift 2
  local h=""; [ -n "$hold" ] && h="-hold_jid ${hold//:/,}"
  if [ -n "$DRY" ]; then echo "qsub -N $name $h $*" >&2; echo "<$name>"
  else qsub -terse -N "$name" $h "$@" | cut -d. -f1; fi
}
V="CONFIG=$CONFIG,PATHS=$PATHS"
joinc() { local IFS=:; echo "$*"; }

w=$AFTER
if has windows; then w=$(sub ${TAG}_${ENG}_windows "$AFTER" -v $V,STEPS=windows $Q/run_models.qsub); fi

declare -A FIT                             # FIT[model_chr] = colon-separated job ids of that model's fits on that fold
ALLFIT=()
if has fit; then
  for ch in "${F[@]}"; do
    order=()                               # models that wait for another (DEPENDS) go last, so their source is submitted first
    for m in "${M[@]}"; do [[ ",${DEPENDS}," == *",$m:"* ]] || order+=("$m"); done
    for m in "${M[@]}"; do [[ ",${DEPENDS}," == *",$m:"* ]] && order+=("$m"); done
    for m in "${order[@]}"; do
      fv="FOLDS_$m"; fm=${!fv:-all}; [ "$fm" = all ] || [[ ":$fm:" == *":$ch:"* ]] || continue
      hold=$w
      for p in ${DEPENDS//,/ }; do
        if [ "${p%%:*}" = "$m" ]; then src=${p#*:}; [ -n "${FIT[${src}_$ch]:-}" ] && hold=$(joinc ${hold:+$hold} ${FIT[${src}_$ch]}); fi
      done
      sv="SEEDS_$m"; seeds=${!sv:-1}; ids=()
      for s in ${seeds//:/ }; do
        ids+=("$(sub ${TAG}_${ENG}_CRE-${m}_fold-${ch}_s${s} "$hold" -pe omp 8 -l mem_per_core=8G -l h_rt=72:00:00 \
                 -v $V,STEPS=fit,MODELS=$m,SPLIT=ho_$ch,SEEDS=$s $Q/run_models.qsub)")
      done
      FIT[${m}_$ch]=$(joinc "${ids[@]}"); ALLFIT+=("${ids[@]}")
    done
  done
fi

su=""
if has susie; then
  su=$(sub ${TAG}_${ENG}_CRE-finemap_fold-${F[0]}_s1 "$w" -pe omp 8 -l mem_per_core=6G -l h_rt=12:00:00 \
         -v $V,STEPS=fit,MODELS=finemap,SPLIT=ho_${F[0]},SEEDS=1 $Q/run_models.qsub)
fi

OUT=()
if has outputs; then
  for ch in "${F[@]}"; do
    hold=$(joinc ${w:+$w} ${su:+$su}); for m in "${M[@]}"; do [ -n "${FIT[${m}_$ch]:-}" ] && hold=$(joinc ${hold:+$hold} ${FIT[${m}_$ch]}); done
    OUT+=("$(sub ${TAG}_${ENG}_fold-${ch}_outputs "$hold" -pe omp 1 -l mem_per_core=32G -l h_rt=02:00:00 \
              -v $V,STEPS=outputs,SPLIT=ho_$ch $Q/run_models.qsub)")
  done
fi

hr=""
if has heldout; then
  hold=$(joinc ${w:+$w} ${ALLFIT[@]+"${ALLFIT[@]}"})
  hr=$(sub ${TAG}_${ENG}_heldout-results "$hold" -pe omp 1 -l mem_per_core=16G -l h_rt=04:00:00 -v $V,STEPS=outputs $Q/run_heldout.qsub)
fi

ho=""
if has handover; then
  hold=$(joinc ${w:+$w} ${OUT[@]+"${OUT[@]}"})
  ho=$(sub ${TAG}_${ENG}_handover "$hold" -pe omp 1 -l mem_per_core=32G -l h_rt=02:00:00 -v $V,STEPS=handover $Q/run_models.qsub)
fi

msg="$(date) run_main.sh${DRY:+ (DRY)} STAGES=$STAGES FOLDS=$FOLDS MODELS=$MODELS | windows ${w:-} | fits ${ALLFIT[*]:-} | susie ${su:-} | outputs ${OUT[*]:-} | heldout ${hr:-} | handover ${ho:-}"
if [ -n "$DRY" ]; then echo "$msg"; else echo "$msg" | tee -a "$LOG"; fi
