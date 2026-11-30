"""Command-line entry points (the Python twins of r/scripts/run_models.R and run_heldout.R).

  hiddencredit-run-models  --config config/quickstart_simulated.yaml [--paths p.yaml] [--steps windows,fit,outputs,handover]
                           [--model hidden[,encode,kosoy,finemap]] [--split primary|ho_<chr>|heldout] [--seeds 1,2] [--smoke] [--cores N]
  hiddencredit-run-heldout --config ... [--steps fit,outputs] [--task 3] [--list] [--seeds 1] [--smoke]
A bundled config can be given as pkg:config/<path>. SGE_TASK_ID selects the model (run-models fit) or task (run-heldout).
"""
import argparse
import os
import sys


def _config_arg(x):
    if x.startswith("pkg:"):
        from .config import pkg_file
        p = pkg_file(x[4:])
        if not p:
            sys.exit(f"not found: {x}")
        return p
    return x


def _common(ap):
    ap.add_argument("--config", required=True)
    ap.add_argument("--paths", default=os.environ.get("CRE_MODEL_PATHS", ""))
    ap.add_argument("--steps", default=None)
    ap.add_argument("--seeds", default="1")
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--cores", type=int, default=int(os.environ.get("NSLOTS", "1")))


def _sge():
    t = os.environ.get("SGE_TASK_ID", "")
    return int(t) if t and t != "undefined" else None


def run_models_main(argv=None):
    import hiddencredit as hc
    ap = argparse.ArgumentParser(prog="hiddencredit-run-models", description="fit every model of a config side by side, then the module-6 outputs")
    _common(ap)
    ap.add_argument("--model", default=None)
    ap.add_argument("--split", default="primary")
    a = ap.parse_args(argv)
    cfg = _config_arg(a.config)
    steps = (a.steps or "windows,fit,outputs").split(",")
    models = a.model.split(",") if a.model else None
    if "fit" in steps and models is None and _sge() is not None:
        allm = hc.read_config(cfg, a.paths)["model_names"] + ["finemap"]
        models = [allm[_sge() - 1]]
    seeds = [int(s) for s in a.seeds.split(",")]
    smoke = a.smoke or os.environ.get("SMOKE") == "1"
    fit_steps = [s for s in steps if s in ("windows", "fit")]
    out_steps = [s for s in steps if s in ("outputs", "handover")]
    if fit_steps:
        hc.run_models(cfg, models=models, steps=fit_steps, split=a.split, seeds=seeds, smoke=smoke, paths_file=a.paths, cores=a.cores)
    if out_steps:                                   # after fitting one model: the tables of every fitted model (outputs.models)
        hc.run_models(cfg, models=None if fit_steps else models, steps=out_steps, split=a.split, smoke=smoke,
                      paths_file=a.paths, cores=a.cores)


def run_heldout_main(argv=None):
    import hiddencredit as hc
    ap = argparse.ArgumentParser(prog="hiddencredit-run-heldout", description="held-out chromosome fits and heldout_results.tsv")
    _common(ap)
    ap.add_argument("--task", default=None)
    ap.add_argument("--list", action="store_true")
    a = ap.parse_args(argv)
    cfg = _config_arg(a.config)
    g = hc.heldout_tasks(cfg, a.paths)
    if a.list:
        print(g.to_string(index=False))
        return
    steps = (a.steps or "fit,outputs").split(",")
    task = [int(t) for t in a.task.split(",")] if a.task else ([_sge()] if _sge() is not None else None)
    res = hc.run_heldout(cfg, tasks=task, steps=steps, seeds=[int(s) for s in a.seeds.split(",")],
                         smoke=a.smoke or os.environ.get("SMOKE") == "1", paths_file=a.paths, cores=a.cores)
    if "outputs" in steps:
        print(res.to_string(index=False))
