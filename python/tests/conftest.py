import os

import pytest
import yaml


def write_cfg(d, cfg, name="c.yaml"):
    os.makedirs(str(d), exist_ok=True)
    f = os.path.join(str(d), name)
    with open(f, "w") as fh:
        yaml.safe_dump(cfg, fh, sort_keys=False)
    return f


def sim_config(tmp, engine="gaussian_em", mode="none", extra=None, n_windows=200, J=12, seed=1, max_iter=30):
    cfg = dict(name=f"sim_{engine}_{mode}", engine=engine, paths=dict(root=str(tmp), output="output"),
               variants=dict(source="simulated"), simulation=dict(n_windows=n_windows, J=J, seed=seed),
               likelihood=dict(z_scale="z"), states=dict(mode=mode, K=2, label_source="encode"),
               label_sources=dict(kosoy=dict(table="cres", id_column="peak", column="annotationSimple")),
               scale=dict(covariates=["openness"]), prior=dict(covariates=["openness"], include_labels=False),
               fit=dict(max_iter=max_iter, tol=1e-8), v1=dict(model="M2s", K=2, seeds=1, max_iter=max_iter),
               split=dict(primary=dict(test_chr=["chr8", "chr9"])))
    from hiddencredit.config import merge_cfg
    return write_cfg(tmp, merge_cfg(cfg, extra or {}), cfg["name"] + ".yaml")


def models_config(tmp, n_groups=2, n_windows=160, max_iter=5, K=2, half_bp=2000):
    lab = lambda s: dict(include=[f"pkg:config/modules/cre/labels_{s}.yaml"], scale=dict(covariates=["openness", "label"]),
                         prior=dict(covariates=["openness"], include_labels=True))
    cfg = dict(name=f"sim3_g{n_groups}", engine="gaussian_em", paths=dict(root=str(tmp), output="output"),
               variants=dict(source="simulated"), window=dict(half_bp=half_bp),
               simulation=dict(n_windows=n_windows, J=12, seed=2, n_groups=n_groups), likelihood=dict(z_scale="correlation"),
               fit=dict(max_iter=max_iter), label_sources=dict(kosoy=dict(table="cres", id_column="peak", column="annotationSimple")),
               models=dict(hidden=dict(include=["pkg:config/modules/cre/hidden.yaml"], states=dict(K=K),
                                       scale=dict(covariates=["openness"]), prior=dict(covariates=["openness"], include_labels=False)),
                           encode=lab("encode"), kosoy=lab("kosoy")),
               heldout=dict(chrs=["chr2", "chr3"], B=100), split=dict(primary=dict(test_chr=["chr8", "chr9"])))
    return write_cfg(tmp, cfg, "three.yaml")


def ready(f):
    import hiddencredit as hc
    cfg = hc.read_config(f)
    from hiddencredit.config import windows_file
    if not os.path.exists(windows_file(cfg)):
        hc.save_windows(hc.build_windows(cfg, verbose=False), cfg)
    return cfg
