"""config.py -- one YAML config per run: defaults, includes, models, reading, checks and the windows id.

Python port of r/R/config.R (same defaults, same merge rule, same checks). The YAML files are the shared ones in
config/ (packaged as hiddencredit/config). "pkg:config/<path>" refers to them.
"""
import copy
import hashlib
import json
import math
import os
import re
from pathlib import Path

import yaml

from .registry import get_module, register_label_source_from_cfg

PKG_DIR = Path(__file__).resolve().parent
PLACEHOLDER = "FILL_ME"


# ---- YAML: floats as in YAML 1.2 (1e5, 1e-8 are numbers, as in R's yaml package) --------------------------------
class _Loader(yaml.SafeLoader):
    pass


_Loader.add_implicit_resolver(
    "tag:yaml.org,2002:float",
    re.compile(r"""^(?:[-+]?(?:[0-9][0-9_]*)(?:\.[0-9_]*)?(?:[eE][-+]?[0-9]+)?
               |[-+]?\.[0-9_]+(?:[eE][-+]?[0-9]+)?
               |[-+]?\.(?:inf|Inf|INF)|\.(?:nan|NaN|NAN))$""", re.X),
    list("-+0123456789."))


def _int_or_float(loader, node):
    v = loader.construct_scalar(node)
    try:
        return int(v)
    except ValueError:
        pass
    vv = v.replace("_", "")
    low = vv.lower()
    if low in (".inf", "+.inf"):
        return math.inf
    if low == "-.inf":
        return -math.inf
    if low == ".nan":
        return math.nan
    if vv == ".":
        return math.nan                                   # R's yaml reads a bare "." as NaN
    f = float(vv)
    return int(f) if re.fullmatch(r"[-+]?[0-9]+", vv) else f


_Loader.add_constructor("tag:yaml.org,2002:float", _int_or_float)


def read_yaml(path):
    with open(path) as fh:
        x = yaml.load(fh, Loader=_Loader)
    return {} if x is None else x


def write_yaml(x, path):
    with open(path, "w") as fh:
        yaml.safe_dump(_plain(x), fh, sort_keys=False, default_flow_style=False)


def _plain(x):
    if isinstance(x, dict):
        return {str(k): _plain(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_plain(v) for v in x]
    if hasattr(x, "item") and not isinstance(x, (str, bytes)):
        try:
            return x.item()
        except Exception:
            return str(x)
    return x


CFG_DEFAULTS = {
    "name": None,
    "engine": "gaussian_em",
    "paths": {
        "root": ".", "output": "output", "work": None, "fits": None, "table": None, "figure": None,
        "python": "python3", "genome_fasta": None, "peaks": None, "variant_alleles": None, "motif_list": None,
        "homer_known_motifs": None, "motif_work": None, "motif_table": None, "rna_voom": None,
        "motif_hits": None, "motif_group_map": None, "motif_peak_sites": None,
        "ld_work": None, "psam": None, "kosoy_caqtl_dir": None, "genotypes_1000g": None,
        "kosoy_tests": None, "legacy_model_snps": None, "cres": None, "kosoy_resid": None,
        "kosoy_peakinfo": None, "kosoy_finemap": None, "kosoy_variants": None, "window_exchange": None},
    "motif": {"method": "jaspar_scan", "list": "motifv1", "cutoff": "1e5", "smoke": False, "tf_groups": "all",
              "peak_counts": "full", "min_sites_per_cre": 0.5,
              "groups": {}, "negative_controls_as_classes": False, "hit_column": "auto",
              "scan": {"bg_n": 3000, "bg_len": 4001, "bg_seed": 7, "sites": True, "matrix_hits": False}},
    "ld": {"option": PLACEHOLDER, "weights": {"EUR": PLACEHOLDER, "AMR": PLACEHOLDER, "AFR": PLACEHOLDER},
           "lambda": PLACEHOLDER, "maf_min": 0.01, "maf_rule": "keep_all", "genotypes": "geno_all",
           "consistency_filter": False},
    "variants": {"source": "kosoy_all", "chromosomes": None, "max_peaks": None},
    "window": {"half_bp": 2000},
    "likelihood": {"n_eff": 93, "z_scale": "correlation", "sigma2_floor": 1e-6, "sigma2_cap": "none"},
    "states": {"mode": "labels", "label_source": "encode", "K": 6, "ref_class": "flank_nomotif",
               "equal_total_variance": "auto", "theta_on": True, "theta_shrink_sd": "none", "logw_shrink_sd": "none",
               "starts": [], "informative_seeds": 2, "start_fold": 4, "start_jitter_sd": 0.3, "random_sd": 0.7,
               "w_min": 1e-4, "w_max": 1e4, "scale_tier_tol": 2},
    "scale": {"covariates": ["openness", "resid_sd", "log_J", "in_peak_share"], "ridge": 1e-3,
              "init_log_s": math.log(0.01)},
    "prior": {"covariates": ["openness", "log_J", "log1p_motif_sites"], "include_labels": True, "ridge": 1e-3},
    "fit": {"max_iter": 400, "tol": 1e-7, "cm_cycles": 2},
    "susie": {"L": 10, "use_n": True, "estimate_s_rss": True, "coverage": 0.95, "min_abs_corr": 0.5,
              "max_iter": 100, "prior_weights": "none", "backend": "python"},
    "benchmark": {"baselines": ["top_z", "top_z_in_peak", "abf"], "abf_W": 5.70, "coverage": 0.95,
                  "reference": "none", "fits": "all", "external": [], "kosoy_finemap": False},
    "simulation": {"n_windows": 400, "J": 12, "seed": 1},
    "label_sources": {},
    "models": {},
    "outputs": {"split": "primary", "models": "all",
                "handover": {"dir": "handover", "file": "snp_peak_betas.tsv.gz", "base_split": "auto", "main_model": "none",
                             "strong_post_z": 3, "strong_pip": 0.5, "top_n": 200},
                "theta_bootstrap": False,
                "finemap": {"include": ["pkg:config/modules/engine/susie_rss.yaml"], "states": {"mode": "none"}}},
    "heldout": {"chrs": ["chr22", "chr16", "chr11", "chr6", "chr1"],
                "baseline": {"include": ["pkg:config/modules/cre/none.yaml"]},
                "posteriors": True, "B": 1000, "seed": 1},
    "split": {"primary": {"test_chr": ["chr8", "chr9"], "test_ranges": []},
              "second": {"test_chr": ["chr3", "chr5", "chr11"], "test_ranges": []}},
}

ENGINE_ALIASES = {"gaussian": "gaussian_em", "susie": "susie_rss"}


def merge_cfg(d, x):
    """R's merge_cfg: dicts merged field by field; anything else (lists, scalars) replaced; None sets None."""
    d = copy.deepcopy(d) if d is not None else {}
    for k, v in (x or {}).items():
        if isinstance(d.get(k), dict) and isinstance(v, dict) and len(d[k]) > 0:
            d[k] = merge_cfg(d[k], v)
        else:
            d[k] = copy.deepcopy(v)
    return d


def as_list(x):
    if x is None:
        return []
    if isinstance(x, (list, tuple)):
        return list(x)
    return [x]


def num_or_inf(x):
    if x is None or x == "none" or (isinstance(x, str) and x.lower() in ("inf", ".inf")):
        return math.inf
    return float(x)


def norm_cutoff(x):
    s = str(x)
    if isinstance(x, float):
        s = {1e5: "1e5", 1e-5: "1e5", 1e4: "1e4", 1e-4: "1e4"}.get(x, s)
    if s in ("1e5", "1e-05", "1e-5", "1e+05", "100000", "100000.0"):
        return "1e5"
    if s in ("1e4", "1e-04", "1e-4", "1e+04", "10000", "10000.0"):
        return "1e4"
    raise ValueError(f"motif.cutoff must be 1e5 or 1e4 (FPR 1e-5 or 1e-4); got: {x}")


def pkg_file(rel):
    rel = rel[len("config/"):] if rel.startswith("config/") else rel
    p = PKG_DIR / "config" / rel
    return str(p) if p.exists() else ""


def resolve_cfg_file(f, base_dir):
    if f.startswith("pkg:"):
        p = pkg_file(f[4:])
        if not p:
            raise FileNotFoundError(f"package file not found: {f}")
        return p
    if os.path.exists(f):
        return os.path.abspath(f)
    g = os.path.join(base_dir, f)
    if os.path.exists(g):
        return os.path.abspath(g)
    raise FileNotFoundError(f"config file not found: {f} (also looked in {base_dir})")


def read_yaml_with_includes(path, depth=0):
    if depth > 10:
        raise RuntimeError(f"include depth > 10 (loop?) at {path}")
    raw = read_yaml(path)
    inc = as_list(raw.pop("include", None))
    base = {}
    for f in inc:
        base = merge_cfg(base, read_yaml_with_includes(resolve_cfg_file(f, os.path.dirname(path)), depth + 1))
    return merge_cfg(base, raw)


def read_config(path, paths_file=None, overrides=None, model=None):
    """Read a config (see r/R/config.R::read_config): includes, a model of the models: section, paths file, defaults."""
    if paths_file is None:
        paths_file = os.environ.get("CRE_MODEL_PATHS", "")
    path = os.path.abspath(path)
    raw = read_yaml_with_includes(path)
    models = raw.get("models") or {}
    model_names = list(models.keys())
    run_name = raw.get("name")
    if model is not None and model not in model_names and model == "none":
        bl = (raw.get("heldout") or {}).get("baseline") or CFG_DEFAULTS["heldout"]["baseline"]
        models = dict(models); models["none"] = bl; model_names.append("none")
    if model is not None and model not in model_names and model == "finemap":
        fm = (raw.get("outputs") or {}).get("finemap")
        fm = fm if isinstance(fm, dict) else CFG_DEFAULTS["outputs"]["finemap"]
        models = dict(models); models["finemap"] = fm; model_names.append("finemap")
    if model is not None:
        if model not in model_names:
            raise ValueError(f"model '{model}' is not in the models: section of {path} (models: {', '.join(model_names)})")
        mraw = copy.deepcopy(models[model])
        inc = as_list(mraw.pop("include", None))
        mb = {}
        for f in inc:
            mb = merge_cfg(mb, read_yaml_with_includes(resolve_cfg_file(f, os.path.dirname(path))))
        raw = merge_cfg(raw, merge_cfg(mb, mraw))
        raw["name"] = f"{run_name}_{model}"
    raw.pop("models", None)
    ld_src = "the config itself"
    if raw.get("ld_file") is not None:
        lf = resolve_cfg_file(raw["ld_file"], os.path.dirname(path))
        ldy = read_yaml(lf)
        ldy = ldy.get("ld", ldy)
        raw["ld"] = ldy if raw.get("ld") is None else merge_cfg(ldy, raw["ld"])
        ld_src = lf
        raw.pop("ld_file")
    if paths_file:
        py = read_yaml(paths_file)
        py = py.get("paths", py)
        raw["paths"] = py if raw.get("paths") is None else merge_cfg(raw["paths"], py)
    if overrides:
        raw = merge_cfg(raw, overrides)
    cfg = merge_cfg(CFG_DEFAULTS, raw)
    cfg["ld_source"] = ld_src
    if not cfg.get("name"):
        b = os.path.splitext(os.path.basename(path))[0]
        cfg["name"] = re.sub("^config_", "", b)
    cfg["config_file"] = path
    cfg["run_name"] = cfg["name"] if not run_name else run_name
    cfg["model"] = model
    cfg["model_names"] = model_names
    return check_config(cfg)


def check_config(cfg):
    cfg["motif"]["cutoff"] = norm_cutoff(cfg["motif"]["cutoff"])
    if cfg["likelihood"]["z_scale"] not in ("z", "correlation"):
        raise ValueError("likelihood.z_scale must be z or correlation")
    cfg["engine"] = ENGINE_ALIASES.get(cfg["engine"], cfg["engine"])
    if cfg["ld"]["maf_rule"] not in ("each_panel", "mixture", "keep_all"):
        raise ValueError("ld.maf_rule must be keep_all, mixture or each_panel")
    get_module("variants", cfg["variants"]["source"])
    get_module("motif", cfg["motif"]["method"])
    hb = cfg["window"]["half_bp"]
    try:
        hb = float(hb)
    except (TypeError, ValueError):
        hb = math.nan
    if not math.isfinite(hb) or hb <= 0:
        raise ValueError("window.half_bp must be a positive number of bp")
    for chr_ in as_list(cfg["heldout"]["chrs"]):
        key = f"ho_{chr_}"
        if cfg["split"].get(key) is None:
            cfg["split"][key] = {"test_chr": [chr_], "test_ranges": []}
    for s in list(cfg["split"].keys()):
        sd = cfg["split"][s] or {}
        cfg["split"][s] = {"test_chr": [str(v) for v in as_list(sd.get("test_chr"))],
                           "test_ranges": [str(v) for v in as_list(sd.get("test_ranges"))]}
    cfg["paths"] = resolve_paths(cfg["paths"])
    from .cre import LABEL_SOURCE_DEFAULTS
    for nm in list(dict.fromkeys(list(LABEL_SOURCE_DEFAULTS) + list((cfg.get("label_sources") or {}).keys()))):
        register_label_source_from_cfg(nm, (cfg.get("label_sources") or {}).get(nm) or {}, cfg["paths"])
    cfg = get_module("states", cfg["states"]["mode"])["check"](cfg)
    return cfg


def resolve_paths(p):
    p = dict(p)
    root = p.get("root")
    if root is None or not isinstance(root, str) or not root:
        root = "."
    root = os.path.abspath(root)

    def abs_(x):
        if x is None or not isinstance(x, str) or not x or x.startswith("/") or x.startswith("~"):
            return x
        return os.path.join(root, x)
    for k in list(p.keys()):
        if k in ("root", "python"):
            continue
        p[k] = abs_(p[k])
    p["root"] = root
    for d in ("work", "fits", "table", "figure"):
        if p.get(d) is None:
            p[d] = os.path.join(p["output"], d)
    if p.get("motif_work") is None:
        p["motif_work"] = os.path.join(p["output"], "motif", "work")
    if p.get("motif_table") is None:
        p["motif_table"] = os.path.join(p["output"], "motif", "table")
    if p.get("ld_work") is None:
        p["ld_work"] = os.path.join(p["output"], "ld", "work")
    return p


def need_path(cfg, key):
    v = cfg["paths"].get(key)
    if not v:
        raise ValueError(f"paths.{key} is not set in the config ({cfg['config_file']})")
    if not os.path.exists(v):
        raise FileNotFoundError(f"paths.{key} does not exist: {v}")
    return v


def check_ld_filled(cfg):
    if cfg["variants"]["source"] in ("simulated", "exchange"):
        return True
    ld = cfg["ld"]
    bad = []
    if ld["option"] == PLACEHOLDER:
        bad.append("ld.option")
    if ld["option"] == "mixture":
        bad += [f"ld.weights.{p}" for p, v in ld["weights"].items() if v == PLACEHOLDER]
    if ld["lambda"] == PLACEHOLDER:
        bad.append("ld.lambda")
    if bad:
        raise ValueError(f"The LD module is not chosen yet for {cfg['config_file']} (LD fields read from: "
                         f"{cfg['ld_source']}). Placeholder '{PLACEHOLDER}' still in: {', '.join(bad)}. Choose the best "
                         "LD option first (module 2), then set ld.option, ld.weights and ld.lambda. See docs/modules.md.")
    get_module("ld", ld["option"])
    if ld["option"] == "mixture":
        w = {k: float(v) for k, v in ld["weights"].items()}
        if not all(k in w for k in ("EUR", "AMR", "AFR")) or any(v < 0 for v in w.values()) or sum(w.values()) <= 0:
            raise ValueError("ld.weights must give non-negative numbers for EUR, AMR and AFR")
    lam = float(ld["lambda"])
    if not (0 <= lam < 1):
        raise ValueError("ld.lambda must be in [0, 1)")
    if ld.get("consistency_filter"):
        raise NotImplementedError("ld.consistency_filter = true is implemented in the R version only (r/R/module_windows.R, "
                                  "added 2026-11-25); the Python port does not have it yet. Use the R version for this "
                                  "config, or set ld.consistency_filter: false.")
    return True


def ld_weights(cfg):
    w = cfg["ld"]["weights"]
    v = [float(w["EUR"]), float(w["AMR"]), float(w["AFR"])]
    s = sum(v)
    return {"EUR": v[0] / s, "AMR": v[1] / s, "AFR": v[2] / s}


def ld_tag(cfg):
    src = cfg["variants"]["source"]
    if src == "simulated":
        return "SIM"
    if src == "exchange":
        return "EXCH"
    o = cfg["ld"]["option"]
    if o == "mixture":
        w = ld_weights(cfg)
        return "EUR%02d_AMR%02d_AFR%02d" % (round(12 * w["EUR"]), round(12 * w["AMR"]), round(12 * w["AFR"]))
    if o == "ALL":
        return "ALL"
    return str(o)


def windows_fingerprint(cfg):
    x = {"motif": cfg["motif"], "ld": cfg["ld"], "window": cfg["window"], "variants": cfg["variants"]}
    if cfg["variants"]["source"] == "simulated":
        x["simulation"] = cfg["simulation"]
    if cfg["variants"]["source"] == "exchange":
        x["window_exchange"] = cfg["paths"].get("window_exchange")
    return json.dumps(_plain(x), sort_keys=True, default=str)


def windows_id(cfg):
    h = hashlib.md5(windows_fingerprint(cfg).encode()).hexdigest()[:6]
    try:
        lam = float(cfg["ld"]["lambda"])
        lam_s = ("%g" % lam)
    except (TypeError, ValueError):
        lam_s = "NA"
    return f"cut{cfg['motif']['cutoff']}_{ld_tag(cfg)}_lam{lam_s}{'_smoke' if cfg['motif'].get('smoke') else ''}_{h}"


def windows_file(cfg):
    return os.path.join(cfg["paths"]["work"], f"windows_{windows_id(cfg)}.pkl")


def in_test(chrom, centre, split_def):
    import numpy as np
    chrom = np.asarray(chrom, dtype=object)
    centre = np.asarray(centre, float)
    te = np.isin(chrom, split_def.get("test_chr", []))
    for rg in split_def.get("test_ranges", []):
        m = re.match(r"^(chr[^:]+):([0-9]+)-([0-9]+)$", rg)
        if not m:
            raise ValueError(f"bad test range: {rg}")
        te = te | ((chrom == m.group(1)) & (centre >= float(m.group(2))) & (centre <= float(m.group(3))))
    return te


def ensure_dirs(cfg):
    for d in ("work", "fits", "table", "figure"):
        os.makedirs(cfg["paths"][d], exist_ok=True)
    return cfg
