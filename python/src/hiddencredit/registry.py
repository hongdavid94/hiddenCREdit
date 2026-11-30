"""registry.py -- the module registry (Python port of r/R/registry.R): every swappable piece is a named implementation.

Kinds: motif, ld, variants, labels, states, engine, baseline, external. An implementation is a dict of functions and
fields; a config selects it by name. register_module() adds one.
"""
MODULE_KINDS = ("motif", "ld", "variants", "labels", "states", "engine", "baseline", "external")
MODULE_REQUIRED = {"motif": ("run", "files"), "ld": ("window_ld",), "variants": ("load",),
                   "labels": ("groups", "ref", "assign"), "states": ("check",), "engine": ("run",),
                   "baseline": ("lead",), "external": ("load",)}
_REGISTRY = {k: {} for k in MODULE_KINDS}


def register_module(kind, name, impl, overwrite=True):
    if kind not in MODULE_KINDS:
        raise ValueError(f"unknown module kind {kind}")
    miss = [f for f in MODULE_REQUIRED[kind] if f not in impl]
    if miss:
        raise ValueError(f"a '{kind}' implementation needs: {', '.join(miss)}")
    if not overwrite and name in _REGISTRY[kind]:
        raise ValueError(f"{kind} '{name}' is already registered")
    _REGISTRY[kind][name] = impl
    return impl


def get_module(kind, name):
    impl = _REGISTRY[kind].get(name)
    if impl is None:
        raise ValueError(f"no {kind} implementation named '{name}'. Registered: {', '.join(_REGISTRY[kind])}")
    return impl


def list_modules(kind=None):
    import pandas as pd
    kinds = MODULE_KINDS if kind is None else (kind,)
    rows = [dict(kind=k, name=n, description=v.get("description", "")) for k in kinds for n, v in _REGISTRY[k].items()]
    return pd.DataFrame(rows, columns=["kind", "name", "description"])


def register_label_source_from_cfg(name, spec, paths):
    from .cre import register_label_source
    return register_label_source(name, spec, paths)
