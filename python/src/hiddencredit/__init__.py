"""hiddencredit -- hidden CRE states for caQTL fine-mapping with a TF-informed prior (Python version).

The main model is the hidden-state EM (states.mode = programs, K hidden CRE states, no known label); models that use
known CRE labels (ENCODE, Kosoy) are comparisons. Same behaviour and numbers as the R package (r/), which is the
reference; see docs/cross_language.md. Python only: no R is needed (SuSiE-RSS is pure Python; rpy2 is optional).
"""
__version__ = "1.0.1"

from .registry import get_module, list_modules, register_module  # noqa: E402,F401
from .cre import register_builtin_cre, register_label_source, label_reference, build_design  # noqa: E402,F401
from .motif import register_builtin_motif, hits_map_snp_table  # noqa: E402,F401
from .ld import register_builtin_ld, validate_window, ld_full, mixture_ld, shrink_ld  # noqa: E402,F401
from .windows import (register_builtin_variants, build_windows, save_windows, load_windows, simulate_window_file,  # noqa: E402,F401
                      read_window_exchange, write_window_exchange, in_peak_bed)
from .engine_em import register_builtin_em_v2  # noqa: E402
from .engine_susie import register_builtin_susie, fit_susie_window  # noqa: E402,F401
from .benchmark import register_builtin_baselines, run_benchmark  # noqa: E402,F401
from .config import read_config  # noqa: E402,F401
from .pipeline import run_fit, run_pipeline  # noqa: E402,F401
from .outputs import run_models, write_model_outputs, write_handover, membership_tables, snp_peak_columns, cluster_agreement  # noqa: E402,F401
from .heldout import run_heldout, heldout_tasks  # noqa: E402,F401

register_builtin_motif()
register_builtin_ld()
register_builtin_variants()
register_builtin_cre()
register_builtin_em_v2()
register_builtin_susie()
register_builtin_baselines()
