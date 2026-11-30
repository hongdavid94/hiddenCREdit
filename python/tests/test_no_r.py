"""The Python version must run end to end with no R: rpy2 not importable and no R on PATH."""
import os
import subprocess
import sys
import textwrap

from conftest import models_config


def test_pipeline_runs_without_r(tmp_path):
    f = models_config(tmp_path, n_windows=80, max_iter=2)
    code = textwrap.dedent(f"""
        import sys, shutil
        sys.modules['rpy2'] = None                      # rpy2 cannot be imported
        assert shutil.which('R') is None and shutil.which('Rscript') is None
        import hiddencredit as hc
        hc.run_models({f!r})
        res = hc.run_heldout({f!r})
        print('OK', len(res))
    """)
    path = os.pathsep.join(p for p in os.environ.get("PATH", "").split(os.pathsep)
                           if not (os.path.exists(os.path.join(p, "R")) or os.path.exists(os.path.join(p, "Rscript"))))
    env = dict(os.environ, PATH=path)
    env.pop("R_HOME", None)
    r = subprocess.run([sys.executable, "-c", code], env=env, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-3000:]
    assert "OK 8" in r.stdout
