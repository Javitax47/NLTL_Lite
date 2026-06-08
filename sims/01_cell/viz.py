"""Visualizaciones de la carpeta 01_cell (A1, A2, A3).

REGISTRY mapea exp_id → callable que renderiza ped + sci de ese experimento.
"""
import os, sys, subprocess

_HERE = os.path.dirname(os.path.abspath(__file__))
_PROJECT_ROOT = os.path.abspath(os.path.join(_HERE, "..", ".."))


def _run_script(name):
    """Ejecuta un viz_<ID>.py local como subproceso."""
    script = os.path.join(_HERE, name)
    env = os.environ.copy()
    env["PYTHONIOENCODING"] = "utf-8"
    subprocess.run([sys.executable, script], env=env, check=False)


def render_A1():
    _run_script("viz_A1.py")
    # A1 ped GIFs vienen del batch_static
    sys.path.insert(0, os.path.join(_PROJECT_ROOT, "sims", "lib"))
    import batch_static
    batch_static.viz_A1()


def render_A2():
    _run_script("viz_A2.py")
    sys.path.insert(0, os.path.join(_PROJECT_ROOT, "sims", "lib"))
    import batch_static
    batch_static.viz_A2()


def render_A3():
    _run_script("viz_A3.py")
    sys.path.insert(0, os.path.join(_PROJECT_ROOT, "sims", "lib"))
    import batch_static
    batch_static.viz_A3()


REGISTRY = {"A1": render_A1, "A2": render_A2, "A3": render_A3}
