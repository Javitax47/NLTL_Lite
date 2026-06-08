"""Visualizaciones de la carpeta 10_speculative (M1-M7, N1-N5)."""
import os, sys, subprocess

_HERE = os.path.dirname(os.path.abspath(__file__))
_PROJECT_ROOT = os.path.abspath(os.path.join(_HERE, "..", ".."))


def _local_script(name):
    script = os.path.join(_HERE, name)
    env = os.environ.copy(); env["PYTHONIOENCODING"] = "utf-8"
    subprocess.run([sys.executable, script], env=env, check=False)


def _batch_2d(fn_name):
    sys.path.insert(0, os.path.join(_PROJECT_ROOT, "sims", "lib"))
    import batch_2d
    getattr(batch_2d, fn_name)()


def render_M1(): _batch_2d("viz_M1")
def render_M2(): _batch_2d("viz_M2")
def render_M3(): _batch_2d("viz_M3")
def render_M4(): _batch_2d("viz_M4")
def render_M5(): _batch_2d("viz_M5")
def render_M6(): _batch_2d("viz_M6")
def render_M7(): _batch_2d("viz_M7")
def render_N1(): _local_script("viz_N1.py")
def render_N2(): _batch_2d("viz_N2")
def render_N3(): _batch_2d("viz_N3")
def render_N4(): _batch_2d("viz_N4")
def render_N5(): _local_script("viz_N5.py")


REGISTRY = {f"M{i}": globals()[f"render_M{i}"] for i in range(1, 8)}
REGISTRY.update({f"N{i}": globals()[f"render_N{i}"] for i in range(1, 6)})
