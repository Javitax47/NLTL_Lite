"""Visualizaciones de la carpeta 08_kerr (K1-K5)."""
import os, sys, subprocess

_HERE = os.path.dirname(os.path.abspath(__file__))
_PROJECT_ROOT = os.path.abspath(os.path.join(_HERE, "..", ".."))


def _local_script(name):
    script = os.path.join(_HERE, name)
    env = os.environ.copy(); env["PYTHONIOENCODING"] = "utf-8"
    subprocess.run([sys.executable, script], env=env, check=False)


def render_K1():
    sys.path.insert(0, os.path.join(_PROJECT_ROOT, "sims", "lib"))
    import batch_2d
    batch_2d.viz_K1()


def render_K2(): _local_script("viz_K2.py")
def render_K3(): _local_script("viz_K3.py")
def render_K4(): _local_script("viz_K4.py")
def render_K5(): _local_script("viz_K5.py")


REGISTRY = {"K1": render_K1, "K2": render_K2, "K3": render_K3,
            "K4": render_K4, "K5": render_K5}
