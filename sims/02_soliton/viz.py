"""Visualizaciones de la carpeta 02_soliton (B1, B1b)."""
import os, sys, subprocess

_HERE = os.path.dirname(os.path.abspath(__file__))
_PROJECT_ROOT = os.path.abspath(os.path.join(_HERE, "..", ".."))


def render_B1():
    script = os.path.join(_HERE, "viz_B1.py")
    env = os.environ.copy(); env["PYTHONIOENCODING"] = "utf-8"
    subprocess.run([sys.executable, script], env=env, check=False)


def render_B1b():
    sys.path.insert(0, os.path.join(_PROJECT_ROOT, "sims", "lib"))
    import batch_static
    batch_static.viz_B1b()


REGISTRY = {"B1": render_B1, "B1b": render_B1b}
