"""Visualizaciones de la carpeta 04_bhl (B4 — resultado estrella)."""
import os, sys, subprocess

_HERE = os.path.dirname(os.path.abspath(__file__))


def render_B4():
    script = os.path.join(_HERE, "viz_B4.py")
    env = os.environ.copy(); env["PYTHONIOENCODING"] = "utf-8"
    subprocess.run([sys.executable, script], env=env, check=False)


REGISTRY = {"B4": render_B4}
