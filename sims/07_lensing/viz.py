"""Visualizaciones de la carpeta 07_lensing (G1 — Einstein arc)."""
import os, sys, subprocess

_HERE = os.path.dirname(os.path.abspath(__file__))


def render_G1():
    script = os.path.join(_HERE, "viz_G1.py")
    env = os.environ.copy(); env["PYTHONIOENCODING"] = "utf-8"
    subprocess.run([sys.executable, script], env=env, check=False)


REGISTRY = {"G1": render_G1}
