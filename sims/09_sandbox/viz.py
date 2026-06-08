"""Visualizaciones de la carpeta 09_sandbox (F sandbox)."""
import os, sys

_HERE = os.path.dirname(os.path.abspath(__file__))
_PROJECT_ROOT = os.path.abspath(os.path.join(_HERE, "..", ".."))


def render_F():
    sys.path.insert(0, os.path.join(_PROJECT_ROOT, "sims", "lib"))
    import batch_2d
    batch_2d.viz_F()


REGISTRY = {"F": render_F}
