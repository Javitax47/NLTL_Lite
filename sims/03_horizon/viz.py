"""Visualizaciones de la carpeta 03_horizon (B2, B3).

B2 (BH horizon 1D) y B3 (white hole 1D) — dinámicas 1D con SPICE inline.
"""
import os, sys

_HERE = os.path.dirname(os.path.abspath(__file__))
_PROJECT_ROOT = os.path.abspath(os.path.join(_HERE, "..", ".."))


def render_B2():
    sys.path.insert(0, os.path.join(_PROJECT_ROOT, "sims", "lib"))
    import batch_static
    batch_static.viz_B2()


def render_B3():
    sys.path.insert(0, os.path.join(_PROJECT_ROOT, "sims", "lib"))
    import batch_static
    batch_static.viz_B3()


REGISTRY = {"B2": render_B2, "B3": render_B3}
