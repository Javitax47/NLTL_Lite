"""Visualizaciones de la carpeta 06_propagation (D1-D5)."""
import os, sys

_HERE = os.path.dirname(os.path.abspath(__file__))
_PROJECT_ROOT = os.path.abspath(os.path.join(_HERE, "..", ".."))


def _batch_2d(fn_name):
    sys.path.insert(0, os.path.join(_PROJECT_ROOT, "sims", "lib"))
    import batch_2d
    getattr(batch_2d, fn_name)()


def _batch_static(fn_name):
    sys.path.insert(0, os.path.join(_PROJECT_ROOT, "sims", "lib"))
    import batch_static
    getattr(batch_static, fn_name)()


def render_D1(): _batch_static("viz_D1")
def render_D2(): _batch_2d("viz_D2")
def render_D3(): _batch_static("viz_D3")
def render_D4(): _batch_2d("viz_D4")
def render_D5(): _batch_2d("viz_D5")


REGISTRY = {"D1": render_D1, "D2": render_D2, "D3": render_D3,
            "D4": render_D4, "D5": render_D5}
