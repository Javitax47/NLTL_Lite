"""Visualizaciones de la carpeta 05_cluster (S1, S2, S3, S3b, S4)."""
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


def render_S1():  _local_script("viz_S1.py")
def render_S2():  _batch_2d("viz_S2")
def render_S3():  _batch_2d("viz_S3")
def render_S3b(): _local_script("viz_S3b.py")
def render_S4():
    sys.path.insert(0, os.path.join(_PROJECT_ROOT, "sims", "lib"))
    import batch_static
    batch_static.viz_S4()


REGISTRY = {"S1": render_S1, "S2": render_S2, "S3": render_S3,
            "S3b": render_S3b, "S4": render_S4}
