"""
envelope.py — envolvente para señales oscilatorias.

En MicroPython no hay scipy.signal.hilbert. Para BHL/QNM (banda estrecha)
usamos:
    1. Detector cuadrático: |x|² seguido de filtro pasabajo
    2. Para banda ancha (solitón): peak hold por ventanas

Calidad suficiente para extraer Γ en BHL al ±10% (lo que pide la receta v31).
"""
import math


def compute(samples, method: str = "quadratic", window: int = 16):
    """Envolvente de un buffer de muestras (list[float] en volts)."""
    if method == "quadratic":
        return _quadratic_envelope(samples, window)
    elif method == "peak_hold":
        return _peak_hold(samples, window)
    raise ValueError(f"método desconocido: {method}")


def _quadratic_envelope(samples, window):
    """|x|² → boxcar smoothing → sqrt."""
    L = len(samples)
    sq = [s * s for s in samples]
    # cumulative-sum trick para boxcar O(N)
    csum = [0.0] * (L + 1)
    for i in range(L):
        csum[i + 1] = csum[i] + sq[i]
    half = window // 2
    out = [0.0] * L
    for i in range(L):
        lo = max(0, i - half)
        hi = min(L, i + half + 1)
        avg = (csum[hi] - csum[lo]) / (hi - lo)
        out[i] = math.sqrt(avg)
    return out


def _peak_hold(samples, window):
    L = len(samples)
    out = [0.0] * L
    for i in range(L):
        lo = max(0, i - window)
        hi = min(L, i + window + 1)
        out[i] = max(abs(s) for s in samples[lo:hi])
    return out
