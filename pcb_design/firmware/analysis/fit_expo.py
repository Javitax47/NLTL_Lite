"""
fit_expo.py — ajuste exponencial por mínimos cuadrados en log.

Para BHL: y(t) = A·exp(Γ·t) → log(y) = log(A) + Γ·t  →  regresión lineal.
"""
import math


def fit(envelope, fs_hz):
    """
    Recibe un array de valores positivos (envolvente). Devuelve (Gamma[1/s],
    residual).
    """
    L = len(envelope)
    if L < 4:
        return 0.0, float("inf")
    dt = 1.0 / fs_hz
    # log positivo solo: filtrar ceros/negativos
    xs = []
    ys = []
    for i in range(L):
        if envelope[i] > 1e-9:
            xs.append(i * dt)
            ys.append(math.log(envelope[i]))
    n = len(xs)
    if n < 4:
        return 0.0, float("inf")
    sx = sy = sxx = sxy = 0.0
    for i in range(n):
        sx += xs[i]; sy += ys[i]
        sxx += xs[i] * xs[i]; sxy += xs[i] * ys[i]
    denom = n * sxx - sx * sx
    if abs(denom) < 1e-20:
        return 0.0, float("inf")
    slope = (n * sxy - sx * sy) / denom    # Γ [1/s]
    intercept = (sy - slope * sx) / n
    # residual r² (1 - SS_res/SS_tot)
    ymean = sy / n
    ss_res = ss_tot = 0.0
    for i in range(n):
        yhat = slope * xs[i] + intercept
        ss_res += (ys[i] - yhat) ** 2
        ss_tot += (ys[i] - ymean) ** 2
    r2 = 1.0 - ss_res / max(ss_tot, 1e-20)
    return slope, r2
