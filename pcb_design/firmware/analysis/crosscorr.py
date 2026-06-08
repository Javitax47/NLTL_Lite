"""
crosscorr.py — correlación cruzada para extraer retardos de propagación.

Implementación O(N·M) directa. Para N≤4096 y M≤128 (búsqueda ±128 samples)
da <100 ms en RP2350 — aceptable. Si hace falta más rápido, usar FFT.
"""


def delay_seconds(a, b, fs_hz, max_lag: int = 256):
    """
    Retardo de `b` respecto a `a` (segundos). Asume señales similares.
    `max_lag` limita la ventana de búsqueda (en samples).
    """
    L = min(len(a), len(b))
    a = a[:L]; b = b[:L]
    # quitar offset DC
    ma = sum(a) / L
    mb = sum(b) / L
    a0 = [x - ma for x in a]
    b0 = [x - mb for x in b]
    best_lag = 0
    best_corr = -1e30
    for lag in range(0, max_lag):
        s = 0.0
        # b retrasado lag samples: alineamos a[i] con b[i-lag]
        for i in range(lag, L):
            s += a0[i] * b0[i - lag]
        if s > best_corr:
            best_corr = s
            best_lag = lag
    return best_lag / fs_hz


def delay_subsample(a, b, fs_hz, max_lag: int = 256):
    """Como delay_seconds pero refina con interpolación parabólica."""
    L = min(len(a), len(b))
    a = a[:L]; b = b[:L]
    ma = sum(a) / L; mb = sum(b) / L
    a0 = [x - ma for x in a]; b0 = [x - mb for x in b]
    corrs = []
    for lag in range(0, max_lag):
        s = 0.0
        for i in range(lag, L):
            s += a0[i] * b0[i - lag]
        corrs.append(s)
    # pico
    k = max(range(len(corrs)), key=lambda i: corrs[i])
    if 0 < k < len(corrs) - 1:
        y0, y1, y2 = corrs[k - 1], corrs[k], corrs[k + 1]
        denom = (y0 - 2 * y1 + y2)
        delta = 0.5 * (y0 - y2) / denom if abs(denom) > 1e-20 else 0.0
        return (k + delta) / fs_hz
    return k / fs_hz
