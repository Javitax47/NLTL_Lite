"""
stats.py — estadística básica sin numpy.
"""
import math


def mean(xs):
    return sum(xs) / max(len(xs), 1)


def std(xs):
    n = len(xs)
    if n < 2:
        return 0.0
    m = mean(xs)
    s = sum((x - m) ** 2 for x in xs)
    return math.sqrt(s / (n - 1))


def peak_to_peak(xs):
    return max(xs) - min(xs)


def rms(xs):
    n = len(xs)
    if n == 0:
        return 0.0
    return math.sqrt(sum(x * x for x in xs) / n)


def percentile(xs, p):
    if not xs:
        return 0.0
    s = sorted(xs)
    k = (len(s) - 1) * p / 100
    f = int(k)
    c = min(f + 1, len(s) - 1)
    return s[f] + (s[c] - s[f]) * (k - f)


def snr_db(signal, noise_ref):
    """SNR estimado: signal vs trozo (noise_ref) sin actividad."""
    sig = rms(signal)
    noi = max(rms(noise_ref), 1e-9)
    return 20 * math.log10(sig / noi)
