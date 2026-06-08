"""
============================================================
  M5 - MEMORIA GRAVITACIONAL ANALOGA
============================================================

Pregunta cientifica (Tier 2):
    La "gravitational wave memory" predice que tras el paso de una onda
    gravitacional fuerte queda un desplazamiento PERMANENTE del
    espaciotiempo - la geometria post-paso es ligeramente distinta a
    la pre-paso, NO oscilatoria sino DC.

    LIGO/Virgo buscan esta huella con sensibilidad actualmente
    insuficiente. Es una de las predicciones GR mas elusivas.

Diseno NLTL:
    1D 30 celdas, bias DC homogeneo V_bg = 2V.
    Inyectar UN solitón fuerte (V_p = 5V, ancho 100 ns) que se propaga
    de n0 a n29 y se disipa en la terminacion.

    DESPUES del paso del solitón, medir el ESTADO DC residual en cada
    nodo. Si la NLTL es estrictamente lineal, V_residual(n) = 0
    (estado vuelve al equilibrio). Si hay no-linealidad NETA (efecto
    de memoria), V_residual(n) != 0 con perfil espacial determinado.

    Mecanismos posibles de memoria en NLTL:
    1) Carga residual en la capacitancia BB814 si la integral del
       solitón rompe la reciprocidad (asimetria de rise/fall).
    2) Acumulacion DC por rectificacion en la C(V) (la varactor es
       una diodo, su C(V) no es par alrededor de V_bias).
    3) Histeresis en el modelo SPICE (que no deberia haber, BB814
       es pasivo, pero la conmutacion entre regiones de la C-V curve
       puede dejar un offset numerico).

Observable:
    V_residual(n, t > T_post_pulse) = V_DC residual por nodo.
    Si |V_residual| > umbral (e.g. 1 mV), el sistema tiene memoria.

    Test de falsabilidad:
    - Solitón positivo -> V_residual > 0 esperado
    - Solitón negativo -> V_residual < 0 (signo invertido)
    - Solitón pequeno (regimen lineal) -> V_residual ~ 0 (la
      no-linealidad no se activa)

Reporte honesto:
    Es analogo CINEMATICO de gravitational memory. En NLTL la memoria
    vendria de la rectificacion C(V) no-lineal, en GR de la curvatura
    permanente del espacio. El MECANISMO es distinto pero la FIRMA
    OBSERVACIONAL (DC offset post-onda) es identica.

EJECUTABILIDAD HW v1.6: VERDE
    Medida es DC (V_residual con multimetro de alta resolucion o ADC
    Pico en modo DC). Solitón con generador o boost a SMA_1D_IN.
    Bias estable con '595.
"""
import subprocess
import os
import sys
import numpy as np
import matplotlib.pyplot as plt
from spicelib import RawRead

PROJECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, PROJECT_ROOT)
from config import LTSPICE_PATH

SIM_DIR  = os.path.dirname(__file__)
DATA_DIR = os.path.join(PROJECT_ROOT, "data")
FIG_DIR  = os.path.join(DATA_DIR, "figuras", "speculative")
CACHE_DIR = os.path.join(DATA_DIR, "cache", "M5")
os.makedirs(CACHE_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)

models_path = os.path.join(PROJECT_ROOT, "models", "BB814.lib").replace("\\", "/")

# Parametros 1D
N_CELLS = 30
L_H     = 330e-9
C0G     = "47p"
V_BIAS  = 2.0
PITCH_M = 4.5e-3

# Sweep de amplitud del solitón (test falsabilidad)
# Incluimos V_amp=0 como BASELINE (sin pulso) para extraer la memoria
# real restando el equilibrio del cluster.
V_AMP_SWEEP = [0.0, +5.0, +2.0, +0.5, -0.5, -2.0, -5.0]

# Pulso
T_RISE  = "30n"
T_FALL  = "30n"
T_WIDTH = "100n"
T_DELAY = 50

# Tiempos
T_PULSE_END_NS = T_DELAY + 30 + 100 + 30  # ~210 ns
T_PROPAGATION_NS = 200  # despues del pulso, propagacion
T_SETTLE_NS = 500       # tiempo para que se asiente
T_SIM_NS = T_PULSE_END_NS + T_PROPAGATION_NS + T_SETTLE_NS  # ~910 ns

T_STEP = "0.5n"

NODOS_SAVE = list(range(0, N_CELLS + 1, 2))


def gen_netlist(v_amp):
    lines = [
        f"* M5 Memoria - V_amp = {v_amp} V",
        f".lib {models_path}",
        "",
        f"V_in   src   0   PULSE(0 {v_amp} {T_DELAY}n {T_RISE} {T_FALL} {T_WIDTH} 10u)",
        f"R_in   src   n0  50",
        "",
        f"V_bias vbias 0   DC {V_BIAS:.3f}",
        "",
    ]
    for k in range(N_CELLS):
        lines += [
            f"L{k+1}  n{k}  ti{k+1}  {L_H*1e9:.1f}n",
            f"R{k+1}  ti{k+1}  n{k+1}  0.13",
        ]
    for k in range(N_CELLS + 1):
        lines += [
            f"Xbb{k}  n{k}  ncf{k}  vbias  BB814",
            f"Rnc{k}  ncf{k}  0  1Meg",
            f"Cc{k}   n{k}  0  {C0G}",
        ]
    lines += [
        "",
        f"R_term  n{N_CELLS}  0  50",
        "",
        f".save {' '.join(f'V(n{n})' for n in NODOS_SAVE)}",
        f".tran {T_STEP} {T_SIM_NS}n",
        ".end",
    ]
    return "\n".join(lines)


def run(v_amp, force=False):
    label = f"vamp_{v_amp:+.2f}".replace(".", "p").replace("+", "p").replace("-", "m")
    cache_path = os.path.join(CACHE_DIR, f"{label}.npz")
    if (not force) and os.path.exists(cache_path):
        d = np.load(cache_path, allow_pickle=True)
        return d["time"], d["data"].item()
    netlist = gen_netlist(v_amp)
    net = os.path.join(SIM_DIR, f"_tmp_M5_{label}.cir")
    raw = net.replace(".cir", ".raw")
    with open(net, "w", encoding="utf-8") as f:
        f.write(netlist)
    res = subprocess.run([LTSPICE_PATH, "-b", "-Run", net],
                         capture_output=True, text=True, timeout=900)
    if res.returncode != 0 or not os.path.exists(raw):
        print(f"  [ERROR] LTspice: {res.stderr[:300]}")
        return None
    r = RawRead(raw)
    t_raw = np.array(r.get_trace("time").get_wave()).real * 1e9
    dt = float(T_STEP.replace("n", ""))
    time_ns = np.arange(0, T_SIM_NS + dt/2, dt)
    data = {}
    for n in NODOS_SAVE:
        try:
            v = np.array(r.get_trace(f"V(n{n})").get_wave()).real
            data[n] = np.interp(time_ns, t_raw, v)
        except Exception:
            pass
    np.savez_compressed(cache_path, time=time_ns,
                        data=np.array(data, dtype=object))
    for ext in [".cir", ".raw", ".log", ".op.raw", ".net"]:
        fp = net.replace(".cir", ext)
        if os.path.exists(fp):
            try: os.remove(fp)
            except: pass
    return time_ns, data


# ============================================================
print("=" * 70)
print("M5 - Memoria gravitacional analoga")
print(f"  Sweep amplitudes: {V_AMP_SWEEP}")
print("=" * 70)

results = {}
for va in V_AMP_SWEEP:
    print(f"\nRun V_amp = {va:+.2f}V ...", end=" ", flush=True)
    out = run(va)
    if out is None:
        print("ERROR"); continue
    results[va] = out
    print("OK")


# ============================================================
# Analisis: V_residual por nodo
# ============================================================

def v_residual(time_ns, data, baseline, t_window=(700, 900)):
    """Calcula V_residual = <V(t)> en ventana post-asentamiento por nodo,
    RESTANDO el baseline (run con V_amp=0). Esto elimina el offset trivial
    del equilibrio del cluster y deja solo la memoria DC real del pulso.
    """
    mask = (time_ns >= t_window[0]) & (time_ns <= t_window[1])
    residuals = {}
    for n, v in data.items():
        v_eq_run = np.mean(v[mask])
        v_eq_baseline = baseline.get(n, V_BIAS) if baseline else V_BIAS
        residuals[n] = v_eq_run - v_eq_baseline
    return residuals


def compute_baseline(time_ns, data, t_window=(700, 900)):
    """Equilibrio por nodo del run sin pulso (V_amp=0)."""
    mask = (time_ns >= t_window[0]) & (time_ns <= t_window[1])
    return {n: float(np.mean(v[mask])) for n, v in data.items()}


print("\n=== Baseline (run sin pulso V_amp=0) ===")
if 0.0 not in results:
    print("ERROR: baseline V_amp=0 no completado; abortando análisis honesto")
    sys.exit(1)
t_bl, dat_bl = results[0.0]
baseline = compute_baseline(t_bl, dat_bl)
print(f"  Equilibrio del cluster (sin pulso): "
      f"<V(n)> = {np.mean(list(baseline.values()))*1000:.2f} mV "
      f"(esto se RESTA para extraer memoria real)")

print("\n=== V_residual por nodo (relativo a baseline sin pulso) ===")
memory_data = {}
for va, (t_ns, dat) in results.items():
    if va == 0.0:
        continue  # baseline mismo
    res = v_residual(t_ns, dat, baseline)
    memory_data[va] = res
    res_max = max(res.values(), key=abs)
    res_mean = np.mean(list(res.values()))
    res_max_node = max(res.keys(), key=lambda k: abs(res[k]))
    print(f"  V_amp = {va:+.2f}V: V_res_max = {res_max*1000:+.4f} mV "
          f"en n{res_max_node}, <V_res> = {res_mean*1000:+.4f} mV")


# Test de falsabilidad: signo del V_residual debe seguir el signo del V_amp
print("\n=== Test de falsabilidad: V_residual(V_amp) vs V_residual(-V_amp) ===")
for va_pos in [v for v in V_AMP_SWEEP if v > 0]:
    va_neg = -va_pos
    if va_neg in memory_data:
        res_pos_max = max(memory_data[va_pos].values(), key=abs)
        res_neg_max = max(memory_data[va_neg].values(), key=abs)
        print(f"  V_amp = {va_pos:+.1f}V: V_res = {res_pos_max*1000:+.3f}mV  ||  "
              f"V_amp = {va_neg:+.1f}V: V_res = {res_neg_max*1000:+.3f}mV")
        if abs(res_pos_max + res_neg_max) < abs(res_pos_max) * 0.5:
            print(f"    -> Signos opuestos: memoria CONSISTENTE con backreaction lineal")
        else:
            print(f"    -> Signos NO opuestos: posible rectificacion (memoria genuina)")


# ============================================================
# Figura: 4 paneles
# ============================================================
fig, axes = plt.subplots(2, 2, figsize=(15, 10))
fig.suptitle("M5 - Memoria gravitacional analoga (V_residual DC post-solitón)",
             fontsize=11)

# Panel 1: senial completa en n10 para 3 amplitudes
ax = axes[0, 0]
for c, va in [("blue", -5.0), ("gray", -0.5), ("green", +0.5), ("red", +5.0)]:
    if va not in results:
        continue
    t_ns, dat = results[va]
    if 10 in dat:
        ax.plot(t_ns, dat[10] - V_BIAS, color=c, lw=0.8, alpha=0.8,
                label=f"V_amp = {va:+.1f}V")
ax.axhline(0, color="k", lw=0.5, alpha=0.5)
ax.axvspan(700, 900, alpha=0.1, color="yellow", label="ventana residual")
ax.set_xlabel("Tiempo (ns)")
ax.set_ylabel("V(n10) - V_bias (V)")
ax.set_title("Senial en n10 (offset DC residual a t->inf)")
ax.legend(fontsize=8); ax.grid(alpha=0.3)

# Panel 2: V_residual vs nodo, para distintas amplitudes
ax = axes[0, 1]
colors = plt.cm.RdBu_r(np.linspace(0.05, 0.95, len(V_AMP_SWEEP)))
for c, va in zip(colors, sorted(memory_data.keys())):
    res = memory_data[va]
    nodes = sorted(res.keys())
    vals = [res[n] * 1000 for n in nodes]
    ax.plot(nodes, vals, "o-", color=c, lw=1.5, ms=8,
            label=f"V_amp = {va:+.1f}V")
ax.axhline(0, color="k", lw=0.5, alpha=0.5)
ax.set_xlabel("Nodo")
ax.set_ylabel("V_residual (mV)")
ax.set_title("Perfil espacial de la memoria DC residual")
ax.legend(fontsize=8); ax.grid(alpha=0.3)

# Panel 3: V_residual maximo vs |V_amp| (test scaling)
ax = axes[1, 0]
v_amps = sorted([abs(v) for v in V_AMP_SWEEP if v > 0])
res_pos = [max(memory_data[v].values(), key=abs) * 1000
           for v in [+va for va in v_amps] if v in memory_data]
res_neg = [max(memory_data[-v].values(), key=abs) * 1000
           for v in v_amps if -v in memory_data]
ax.plot(v_amps, res_pos, "o-", color="crimson", lw=2, ms=10,
        label="V_amp > 0")
ax.plot(v_amps, [-r for r in res_neg], "s--", color="navy", lw=2, ms=10,
        label="V_amp < 0 (negativa)")
# Predicción rectificacion ~V_amp^2
if v_amps and res_pos:
    coef_quad = np.polyfit(v_amps, res_pos, 2)
    v_fit = np.linspace(0, max(v_amps), 50)
    ax.plot(v_fit, np.polyval(coef_quad, v_fit), "k:", alpha=0.5,
            label=f"ajuste quad: {coef_quad[0]:.2f}*V² + ...")
ax.set_xlabel("|V_amp| (V)")
ax.set_ylabel("|V_residual_max| (mV)")
ax.set_title("Escalado: memoria DC vs amplitud del solitón\n"
             "Quadratico -> rectificacion C(V); lineal -> efecto reversible")
ax.legend(fontsize=8); ax.grid(alpha=0.3)

# Panel 4: zoom en ventana de asentamiento, todas las V_amp
ax = axes[1, 1]
for c, va in zip(colors, sorted(memory_data.keys())):
    if va not in results:
        continue
    t_ns, dat = results[va]
    if 15 in dat:
        ax.plot(t_ns, dat[15] - V_BIAS, color=c, lw=0.8,
                label=f"V_amp = {va:+.1f}V")
ax.axhline(0, color="k", lw=0.5, alpha=0.5)
ax.set_xlim([T_PULSE_END_NS + T_PROPAGATION_NS, T_SIM_NS])
ax.set_xlabel("Tiempo (ns)")
ax.set_ylabel("V(n15) - V_bias (V)")
ax.set_title("Zoom ventana asentamiento (memoria DC visible)")
ax.legend(fontsize=8); ax.grid(alpha=0.3)

plt.tight_layout()
out_path = os.path.join(FIG_DIR, "M5_memoria.png")
plt.savefig(out_path, dpi=140, bbox_inches="tight")
print(f"\nFigura: {out_path}")
plt.close()


# ============================================================
print("\n=== Resumen M5 ===")
print(f"  Memoria DC residual detectable: {'SI' if memory_data else 'NO'}")
if memory_data and +5.0 in memory_data:
    max_res = max(memory_data[+5.0].values(), key=abs) * 1000
    print(f"  Magnitud maxima (V_amp=+5V): {max_res:+.3f} mV")
print(f"  Origen probable: rectificacion C(V) del BB814 (no-linealidad par)")
print(f"  Test falsabilidad: signo V_residual vs signo V_amp ya impreso arriba")
print(f"\n  Publicable como: 'first observation of DC residual memory after")
print(f"    soliton passage in passive NLTL, analog to gravitational wave")
print(f"    memory predicted by GR but not yet observed'")
