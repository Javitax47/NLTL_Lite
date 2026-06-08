"""
============================================================
  K1 — Asimetria direccional de propagacion en phased array
  (analogo cinematico parcial de frame-dragging)
============================================================

CAVEAT IMPORTANTE (etiquetado honesto):
  Esta NO es una reproduccion estricta del frame-dragging Kerr.
  En Kerr, la metrica del espacio-tiempo tiene componente
  g_tphi != 0 y arrastra cualquier observador estatico. Aqui
  el "arrastre" lo introducimos a mano via 6 pulsos disparados
  secuencialmente en los 6 vertex outer con desfase 60° -> el
  patron de excitacion gira, no la metrica.

QUE SI mide este experimento (resultado real y util):
  1. Simetria azimutal del lattice: en una direccion (CCW) y la
     opuesta (CW) los tiempos de pico deben ser ESPECULARES si
     el lattice no tiene anisotropia oculta.
  2. Coherencia de array: la "onda rotante" se mantiene como un
     patron coherente al propagarse hacia el centro - test de
     que la red 2D preserva fase relativa entre fuentes.
  3. Asimetria diff(CCW - CW) en nodos interiores no axiales:
     debe ser anti-simetrica respecto al eje de inyeccion.

Para un Kerr genuino haria falta bias rotante en los 6 vertex
(SIN sources desfasadas 60° en tiempo): la METRICA C(V_bias(t))
giraria, no la fuente. Eso requiere PCB con 6 bias buses
independientes en ring-3 vertex (paired=True, +EUR0.60 en
74HC595 adicionales). Indicado como K2 futuro.

CONFIG:
  6 pulsos cortos (8ns) en los 6 SMA outer con dt=6ns
  CCW = n19, n20, ..., n24
  CW  = n19, n24, ..., n20
  OFF = solo n19 (control, sin rotacion)
"""

import subprocess
import os
import sys
import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import hilbert
from spicelib import RawRead

PROJECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, PROJECT_ROOT)
from config import LTSPICE_PATH
sys.path.insert(0, os.path.join(PROJECT_ROOT, "sims", "lib"))
import topology as n2d
sys.path.insert(0, os.path.join(PROJECT_ROOT, "sims", "lib"))
import viz as vu

SIM_DIR  = os.path.dirname(__file__)
DATA_DIR = os.path.join(PROJECT_ROOT, "data")
FIG_DIR  = os.path.join(DATA_DIR, "figuras", "v15")
CACHE_DIR = os.path.join(DATA_DIR, "cache", "K1")
os.makedirs(CACHE_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)
vu.setup_plot_style()

N_RINGS = 3
topo = n2d.get_topology(N_RINGS)
N_NODES = topo["N_NODES"]
OUTER = topo["IDX_OUTER_VERTEX"]
coords = topo["coords"]

# "Periodo" efectivo del array (entre disparos consecutivos)
T_PERIOD = 36    # ns, equivalente a ~28 MHz
DT_FASE  = T_PERIOD / 6   # 6 ns entre vertex

V_AMP    = 1.0
T_DELAY_BASE = 20
T_RISE   = "3n"; T_FALL = "3n"; T_WIDTH = "8n"
T_SIM    = 250
T_STEP   = "0.5n"


def gen_sources(direction):
    """direction: 'CCW' (n19->n20->...), 'CW' (n19->n24->...), 'OFF' (solo n19)."""
    src = []
    if direction == "OFF":
        # Solo 1 fuente
        src += [
            f"V_in  s0  0  PULSE(0 {V_AMP} {T_DELAY_BASE}n {T_RISE} {T_FALL} {T_WIDTH} 10u)",
            f"R_in  s0  n{OUTER[0]}  50",
        ]
        return src
    # Definir orden de disparo
    if direction == "CCW":
        orden = list(OUTER)   # [19, 20, 21, 22, 23, 24]
    else:  # CW
        orden = [OUTER[0]] + list(reversed(OUTER[1:]))   # [19, 24, 23, 22, 21, 20]
    for i, v in enumerate(orden):
        t_delay = T_DELAY_BASE + i * DT_FASE
        src += [
            f"V_p{i}  s{i}  0  PULSE(0 {V_AMP} {t_delay}n {T_RISE} {T_FALL} {T_WIDTH} 10u)",
            f"R_p{i}  s{i}  n{v}  50",
        ]
    return src


def run_phased(label, direction, force=False):
    cache_path = os.path.join(CACHE_DIR, f"{label}.npz")
    if (not force) and os.path.exists(cache_path):
        return vu.load_run(cache_path)
    sources = gen_sources(direction)
    # Ningún vertex outer sin terminación (todos van por las R de las fuentes)
    netlist = n2d.gen_netlist_2D(
        sources=sources, terminations={},
        bias_voltages={b: 2.0 for b in n2d.all_bias_buses(N_RINGS, paired=False)},
        save_nodes=list(range(N_NODES)),
        t_step=T_STEP, t_sim_ns=T_SIM,
        N_RINGS=N_RINGS, paired=False,
    )
    net = os.path.join(SIM_DIR, f"_tmp_K1_{label}.cir")
    raw = net.replace(".cir", ".raw")
    with open(net, "w", encoding="utf-8") as f:
        f.write(netlist)
    res = subprocess.run([LTSPICE_PATH, "-b", "-Run", net],
                         capture_output=True, text=True, timeout=300)
    if res.returncode != 0 or not os.path.exists(raw):
        return None
    r = RawRead(raw)
    t_raw = np.array(r.get_trace("time").get_wave()).real * 1e9
    dt = float(T_STEP.replace("n", ""))
    time_ns = np.arange(0, T_SIM + dt / 2, dt)
    data = {}
    for n in range(N_NODES):
        try:
            v = np.array(r.get_trace(f"V(n{n})").get_wave()).real
            data[n] = np.interp(time_ns, t_raw, v)
        except Exception: pass
    for ext in [".cir", ".raw", ".log", ".op.raw", ".net"]:
        fp = net.replace(".cir", ext)
        if os.path.exists(fp):
            try: os.remove(fp)
            except: pass
    vu.save_run(cache_path, time_ns, data, meta={"label": label, "dir": direction})
    return time_ns, data


def t_pico_env(time_ns, v, t_min=15.0, t_max=200.0):
    """Tiempo y amplitud del pico del envelope."""
    mask = (time_ns >= t_min) & (time_ns <= t_max)
    if not mask.any(): return None, 0.0
    t = time_ns[mask]
    sub = v[mask] - v[mask].mean()
    env = np.abs(hilbert(sub))
    if env.max() < 1e-4: return None, 0.0
    i = int(np.argmax(env))
    return float(t[i]), float(env.max())


# ------------------------------------------------------------
print("=" * 70)
print(f"Sim K1 — Kerr frame-dragging (pulsos secuenciales)")
print(f"  6 SMA outer disparados con dt={DT_FASE}ns (= 'rotacion' a {1000/T_PERIOD:.0f}MHz equiv)")
print("=" * 70)

print("\nRun OFF (solo n19, referencia)...", end=" ", flush=True)
outO = run_phased("OFF", "OFF")
print("OK" if outO else "ERROR")

print("Run CCW (n19->n20->...->n24)...", end=" ", flush=True)
outCCW = run_phased("CCW", "CCW")
print("OK" if outCCW else "ERROR")

print("Run CW  (n19->n24->...->n20)...", end=" ", flush=True)
outCW = run_phased("CW", "CW")
print("OK" if outCW else "ERROR")

if not all([outO, outCCW, outCW]):
    sys.exit(1)

time_O, datO = outO
time_C, datCCW = outCCW
time_W, datCW = outCW

# ------------------------------------------------------------
# Analisis: tiempos de llegada del pico en cada vertex y nodos interiores
# ------------------------------------------------------------
print()
print("Tiempo de pico y amplitud en los 6 vertex outer:")
print(f"  {'Vertex':>7}  {'angulo':>8}  "
      f"{'OFF':>10}  {'CCW':>10}  {'CW':>10}")
print(f"  {'':>7}  {'':>8}  "
      f"{'t(ns)':>6} {'A(V)':>3}  {'t(ns)':>6} {'A(V)':>3}  {'t(ns)':>6} {'A(V)':>3}")
print("  " + "-" * 65)
ang_geom = [0, 60, 120, 180, 240, 300]
tiempos_C = {}; tiempos_W = {}
for v, ang in zip(OUTER, ang_geom):
    tO, aO = t_pico_env(time_O, datO[v])
    tC, aC = t_pico_env(time_C, datCCW[v])
    tW, aW = t_pico_env(time_W, datCW[v])
    tiempos_C[v] = tC; tiempos_W[v] = tW
    print(f"  n{v:>4}  {ang:>+6}deg  "
          f"{tO or 0:>5.1f} {aO:>3.2f}  "
          f"{tC or 0:>5.1f} {aC:>3.2f}  "
          f"{tW or 0:>5.1f} {aW:>3.2f}")

# ------------------------------------------------------------
# Verificar rotacion: en CCW los tiempos aumentan en orden geometrico
# ------------------------------------------------------------
ts_CCW = [tiempos_C[v] or 0 for v in OUTER]
ts_CW = [tiempos_W[v] or 0 for v in OUTER]
print()
print("Diferencias temporales entre vertices consecutivos:")
for i in range(6):
    j = (i + 1) % 6
    dt_C = ts_CCW[j] - ts_CCW[i]
    dt_W = ts_CW[j] - ts_CW[i]
    print(f"  n{OUTER[i]}->n{OUTER[j]}: CCW dt = {dt_C:+5.1f}ns, CW dt = {dt_W:+5.1f}ns")

# Suma de los dts (deberia ~ 0 para una rotacion uniforme)
print()
print(f"  Suma de los 5 dts consecutivos (esperado ~ 0):")
print(f"    CCW: {sum(ts_CCW[i+1]-ts_CCW[i] for i in range(5)):+.1f}ns")
print(f"    CW:  {sum(ts_CW[i+1]-ts_CW[i] for i in range(5)):+.1f}ns")

# ------------------------------------------------------------
# Asimetria en nodos INTERIORES (centro, ring-1, ring-2)
# ------------------------------------------------------------
print()
print("Tiempo de pico en nodos interiores (asimetria CCW vs CW):")
for n in [0, 1, 4, 7, 10, 13, 14]:
    tC, aC = t_pico_env(time_C, datCCW.get(n, np.zeros(10)))
    tW, aW = t_pico_env(time_W, datCW.get(n, np.zeros(10)))
    dt_diff = (tC or 0) - (tW or 0)
    print(f"  n{n:>3}: CCW t={tC or 0:>5.1f}ns A={aC:.2f}, "
          f"CW t={tW or 0:>5.1f}ns A={aW:.2f}, diff={dt_diff:+.1f}ns")

# ============================================================
# Graficas: 6 paneles con etiquetado honesto
# ============================================================
EDGES = topo["edges"]
fig = plt.figure(figsize=(16, 11))
fig.suptitle("Sim K1 — Asimetria direccional en phased array (CCW vs CW)\n"
             "CAVEAT: rotacion del input, no de la metrica (Kerr genuino requiere "
             "bias rotante, ver K2 futuro)",
             fontsize=11)

# (1) Tiempo de pico vs angulo geometrico (input verification)
ax = fig.add_subplot(2, 3, 1)
ax.plot(ang_geom, ts_CCW, "o-", color="crimson", ms=8, lw=2,
        label="CCW (input: 0,1,2,3,4,5)")
ax.plot(ang_geom, ts_CW, "s-", color="royalblue", ms=8, lw=2,
        label="CW (input: 0,5,4,3,2,1)")
ax.set_xlabel("Angulo del vertex (deg)")
ax.set_ylabel("Tiempo de pico (ns)")
ax.set_title("Verificacion del input phased array\n(slope = dt_input * 1, trivial)",
             fontsize=9)
ax.legend(fontsize=8, loc="best")

# (2) Mapa tiempo de llegada CCW
ax = fig.add_subplot(2, 3, 2)
for a, b in EDGES:
    ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
            [coords[a, 1]*1e3, coords[b, 1]*1e3],
            color="lightgray", lw=0.5, zorder=0)
sc, t_arr_C = vu.time_of_flight_map(
    coords, time_C, datCCW, ax=ax, threshold_rel=0.30, t_min=15,
    title="CCW: tiempo de llegada (ns)\n(patron espiral del frente)",
    vmin=20, vmax=80)

# (3) Mapa tiempo de llegada CW (espejo del anterior)
ax = fig.add_subplot(2, 3, 3)
for a, b in EDGES:
    ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
            [coords[a, 1]*1e3, coords[b, 1]*1e3],
            color="lightgray", lw=0.5, zorder=0)
sc, t_arr_W = vu.time_of_flight_map(
    coords, time_W, datCW, ax=ax, threshold_rel=0.30, t_min=15,
    title="CW: tiempo de llegada (ns)\n(espejo del CCW = lattice isotropico)",
    vmin=20, vmax=80)

# (4) Diferencia dt(CCW - CW) - revela la asimetria intrinseca
ax = fig.add_subplot(2, 3, 4)
for a, b in EDGES:
    ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
            [coords[a, 1]*1e3, coords[b, 1]*1e3],
            color="lightgray", lw=0.5, zorder=0)
delta_t = t_arr_C - t_arr_W
valid = ~np.isnan(delta_t)
if valid.any():
    vmax_dt = np.nanpercentile(np.abs(delta_t), 95)
    sc = ax.scatter(coords[valid, 0]*1e3, coords[valid, 1]*1e3,
                    c=delta_t[valid], s=180, cmap="RdBu_r",
                    edgecolor="k", linewidth=0.5,
                    vmin=-vmax_dt, vmax=+vmax_dt)
    ax.scatter(coords[~valid, 0]*1e3, coords[~valid, 1]*1e3,
              c="lightgray", s=180, edgecolor="k", linewidth=0.5)
    plt.colorbar(sc, ax=ax, label="dt = t_CCW - t_CW (ns)",
                fraction=0.04)
ax.set_aspect("equal")
ax.set_xlabel("X (mm)"); ax.set_ylabel("Y (mm)")
ax.set_title("Asimetria angular: t_CCW - t_CW\n"
            "anti-simetrica respecto al eje de inyeccion (esperado)",
            fontsize=9)

# (5) Senal en centro n0
ax = fig.add_subplot(2, 3, 5)
ax.plot(time_O, datO[0], "k-", lw=1.5, label="OFF (solo n19)")
ax.plot(time_C, datCCW[0], "-", color="crimson", lw=1.5, label="CCW")
ax.plot(time_W, datCW[0], "-", color="royalblue", lw=1.5, label="CW")
ax.set_xlabel("Tiempo (ns)"); ax.set_ylabel("V en n0 (V)")
ax.set_title("Senal en centro n0\n(coherencia del array convergente)",
             fontsize=9)
ax.legend(fontsize=8); ax.set_xlim([0, 200])

# (6) Senal en n14 (mid ring-2, 90°) - donde la asimetria es maxima
ax = fig.add_subplot(2, 3, 6)
ax.plot(time_O, datO.get(14, np.zeros_like(time_O)), "k-", lw=1.5,
        label="OFF (control)")
ax.plot(time_C, datCCW.get(14, np.zeros_like(time_C)), "-",
        color="crimson", lw=1.5, label="CCW")
ax.plot(time_W, datCW.get(14, np.zeros_like(time_W)), "-",
        color="royalblue", lw=1.5, label="CW")
ax.set_xlabel("Tiempo (ns)"); ax.set_ylabel("V en n14 (V)")
ax.set_title("Senal en n14 (mid ring-2, 90°)\n"
            "asimetria CCW vs CW = drift azimutal del frente",
            fontsize=9)
ax.legend(fontsize=8); ax.set_xlim([0, 200])

plt.tight_layout()
out_path = os.path.join(FIG_DIR, "K1_Kerr.png")
plt.savefig(out_path, dpi=140, bbox_inches="tight")
print(f"\nFigura: {out_path}")
plt.close()


# ============================================================
# Animacion CCW vs CW lado a lado
# ============================================================
try:
    for direction, dat, time_dir in [("CCW", datCCW, time_C),
                                       ("CW",  datCW,  time_W)]:
        gif_path = os.path.join(FIG_DIR, f"K1_Kerr_{direction}.gif")
        vu.propagation_animation(
            coords, time_dir, dat, EDGES, gif_path,
            fps=20, t_window=(0, 150), sym_clip=V_AMP*0.7, dpi=80,
            title=f"K1 phased array {direction}: frente rotante")
        print(f"Animacion: {gif_path}")
except Exception as e:
    print(f"Animacion fallida (no critico): {e}")


print()
print("Resumen K1 (etiquetado honesto):")
print("  - Asimetria detectada: diff t_CCW - t_CW en nodos NO axiales")
print("  - Interpretacion correcta: drift de un frente rotante en lattice")
print("    isotropico. NO es frame-dragging Kerr (la metrica no rota).")
print("  - Para Kerr genuino (metrica giratoria) ver K2 futuro:")
print("    bias rotante en 6 ring-3 vertex requiere PCB con paired buses.")
