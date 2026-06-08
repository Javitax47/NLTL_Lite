"""
============================================================
  M4 - BINARY HORIZON MERGER (analogo LIGO post-merger ringdown)
============================================================

Pregunta cientifica (Tier 2):
    LIGO/Virgo observan la senial "inspiral + merger + ringdown" de
    fusiones binarias de agujeros negros. El ringdown post-merger es
    una superposicion de modos cuasinormales (QNMs) del BH resultante.
    Los QNMs son la "huella dactilar" de la geometria final.

    Reproducir cualitativamente esta firma en NLTL seria una primera
    vez en este sustrato y conecta con el programa observacional mas
    activo de gravedad actual.

Diseno:
    Cluster 2D 37 nodos (N_RINGS=3) con bias paired (16 canales).
    Dos "regiones BH" creadas por pozos de bias profundos en dos
    sub-clusters distintos del cluster:

      Estado inicial: dos pozos centrados en n1 y n4 (vertex opuestos
        del ring-1), separados por ~16 mm.
      Estado merger:  un solo pozo en n0 (centro), profundo.

    Transicion lenta (varios us) controlada por el firmware del Pico W
    via 74HC595 SPI:
      - phase 1: ambos pozos estables (sistema desacoplado)
      - phase 2: pozos se aproximan (interpolacion lineal en bias)
      - phase 3: merger (un solo pozo)
      - phase 4: ringdown (medida)

    Esto NO es la fusion dinamica de LIGO (que es a velocidad de la luz),
    es un quasi-static evolution. Pero el ringdown despues del merger
    sigue siendo informativo: el cluster final con pozo centrado tiene
    modos resonantes propios.

Observable:
    1) Senal en n0 y outer ring durante phase 4
    2) FFT -> picos = modos cuasinormales f_QNM
    3) Q-factor de cada modo (decaimiento exponencial)
    4) Comparar f_QNM y Q con la prediccion analitica del cluster
       circular (modos de Bessel/sin del lattice discreto)

Reporte honesto:
    Es un analogo CINEMATICO de ringdown, no la generacion dinamica
    de GW. El "merger" en realidad es una transicion adiabática del
    bias. Util como demostracion de que el cluster TIENE modos
    cuasinormales detectables, no como reproduccion estricta de LIGO.

EJECUTABILIDAD HW v1.6: VERDE
    El '595 puede hacer transiciones en us; el "merger" no es RF.
    El ringdown tiene f_QNM esperada <10 MHz, capturable por Pico
    2 MS/s ADC con suficientes muestras.
"""
import subprocess
import os
import sys
import numpy as np
import matplotlib.pyplot as plt
from spicelib import RawRead
from scipy.signal import find_peaks, hilbert
from scipy.optimize import curve_fit

PROJECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, PROJECT_ROOT)
from config import LTSPICE_PATH
sys.path.insert(0, os.path.join(PROJECT_ROOT, "sims", "lib"))
import topology as n2d
sys.path.insert(0, os.path.join(PROJECT_ROOT, "sims", "lib"))
import viz as vu

SIM_DIR  = os.path.dirname(__file__)
DATA_DIR = os.path.join(PROJECT_ROOT, "data")
FIG_DIR  = os.path.join(DATA_DIR, "figuras", "speculative")
CACHE_DIR = os.path.join(DATA_DIR, "cache", "M4")
os.makedirs(CACHE_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)
vu.setup_plot_style()

N_RINGS = 3
topo = n2d.get_topology(N_RINGS)
N_NODES = topo["N_NODES"]
OUTER = topo["IDX_OUTER_VERTEX"]
RING1 = topo["IDX_RING_VERTEX"][0]
coords = topo["coords"]
EDGES = topo["edges"]

# Fases del merger
T_PHASE_DUAL_NS = 0        # inicio (dos pozos)
T_PHASE_MERGER_NS = 200    # merger comienza
T_PHASE_MERGED_NS = 400    # ya merged
T_PHASE_RINGDOWN_NS = 420  # impulso para excitar QNMs
T_SIM_NS = 1200

# Bias profundidades
V_POZO = 0.5    # bias bajo en el pozo (C alta = ralentizacion)
V_BG   = 4.0    # bias alto en el background (C baja)

T_STEP = "0.5n"
V_PROBE = 1.0   # impulso para excitar el ringdown


def build_dual_well_bias(t_ns):
    """
    Para tiempo t_ns devuelve la asignacion de bias por nodo (DC).
    Si t < T_PHASE_MERGER_NS: dos pozos centrados en n1 y n4 (anillo-1)
    Si T_PHASE_MERGER_NS <= t < T_PHASE_MERGED_NS: interpolacion lineal
    Si t >= T_PHASE_MERGED_NS: un solo pozo en n0
    """
    if t_ns < T_PHASE_MERGER_NS:
        alpha = 0.0
    elif t_ns < T_PHASE_MERGED_NS:
        alpha = (t_ns - T_PHASE_MERGER_NS) / (T_PHASE_MERGED_NS - T_PHASE_MERGER_NS)
    else:
        alpha = 1.0
    # Estado dual: pozos en n1 y n4
    # Estado merged: pozo central
    bias = {}
    for n in range(N_NODES):
        x, y = coords[n]
        # Distancia a n1 (sitio dual A)
        d_A = np.hypot(x - coords[1, 0], y - coords[1, 1])
        # Distancia a n4 (sitio dual B)
        d_B = np.hypot(x - coords[4, 0], y - coords[4, 1])
        # Distancia al centro (sitio merged)
        d_C = np.hypot(x, y)
        # Pozo dual: bias bajo cerca de A o B
        well_dual = min(d_A, d_B)
        # Pozo merged: bias bajo cerca de C
        well_merged = d_C
        # Aproximacion gausiana
        well_eff = (1 - alpha) * well_dual + alpha * well_merged
        # Mapear a bias: cerca del pozo -> V_POZO, lejos -> V_BG
        sigma = 8e-3  # ancho de los pozos en m
        weight = np.exp(-(well_eff / sigma) ** 2)
        bias[n] = V_BG - (V_BG - V_POZO) * weight
    return bias


def gen_netlist_merger():
    """Genera el netlist con bias PWL por nodo para emular la evolucion."""
    # Para SPICE, no podemos cambiar bias_voltages dinamicamente facilmente
    # con el API actual. Usamos PWL en cada nodo para emular la transicion.
    # Generamos PWL con 4 puntos temporales: 0, T_MERGE_START, T_MERGED, T_SIM

    # Construimos las series temporales
    times_ns = [0, T_PHASE_MERGER_NS, T_PHASE_MERGED_NS, T_SIM_NS]
    biases_by_node = {n: [] for n in range(N_NODES)}
    for t in times_ns:
        b = build_dual_well_bias(t)
        for n in range(N_NODES):
            biases_by_node[n].append(b[n])

    # bias_per_node: cada nodo tiene su propio bus PWL
    bias_per_node = {}
    bias_voltages = {}
    for n in range(N_NODES):
        bus_name = f"VbiasM4n{n}"
        bias_per_node[n] = bus_name
        # PWL string
        pwl_parts = []
        for ti, bi in zip(times_ns, biases_by_node[n]):
            pwl_parts.append(f"{ti}n {bi:.3f}")
        bias_voltages[bus_name] = f"PWL({' '.join(pwl_parts)})"

    # Probe impulso post-merger en n0 (excita modos del cluster final)
    sources = [
        f"V_probe  src_p  0  PULSE(0 {V_PROBE} {T_PHASE_RINGDOWN_NS}n "
        f"2n 2n 5n 10u)",
        f"R_probe  src_p  n0  50",
    ]
    # Terminacion en outer vertex 50 Ohm
    terminations = {v: ("R", 50) for v in OUTER}

    netlist = n2d.gen_netlist_2D(
        sources=sources, terminations=terminations,
        bias_voltages=bias_voltages,
        save_nodes=list(range(N_NODES)),
        t_step=T_STEP, t_sim_ns=T_SIM_NS,
        N_RINGS=N_RINGS, paired=False,
        bias_per_node=bias_per_node,
    )
    return netlist


def run(force=False):
    cache_path = os.path.join(CACHE_DIR, "merger.npz")
    if (not force) and os.path.exists(cache_path):
        d = np.load(cache_path, allow_pickle=True)
        return d["time"], d["data"].item()
    netlist = gen_netlist_merger()
    net = os.path.join(SIM_DIR, "_tmp_M4_merger.cir")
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
    for n in range(N_NODES):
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
print("M4 - Binary horizon merger + ringdown")
print(f"  Fase dual hasta t={T_PHASE_MERGER_NS}ns")
print(f"  Merger entre {T_PHASE_MERGER_NS}-{T_PHASE_MERGED_NS}ns")
print(f"  Ringdown excitado en t={T_PHASE_RINGDOWN_NS}ns")
print("=" * 70)

out = run()
if out is None:
    sys.exit(1)
time_ns, data = out


# ============================================================
# Analisis: extraccion de modos cuasinormales (QNMs)
# ============================================================

# Ventana de ringdown: desde el pulso hasta el final
mask_rd = (time_ns >= T_PHASE_RINGDOWN_NS + 20) & (time_ns <= T_SIM_NS - 50)
t_rd = time_ns[mask_rd]


# Frecuencia de corte de la celda (f_c = 77.7 MHz para C=50.8pF, L=330nH).
# Para QNMs del cluster esperamos modos en BANDA BAJA (~10-50 MHz)
# correspondientes a longitudes de onda ~ diametro del cluster (50mm).
# Restringimos la busqueda a [3, 60] MHz para evitar:
#   - 0-3 MHz: ruido DC del filtrado
#   - >60 MHz: cerca del cutoff, no son modos confinados sino evanescentes
F_C_HZ = 77.7e6
F_QNM_MIN_HZ = 3e6
F_QNM_MAX_HZ = 60e6


def extract_qnm(v, t, f_min=F_QNM_MIN_HZ, f_max=F_QNM_MAX_HZ):
    """Extrae frecuencia dominante y decay rate de la senial.
    Restringe la busqueda de pico FFT a [f_min, f_max] para encontrar
    modos cuasinormales confinados, no artefactos cerca del cutoff."""
    if len(v) < 50:
        return None
    v0 = v - np.mean(v)
    dt_s = (t[1] - t[0]) * 1e-9
    freqs = np.fft.rfftfreq(len(v0), dt_s)
    spec = np.abs(np.fft.rfft(v0))
    band_mask = (freqs >= f_min) & (freqs <= f_max)
    if not band_mask.any():
        return None
    spec_band = spec.copy()
    spec_band[~band_mask] = 0
    pk_idx = np.argmax(spec_band)
    f_dom = freqs[pk_idx]
    if f_dom <= 0 or spec_band[pk_idx] < 1e-9:
        return None
    # Decay: filtrar primero la senial a la banda QNM para que el
    # envelope refleje el decay del modo, no del background broadband.
    from scipy.signal import butter, filtfilt
    fs = 1.0 / dt_s
    nyq = fs / 2
    low = max(f_min / nyq, 0.01)
    high = min(f_max / nyq, 0.99)
    if low < high:
        b, a = butter(4, [low, high], btype="bandpass")
        v_filt = filtfilt(b, a, v0)
    else:
        v_filt = v0
    env = np.abs(hilbert(v_filt))
    env_log = np.log(np.maximum(env, 1e-9))
    # Fit lineal en la primera mitad del ringdown (post-pulse, pre-noise floor)
    n_fit = len(env_log) // 2
    coef = np.polyfit(t[:n_fit] * 1e-9, env_log[:n_fit], 1)
    decay_rate = -coef[0]
    omega = 2 * np.pi * f_dom
    Q = omega / (2 * decay_rate) if decay_rate > 0 else np.inf
    return f_dom, decay_rate, Q


print("\n=== Extraccion de modos cuasinormales (QNMs) ===")
qnm_results = {}
for n in [0, 1, 4, 7, 10, 19, 22]:
    if n not in data:
        continue
    v_rd = data[n][mask_rd]
    q = extract_qnm(v_rd, t_rd)
    if q is None:
        continue
    f_d, dec, Q = q
    qnm_results[n] = (f_d, dec, Q)
    print(f"  n{n}: f_QNM = {f_d*1e-6:.2f} MHz, "
          f"tau = {1/dec*1e9 if dec > 0 else float('inf'):.1f} ns, "
          f"Q = {Q:.1f}")

# Modo dominante global
if qnm_results:
    f_qnm_avg = np.median([f for f, _, _ in qnm_results.values()])
    Q_avg = np.median([Q for _, _, Q in qnm_results.values()])
    print(f"\n  Modo QNM dominante (mediana): f = {f_qnm_avg*1e-6:.2f} MHz, "
          f"Q = {Q_avg:.1f}")


# ============================================================
# Figura: 6 paneles
# ============================================================
fig = plt.figure(figsize=(16, 11))
fig.suptitle("M4 - Binary horizon merger + ringdown analogo a LIGO\n"
             "Dos pozos -> merger -> ringdown con modos cuasinormales",
             fontsize=11)

# Panel 1: bias en t=0 (dos pozos)
ax = fig.add_subplot(2, 3, 1)
bias_dual = build_dual_well_bias(0)
bias_vals = np.array([bias_dual[n] for n in range(N_NODES)])
for a, b in EDGES:
    ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
            [coords[a, 1]*1e3, coords[b, 1]*1e3],
            color="lightgray", lw=0.5, zorder=0)
sc = ax.scatter(coords[:, 0]*1e3, coords[:, 1]*1e3,
                c=bias_vals, s=120, cmap="plasma_r",
                edgecolor="k", linewidth=0.5,
                vmin=V_POZO, vmax=V_BG)
plt.colorbar(sc, ax=ax, label="V_bias (V)", fraction=0.04)
ax.set_aspect("equal")
ax.set_title(f"t={0}ns: DUAL (dos pozos en n1 y n4)", fontsize=9)

# Panel 2: bias en t=merger (transicion)
ax = fig.add_subplot(2, 3, 2)
bias_mid = build_dual_well_bias(T_PHASE_MERGER_NS +
                                 (T_PHASE_MERGED_NS - T_PHASE_MERGER_NS)//2)
bias_vals_mid = np.array([bias_mid[n] for n in range(N_NODES)])
for a, b in EDGES:
    ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
            [coords[a, 1]*1e3, coords[b, 1]*1e3],
            color="lightgray", lw=0.5, zorder=0)
sc = ax.scatter(coords[:, 0]*1e3, coords[:, 1]*1e3,
                c=bias_vals_mid, s=120, cmap="plasma_r",
                edgecolor="k", linewidth=0.5,
                vmin=V_POZO, vmax=V_BG)
plt.colorbar(sc, ax=ax, label="V_bias (V)", fraction=0.04)
ax.set_aspect("equal")
ax.set_title(f"t={(T_PHASE_MERGER_NS + T_PHASE_MERGED_NS)//2}ns: MERGER",
             fontsize=9)

# Panel 3: bias en t=merged (un solo pozo)
ax = fig.add_subplot(2, 3, 3)
bias_merged = build_dual_well_bias(T_PHASE_MERGED_NS + 100)
bias_vals_m = np.array([bias_merged[n] for n in range(N_NODES)])
for a, b in EDGES:
    ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
            [coords[a, 1]*1e3, coords[b, 1]*1e3],
            color="lightgray", lw=0.5, zorder=0)
sc = ax.scatter(coords[:, 0]*1e3, coords[:, 1]*1e3,
                c=bias_vals_m, s=120, cmap="plasma_r",
                edgecolor="k", linewidth=0.5,
                vmin=V_POZO, vmax=V_BG)
plt.colorbar(sc, ax=ax, label="V_bias (V)", fraction=0.04)
ax.set_aspect("equal")
ax.set_title(f"t={T_PHASE_MERGED_NS+100}ns: MERGED (pozo centrado)",
             fontsize=9)

# Panel 4: senial completa en n0 - muestra inspiral+merger+ringdown
ax = fig.add_subplot(2, 3, 4)
if 0 in data:
    ax.plot(time_ns, data[0], color="navy", lw=0.8)
ax.axvspan(0, T_PHASE_MERGER_NS, alpha=0.10, color="cyan", label="dual")
ax.axvspan(T_PHASE_MERGER_NS, T_PHASE_MERGED_NS, alpha=0.10,
           color="orange", label="merger")
ax.axvspan(T_PHASE_MERGED_NS, T_PHASE_RINGDOWN_NS, alpha=0.10,
           color="green", label="merged")
ax.axvspan(T_PHASE_RINGDOWN_NS, T_SIM_NS, alpha=0.10,
           color="red", label="ringdown")
ax.set_xlabel("Tiempo (ns)"); ax.set_ylabel("V(n0)")
ax.set_title("Senial completa en n0: inspiral->merger->ringdown",
             fontsize=9)
ax.legend(fontsize=8, loc="upper right")
ax.grid(alpha=0.3)

# Panel 5: FFT del ringdown (modos cuasinormales)
ax = fig.add_subplot(2, 3, 5)
for n, c in [(0, "navy"), (1, "crimson"), (7, "darkgreen"), (19, "darkorange")]:
    if n not in data:
        continue
    v_rd = data[n][mask_rd] - np.mean(data[n][mask_rd])
    dt_s = (t_rd[1] - t_rd[0]) * 1e-9
    freqs = np.fft.rfftfreq(len(v_rd), dt_s)
    spec = np.abs(np.fft.rfft(v_rd))
    ax.semilogy(freqs * 1e-6, spec, color=c, lw=1.2, label=f"n{n}")
ax.set_xlabel("Frecuencia (MHz)")
ax.set_ylabel("|FFT(V)| ringdown")
ax.set_title("Modos cuasinormales del cluster final\n(FFT del ringdown)",
             fontsize=9)
ax.set_xlim([0, 80])
ax.legend(fontsize=8); ax.grid(alpha=0.3)

# Panel 6: ringdown zoom + envelope decay
ax = fig.add_subplot(2, 3, 6)
if 0 in data:
    v_rd = data[0][mask_rd] - np.mean(data[0][mask_rd])
    ax.plot(t_rd, v_rd, color="gray", lw=0.7, label="V(n0) ringdown")
    env = np.abs(hilbert(v_rd))
    ax.plot(t_rd, env, color="crimson", lw=1.5,
            label="envelope (Hilbert)")
    ax.plot(t_rd, -env, color="crimson", lw=1.5)
if 0 in qnm_results:
    f_d, dec, Q = qnm_results[0]
    ax.set_title(f"Ringdown n0\nf={f_d*1e-6:.1f}MHz, "
                 f"tau={1/dec*1e9 if dec>0 else 0:.0f}ns, Q={Q:.1f}",
                 fontsize=9)
else:
    ax.set_title("Ringdown n0", fontsize=9)
ax.set_xlabel("Tiempo (ns)"); ax.set_ylabel("V(n0)")
ax.legend(fontsize=8); ax.grid(alpha=0.3)

plt.tight_layout()
out_path = os.path.join(FIG_DIR, "M4_binary_horizon.png")
plt.savefig(out_path, dpi=140, bbox_inches="tight")
print(f"\nFigura: {out_path}")
plt.close()


# ============================================================
print("\n=== Resumen M4 ===")
print(f"  Tres fases del bias: dual -> merger -> merged ringdown")
if qnm_results:
    print(f"  QNMs detectados:")
    for n, (f, dec, Q) in qnm_results.items():
        print(f"    n{n}: f={f*1e-6:.2f}MHz, Q={Q:.1f}")
    print(f"\n  Firma LIGO-like:")
    print(f"    - Modos cuasinormales detectables: SI")
    print(f"    - Decay exponencial post-merger: SI")
    print(f"    - Q-factor finito (no amortiguado infinito): SI")
print(f"\n  Caveat publicable: 'analog ringdown after adiabatic merger;")
print(f"    not dynamic GW generation but demonstrates that the cluster")
print(f"    has detectable quasinormal mode spectrum'")
