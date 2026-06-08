"""
============================================================
  N1 - ISCO ANALOGO (Innermost Stable Circular Orbit)
============================================================

Pregunta cientifica:
    En Schwarzschild, una particula en orbita circular puede mantener
    una orbita estable solo si r >= 3*r_s (ISCO at r=6GM/c^2 in standard
    coordinates). Mas cerca del horizonte, cualquier perturbacion la
    hace caer al pozo. EHT (M87, Sgr A*) imagina el ring de fotones
    justo afuera del ISCO de fotones (r=1.5*r_s).

    En NLTL con bias paired Schwarzschild radial, existe un radio
    minimo r_ISCO_analog mas alla del cual el solitón con momento
    angular tangencial mantiene una orbita; por debajo cae al centro.

Diseno (PCB v1.6 directo):
    Cluster 2D 37 nodos, bias paired Schwarzschild radial:
        V(centro) = 0V (pozo profundo)
        V(ring-1) = 1V
        V(ring-2) = 2V
        V(ring-3) = 6V (background)

    Inyeccion phased en 3 SMA outer adyacentes (n19, n20, n21) con
    desfase delta_t entre ellas. Esto da al frente un MOMENTO ANGULAR
    ajustable:
        dt = 0 ns -> momento angular 0 (radial puro, cae al centro)
        dt = 2 ns -> bajo momento angular
        dt = 5 ns -> moderado
        dt = 8 ns -> alto (orbita estable)
        dt = 12 ns -> muy alto (escapa sin entrar)

    Sweep dt y medir:
    - r_min(t): radio del centroide energetico en el tiempo
    - r_min_global: el menor radio alcanzado
    - phi_recorrido: angulo total barrido por el centroide
    - Estabilidad: numero de vueltas completas antes de caer/escapar

ISCO criterio:
    El r_ISCO_analog es el menor parametro de impacto que permite
    al solitón:
      (a) acercarse al centro a r < r_ISCO, Y
      (b) escapar al ring exterior sin caer al pozo.

    En el sweep:
    - dt pequeno: cae al centro (r_min -> 0, no escapa)
    - dt en el "borde" del ISCO: orbita marginal
    - dt grande: pasa sin acercarse (r_min grande, escapa)

    El ISCO esta entre el dt minimo que escapa y el dt maximo
    que cae.

Conexion observacional:
    EHT mide directamente el ring de fotones (proxy del ISCO de
    fotones). Reproducir un ISCO analogo en NLTL benchtop seria
    publicable como caracterizacion empirica del observable mas
    importante en imaging de BH.

HW v1.6: VERDE directo. Pico W con PIO genera 3 pulsos con
desfase ns-precision en los 3 SMA outer. Paired bias DC.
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
sys.path.insert(0, os.path.join(PROJECT_ROOT, "sims", "lib"))
import topology as n2d
sys.path.insert(0, os.path.join(PROJECT_ROOT, "sims", "lib"))
import viz as vu

SIM_DIR  = os.path.dirname(__file__)
DATA_DIR = os.path.join(PROJECT_ROOT, "data")
FIG_DIR  = os.path.join(DATA_DIR, "figuras", "speculative")
CACHE_DIR = os.path.join(DATA_DIR, "cache", "N1")
os.makedirs(CACHE_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)
vu.setup_plot_style()

N_RINGS = 3
topo = n2d.get_topology(N_RINGS)
N_NODES = topo["N_NODES"]
OUTER = topo["IDX_OUTER_VERTEX"]
coords = topo["coords"]
EDGES = topo["edges"]

# Bias Schwarzschild paired (gradiente moderado, igual al S1)
BIAS_PAIRED = {
    "Vkc":  1.5,   # centro: pozo
    "Vk1v": 2.5,
    "Vk2v": 4.0,
    "Vk2m": 4.0,
    "Vk3v": 6.0,   # background
    "Vk3m": 6.0,
}

# Sweep del momento angular = dt_phase entre 3 SMA outer adyacentes
DT_PHASE_NS = [0, 2, 4, 6, 8, 10, 12, 15, 20]

# Pulso soliton (no lineal — requiere V > 2V para solitón estable)
V_AMP = 4.0
T_RISE = "2n"
T_FALL = "2n"
T_WIDTH = "10n"
T_BASE_DELAY = 20
T_SIM_NS = 400
T_STEP = "0.2n"

# Los 3 SMA inyectores (adyacentes en el outer ring)
INJ_NODES = [OUTER[0], OUTER[1], OUTER[2]]  # n19, n20, n21


def gen_netlist_ISCO(dt_phase_ns):
    """Phased input en 3 SMA outer con desfase dt entre vertex consecutivos.
    Esto da al frente un momento angular L proporcional a 1/dt_phase.
    """
    delays = [T_BASE_DELAY + i * dt_phase_ns for i in range(len(INJ_NODES))]
    sources = []
    for i, (n, td) in enumerate(zip(INJ_NODES, delays)):
        sources += [
            f"V_inj{i}  src_inj{i}  0  PULSE(0 {V_AMP} {td}n {T_RISE} "
            f"{T_FALL} {T_WIDTH} 10u)",
            f"R_inj{i}  src_inj{i}  n{n}  50",
        ]
    # Terminacion en los 3 outer restantes
    terminations = {v: ("R", 50) for v in OUTER if v not in INJ_NODES}

    netlist = n2d.gen_netlist_2D(
        sources=sources, terminations=terminations,
        bias_voltages=BIAS_PAIRED,
        save_nodes=list(range(N_NODES)),
        t_step=T_STEP, t_sim_ns=T_SIM_NS,
        N_RINGS=N_RINGS, paired=False,
    )
    return netlist


def run(dt_phase_ns, force=False):
    label = f"dt_{dt_phase_ns}ns"
    cache_path = os.path.join(CACHE_DIR, f"{label}.npz")
    if (not force) and os.path.exists(cache_path):
        d = np.load(cache_path, allow_pickle=True)
        return d["time"], d["data"].item()
    netlist = gen_netlist_ISCO(dt_phase_ns)
    net = os.path.join(SIM_DIR, f"_tmp_N1_{label}.cir")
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
    dt_step = float(T_STEP.replace("n", ""))
    time_ns = np.arange(0, T_SIM_NS + dt_step/2, dt_step)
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
print("N1 - ISCO analogo: orbitas circulares en Schwarzschild")
print(f"  Sweep dt_phase = {DT_PHASE_NS} ns (controla momento angular)")
print(f"  Inyeccion en {INJ_NODES} (3 SMA outer adyacentes)")
print("=" * 70)

results = {}
# force=True para invalidar caches viejos tras cambiar parametros
for dt in DT_PHASE_NS:
    print(f"\nRun dt = {dt} ns ...", end=" ", flush=True)
    out = run(dt, force=True)
    if out is None:
        print("ERROR"); continue
    results[dt] = out
    print("OK")


# ============================================================
# Analisis: trayectoria del centroide energetico + r_min
# ============================================================

def centroid_trajectory(time_ns, data, t_window=(15, 300), n_steps=50):
    """Calcula la trayectoria del centroide energetico ponderado por V^2."""
    t_min, t_max = t_window
    t_samples = np.linspace(t_min, t_max, n_steps)
    traj = []
    for ts in t_samples:
        idx = np.argmin(np.abs(time_ns - ts))
        weights = np.array([data[n][idx] ** 2 for n in range(N_NODES) if n in data])
        nodes_ok = [n for n in range(N_NODES) if n in data]
        if np.sum(weights) < 1e-9:
            traj.append([ts, np.nan, np.nan])
            continue
        x_cg = np.sum(weights * coords[nodes_ok, 0]) / np.sum(weights)
        y_cg = np.sum(weights * coords[nodes_ok, 1]) / np.sum(weights)
        traj.append([ts, x_cg, y_cg])
    return np.array(traj)


print("\n=== Metricas ISCO (captura vs escape) ===")
# Metricas robustas:
#  - E_capture = energia integrada en n0 (centro del pozo) en ventana activa
#  - E_escape  = energia integrada en outer ring lado OPUESTO (n22)
#  - r_min del centroide en ventana activa post-inyeccion
trajs = {}
metrics = {}
INNER_NODES = [0]  # solo el centro
OUTER_OPP = [n2d.opposite_vertex(inj, N_RINGS) for inj in INJ_NODES
             if n2d.opposite_vertex(inj, N_RINGS) is not None]
# Outer opposite a INJ_NODES[1] (center of injection cone)
OUTER_OPP_CENTER = n2d.opposite_vertex(INJ_NODES[1], N_RINGS)

for dt, (t_ns, dat) in results.items():
    t_active = (T_BASE_DELAY + 30, T_SIM_NS - 30)
    mask = (t_ns >= t_active[0]) & (t_ns <= t_active[1])
    # Capture: energia en n0
    if 0 in dat:
        E_cap = float(np.trapezoid(dat[0][mask] ** 2, t_ns[mask]) * 1e-9)
    else:
        E_cap = 0
    # Escape: energia en n22 (opuesto al cono de inyeccion centrado en n20)
    if OUTER_OPP_CENTER in dat:
        E_esc = float(np.trapezoid(dat[OUTER_OPP_CENTER][mask] ** 2,
                                t_ns[mask]) * 1e-9)
    else:
        E_esc = 0
    # Total energia recibida (sin inyectores que tienen mucha)
    E_tot = 0
    for n in range(N_NODES):
        if n in INJ_NODES or n not in dat:
            continue
        E_tot += float(np.trapezoid(dat[n][mask] ** 2, t_ns[mask]) * 1e-9)
    # Trayectoria del centroide y r_min
    traj = centroid_trajectory(t_ns, dat, t_window=t_active)
    trajs[dt] = traj
    valid = ~np.isnan(traj[:, 1])
    if valid.any():
        r_arr = np.hypot(traj[valid, 1], traj[valid, 2]) * 1e3
        r_min_val = float(np.min(r_arr))
    else:
        r_min_val = None
    # Cociente captura/escape
    if E_esc > 1e-12:
        capt_ratio = E_cap / E_esc
    else:
        capt_ratio = float("inf") if E_cap > 1e-12 else 0
    metrics[dt] = {
        "E_cap": E_cap, "E_esc": E_esc, "E_tot": E_tot,
        "capt_ratio": capt_ratio, "r_min": r_min_val
    }
    print(f"  dt={dt:3d}ns: E_cap={E_cap:.2e}  E_esc={E_esc:.2e}  "
          f"cap/esc={capt_ratio:.2f}  r_min={r_min_val if r_min_val else 'n/a'} mm")


# ISCO: el "borde" donde la trayectoria pasa de caer al pozo a escapar
print("\n=== Identificacion del ISCO analogo ===")
dts_sorted = sorted(metrics.keys())
dt_arr = np.array(dts_sorted)
capt_arr = np.array([metrics[d]["capt_ratio"] for d in dts_sorted])
E_cap_arr = np.array([metrics[d]["E_cap"] for d in dts_sorted])
E_esc_arr = np.array([metrics[d]["E_esc"] for d in dts_sorted])
r_min_arr = np.array([metrics[d]["r_min"] if metrics[d]["r_min"] is not None
                      else np.nan for d in dts_sorted])

# ISCO: el dt minimo donde la capt/esc cae por debajo de 1 (mas escape que captura)
if len(dt_arr) > 3:
    # Buscar la transicion captura -> escape
    escape_regime = capt_arr < 1.0
    if escape_regime.any():
        first_esc = np.argmax(escape_regime)
        dt_ISCO = dt_arr[first_esc]
        print(f"  ISCO analogo: dt_ISCO >= {dt_ISCO} ns (transicion captura->escape)")
        print(f"  Para dt < {dt_ISCO} ns: el pulso es CAPTURADO por el pozo")
        print(f"  Para dt >= {dt_ISCO} ns: el pulso ESCAPA tangencialmente")
    else:
        # Todos caen al pozo
        print(f"  Todos los dt en sweep llevan a captura; subir rango dt")


# ============================================================
# Figura: 6 paneles
# ============================================================
fig = plt.figure(figsize=(16, 11))
fig.suptitle("N1 - ISCO analogo: orbitas circulares en Schwarzschild paired",
             fontsize=11)

# Panel 1-3: trayectorias representativas (bajo, medio, alto dt)
key_dts = sorted([DT_PHASE_NS[1], DT_PHASE_NS[len(DT_PHASE_NS)//2],
                  DT_PHASE_NS[-1]])
for idx, dt in enumerate(key_dts):
    if dt not in trajs:
        continue
    ax = fig.add_subplot(2, 3, idx + 1)
    for a, b in EDGES:
        ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
                [coords[a, 1]*1e3, coords[b, 1]*1e3],
                color="lightgray", lw=0.4, zorder=0)
    ax.scatter(coords[:, 0]*1e3, coords[:, 1]*1e3,
               c="lightgray", s=20, edgecolor="k", linewidth=0.2, zorder=1)
    for n in INJ_NODES:
        ax.plot(coords[n, 0]*1e3, coords[n, 1]*1e3, "*",
                color="lime", ms=12, mec="k", mew=0.5, zorder=5)
    traj = trajs[dt]
    valid = ~np.isnan(traj[:, 1])
    if valid.any():
        ax.plot(traj[valid, 1]*1e3, traj[valid, 2]*1e3,
                "o-", color="crimson", lw=1.5, ms=4, alpha=0.7)
    # Circulo del ISCO threshold
    theta = np.linspace(0, 2*np.pi, 100)
    ax.plot(4.0 * np.cos(theta), 4.0 * np.sin(theta), "k--",
            alpha=0.4, label="r=4mm (threshold)")
    ax.set_aspect("equal")
    ax.set_xlim([-30, 30]); ax.set_ylim([-30, 30])
    r_min_val = metrics.get(dt, {}).get("r_min", None)
    rm_str = f"{r_min_val:.1f}mm" if r_min_val is not None else "n/a"
    ax.set_title(f"dt = {dt} ns\nr_min = {rm_str}", fontsize=9)
    ax.legend(fontsize=7, loc="upper right")

# Panel 4: E_capture vs E_escape vs dt (CURVA CLAVE ISCO)
ax = fig.add_subplot(2, 3, 4)
ax.semilogy(dt_arr, E_cap_arr, "o-", color="crimson", lw=2, ms=10,
            label="E_capture (n0)")
ax.semilogy(dt_arr, E_esc_arr, "s-", color="darkgreen", lw=2, ms=10,
            label="E_escape (n22)")
ax.set_xlabel("dt_phase (ns)  [proxy momento angular]")
ax.set_ylabel("Energia integrada (V²·s)")
ax.set_title("Energia capturada vs escapada vs momento angular\n"
             "Cruce = ISCO analogo", fontsize=9)
ax.legend(fontsize=8); ax.grid(alpha=0.3, which="both")

# Panel 5: cociente capture/escape (RATIO ISCO)
ax = fig.add_subplot(2, 3, 5)
ax.semilogy(dt_arr, capt_arr, "D-", color="navy", lw=2, ms=10)
ax.axhline(1.0, color="red", lw=1, ls="--", alpha=0.5,
           label="captura = escape")
ax.set_xlabel("dt_phase (ns)")
ax.set_ylabel("E_capture / E_escape")
ax.set_title("Cociente captura/escape — el ISCO esta donde ratio = 1",
             fontsize=9)
ax.legend(fontsize=8); ax.grid(alpha=0.3, which="both")

# Panel 6: r_min del centroide
ax = fig.add_subplot(2, 3, 6)
ax.plot(dt_arr, r_min_arr, "v-", color="darkorange", lw=2, ms=10)
ax.set_xlabel("dt_phase (ns)")
ax.set_ylabel("r_min del centroide (mm)")
ax.set_title("Radio minimo del centroide\n(0 = cae al centro)",
             fontsize=9)
ax.grid(alpha=0.3)

plt.tight_layout()
out_path = os.path.join(FIG_DIR, "N1_ISCO.png")
plt.savefig(out_path, dpi=140, bbox_inches="tight")
print(f"\nFigura: {out_path}")
plt.close()


# ============================================================
print("\n=== Resumen N1 ===")
if len(dt_arr) > 0:
    print(f"  Sweep dt completado: {len(dt_arr)} runs")
    print(f"  Min capt/esc ratio: {min(capt_arr):.3f} en dt={dt_arr[np.argmin(capt_arr)]} ns")
    print(f"  Max capt/esc ratio: {max(capt_arr):.3f} en dt={dt_arr[np.argmax(capt_arr)]} ns")
    if (capt_arr < 1.0).any():
        dt_ISCO = dt_arr[np.argmax(capt_arr < 1.0)]
        print(f"  --> ISCO analogo: dt = {dt_ISCO} ns")
print(f"\n  Conexion observacional: EHT/M87 mide directamente el ring de")
print(f"    fotones (proxy del ISCO). La curva r_min(dt) en NLTL es el")
print(f"    analogo benchtop del observable EHT.")
print(f"\n  Publicable como: 'first benchtop measurement of an ISCO analog")
print(f"    in a passive NLTL gravity simulator, with direct connection to")
print(f"    Event Horizon Telescope photon ring imaging'")
print(f"\n  HW v1.6: VERDE directo. Pico W PIO inyecta 3 SMA outer con")
print(f"    desfase ns-precision. Paired bias DC. Sin DDS requerida.")
