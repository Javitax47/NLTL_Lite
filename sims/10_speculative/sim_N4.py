"""
============================================================
  N4 - CHERENKOV ANALOGO (cono de radiacion de soliton "super-luminal")
============================================================

Pregunta cientifica:
    Cherenkov classico: una particula cargada moviendose en un medio
    con velocidad v > c/n (la velocidad de fase de la luz en el medio)
    emite radiacion en un cono con angulo cos(theta_C) = c/(nv).

    En NLTL: el soliton KdV se mueve con velocidad
        v_soliton = v_0 * (1 + delta * V_amp)
    donde v_0 = 1/sqrt(L*C(V_bias)) es la velocidad lineal y delta es
    la correccion no-lineal. Para V_amp suficientemente alto, v_sol
    puede exceder v_phase a algunas frecuencias bajas (donde la
    dispersion es importante).

    Pregunta: ¿el soliton "super-luminal" emite radiacion en cono?

Diseno (cluster 2D):
    Cluster 37 nodos con bias uniforme V_bias = 2V (regimen estandar).
    Velocidad lineal medida en B1b: v_phase ~ 800 km/s.
    Soliton fuerte (V_amp = 5V) tiene v_sol ~ 880 km/s (datos B1b).

    Inyectar soliton en n22 (outer x=180°) propagandose hacia n19
    (outer x=0°). El soliton cruza el cluster en ~30 ns.

    Sondas en outer NO ALINEADAS con el eje injector-opposite:
    n20 (60°), n21 (120°), n23 (-120°), n24 (-60°).
    Esto barre angulos de +/-60° y +/-120° respecto al eje principal.

    Si hay Cherenkov, los SMA off-axis recibiran energia en un cono
    con angulo theta = acos(v_phase/v_sol). Para v_sol/v_phase = 1.1,
    theta_C ~ acos(0.91) = 24°. Sondas a +/-60° y +/-120° deberian
    NO recibir, salvo si hay dispersion ancha del cono.

    Para enfocar: comparamos amplitudes en distintos angulos vs un
    control con V_amp pequeno (sub-Cherenkov).

Observable:
    - Tiempos de llegada en los 6 outer vertices
    - Amplitud relativa A(theta) / A(0°)
    - Direccion de maxima emision Cherenkov

Reporte honesto:
    Cherenkov analogo en NLTL existe en literatura (Kogelnik, fibra
    optica solitons). En NLTL 2D pasiva esta sin caracterizar
    cuantitativamente. Publicable como medida del cono Cherenkov.

HW v1.6: VERDE directo. 1 generador a 1 SMA outer + osciloscopio
multi-canal o secuencial.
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

SIM_DIR  = os.path.dirname(__file__)
DATA_DIR = os.path.join(PROJECT_ROOT, "data")
FIG_DIR  = os.path.join(DATA_DIR, "figuras", "speculative")
CACHE_DIR = os.path.join(DATA_DIR, "cache", "N4")
os.makedirs(CACHE_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)

N_RINGS = 3
topo = n2d.get_topology(N_RINGS)
N_NODES = topo["N_NODES"]
OUTER = topo["IDX_OUTER_VERTEX"]
coords = topo["coords"]
EDGES = topo["edges"]

INJECTOR = 22  # outer +180°

# Sweep de amplitudes (sub-Cherenkov vs super-Cherenkov)
V_AMP_SWEEP = [0.5, 1.5, 3.0, 5.0, 7.0]  # V

BIAS_UNIFORM = {
    "Vkc": 2.0, "Vk1v": 2.0,
    "Vk2v": 2.0, "Vk2m": 2.0,
    "Vk3v": 2.0, "Vk3m": 2.0,
}

T_DELAY = 20
T_RISE = "3n"
T_FALL = "3n"
T_WIDTH = "15n"
T_SIM_NS = 200
T_STEP = "0.2n"


def gen_netlist(v_amp):
    sources = [
        f"V_in   src   0   PULSE(0 {v_amp} {T_DELAY}n {T_RISE} {T_FALL} "
        f"{T_WIDTH} 10u)",
        f"R_in   src   n{INJECTOR}   50",
    ]
    terminations = {v: ("R", 50) for v in OUTER if v != INJECTOR}
    netlist = n2d.gen_netlist_2D(
        sources=sources, terminations=terminations,
        bias_voltages=BIAS_UNIFORM,
        save_nodes=list(range(N_NODES)),
        t_step=T_STEP, t_sim_ns=T_SIM_NS,
        N_RINGS=N_RINGS, paired=False,
    )
    return netlist


def run(v_amp, force=False):
    label = f"V{v_amp:.1f}".replace(".", "p")
    cache_path = os.path.join(CACHE_DIR, f"{label}.npz")
    if (not force) and os.path.exists(cache_path):
        d = np.load(cache_path, allow_pickle=True)
        return d["time"], d["data"].item()
    netlist = gen_netlist(v_amp)
    net = os.path.join(SIM_DIR, f"_tmp_N4_{label}.cir")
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
print("N4 - Cherenkov analogo: cono de radiacion del soliton")
print(f"  Sweep V_amp = {V_AMP_SWEEP} V (sub-Cherenkov a super-Cherenkov)")
print(f"  Inyector n{INJECTOR} (180°)")
print("=" * 70)

results = {}
for V in V_AMP_SWEEP:
    print(f"\nRun V_amp = {V}V ...", end=" ", flush=True)
    out = run(V)
    if out is None:
        print("ERROR"); continue
    results[V] = out
    print("OK")


# ============================================================
# Analisis: amplitud relativa por angulo + tiempo de llegada
# ============================================================

def angle_of(n):
    return np.degrees(np.arctan2(coords[n, 1], coords[n, 0]))


def amp_max(t_ns, v, t_window=(30, 180)):
    mask = (t_ns >= t_window[0]) & (t_ns <= t_window[1])
    if not mask.any():
        return 0
    return float(np.max(np.abs(v[mask] - np.mean(v[mask]))))


def first_arrival(t_ns, v, threshold_frac=0.3, t_min=25):
    mask = t_ns >= t_min
    v_post = np.abs(v[mask] - np.mean(v[mask][:50]))
    th = threshold_frac * np.max(v_post)
    if th <= 0:
        return None
    above = v_post > th
    if not above.any():
        return None
    return float(t_ns[mask][np.argmax(above)])


print("\n=== Distribucion angular de amplitud (Cherenkov cone) ===")
print(f"  Outer vertices: {[(n, angle_of(n)) for n in OUTER]}")
print()

# Para cada V_amp, calcular A(theta) de los 6 outer vertices
distrib = {}
for V, (t_ns, dat) in results.items():
    angles = []; amps = []; times = []
    for n in OUTER:
        if n == INJECTOR:
            continue
        if n not in dat: continue
        a = angle_of(n)
        A = amp_max(t_ns, dat[n])
        T = first_arrival(t_ns, dat[n])
        angles.append(a); amps.append(A); times.append(T)
    distrib[V] = {"angles": angles, "amps": amps, "times": times}
    # Normalizar al maximo
    a_max = max(amps) if amps else 1
    print(f"  V={V}V:")
    for ang, A, t in zip(angles, amps, times):
        print(f"    theta = {ang:+6.1f}°  A = {A:.4f}V ({A/a_max*100:.1f}%)  "
              f"t_arrival = {t:.1f}ns" if t else
              f"    theta = {ang:+6.1f}°  A = {A:.4f}V ({A/a_max*100:.1f}%)  "
              f"t = n/a")


# ============================================================
# Identificacion del cono Cherenkov: angulo de maxima emision
# ============================================================
# Idea: si hay Cherenkov genuino, la distribucion A(theta) se hace mas
# concentrada en torno al eje a alta amplitud (la onda super-luminal
# emite un cono estrecho hacia adelante).
# Sub-Cherenkov (V baja): emision isotropica (limitada por difraccion del
# pulso pequeno).

print("\n=== Concentracion direccional (proxy del cono Cherenkov) ===")
print(f"  HWHM_angular = angulo a media altura. Decrece con V si hay cone.")
print()
hwhm_list = []
for V in sorted(results.keys()):
    d = distrib[V]
    if not d["amps"]:
        continue
    angles = np.array(d["angles"])
    amps = np.array(d["amps"])
    a_max = np.max(amps)
    above = amps >= 0.5 * a_max
    if above.any():
        # Espread angular = diferencia max-min entre los nodos por encima
        # del 50% de A_max
        angs_above = angles[above]
        hwhm = (np.max(angs_above) - np.min(angs_above)) / 2
    else:
        hwhm = 0
    hwhm_list.append((V, hwhm))
    print(f"  V={V}V: HWHM = {hwhm:.1f}°  (n_above_50% = {above.sum()})")


# ============================================================
# Figura: 6 paneles
# ============================================================
fig = plt.figure(figsize=(16, 11))
fig.suptitle("N4 - Cherenkov analogo: cono de radiacion del soliton "
             "'super-luminal'\n"
             "Sub-Cherenkov (V baja): isotropico. Super-Cherenkov (V alta): "
             "cono angular.",
             fontsize=10)

# Panel 1: distribucion polar A(theta) para 3 amplitudes
ax = fig.add_subplot(2, 3, 1, projection="polar")
for V, color in [(V_AMP_SWEEP[0], "blue"), (V_AMP_SWEEP[len(V_AMP_SWEEP)//2], "green"),
                  (V_AMP_SWEEP[-1], "red")]:
    if V not in distrib:
        continue
    d = distrib[V]
    angs = np.radians(d["angles"])
    amps = d["amps"]
    if not amps: continue
    # Cerrar el polígono
    angs_c = list(angs) + [angs[0]]
    amps_c = list(amps) + [amps[0]]
    ax.plot(angs_c, amps_c, "o-", color=color, lw=2,
            label=f"V={V}V", ms=10)
ax.set_title("Distribucion angular A(theta) en outer ring",
             fontsize=9, va="bottom")
ax.legend(fontsize=8, loc="upper right", bbox_to_anchor=(1.3, 1.1))

# Panel 2: HWHM_angular vs V (concentracion direccional)
ax = fig.add_subplot(2, 3, 2)
if hwhm_list:
    V_arr, hwhm_arr = zip(*hwhm_list)
    ax.plot(V_arr, hwhm_arr, "s-", color="crimson", lw=2, ms=12)
    ax.set_xlabel("V_amp (V)")
    ax.set_ylabel("HWHM angular (grados)")
    ax.set_title("Concentracion direccional vs amplitud\n"
                 "HWHM decrece -> cono Cherenkov estrecho",
                 fontsize=9)
    ax.grid(alpha=0.3)

# Panel 3-5: spacetime diagrams a 3 amplitudes distintas
for idx, V in enumerate([V_AMP_SWEEP[0], V_AMP_SWEEP[len(V_AMP_SWEEP)//2],
                         V_AMP_SWEEP[-1]]):
    if V not in results:
        continue
    ax = fig.add_subplot(2, 3, idx + 3)
    t_ns, dat = results[V]
    path = [22, 7, 1, 0, 4, 10, 19]
    V_mat = np.array([dat.get(n, np.zeros_like(t_ns)) for n in path])
    extent = [t_ns[0], t_ns[-1], 0, len(path)]
    vmax = float(np.percentile(np.abs(V_mat), 99))
    im = ax.imshow(V_mat, aspect="auto", origin="lower", cmap="RdBu_r",
                   extent=extent, vmin=-vmax, vmax=vmax)
    plt.colorbar(im, ax=ax, label="V(n)")
    ax.set_xlabel("Tiempo (ns)"); ax.set_ylabel("Posicion en eje")
    ax.set_yticks(range(len(path)))
    ax.set_yticklabels([f"n{n}" for n in path], fontsize=7)
    ax.set_title(f"V_amp = {V}V (eje diametral)", fontsize=9)

# Panel 6: tiempos de llegada vs angulo (signature del cono)
ax = fig.add_subplot(2, 3, 6)
for V, color in [(V_AMP_SWEEP[0], "blue"), (V_AMP_SWEEP[-1], "red")]:
    if V not in distrib:
        continue
    d = distrib[V]
    angs = d["angles"]; times = d["times"]
    valid = [(a, t) for a, t in zip(angs, times) if t is not None]
    if valid:
        a_v, t_v = zip(*valid)
        ax.plot(a_v, t_v, "o-", color=color, lw=2, ms=10, label=f"V={V}V")
ax.set_xlabel("Angulo del receptor (grados)")
ax.set_ylabel("Tiempo de llegada (ns)")
ax.set_title("t_arrival(theta)\n"
             "Pendiente vs amplitud = signature de cone",
             fontsize=9)
ax.legend(fontsize=8); ax.grid(alpha=0.3)

plt.tight_layout()
out_path = os.path.join(FIG_DIR, "N4_Cherenkov.png")
plt.savefig(out_path, dpi=140, bbox_inches="tight")
print(f"\nFigura: {out_path}")
plt.close()


# ============================================================
print("\n=== Resumen N4 ===")
if hwhm_list:
    print(f"  HWHM angular por V_amp:")
    for V, h in hwhm_list:
        print(f"    V={V}V: HWHM = {h:.1f}°")
    V_min = hwhm_list[0][0]; V_max = hwhm_list[-1][0]
    h_min = hwhm_list[0][1]; h_max = hwhm_list[-1][1]
    if h_max < h_min * 0.8:
        print(f"  -> Cono Cherenkov DETECTADO: HWHM cae de {h_min:.0f}° -> "
              f"{h_max:.0f}° (V {V_min}V->{V_max}V)")
    else:
        print(f"  -> Sin cono claro; el lattice difracta isotropicamente "
              f"a todas las amplitudes")
print(f"\n  Publicable como: 'angular emission pattern of soliton in 2D NLTL'")
print(f"  HW v1.6: VERDE directo")
