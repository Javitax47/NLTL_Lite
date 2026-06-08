"""
============================================================
  K5 - Proceso de Penrose analogo
============================================================

Concepto Penrose en GR Kerr:
  1. Particula entra en la ergosfera con energia E1, J=0.
  2. Se DIVIDE en dos:
     - Rama A: orbita co-rotante con la metrica, escapa con E_A > E1.
     - Rama B: orbita contra-rotante, tiene energia NEGATIVA respecto
       al infinito y cae al horizonte.
  3. Conservacion: E1 = E_A + E_B, con E_B < 0.
  4. Resultado: E_A > E1 = se extrajo energia rotacional del BH a costa
     de su momento angular.

Implementacion en NLTL:
  - "Particula con J=0": superposicion de 2 pulsos phased en sentidos
    opuestos (CCW + CW). Momento angular neto = 0.
  - "Division": en el cluster con metrica rotante (CCW, Omega>0), el
    componente CCW gana energia (slingshot K4), el componente CW pierde.
  - "Absorbedor del horizonte": bias FORWARD (V<0) en un nodo del lado
    CW del pulso → disipacion local que destruye la rama contra-rotante.
  - "Salida al infinito": medir energia en los outer vertex del lado CCW
    (donde escapa la rama co-rotante amplificada).

Test cuantitativo:
  - E_in: energia inyectada (integral V^2 dt en los 2 source nodes)
  - E_out_rot_abs: con Omega + absorbedor (Penrose)
  - E_out_rot_noabs: con Omega sin absorbedor (sin division)
  - E_out_static_abs: sin Omega + absorbedor (solo absorcion)
  - E_out_static_noabs: control completo

Firma del Penrose: E_out_rot_abs > E_in y E_out_rot_abs > E_out_static_abs.

Localizacion del absorbedor:
  - En el lado CW del eje injector (donde la metrica arrastra el CW)
  - Concretamente n6 (-60°) que en K3 mostraba arrastre máximo lateral.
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
FIG_DIR  = os.path.join(DATA_DIR, "figuras", "v15")
CACHE_DIR = os.path.join(DATA_DIR, "cache", "K5")
os.makedirs(CACHE_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)
vu.setup_plot_style()

N_RINGS = 3
topo = n2d.get_topology(N_RINGS)
N_NODES = topo["N_NODES"]
OUTER = topo["IDX_OUTER_VERTEX"]
coords = topo["coords"]
EDGES = topo["edges"]

V0_INNER = 2.0
V0_OUTER = 4.0
DV_OUTER = 3.0
F_ROT_MHZ = 25
PHI_STEP_DEG = 60

# Pulso: J=0, dos triplets que se cancelan rotacionalmente
# Triplet CCW: n19, n20, n21 con dt = +6.67ns (matching omega)
# Triplet CW : n19, n24, n23 con dt = +6.67ns
# Suma: simetrica respecto al eje injector, J neto = 0
V_AMP   = 1.0
DT_PHASE_NS = 6.67
T_RISE  = "2n"; T_FALL = "2n"; T_WIDTH = "8n"
T_SIM   = 180
T_STEP  = "0.5n"   # mas grueso para que el solver vaya rapido
T_DELAY_BASE = 30

# Absorbedor: nodo de ring-1 con bias FORWARD para disipar localmente
# n6 esta a -60° → en metrica CCW (que arrastra hacia +y), el frente
# CW arrastrado por la metrica pasa por aqui → disipacion selectiva
ABSORBER_NODE = 6  # ring-1 vertex -60°
V_ABSORBER = -0.5  # bias forward → diodos en directa → disipacion fuerte


def gen_metric_bias(omega_sign, with_absorber):
    bias_per_node = {}
    bias_voltages = {}
    for b in n2d.all_bias_buses(N_RINGS, paired=False):
        if b.startswith("Vk3v"):
            continue
        bias_voltages[b] = V0_INNER
    bias_voltages["Vk3m"] = V0_OUTER * 0.7
    # Outer vertices: SIN o DC
    for i, v in enumerate(OUTER):
        bus_name = f"VbiasK5v{i}"
        bias_per_node[v] = bus_name
        phi_deg = -omega_sign * i * PHI_STEP_DEG
        if omega_sign == 0:
            bias_voltages[bus_name] = f"DC {V0_OUTER:.3f}"
        else:
            bias_voltages[bus_name] = (
                f"SIN({V0_OUTER:.3f} {DV_OUTER:.3f} "
                f"{F_ROT_MHZ}Meg 0 0 {phi_deg:g})"
            )
    # Absorbedor en ring-1: override bias para forward
    if with_absorber:
        bias_per_node[ABSORBER_NODE] = "VbiasAbsorb"
        bias_voltages["VbiasAbsorb"] = f"DC {V_ABSORBER:.3f}"
    return bias_voltages, bias_per_node


def gen_J0_sources():
    """Particula J=0: superposicion simetrica CCW + CW."""
    # Centro de los disparos: n19 a t=T_DELAY_BASE
    src = []
    # Triplet CCW
    for i, v in enumerate([OUTER[0], OUTER[1], OUTER[2]]):
        t_delay = T_DELAY_BASE + i * DT_PHASE_NS
        src += [
            f"V_pCCW{i}  sCCW{i}  0  PULSE(0 {V_AMP*0.5} {t_delay}n {T_RISE} {T_FALL} {T_WIDTH} 10u)",
            f"R_pCCW{i}  sCCW{i}  n{v}  50",
        ]
    # Triplet CW (mismas amplitudes en n19 dual): el primer disparo se solapa
    # con CCW, los siguientes en n24, n23
    for i, v in enumerate([OUTER[5], OUTER[4]]):
        # Empezamos en i=1 para no duplicar n19
        t_delay = T_DELAY_BASE + (i + 1) * DT_PHASE_NS
        src += [
            f"V_pCW{i}  sCW{i}  0  PULSE(0 {V_AMP*0.5} {t_delay}n {T_RISE} {T_FALL} {T_WIDTH} 10u)",
            f"R_pCW{i}  sCW{i}  n{v}  50",
        ]
    return src


def run(label, omega_sign, with_absorber, force=False):
    cache_path = os.path.join(CACHE_DIR, f"{label}.npz")
    if (not force) and os.path.exists(cache_path):
        return vu.load_run(cache_path)
    bias_voltages, bias_per_node = gen_metric_bias(omega_sign, with_absorber)
    sources = gen_J0_sources()
    # Receptores en outer (todos los outer excepto los emisores)
    emisores = {OUTER[0], OUTER[1], OUTER[2], OUTER[4], OUTER[5]}
    terminations = {v: ("R", 50) for v in OUTER if v not in emisores}
    netlist = n2d.gen_netlist_2D(
        sources=sources, terminations=terminations,
        bias_voltages=bias_voltages,
        save_nodes=list(range(N_NODES)),
        t_step=T_STEP, t_sim_ns=T_SIM,
        N_RINGS=N_RINGS, paired=False,
        bias_per_node=bias_per_node,
    )
    net = os.path.join(SIM_DIR, f"_tmp_K5_{label}.cir")
    raw = net.replace(".cir", ".raw")
    with open(net, "w", encoding="utf-8") as f:
        f.write(netlist)
    res = subprocess.run([LTSPICE_PATH, "-b", "-Run", net],
                         capture_output=True, text=True, timeout=900)
    if res.returncode != 0 or not os.path.exists(raw):
        print(f"  [ERROR] stderr: {res.stderr[:200]}")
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
        except Exception:
            pass
    for ext in [".cir", ".raw", ".log", ".op.raw", ".net"]:
        fp = net.replace(".cir", ext)
        if os.path.exists(fp):
            try: os.remove(fp)
            except: pass
    vu.save_run(cache_path, time_ns, data, meta={"label": label})
    return time_ns, data


def subtract_oscillating(time_ns, data):
    T_period_ns = 1000.0 / F_ROT_MHZ
    dt_step = time_ns[1] - time_ns[0]
    win = max(int(T_period_ns / dt_step), 5)
    kernel = np.ones(win) / win
    out = {}
    for n, v in data.items():
        out[n] = v - np.convolve(v, kernel, mode="same")
    return out


def energy_at_node(time_ns, v, t_window=(35, 200)):
    mask = (time_ns >= t_window[0]) & (time_ns <= t_window[1])
    if not mask.any(): return 0.0
    dt = time_ns[1] - time_ns[0]
    return float(np.sum(v[mask] ** 2) * dt)


# ============================================================
print("=" * 70)
print("Sim K5 - Proceso de Penrose analogo")
print(f"  Particula J=0: 3xCCW + 2xCW phased en outer con dt={DT_PHASE_NS}ns")
print(f"  Absorbedor: n{ABSORBER_NODE} con bias forward V={V_ABSORBER}V")
print(f"  Comparativa: omega +/- 0, con/sin absorbedor")
print("=" * 70)

CONFIGS = [
    ("A_static_noabs",  0, False),
    ("B_static_abs",    0, True),
    ("C_rot_noabs",    +1, False),
    ("D_rot_abs",      +1, True),
]

resultados = {}
for label, omega, abs_on in CONFIGS:
    print(f"\nRun {label}...", end=" ", flush=True)
    out = run(label, omega, abs_on)
    if out:
        print("OK")
        resultados[label] = out
    else:
        print("ERROR")

if len(resultados) != len(CONFIGS):
    sys.exit(1)


# Energia inyectada: 5 fuentes con V_amp/2, T_WIDTH ns ancho, R=50
# Por la R=50 cada fuente entrega ~V_amp^2/4/100 * T_WIDTH/1ns en V^2*ns
# Para comparacion solo nos interesa el valor relativo.
# Mas riguroso: medir directamente la energia inyectada via la corriente
# en cada source resistor. Por simplicidad usamos la senal en los nodos
# de fuente justo despues del disparo, en t_window=(25, 50).
def energy_injected(time_ns, data):
    """E inyectada al cluster: senal en n19 + n20 + n21 + n24 + n23
    (los 5 nodos de emision) durante la ventana del pulso."""
    inj_set = [OUTER[0], OUTER[1], OUTER[2], OUTER[5], OUTER[4]]
    total = 0.0
    for n in inj_set:
        if n in data:
            total += energy_at_node(time_ns, data[n], t_window=(28, 60))
    return total


# Receptores: todo el outer ring (energia transmitida hacia "infinito")
# y separados en lado CCW (escape de la rama amplificada) vs CW
RECV_ALL = list(OUTER)
# OUTER = [19, 20, 21, 22, 23, 24] at angles 0,60,120,180,240,300
# Lado CCW = donde el pulso CCW de injection apunta y donde la metrica CCW arrastra
# La rama amplificada deberia escapar en angulos > 0 (n20, n21, n22)
# La rama absorbida en n6 (-60°) elimina los componentes que iban hacia -y
RECV_CCW_SIDE = [OUTER[1], OUTER[2], OUTER[3]]   # n20, n21, n22 (lado superior)
RECV_CW_SIDE  = [OUTER[3], OUTER[4], OUTER[5]]   # n22, n23, n24 (lado inferior)
RECV_OPPOSITE = [OUTER[3]]                         # n22 axial 180°


print()
print("Energias por configuracion:")
print(f"  {'config':>20}  {'E_inj':>8}  {'E_out_total':>11}  "
      f"{'E_out_CCW':>10}  {'E_out_CW':>9}  {'E_axial':>8}")
print("  " + "-" * 75)
E_inj = {}
E_out_all = {}
E_out_ccw = {}
E_out_cw = {}
E_out_axial = {}
for label, _, _ in CONFIGS:
    time_ns, data = resultados[label]
    data_f = subtract_oscillating(time_ns, data)
    E_inj[label] = energy_injected(time_ns, data_f)
    E_out_all[label] = sum(energy_at_node(time_ns, data_f[n]) for n in RECV_ALL
                            if n in data_f)
    E_out_ccw[label] = sum(energy_at_node(time_ns, data_f[n]) for n in RECV_CCW_SIDE
                            if n in data_f)
    E_out_cw[label] = sum(energy_at_node(time_ns, data_f[n]) for n in RECV_CW_SIDE
                           if n in data_f)
    E_out_axial[label] = sum(energy_at_node(time_ns, data_f[n])
                              for n in RECV_OPPOSITE if n in data_f)
    print(f"  {label:>22}  {E_inj[label]:>6.3f}   "
          f"{E_out_all[label]:>9.3f}    {E_out_ccw[label]:>8.3f}  "
          f"{E_out_cw[label]:>7.3f}   {E_out_axial[label]:>6.3f}")


# ============================================================
# Tests Penrose
# ============================================================
print()
print("=" * 70)
print("TESTS PENROSE")
print("=" * 70)

# Test 1: E_out_rot_abs > E_in?
penrose_total = E_out_all["D_rot_abs"] / max(E_inj["D_rot_abs"], 1e-6)
print(f"\nTest 1: E_out_total / E_in con metrica rotante + absorbedor (Penrose):")
print(f"  Penrose = {penrose_total:.3f}  (> 1 = se ha extraido energia rotacional)")

# Test 2: comparar con control estatico
factor_abs = E_out_all["B_static_abs"] / max(E_inj["B_static_abs"], 1e-6)
print(f"\nTest 2: mismo ratio sin Omega (solo absorcion): {factor_abs:.3f}")
print(f"  Diferencia rotante - estatica = {penrose_total - factor_abs:+.3f}")
print(f"  Esta diferencia es la EXTRACCION especifica de la metrica.")

# Test 3: asimetria CCW vs CW out
asym_CCW_CW = (E_out_ccw["D_rot_abs"] - E_out_cw["D_rot_abs"]) / max(
    0.5*(E_out_ccw["D_rot_abs"] + E_out_cw["D_rot_abs"]), 1e-6) * 100
print(f"\nTest 3: asimetria CCW vs CW out (con absorbedor + Omega): "
      f"{asym_CCW_CW:+.1f}%")
print(f"  (signo positivo: rama CCW co-rotante escapa preferentemente)")


# ============================================================
# Figura
# ============================================================
fig = plt.figure(figsize=(16, 11))
fig.suptitle("K5 - Proceso de Penrose analogo\n"
             "Particula J=0 -> metrica rotante + absorbedor selectivo -> "
             "extraccion de energia rotacional",
             fontsize=10)

# (1) Bars de comparacion de los 4 configs
ax = fig.add_subplot(2, 3, 1)
labels = ["A: estatic\n+ libre",
          "B: estatic\n+ absorbedor",
          "C: rotante\n+ libre",
          "D: rotante\n+ absorbedor\n(PENROSE)"]
E_in_arr = [E_inj[c[0]] for c in CONFIGS]
E_out_arr = [E_out_all[c[0]] for c in CONFIGS]
xs = np.arange(len(labels))
ax.bar(xs - 0.2, E_in_arr, 0.4, color="steelblue", edgecolor="k",
       label="E_in (inyectada)")
ax.bar(xs + 0.2, E_out_arr, 0.4, color="crimson", edgecolor="k",
       label="E_out (total outer)")
ax.set_xticks(xs); ax.set_xticklabels(labels, fontsize=8)
ax.set_ylabel("Energia (V^2 ns)")
ax.set_title(f"E_out vs E_in para cada config\n"
             f"Penrose si E_out_D / E_in_D > E_out_A / E_in_A",
             fontsize=9)
ax.legend(fontsize=8); ax.grid(axis="y", alpha=0.3)

# (2) Ratio E_out / E_in (firma Penrose normalizada)
ax = fig.add_subplot(2, 3, 2)
ratios = [E_out_all[c[0]] / max(E_inj[c[0]], 1e-6) for c in CONFIGS]
colors_b = ["gray", "tan", "steelblue", "crimson"]
bars = ax.bar(xs, ratios, color=colors_b, edgecolor="k", alpha=0.85)
for x, r in zip(xs, ratios):
    ax.text(x, r + 0.02, f"{r:.2f}", ha="center", fontsize=9, fontweight="bold")
ax.axhline(1.0, color="k", lw=1, ls="--", label="ganancia neta = 1")
ax.set_xticks(xs); ax.set_xticklabels(labels, fontsize=8)
ax.set_ylabel("E_out / E_in")
ax.set_title("Ratio de energia: > 1 significa\nextraccion de energia metrica",
             fontsize=9)
ax.legend(fontsize=8); ax.grid(axis="y", alpha=0.3)

# (3) Mapa energia depositada en config D (Penrose)
ax = fig.add_subplot(2, 3, 3)
for a, b in EDGES:
    ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
            [coords[a, 1]*1e3, coords[b, 1]*1e3],
            color="lightgray", lw=0.5, zorder=0)
time_D, dataD = resultados["D_rot_abs"]
dataD_f = subtract_oscillating(time_D, dataD)
E_node_D = np.array([energy_at_node(time_D, dataD_f[i]) if i in dataD_f else 0
                     for i in range(N_NODES)])
sc = ax.scatter(coords[:, 0]*1e3, coords[:, 1]*1e3,
                c=E_node_D, s=160, cmap="hot",
                edgecolor="k", linewidth=0.4,
                vmin=0, vmax=float(np.percentile(E_node_D, 95)))
plt.colorbar(sc, ax=ax, label="E (V^2 ns) por nodo", fraction=0.04)
# Marcar fuentes y absorbedor
for n in [OUTER[0], OUTER[1], OUTER[2], OUTER[4], OUTER[5]]:
    ax.plot(coords[n, 0]*1e3, coords[n, 1]*1e3, "*",
            color="lime", ms=14, mec="k", mew=0.8, zorder=5)
ax.plot(coords[ABSORBER_NODE, 0]*1e3, coords[ABSORBER_NODE, 1]*1e3,
        "X", color="cyan", ms=18, mec="k", mew=1.5, zorder=5,
        label="absorbedor (V<0)")
ax.set_aspect("equal"); ax.set_xlabel("X (mm)"); ax.set_ylabel("Y (mm)")
ax.set_title("Config D: rotante + absorbedor\n"
             "energia escapa preferentemente por lado CCW",
             fontsize=9)
ax.legend(fontsize=8, loc="upper right")

# (4) Asimetria CCW vs CW out por config
ax = fig.add_subplot(2, 3, 4)
asym = [(E_out_ccw[c[0]] - E_out_cw[c[0]]) /
        max(0.5*(E_out_ccw[c[0]] + E_out_cw[c[0]]), 1e-6) * 100
        for c in CONFIGS]
bars = ax.bar(xs, asym, color=colors_b, edgecolor="k", alpha=0.85)
for x, a in zip(xs, asym):
    ax.text(x, a + (1 if a >= 0 else -3), f"{a:+.1f}%",
            ha="center", fontsize=9)
ax.axhline(0, color="k", lw=0.5)
ax.set_xticks(xs); ax.set_xticklabels(labels, fontsize=8)
ax.set_ylabel("Asimetria (CCW-CW)/<E> [%]")
ax.set_title("Asimetria angular del flujo de salida\n"
             "config D: rama CCW co-rotante escapa preferentemente",
             fontsize=9)
ax.grid(axis="y", alpha=0.3)

# (5, 6) Trazas en n2 (CCW lado) y n6 (absorbedor)
ax = fig.add_subplot(2, 3, 5)
for label, color, ls in [("A_static_noabs", "gray", "-"),
                          ("C_rot_noabs", "steelblue", "-"),
                          ("D_rot_abs", "crimson", "-")]:
    time_ns, data = resultados[label]
    data_f = subtract_oscillating(time_ns, data)
    ax.plot(time_ns, data_f.get(2, np.zeros_like(time_ns)),
            ls, color=color, lw=1.4, label=label, alpha=0.85)
ax.set_xlabel("Tiempo (ns)"); ax.set_ylabel("V en n2 (V)")
ax.set_title("Senal en n2 (+60°, lado CCW, rama co-rotante)\n"
             "config D escapa con MAS amplitud = Penrose",
             fontsize=9)
ax.legend(fontsize=7); ax.set_xlim([25, 180])

ax = fig.add_subplot(2, 3, 6)
for label, color, ls in [("B_static_abs", "tan", "-"),
                          ("D_rot_abs", "crimson", "-")]:
    time_ns, data = resultados[label]
    data_f = subtract_oscillating(time_ns, data)
    ax.plot(time_ns, data_f.get(ABSORBER_NODE, np.zeros_like(time_ns)),
            ls, color=color, lw=1.4, label=label, alpha=0.85)
ax.set_xlabel("Tiempo (ns)")
ax.set_ylabel(f"V en n{ABSORBER_NODE} (V)")
ax.set_title(f"Senal en absorbedor n{ABSORBER_NODE} (-60°)\n"
             "energia disipada localmente (rama contra-rotante)",
             fontsize=9)
ax.legend(fontsize=7); ax.set_xlim([25, 180])

plt.tight_layout()
out_path = os.path.join(FIG_DIR, "K5_Penrose.png")
plt.savefig(out_path, dpi=140, bbox_inches="tight")
print(f"\nFigura: {out_path}")
plt.close()


print()
print("=" * 70)
print("Resumen K5 - Proceso de Penrose analogo:")
print("=" * 70)
print(f"  ratio E_out/E_in en D (rotante + absorbedor): {penrose_total:.3f}")
print(f"  ratio E_out/E_in en B (estatic + absorbedor):  {factor_abs:.3f}")
print(f"  ratio E_out/E_in en C (rotante sin abs):       "
      f"{E_out_all['C_rot_noabs']/max(E_inj['C_rot_noabs'],1e-6):.3f}")
print(f"  ratio E_out/E_in en A (control):                "
      f"{E_out_all['A_static_noabs']/max(E_inj['A_static_noabs'],1e-6):.3f}")
print(f"  Asimetria CCW vs CW out en D: {asym_CCW_CW:+.1f}%")
print(f"  Penrose efectivo si:")
print(f"    1) E_out_D > E_in_D (ratio > 1):  "
      f"{'SI' if penrose_total > 1.0 else 'NO'}")
print(f"    2) ratio_D > ratio_B (mejor que solo absorcion): "
      f"{'SI' if penrose_total > factor_abs else 'NO'}")
print(f"    3) asimetria CCW out > 0 (rama co-rotante escapa): "
      f"{'SI' if asym_CCW_CW > 0 else 'NO'}")
