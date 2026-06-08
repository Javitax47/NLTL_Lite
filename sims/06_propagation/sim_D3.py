"""
============================================================
  Experimento D3 — Interferencia solitonica 2D (#4 del plan)
============================================================

Dos solitones coherentes inyectados desde dos vertex del anillo
exterior (ring-3) crean un patron de interferencia en el cluster.

Configuraciones:
  - Vertex opuestos (n19 y n22, 180° apart): interferencia "head-on"
    -> patron de franjas perpendicular al eje
  - Vertex adyacentes (n19 y n20, 60° apart): interferencia con
    angulo agudo -> franjas en bisectriz
  - Solo n19 (referencia): sin interferencia

Verificar:
  1. Constructiva en la bisectriz (suma de amplitudes)
  2. Destructiva en los nodos donde phi_1 - phi_2 = pi
  3. Velocidad del frente == individual (sin saturacion)
  4. Estabilidad de los solitones (siguen siendo solitones tras
     interferir, signo distintivo)

Esto es analogo de un patron de difraccion de Young 2D.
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

SIM_DIR  = os.path.dirname(__file__)
DATA_DIR = os.path.join(PROJECT_ROOT, "data")

N_RINGS = 3
topo = n2d.get_topology(N_RINGS)
N_NODES = topo["N_NODES"]
OUTER = topo["IDX_OUTER_VERTEX"]   # [19,20,21,22,23,24]

# Pulso soliton (mas pequenio que B2/S2 — queremos ver superposicion lineal)
V_SOL = 2.0
T_DELAY = "20n"
T_RISE = "10n"; T_FALL = "10n"; T_WIDTH = "30n"
T_SIM = 500
T_STEP = "0.2n"


def run_config(label, vertices_inj):
    """vertices_inj: lista de indices (vertex outer) donde inyectar."""
    sources = []
    for i, v in enumerate(vertices_inj):
        sources += [
            f"V_s{i}  s{i}  0  PULSE(0 {V_SOL} {T_DELAY} {T_RISE} {T_FALL} {T_WIDTH} 10u)",
            f"R_s{i}  s{i}  n{v}  50",
        ]
    # Terminacion 50 Ohm en los vertex no usados
    used = set(vertices_inj)
    terminations = {v: ("R", 50) for v in OUTER if v not in used}
    # Tambien las entradas se terminan via su propio R_s (50 Ohm)

    netlist = n2d.gen_netlist_2D(
        sources=sources, terminations=terminations,
        bias_voltages={b: 2.0 for b in n2d.all_bias_buses(N_RINGS, paired=False)},
        save_nodes=list(range(N_NODES)),
        t_step=T_STEP, t_sim_ns=T_SIM,
        N_RINGS=N_RINGS, paired=False,
    )
    net = os.path.join(SIM_DIR, f"_tmp_D3_{label}.cir")
    raw = net.replace(".cir", ".raw")
    with open(net, "w", encoding="utf-8") as f:
        f.write(netlist)
    res = subprocess.run([LTSPICE_PATH, "-b", "-Run", net],
                         capture_output=True, text=True, timeout=900)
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
        except Exception:
            pass
    for ext in [".cir", ".raw", ".log", ".op.raw", ".net"]:
        fp = net.replace(".cir", ext)
        if os.path.exists(fp):
            try: os.remove(fp)
            except: pass
    return time_ns, data


def amp_max(data, n):
    if n in data:
        return float(np.max(np.abs(data[n])))
    return 0.0


# ------------------------------------------------------------
print("=" * 70)
print(f"Sim D3 — Interferencia solitonica 2D (#4 del plan)")
print(f"  3 configs: solo_n19, oposite (n19+n22), adjacent (n19+n20)")
print("=" * 70)

print("\nRun A: solo n19 (referencia)...", end=" ", flush=True)
outA = run_config("A_solo", [19])
print("OK" if outA else "ERROR")

print("Run B: oposite n19 + n22 (180°)...", end=" ", flush=True)
outB = run_config("B_oposite", [19, 22])
print("OK" if outB else "ERROR")

print("Run C: adjacent n19 + n20 (60°)...", end=" ", flush=True)
outC = run_config("C_adjacent", [19, 20])
print("OK" if outC else "ERROR")

if not all([outA, outB, outC]):
    sys.exit(1)

time_ns, datA = outA
_,       datB = outB
_,       datC = outC

# ------------------------------------------------------------
# Analisis: ratio amplitud interferencia / 2*amp_individual
# ------------------------------------------------------------
coords = topo["coords"]
print()
print("Test de superposicion lineal: A(B) / (2*A(A)) en nodos clave")
print("(ratio = 1 -> superposicion perfecta, > 1 -> constructiva, < 1 -> destructiva)")
print()
print(f"  {'Nodo':>6}  {'pos (mm)':>14}  {'A_solo':>8}  {'A_oposite':>11}  "
      f"{'ratio_op':>9}  {'A_adj':>8}  {'ratio_adj':>10}")
print("  " + "-" * 80)
nodos_interes = [0, 1, 2, 3, 4, 5, 6,        # ring-1 y centro
                 7, 8, 9, 10, 11, 12,        # ring-2 vertex
                 19, 20, 21, 22, 23, 24]     # ring-3 vertex

for n in nodos_interes:
    aA = amp_max(datA, n)
    aB = amp_max(datB, n)
    aC = amp_max(datC, n)
    rB = aB / (2 * aA) if aA > 0.001 else 0
    rC = aC / (2 * aA) if aA > 0.001 else 0
    x, y = coords[n] * 1e3
    print(f"  n{n:>4}  ({x:>+5.1f},{y:>+5.1f})  {aA:>7.3f}  "
          f"{aB:>10.3f}  {rB:>8.2f}  {aC:>7.3f}  {rC:>9.2f}")

# ------------------------------------------------------------
# Detectar franja constructiva en bisectriz
# ------------------------------------------------------------
# Config oposite (n19, n22): bisectriz es n0 -> n1 (centro y los nodos del eje X)
print("\nFranja constructiva (config OPOSITE) — bisectriz n0:")
for n in [0, 1, 4, 7, 10]:
    aA = amp_max(datA, n)
    aB = amp_max(datB, n)
    print(f"  n{n}: A_solo={aA:.3f}V, A_oposite={aB:.3f}V, "
          f"ratio={aB/max(aA, 0.001):.2f}")

print("\nFranja constructiva (config ADJACENT) — bisectriz n19/n20:")
# La bisectriz de n19(0°) y n20(60°) es a 30°, donde estan los mids ring-3
# Mid de ring-3 a 30°: el primer mid del sector 0-1 de ring-3 esta a ~30°
# Indices de mids ring-3: 25..36, en orden m=1,2 del sector 0-1, sector 1-2,...
mids_r3 = topo["IDX_RING_MID"][2]  # ring-3 mids
# Primero del sector 0 (entre n19 y n20):
mid_bis = mids_r3[0] if len(mids_r3) > 0 else None
if mid_bis is not None:
    for n in [0, 1, 2, mid_bis]:
        aA = amp_max(datA, n)
        aC = amp_max(datC, n)
        print(f"  n{n}: A_solo={aA:.3f}V, A_adj={aC:.3f}V, "
              f"ratio={aC/max(aA, 0.001):.2f}")


# ------------------------------------------------------------
# Graficas
# ------------------------------------------------------------
fig, axes = plt.subplots(2, 3, figsize=(18, 11))
fig.suptitle("Sim D3 — Interferencia solitonica 2D",
             fontsize=11)

for ax, (label, data) in zip(axes[0],
                              [("A: solo n19", datA),
                               ("B: oposite n19+n22", datB),
                               ("C: adjacent n19+n20", datC)]):
    amps = [amp_max(data, n) for n in range(N_NODES)]
    sc = ax.scatter(coords[:, 0]*1e3, coords[:, 1]*1e3,
                    c=amps, s=200, cmap="hot", edgecolor="k",
                    vmin=0, vmax=V_SOL*0.5)
    for i in range(N_NODES):
        ax.annotate(f"n{i}", (coords[i, 0]*1e3, coords[i, 1]*1e3),
                    ha="center", va="center", fontsize=6,
                    color="cyan" if amps[i] > V_SOL*0.25 else "k")
    ax.set_aspect("equal"); ax.set_xlabel("X (mm)"); ax.set_ylabel("Y (mm)")
    ax.set_title(label)
    plt.colorbar(sc, ax=ax, label="max |V| (V)")

# Graf bot izq: ratio interferencia/superposicion en bisectriz
ax = axes[1][0]
nodos_eje = [22, 4, 0, 1, 19]   # eje horizontal del cluster
xs = [coords[n][0]*1e3 for n in nodos_eje]
rs_B = []
for n in nodos_eje:
    aA = amp_max(datA, n); aB = amp_max(datB, n)
    rs_B.append(aB/(2*aA) if aA > 0.001 else 0)
ax.plot(xs, rs_B, "ro-", ms=8, lw=2,
        label="Oposite (n19, n22): ratio A_int / 2*A_individual")
ax.axhline(1.0, color="k", ls="--", lw=1, label="Superposicion perfecta")
ax.set_xlabel("Posicion X (mm)"); ax.set_ylabel("ratio")
ax.set_title("Test superposicion lineal en eje X")
for i, (x, r) in enumerate(zip(xs, rs_B)):
    ax.annotate(f"n{nodos_eje[i]}", (x, r), fontsize=8, ha="center")
ax.legend(fontsize=9); ax.grid(True, alpha=0.3)

# Graf bot medio: trazas temporales en n0 (centro)
ax = axes[1][1]
ax.plot(time_ns, datA[0], "b-", lw=1.5, label="Solo n19")
ax.plot(time_ns, datB[0], "r-", lw=1.5, label="n19+n22 (oposite)")
ax.plot(time_ns, datC[0], "g-", lw=1.5, label="n19+n20 (adjacent)")
ax.set_xlabel("Tiempo (ns)"); ax.set_ylabel("V(n0) (V)")
ax.set_title("Senal en el centro (n0)\nSuperposicion temporal")
ax.legend(fontsize=9); ax.grid(True, alpha=0.3)
ax.set_xlim([0, 200])

# Graf bot der: diferencia B - 2A (mide no-linealidad)
ax = axes[1][2]
diff_B = datB[0] - 2 * datA[0]
diff_C = datC[0] - 2 * datA[0]
ax.plot(time_ns, diff_B, "r-", lw=1.5, label="B - 2A (oposite)")
ax.plot(time_ns, diff_C, "g-", lw=1.5, label="C - 2A (adjacent)")
ax.axhline(0, color="k", ls="--", lw=1)
ax.set_xlabel("Tiempo (ns)"); ax.set_ylabel("V (V)")
ax.set_title("Residuo: V_2sol - 2*V_1sol\n(no-linealidad = no zero)")
ax.legend(fontsize=9); ax.grid(True, alpha=0.3)
ax.set_xlim([0, 200])

plt.tight_layout()
out_path = os.path.join(DATA_DIR, "D3_interferencia.png")
plt.savefig(out_path, dpi=140, bbox_inches="tight")
print(f"\nGrafica guardada: {out_path}")
plt.close()

print()
print("Decision PCB: la inyeccion simultanea desde 2 vertex outer requiere")
print("  2x fuentes externas independientes (puente H o 2 generadores). El")
print("  PCB ya soporta esto: los 6 SMA del outer ring son independientes.")
print("  Sin cambios adicionales al PCB.")
