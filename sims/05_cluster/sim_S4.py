"""
============================================================
  Experimento S4 v1.5 — BHL 2D en 37 nodos
============================================================

Version 3-anillos del BHL 2D. Comparamos las dos variantes que
estuvieron al borde en N=2:
  - cavidad_gradiente: Gamma = -0.08 +- 0.08 /us
  - quad_bombeo:       Gamma = +0.00 +- 0.009 /us  (umbral)

Hipotesis (NO confirmada): con mas distancia (3 saltos centro-vertex
en lugar de 2) habria mas tiempo para acumular ganancia BHL -> Gamma > 0.
RESULTADO: NO cruza umbral (Gamma <= 0); el BHL 2D NO escala con N anillos.

Tres configuraciones:
  V1 (quad_bombeo): 4 solitones desde 4 vertex outer (n19,n20,n22,n23)
                    con polaridades +/- alternadas
  V2 (cavidad_grad): gradiente bias profundo, sin anillos coaxiales
  V3 (combo): quad_bombeo + gradiente

Receta:
  V_bias_centro = 0V (modo cavidad gradiente)
  V_bias_outer  = 8V
  V_sol = +-18V
  R_term = 15k en los 2 vertex restantes
"""

import subprocess
import os
import sys
import numpy as np
import matplotlib.pyplot as plt
from spicelib import RawRead
from scipy.signal import hilbert

PROJECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, PROJECT_ROOT)
from config import LTSPICE_PATH
sys.path.insert(0, os.path.dirname(__file__))
import topology as n2d

SIM_DIR  = os.path.dirname(__file__)
DATA_DIR = os.path.join(PROJECT_ROOT, "data")

N_RINGS = 3
topo = n2d.get_topology(N_RINGS)
N_NODES = topo["N_NODES"]
OUTER = topo["IDX_OUTER_VERTEX"]   # [19, 20, 21, 22, 23, 24]
N_CAV = 0

V_BIAS  = 2.0
V_SOL   = 18.0
T_SOL_W = 30000
T_STEP  = "0.5n"
T_FIT_INI = 1500
T_FIT_FIN = 6000
T_SIM_NS  = 7000
R_TERM_CAVITY = 15000


def gen_netlist_BHL_v15(variant, seed=0):
    T_SOL_NS = 50 + seed
    T_PERT   = 500 + seed

    # 4 vertex de bombeo: 2 pares opuestos (n19/n22, n20/n23)
    n_a, n_b, n_c, n_d = OUTER[0], OUTER[3], OUTER[1], OUTER[4]

    if variant in ("quad_bombeo", "combo"):
        # 4 solitones contra-propagantes (2 pares)
        sources = [
            f"V_sA  sA  0  PULSE(0  {V_SOL}  {T_SOL_NS}n  20n  20n {T_SOL_W}n  100u)",
            f"C_sA  sA  n{n_a}  1pF",
            f"V_sB  sB  0  PULSE(0 -{V_SOL}  {T_SOL_NS}n  20n  20n {T_SOL_W}n  100u)",
            f"C_sB  sB  n{n_b}  1pF",
            f"V_sC  sC  0  PULSE(0  {V_SOL}  {T_SOL_NS+10}n 20n 20n {T_SOL_W}n 100u)",
            f"C_sC  sC  n{n_c}  1pF",
            f"V_sD  sD  0  PULSE(0 -{V_SOL}  {T_SOL_NS+10}n 20n 20n {T_SOL_W}n 100u)",
            f"C_sD  sD  n{n_d}  1pF",
        ]
        used = {n_a, n_b, n_c, n_d}
    else:
        # solo 2 (cavidad_gradiente)
        sources = [
            f"V_sA  sA  0  PULSE(0  {V_SOL}  {T_SOL_NS}n  20n  20n {T_SOL_W}n  100u)",
            f"C_sA  sA  n{n_a}  1pF",
            f"V_sB  sB  0  PULSE(0 -{V_SOL}  {T_SOL_NS}n  20n  20n {T_SOL_W}n  100u)",
            f"C_sB  sB  n{n_b}  1pF",
        ]
        used = {n_a, n_b}

    # Perturbacion en centro
    sources += [
        f"V_pert  sp  0  PULSE(0 0.3 {T_PERT}n 1n 1n 5n 100u)",
        f"R_pert  sp  n{N_CAV}  150",
    ]

    # Bias
    if variant in ("cavidad_grad", "combo"):
        bias_voltages = {
            "Vkc":  0.0,
            "Vk1v": 0.0,
            "Vk2v": 4.0,
            "Vk2m": 2.0,
            "Vk3v": 8.0,
            "Vk3m": 8.0,
        }
    else:
        bias_voltages = {b: V_BIAS for b in n2d.all_bias_buses(N_RINGS, paired=False)}

    # Terminaciones: 15k en los vertex no usados
    terminations = {v: ("R", R_TERM_CAVITY) for v in OUTER if v not in used}
    for v in used:
        terminations[v] = ("R", R_TERM_CAVITY)

    extra = []
    save_nodes = [N_CAV] + list(OUTER) + [1, 4, 7, 10]

    return n2d.gen_netlist_2D(
        sources=sources,
        terminations=terminations,
        bias_voltages=bias_voltages,
        save_nodes=save_nodes,
        t_step=T_STEP, t_sim_ns=T_SIM_NS,
        N_RINGS=N_RINGS, paired=False,
        extra_lines=extra,
    )


def run_BHL(variant, seed=0):
    tag = f"{variant}_s{seed}"
    net = os.path.join(SIM_DIR, f"_tmp_S4v15_{tag}.cir")
    raw = net.replace(".cir", ".raw")
    with open(net, "w", encoding="utf-8") as f:
        f.write(gen_netlist_BHL_v15(variant, seed))
    res = subprocess.run([LTSPICE_PATH, "-b", "-Run", net],
                         capture_output=True, text=True, timeout=3000)
    if res.returncode != 0 or not os.path.exists(raw):
        print(f"  ERROR {tag}: {res.stderr[:300]}")
        return None
    r = RawRead(raw)
    t_raw = np.array(r.get_trace("time").get_wave()).real * 1e9
    try:
        v_cav_raw = np.array(r.get_trace(f"V(n{N_CAV})").get_wave()).real
    except Exception:
        return None
    dt = float(T_STEP.replace("n", ""))
    time_ns = np.arange(0, T_SIM_NS + dt / 2, dt)
    v_cav = np.interp(time_ns, t_raw, v_cav_raw)
    for ext in [".cir", ".raw", ".log", ".op.raw", ".net"]:
        fp = net.replace(".cir", ext)
        if os.path.exists(fp):
            try: os.remove(fp)
            except: pass
    wn = max(int(40 / dt), 5)
    vdc = np.convolve(v_cav, np.ones(wn) / wn, mode="same")
    env = np.abs(hilbert(v_cav - vdc))
    mask = (time_ns >= T_FIT_INI) & (time_ns <= T_FIT_FIN) & (env > 1e-8)
    if mask.sum() > 200:
        coef = np.polyfit(time_ns[mask], np.log(env[mask]), 1)
        Gns = float(coef[0])
        resid = np.log(env[mask]) - np.polyval(coef, time_ns[mask])
        std = np.std(resid) / np.sqrt(mask.sum())
    else:
        Gns, std = 0.0, 0.0
    return {"tag": tag, "time": time_ns, "v_cav": v_cav, "env": env,
            "v_max": float(np.max(np.abs(v_cav))),
            "Gamma_us": Gns * 1000, "std_us": std * 1000}


# ------------------------------------------------------------
print("=" * 72)
print(f"Sim S4 v1.5 — BHL en 37 nodos (3 anillos)")
print(f"  4 vertex de bombeo: n{OUTER[0]} n{OUTER[3]} (par 1) y "
      f"n{OUTER[1]} n{OUTER[4]} (par 2)")
print(f"  V_sol +-{V_SOL}V, distancia centro = 3 saltos (vs 2 en N=2)")
print("=" * 72)

variantes = ["quad_bombeo", "cavidad_grad", "combo"]
resultados = {v: [] for v in variantes}

for variant in variantes:
    print(f"\n  Variante: {variant}")
    for seed in [0, 1, 2]:
        print(f"    seed {seed}...", end=" ", flush=True)
        r = run_BHL(variant, seed=seed)
        if r:
            print(f"Gamma = {r['Gamma_us']:+.3f} +/- {r['std_us']:.3f} /us, "
                  f"v_max = {r['v_max']:.3f}V")
            resultados[variant].append(r)
        else:
            print("ERROR")

# Resumen
print()
print("=" * 72)
print("RESUMEN — BHL v1.5 (37 nodos) vs v1 (19 nodos)")
print("=" * 72)
print(f"  {'Variante':<22}  {'Gamma v1.5 (/us)':>22}  {'vs v1':>15}")
print("  " + "-" * 60)
v1_results = {
    "quad_bombeo": (+0.000, 0.009),
    "cavidad_grad": (-0.080, 0.076),
    "combo": (-0.104, 0.152),
}
for v in variantes:
    if not resultados[v]: continue
    Gs = [r["Gamma_us"] for r in resultados[v]]
    Gmean = np.mean(Gs); Gstd = np.std(Gs)
    Gv1, Sv1 = v1_results[v]
    delta = Gmean - Gv1
    note = ""
    if Gmean > 0.1:
        note = " <-- UMBRAL CRUZADO ROBUSTO"
    elif Gmean > 0:
        note = " <-- cruza umbral"
    elif Gmean > Gv1:
        note = f" <-- mejora {delta:+.2f} vs v1"
    print(f"  {v:<22}  {Gmean:>+12.3f}+/-{Gstd:.3f}  "
          f"v1: {Gv1:>+6.3f}{note}")

# Graficas
fig, axes = plt.subplots(2, 2, figsize=(15, 11))
fig.suptitle(f"Sim S4 v1.5 — BHL en 37 nodos\n"
             f"V_sol +-{V_SOL}V, 4 vertex bombeo",
             fontsize=11)

colors = {"quad_bombeo": "purple", "cavidad_grad": "green", "combo": "red"}
for ax, v in zip(axes.flat[:3], variantes):
    for r in resultados[v]:
        ax.semilogy(r["time"], r["env"] + 1e-9, lw=1.0, alpha=0.7,
                    label=f"{r['tag']} G={r['Gamma_us']:+.2f}")
    ax.axvspan(T_FIT_INI, T_FIT_FIN, color="yellow", alpha=0.15)
    ax.set_xlabel("Tiempo (ns)"); ax.set_ylabel("env|V| n0 (log)")
    ax.set_title(f"{v}")
    ax.legend(fontsize=7); ax.grid(True, alpha=0.3, which="both")
    ax.set_ylim([1e-5, 1])

# Comparativa v1 vs v1.5
ax = axes[1][1]
nombres = list(variantes)
vs1 = [v1_results[n][0] for n in nombres]
vs15 = [np.mean([r["Gamma_us"] for r in resultados[n]]) if resultados[n] else 0
        for n in nombres]
errs15 = [np.std([r["Gamma_us"] for r in resultados[n]]) if resultados[n] else 0
          for n in nombres]
x = np.arange(len(nombres))
ax.bar(x - 0.2, vs1, 0.4, color="lightblue", edgecolor="k",
       label="v1 (19 nodos)")
ax.bar(x + 0.2, vs15, 0.4, yerr=errs15, color="lightcoral", edgecolor="k",
       label="v1.5 (37 nodos)", capsize=6)
ax.axhline(0, color="k", lw=1)
ax.set_xticks(x); ax.set_xticklabels(nombres, fontsize=9)
ax.set_ylabel("Gamma (/us)")
ax.set_title("Comparativa v1 vs v1.5")
ax.legend(fontsize=9)
ax.grid(True, alpha=0.3, axis="y")
for i, (v1, v15) in enumerate(zip(vs1, vs15)):
    ax.text(i-0.2, v1 + 0.02, f"{v1:+.2f}", ha="center", fontsize=8)
    ax.text(i+0.2, v15 + 0.02, f"{v15:+.2f}", ha="center", fontsize=8)

plt.tight_layout()
out_path = os.path.join(DATA_DIR, "S4_v15_BHL.png")
plt.savefig(out_path, dpi=140, bbox_inches="tight")
print(f"\nGrafica guardada: {out_path}")
plt.close()
