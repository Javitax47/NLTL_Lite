"""
============================================================
  M2 — SENSIBILIDAD TRANS-PLANCKIANA (UV scale)
============================================================

Pregunta abierta de GR (Tier 1, Jacobson 1991, Unruh 1995):
    El cálculo original de Hawking invoca modos de longitud de
    onda arbitrariamente corta — físicamente más cortos que la
    escala de Planck donde la teoría falla. ¿Depende el espectro
    de Hawking de la física UV desconocida, o es robusto?

    En NLTL la dispersión está determinada por:
      - la discretización del lattice (a = pitch)
      - la C(V) no-lineal en la celda
    Tenemos una escala UV CONCRETA y AJUSTABLE.

Diseño:
    Tres "lattices efectivos" con distinta escala UV:

    A) Lattice fino: cada celda activa (UV ~ 1/pitch nominal).
       30 celdas con pitch 4.5 mm.

    B) Lattice medio: cada 2 celdas activas, agrupadas por puente
       (jumper SPICE que cortocircuita inductores y suma C).
       15 celdas efectivas con pitch 9 mm. UV/2.

    C) Lattice grueso: cada 3 celdas activas. 10 celdas efectivas
       con pitch 13.5 mm. UV/3.

    En las 3 configs:
      - Mismo step bias V_HI=6 a V_LO=1 a la mitad del trayecto
      - Mismo pump fuerte V_p = 5V (formador del horizonte)
      - Misma sonda débil 0.05V CW @ 20 MHz

Observable:
    Espectro de "Hawking estimulado" = amplitud de la sonda
    reflejada en el horizonte vs frecuencia. Es la amplificación
    paramétrica que el horizonte cinemático ejerce sobre la sonda.

    Para 3 cortes UV distintos:
      - Si el espectro es ROBUSTO → coincide en las 3 configs
      - Si depende de la UV → cambia con el lattice

Reporte honesto:
    No vamos a resolver la pregunta (es teóricamente abierta).
    Aportamos datos cuantitativos en un sistema donde la UV es
    controlable. Resultado plausible: el espectro a bajas
    frecuencias (lejos del cutoff de cada lattice) es robusto;
    cerca del cutoff propio de cada lattice diverge.

Publicable: Class. Quant. Grav. / Phys. Rev. D como
caracterización experimental de la dependencia UV en analógo NLTL.
"""

import os
import sys
import subprocess
import numpy as np
import matplotlib.pyplot as plt
from spicelib import RawRead

PROJECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, PROJECT_ROOT)
from config import LTSPICE_PATH

SIM_DIR  = os.path.dirname(__file__)
DATA_DIR = os.path.join(PROJECT_ROOT, "data")
FIG_DIR  = os.path.join(DATA_DIR, "figuras", "v15")
CACHE_DIR = os.path.join(DATA_DIR, "cache", "M2")
os.makedirs(CACHE_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)

BB814_LIB = os.path.join(PROJECT_ROOT, "models", "BB814.lib").replace("\\", "/")

# Lattices a explorar: (label, group_factor, N_cells_total)
# group_factor=k significa "k inductores en serie + k varactores en paralelo"
# emulando una celda efectiva más gruesa
LATTICES = [
    ("UV1",   1, 30),   # fino
    ("UV1_2", 2, 30),   # medio
    ("UV1_3", 3, 30),   # grueso
]

V_HI    = 6.0
V_LO    = 1.0
V_PUMP  = 5.0
V_PROBE = 0.05
F_PROBES_MHZ = [5, 10, 15, 20, 30, 40, 60]  # sweep de frecuencia
T_SIM  = 1200
T_STEP = "0.5n"


def gen_netlist_lattice(group_k, N_total, f_probe_mhz, V_pump):
    """Genera lattice con group_k inductores efectivos en cada celda virtual.

    Para emular pitch mayor: agrupamos group_k celdas físicas en una
    "celda efectiva" sumando capacitancia (varactores en paralelo) y
    sumando inductancia (inductores en serie).
    """
    n_effective = N_total // group_k
    step_eff = n_effective // 2

    lines = [
        f"* M2 lattice UV: group_k={group_k}, N_eff={n_effective}, "
        f"f_probe={f_probe_mhz}MHz, V_pump={V_pump}V",
        f".lib {BB814_LIB}",
        "",
    ]
    # Inyección: sonda + pump
    if V_pump > 0:
        lines += [
            f"V_pump   src_p 0     PULSE(0 {V_pump} 30n 20n 20n 80n 10u)",
            f"V_probe  src   src_p SIN(0 {V_PROBE} {f_probe_mhz}Meg 10n)",
            "R_in  src  n0  50",
        ]
    else:
        lines += [
            f"V_probe  src  0  SIN(0 {V_PROBE} {f_probe_mhz}Meg 10n)",
            "R_in  src  n0  50",
        ]
    lines += [
        f"V_hi  Vhi  0  DC {V_HI}",
        f"V_lo  Vlo  0  DC {V_LO}",
        "",
    ]
    # Celdas efectivas: cada una es group_k inductores en serie
    # (L_eff = k * L_nom) y group_k varactores en paralelo (C_eff = k * C(V))
    for i in range(1, n_effective + 1):
        bus = "Vhi" if i <= step_eff else "Vlo"
        L_eff = 330 * group_k
        R_eff = 0.13 * group_k
        lines += [
            f"L{i}  n{i-1}  ti{i}  {L_eff}n",
            f"R{i}  ti{i}  n{i}  {R_eff:g}",
        ]
        # k varactores en paralelo en el nodo n{i}
        for j in range(group_k):
            lines += [
                f"Xbb{i}_{j}  n{i}  nc{i}_{j}  {bus}  BB814",
                f"Rnc{i}_{j}  nc{i}_{j}  0  1Meg",
            ]
    lines += [
        "",
        f"R_term  n{n_effective}  0  50",
        "",
        ".save " + " ".join(f"V(n{n})" for n in range(0, n_effective + 1)),
        f".tran {T_STEP} {T_SIM}n",
        ".end",
    ]
    return "\n".join(lines), n_effective


def run(label, group_k, N_total, f_probe_mhz, V_pump, force=False):
    cache = os.path.join(CACHE_DIR, f"{label}.npz")
    if (not force) and os.path.exists(cache):
        d = np.load(cache, allow_pickle=True)
        return d["time_ns"], d["data"].item(), int(d["n_eff"])
    netlist, n_eff = gen_netlist_lattice(group_k, N_total, f_probe_mhz, V_pump)
    net = os.path.join(SIM_DIR, f"_tmp_M2_{label}.cir")
    raw = net.replace(".cir", ".raw")
    with open(net, "w", encoding="utf-8") as f:
        f.write(netlist)
    res = subprocess.run([LTSPICE_PATH, "-b", "-Run", net],
                         capture_output=True, text=True, timeout=900)
    if res.returncode != 0 or not os.path.exists(raw):
        print(f"  [ERROR] {label}: {res.stderr[:200]}")
        return None, None, n_eff
    r = RawRead(raw)
    t_raw = np.array(r.get_trace("time").get_wave()).real * 1e9
    dt = float(T_STEP.replace("n", ""))
    time_ns = np.arange(0, T_SIM + dt / 2, dt)
    data = {}
    for n in range(0, n_eff + 1):
        try:
            v = np.array(r.get_trace(f"V(n{n})").get_wave()).real
            data[n] = np.interp(time_ns, t_raw, v)
        except Exception:
            pass
    np.savez_compressed(cache, time_ns=time_ns, data=data, n_eff=n_eff)
    for ext in [".cir", ".raw", ".log", ".op.raw", ".net"]:
        fp = net.replace(".cir", ext)
        if os.path.exists(fp):
            try: os.remove(fp)
            except: pass
    return time_ns, data, n_eff


def probe_reflection(time_ns, data, n_eff, f_probe_mhz, t_window=(100, 1000)):
    """Devuelve amplitud de la sonda en n0 (incidente + reflejada) y
    en n_eff/2 (entrando al horizonte). El cociente da reflectividad."""
    mask = (time_ns >= t_window[0]) & (time_ns <= t_window[1])
    f_hz = f_probe_mhz * 1e6
    dt = (time_ns[1] - time_ns[0]) * 1e-9
    n_in = 1  # cerca de la inyección
    n_out = n_eff - 1
    n_mid = n_eff // 2
    out = {}
    for tag, nn in [("in", n_in), ("mid", n_mid), ("out", n_out)]:
        if nn not in data:
            out[tag] = 0.0
            continue
        v = data[nn][mask]
        V = np.fft.rfft(v)
        freqs = np.fft.rfftfreq(len(v), dt)
        idx = np.argmin(np.abs(freqs - f_hz))
        out[tag] = float(np.abs(V[idx]) / (len(v) / 2))
    return out


# ============================================================
print("=" * 70)
print("M2 — Sensibilidad trans-Planckiana del horizonte estimulado")
print("=" * 70)

results = {}
for lat_label, group_k, N_total in LATTICES:
    print(f"\n--- Lattice {lat_label} (group={group_k}) ---")
    results[lat_label] = {}
    for f_probe in F_PROBES_MHZ:
        label = f"{lat_label}_f{f_probe}MHz"
        print(f"  f={f_probe}MHz...", end=" ", flush=True)
        time_ns, data, n_eff = run(label, group_k, N_total, f_probe, V_PUMP)
        if data is None:
            print("ERROR"); continue
        refl = probe_reflection(time_ns, data, n_eff, f_probe)
        results[lat_label][f_probe] = refl
        print(f"in={refl['in']*1e3:.2f}mV mid={refl['mid']*1e3:.2f}mV "
              f"out={refl['out']*1e3:.2f}mV")

# ============================================================
# Figura
# ============================================================
fig = plt.figure(figsize=(14, 9))
fig.suptitle("M2 — Sensibilidad trans-Planckiana: amplificación de sonda\n"
             "vs frecuencia para 3 escalas UV del lattice",
             fontsize=10)

# (1) Amplitud de la sonda "out" (después del horizonte) vs f para 3 UV
ax = fig.add_subplot(2, 2, 1)
colors = ["royalblue", "darkorange", "crimson"]
for color, (lat_label, group_k, _) in zip(colors, LATTICES):
    fs = [f for f in F_PROBES_MHZ if f in results[lat_label]]
    amps = [results[lat_label][f]["out"] * 1e3 for f in fs]
    ax.plot(fs, amps, "-o", color=color, lw=1.5, ms=7,
            label=f"{lat_label} (pitch×{group_k})")
ax.set_xlabel("f_probe (MHz)"); ax.set_ylabel("|V(n_out)| sonda (mV)")
ax.set_title("Amplitud transmitida post-horizonte\n"
             "(robusto si las 3 curvas coinciden a bajas f)")
ax.legend(fontsize=9); ax.grid(alpha=0.3); ax.set_yscale("log")

# (2) Ratio mid/in (atenuación en el horizonte) vs f
ax = fig.add_subplot(2, 2, 2)
for color, (lat_label, group_k, _) in zip(colors, LATTICES):
    fs = [f for f in F_PROBES_MHZ if f in results[lat_label]]
    ratios = []
    for f in fs:
        r = results[lat_label][f]
        ratios.append(r["mid"] / r["in"] if r["in"] > 0 else 0)
    ax.plot(fs, ratios, "-o", color=color, lw=1.5, ms=7,
            label=f"{lat_label}")
ax.set_xlabel("f_probe (MHz)"); ax.set_ylabel("V(mid) / V(in)")
ax.set_title("Coeficiente de transmisión al horizonte\n"
             "= sensibilidad de la 'penetración' al cutoff UV")
ax.legend(fontsize=9); ax.grid(alpha=0.3)

# (3) Comparación lattice-by-lattice: razón out/in normalizado al primer punto
ax = fig.add_subplot(2, 2, 3)
ref_lat = LATTICES[0][0]
fs_ref = [f for f in F_PROBES_MHZ if f in results[ref_lat]]
for color, (lat_label, group_k, _) in zip(colors, LATTICES):
    fs = [f for f in F_PROBES_MHZ if f in results[lat_label]]
    rel = []
    for f in fs:
        if f in results[ref_lat]:
            r0 = results[ref_lat][f]["out"]
            rL = results[lat_label][f]["out"]
            rel.append(rL / r0 if r0 > 0 else 0)
        else:
            rel.append(np.nan)
    ax.plot(fs, rel, "-o", color=color, lw=1.5, ms=7,
            label=f"{lat_label} / {ref_lat}")
ax.axhline(1.0, color="k", ls="--", alpha=0.5, label="UV-robusto")
ax.set_xlabel("f_probe (MHz)"); ax.set_ylabel("Ratio (lattice / UV1)")
ax.set_title("Test directo de UV-robustez:\n"
             "ratio ≈ 1 → espectro independiente de la escala UV")
ax.legend(fontsize=9); ax.grid(alpha=0.3)

# (4) Resumen de interpretación
ax = fig.add_subplot(2, 2, 4)
ax.axis("off")
ax.text(0.05, 0.95,
        "Interpretación del test:\n\n"
        "• Si las 3 curvas (UV1, UV1/2, UV1/3) coinciden a bajas f:\n"
        "  el espectro es UV-ROBUSTO en ese régimen.\n"
        "  → Soporta robustez del cálculo de Hawking en NLTL análogo.\n\n"
        "• Si las curvas divergen sistemáticamente:\n"
        "  el espectro DEPENDE de la escala UV.\n"
        "  → La predicción Hawking debe corregirse con física UV.\n\n"
        "• Cutoff visible: cada lattice tiene su propia f_c.\n"
        "  Esperable: amplitudes caen por encima de f_c efectiva.\n\n"
        "Reporte honesto:\n"
        "  No resolvemos la pregunta abierta. Aportamos datos\n"
        "  experimentales (vía sim) en un sistema donde la UV es\n"
        "  controlable, complementando estudios en BEC y fibra.",
        family="monospace", fontsize=8.5, va="top")

plt.tight_layout()
out_path = os.path.join(FIG_DIR, "M2_transplanckiano.png")
plt.savefig(out_path, dpi=140, bbox_inches="tight")
print(f"\nFigura: {out_path}")
plt.close()

print()
print("Resumen M2:")
for lat_label, group_k, _ in LATTICES:
    print(f"  {lat_label} (pitch ×{group_k}):")
    for f in F_PROBES_MHZ:
        if f in results[lat_label]:
            r = results[lat_label][f]
            print(f"    f={f:>3}MHz  in={r['in']*1e3:>6.2f}mV  "
                  f"mid={r['mid']*1e3:>6.2f}mV  out={r['out']*1e3:>6.2f}mV")
print()
print("Interpretación: comparar amplitudes en la misma f a través de UVs.")
print("Curvas coincidentes a bajas f → robustez UV; divergencia → sensibilidad.")
