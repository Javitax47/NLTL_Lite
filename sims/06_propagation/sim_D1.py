"""
============================================================
  Experimento D1 — Dispersion caracteristica (#2 del plan)
============================================================

Mide H(omega) = V(n_k)/V(n_0) a partir de la respuesta a un
impulso corto. Mucho mas limpio que el barrido CW (que sufre
reflexiones por R_term mal matched).

Metodo:
  1. Inyectar pulso corto (1 ns) en n0 -> aproximacion a impulso
  2. Capturar V(n0..n16) hasta llegar al final
  3. FFT de cada V(n_k)
  4. H(f, n_k) = V(n_k)/V(n_0) en el dominio frecuencia
  5. |H| -> atenuacion, arg(H) -> fase -> k(f)
  6. Curva omega(k) extraida de phi(f) en distintos nodos

NOTA: este es un experimento 1D, usa el subsistema 1D del PCB
(20 celdas), no el cluster 2D.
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
BB814_LIB = os.path.join(PROJECT_ROOT, "models", "BB814.lib").replace("\\", "/")

N_CELLS = 20
V_BIAS  = 2.0
L_NH    = 330
R_DCR   = 0.13
PITCH_M = 4.5e-3
V_PULSE = 0.1      # pequena, regimen lineal
T_PULSE = 1.0      # ns - pulso corto
T_DELAY = 5.0      # ns inicio del pulso
T_STEP  = 0.1      # ns - paso fino para resolver hasta 1 GHz

NODOS_MEDIDA = [0, 2, 4, 6, 8, 10, 12, 16, 20]

# Terminacion matched a Z0 teorico para evitar reflexiones
# C_var(2V) = 25.4 pF (1 diodo efectivo)
# Z0 = sqrt(L/C) = sqrt(330e-9 / 25.4e-12) = 114 Ohm
R_TERM = 114


def gen_netlist(t_sim_ns):
    lines = [
        f"* D1 dispersion via impulse method",
        f".lib {BB814_LIB}",
        "",
        f"V_in  src  0  PULSE(0 {V_PULSE} {T_DELAY}n 0.2n 0.2n {T_PULSE}n 100u)",
        f"R_in  src  n0  {R_TERM}",
        "",
        f"V_bias  Vk  0  DC {V_BIAS}",
        "",
    ]
    for i in range(1, N_CELLS + 1):
        prev = f"n{i-1}"; curr = f"n{i}"
        lines += [
            f"L{i}  {prev}  ti{i}  {L_NH}n",
            f"R{i}  ti{i}  {curr}  {R_DCR}",
            f"Xbb{i}  {curr}  ncf{i}  Vk  BB814",
            f"Rnc{i}  ncf{i}  0  1Meg",
        ]
    lines += [
        f"R_term  n{N_CELLS}  0  {R_TERM}",
        "",
        f".save " + " ".join(f"V(n{n})" for n in NODOS_MEDIDA),
        f".tran 0 {t_sim_ns}n 0 {T_STEP}n",
        ".end",
    ]
    return "\n".join(lines)


def run_one():
    t_sim_ns = 300
    net = os.path.join(SIM_DIR, "_tmp_D1_imp.cir")
    raw = net.replace(".cir", ".raw")
    with open(net, "w", encoding="utf-8") as f:
        f.write(gen_netlist(t_sim_ns))
    res = subprocess.run([LTSPICE_PATH, "-b", "-Run", net],
                         capture_output=True, text=True, timeout=900)
    if res.returncode != 0 or not os.path.exists(raw):
        return None
    r = RawRead(raw)
    t_raw = np.array(r.get_trace("time").get_wave()).real * 1e9
    time_ns = np.arange(0, t_sim_ns, T_STEP)
    data = {}
    for n in NODOS_MEDIDA:
        v = np.array(r.get_trace(f"V(n{n})").get_wave()).real
        data[n] = np.interp(time_ns, t_raw, v)
    for ext in [".cir", ".raw", ".log", ".op.raw", ".net"]:
        fp = net.replace(".cir", ext)
        if os.path.exists(fp):
            try: os.remove(fp)
            except: pass
    return time_ns, data


# ------------------------------------------------------------
print("=" * 70)
print("Sim D1 — Dispersion caracteristica via metodo impulso")
print(f"  N={N_CELLS} celdas, V_bias={V_BIAS}V, R_term={R_TERM} Ohm matched")
print("=" * 70)

# Parametros teoricos
CJO, VJ, M = 56e-12, 2.0, 1.14
C_var_1diode = CJO / (1.0 + V_BIAS / VJ) ** M  # 1 diodo (lo que usa la sim)
C_var_2diode = 2 * C_var_1diode                 # 2 diodos (hardware real)
L_H = L_NH * 1e-9
fc_1d = 1 / (np.pi * np.sqrt(L_H * C_var_1diode))
fc_2d = 1 / (np.pi * np.sqrt(L_H * C_var_2diode))
Z0_1d = np.sqrt(L_H / C_var_1diode)
Z0_2d = np.sqrt(L_H / C_var_2diode)

print(f"\nParametros teoricos a V_bias={V_BIAS}V:")
print(f"  C_node (1 diodo, en sim):    {C_var_1diode*1e12:.2f} pF -> "
      f"f_c={fc_1d/1e6:.1f} MHz, Z0={Z0_1d:.0f} Ohm")
print(f"  C_node (2 diodos, hardware): {C_var_2diode*1e12:.2f} pF -> "
      f"f_c={fc_2d/1e6:.1f} MHz, Z0={Z0_2d:.0f} Ohm")
print(f"  R_term usado en sim: {R_TERM} Ohm (matched a 1 diodo Z0)")

print("\nEjecutando impulso...")
out = run_one()
if out is None:
    print("ERROR")
    sys.exit(1)
time_ns, data = out
print(f"  OK ({len(time_ns)} puntos, {len(data)} nodos)")

# ------------------------------------------------------------
# Analisis: FFT y H(omega) por nodo
# ------------------------------------------------------------
# Solo la primera onda (antes de reflexiones): t < 2*N_CELLS*tau
# tau_celda = sqrt(L*C) = sqrt(330e-9*25.4e-12) ~ 2.9 ns
# 2*N*tau ~ 116 ns. Tomamos los primeros 150 ns para tener margen.
T_FFT = 150
mask = time_ns < T_FFT
t_fft = time_ns[mask]
N_fft = mask.sum()
dt_s = (t_fft[1] - t_fft[0]) * 1e-9
freqs = np.fft.rfftfreq(N_fft, dt_s)  # Hz

FFTs = {}
for n in NODOS_MEDIDA:
    if n in data:
        FFTs[n] = np.fft.rfft(data[n][mask])

# H(f) = V(n_k) / V(n_0) en cada frecuencia
ref = FFTs[0]
mask_ref = np.abs(ref) > 0.01 * np.max(np.abs(ref))  # solo freqs con energia

# Tomamos n=8 como nodo de referencia para extraer k(f)
n_phase = 8
H_n = FFTs[n_phase] / ref
phi = np.unwrap(np.angle(H_n))
# k*d = -phi / n (n celdas), pero solo en banda valida
# k*d positivo significa onda viajando hacia +x
k_d = -phi / n_phase

# Atenuacion |H| en n=8
mag = np.abs(H_n)

# ------------------------------------------------------------
print("\nResultado:")
# Frecuencia donde |H(f, n8)| cae a 0.5 -> "cutoff de 8 celdas"
mag_band = mag[mask_ref]
freqs_band = freqs[mask_ref]
idx_3db = np.argmin(np.abs(mag_band - 0.5))
f_3db = freqs_band[idx_3db]
print(f"  f donde |H|=0.5 (cutoff 8 celdas): {f_3db/1e6:.1f} MHz")
print(f"  f_c teorico (1 diodo, sim):        {fc_1d/1e6:.1f} MHz")
print(f"  Acuerdo: {f_3db/fc_1d*100:.0f}%")

# ------------------------------------------------------------
# Graficas
# ------------------------------------------------------------
fig, axes = plt.subplots(2, 2, figsize=(15, 11))
fig.suptitle(f"Sim D1 — Dispersion via metodo impulso ({N_CELLS} celdas)\n"
             f"V_bias={V_BIAS}V, R_term={R_TERM}Ω matched",
             fontsize=11)

# Graf 1: respuesta temporal del impulso en varios nodos
ax = axes[0][0]
nodos_show = [0, 4, 8, 12, 16, 20]
for i, n in enumerate(nodos_show):
    if n in data:
        ax.plot(time_ns, data[n] + i*0.04, lw=1.2, label=f"n{n}")
ax.set_xlabel("Tiempo (ns)"); ax.set_ylabel("V + offset (V)")
ax.set_title("Respuesta al impulso (waterfall)")
ax.legend(fontsize=8); ax.grid(True, alpha=0.3)
ax.set_xlim([0, 150])

# Graf 2: |H(f)| en distintos nodos
ax = axes[0][1]
for n in [4, 8, 12, 16, 20]:
    if n in FFTs:
        H = FFTs[n] / ref
        ax.semilogy(freqs[mask_ref]/1e6, np.abs(H[mask_ref]),
                    lw=1.5, label=f"|H(f, n{n})|")
ax.axhline(0.5, color="gray", ls="--", lw=1)
ax.axvline(fc_1d/1e6, color="blue", ls=":", lw=1.5,
           label=f"f_c (1 diodo) = {fc_1d/1e6:.0f}MHz")
ax.axvline(fc_2d/1e6, color="red", ls=":", lw=1.5,
           label=f"f_c (2 diodos HW) = {fc_2d/1e6:.0f}MHz")
ax.set_xlabel("Frecuencia (MHz)"); ax.set_ylabel("|H(f)|")
ax.set_title("Transferencia frecuencial por nodo")
ax.legend(fontsize=8); ax.grid(True, alpha=0.3, which="both")
ax.set_xlim([0, 250])
ax.set_ylim([0.001, 2])

# Graf 3: curva omega(k) — dispersion
ax = axes[1][0]
# Teoria: omega = 2/sqrt(LC) * |sin(k*d/2)|
k_teor = np.linspace(0.01, np.pi, 200)
f_teor_1d = (1/np.pi) * np.abs(np.sin(k_teor/2)) / np.sqrt(L_H * C_var_1diode) / 1e6
f_teor_2d = (1/np.pi) * np.abs(np.sin(k_teor/2)) / np.sqrt(L_H * C_var_2diode) / 1e6
ax.plot(k_teor, f_teor_1d, "b-", lw=2, label=f"Teoria (1 diodo, sim)")
ax.plot(k_teor, f_teor_2d, "r-", lw=2, label=f"Teoria (2 diodos, HW real)")
# Medidas: solo frecuencias en banda valida
mask_disp = (freqs > 5e6) & (freqs < 200e6) & (np.abs(ref) > 0.05 * np.max(np.abs(ref)))
ax.plot(np.abs(k_d[mask_disp]), freqs[mask_disp]/1e6,
        "go", ms=5, alpha=0.7, label="Sim (k extraida de fase)")
ax.set_xlabel("k·d (rad)"); ax.set_ylabel("f (MHz)")
ax.set_title("Curva de dispersion omega(k)")
ax.legend(fontsize=9); ax.grid(True, alpha=0.3)
ax.set_xlim([0, np.pi*1.05]); ax.set_ylim([0, 200])

# Graf 4: spectrum del impulso (verificacion del input)
ax = axes[1][1]
ax.semilogy(freqs/1e6, np.abs(ref), "k-", lw=1.2, label="|FFT(V(n0))|")
ax.set_xlabel("Frecuencia (MHz)"); ax.set_ylabel("|V(f)| (V/Hz)")
ax.set_title("Espectro del impulso de entrada\n(verificar banda excitada)")
ax.legend(fontsize=9); ax.grid(True, alpha=0.3, which="both")
ax.set_xlim([0, 500])

plt.tight_layout()
out_path = os.path.join(DATA_DIR, "D1_dispersion.png")
plt.savefig(out_path, dpi=140, bbox_inches="tight")
print(f"\nGrafica guardada: {out_path}")
plt.close()

print()
print("Decision PCB: caracterizacion del filtro pasa-bajos de la NLTL")
print(f"  La banda util esta hasta ~{f_3db/1e6:.0f} MHz (1 diodo) o ~{fc_2d/1e6:.0f} MHz")
print(f"  (en hardware con 2 diodos en paralelo). Suficiente para soliton")
print(f"  (banda 20-50 MHz) y sonda BHL (~40 MHz). Sin cambios.")
