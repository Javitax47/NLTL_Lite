"""
============================================================
  ★ SCRIPT DEFINITIVO ★  Experimento A1 — Inductor
============================================================

Sim A1: Verificacion del modelo del inductor LQW18AN331J
CORREGIDO: Q calculado sobre Z del inductor solo, sin incluir R_carga

NOTA: este modelo (LQW18AN331J, DCR=0.8 ohm) caracteriza el inductor
del cluster 2D. La linea 1D del BHL usa un inductor air-core bobinado
a mano (mismos 330 nH pero DCR <= 0.16 ohm) para minimizar perdidas.
"""

import subprocess
import os
import sys
import numpy as np
import matplotlib.pyplot as plt
from spicelib import RawRead

# -- Localizar config.py del proyecto
PROJECT_ROOT = os.path.abspath(
    os.path.join(os.path.dirname(__file__), "..", "..")
)
sys.path.insert(0, PROJECT_ROOT)
from config import LTSPICE_PATH

# -- Rutas de trabajo
SIM_DIR  = os.path.join(PROJECT_ROOT, "sims", "01_cell")
NET_FILE = os.path.join(SIM_DIR, "A1_inductor.cir")
RAW_FILE = os.path.join(SIM_DIR, "A1_inductor.raw")
DATA_DIR = os.path.join(PROJECT_ROOT, "data")
os.makedirs(DATA_DIR, exist_ok=True)

R_CARGA = 50.0  # ohm — resistencia de terminacion del circuito de prueba

# -- Generar el netlist
netlist = """\
* Sim A1: Verificacion inductor LQW18AN331J
* Circuito: fuente AC 1V -> modelo RLC del inductor -> carga 50 ohm
*
* Modelo RLC del LQW18AN331J:
*   L1  = 330 nH  (inductancia nominal)
*   R1  = 0.8 ohm (DCR, resistencia DC del devanado)
*   Cp  = 0.28 pF (capacidad parasita de devanado, causa la SRF a ~520 MHz)

V1     p1    0     AC 1
L1     p1    int1  330n
R1     int1  p2    0.8
Cp     p1    p2    0.28p
Rload  p2    0     50

.ac dec 200 1Meg 1000Meg
.end
"""

with open(NET_FILE, "w", encoding="utf-8") as f:
    f.write(netlist)
print(f"Netlist generado: {NET_FILE}")

# -- Ejecutar LTspice en modo batch
print("Ejecutando LTspice...")
resultado = subprocess.run(
    [LTSPICE_PATH, "-b", "-Run", NET_FILE],
    capture_output=True,
    text=True,
    timeout=60
)

if resultado.returncode != 0:
    print("ERROR de LTspice:")
    print(resultado.stderr)
    sys.exit(1)

if not os.path.exists(RAW_FILE):
    print(f"ERROR: No se genero {RAW_FILE}")
    sys.exit(1)

print("Simulacion completada")

# -- Leer resultados
print("Leyendo resultados...")
raw = RawRead(RAW_FILE)

freq = np.array(raw.get_trace("frequency").get_wave()).real
I_V1 = np.array(raw.get_trace("I(V1)").get_wave())
V_p1 = np.array(raw.get_trace("V(p1)").get_wave())

# -- Calcular impedancias
# Z11_total = impedancia vista desde la fuente (incluye R_carga)
Z11_total = V_p1 / (-I_V1)

# Z_inductor = solo el modelo del inductor, sin la R_carga en serie
# Nota: R_carga es puramente real, Im(Z11) no cambia al restarla
Z_inductor = Z11_total - R_CARGA

# Inductancia efectiva: L = Im(Z_inductor) / (2*pi*f)
# Im(Z11_total) == Im(Z_inductor) porque R_carga es real
L_eff_nH = np.imag(Z11_total) / (2.0 * np.pi * freq) * 1e9

# Factor Q del inductor: Q = Im(Z_inductor) / Re(Z_inductor)
Re_Zind = np.real(Z_inductor)
Im_Zind = np.imag(Z_inductor)
Q = np.where(np.abs(Re_Zind) > 1e-10, Im_Zind / Re_Zind, 0.0)

# -- Verificar criterios de paso
idx_10MHz  = np.argmin(np.abs(freq - 10e6))
idx_100MHz = np.argmin(np.abs(freq - 100e6))

L_a_10MHz  = float(L_eff_nH[idx_10MHz].real)
Q_a_100MHz = float(Q[idx_100MHz].real)

# Detectar SRF: donde L_eff cruza cero viniendo de positivo
# (La SRF es donde Im(Z) = 0 al subir, antes del pico)
cruce_cero = np.where(np.diff(np.sign(np.imag(Z11_total))))[0]
if len(cruce_cero) > 0:
    idx_srf = cruce_cero[0]
    SRF_MHz = freq[idx_srf] / 1e6
else:
    SRF_MHz = None

print("\n" + "="*55)
print("RESULTADOS Sim A1 — Inductor LQW18AN331J")
print("="*55)
print(f"  L efectiva @ 10 MHz : {L_a_10MHz:.1f} nH")
print(f"  Q del inductor @ 100 MHz : {Q_a_100MHz:.0f}")
if SRF_MHz:
    print(f"  SRF detectada : {SRF_MHz:.0f} MHz")
else:
    print(f"  SRF : no detectada en rango 1-1000 MHz")

print()
print("  Nota sobre Q:")
print(f"    Q_modelo = {Q_a_100MHz:.0f} (calculado con R_DC = 0.8 ohm solamente)")
print(f"    Q_real estimado ~ 40-60 (el efecto piel aumenta R a altas f)")
print(f"    Para simulacion de solitones el modelo es conservador")

paso_L   = 297 <= L_a_10MHz <= 363
paso_Q   = Q_a_100MHz >= 40
paso_SRF = (SRF_MHz is not None) and (400 <= SRF_MHz <= 650)

print()
print(f"  Criterio L  (297-363 nH @ 10 MHz)  : {'PASA' if paso_L   else 'FALLA'}")
print(f"  Criterio Q  (>= 40 @ 100 MHz)       : {'PASA' if paso_Q   else 'FALLA'}")
print(f"  Criterio SRF (400-650 MHz)           : {'PASA' if paso_SRF else 'FALLA'}")

if paso_L and paso_Q and paso_SRF:
    print("\n  -> MODELO VALIDO. Continuar con Sim A2 (curva C-V varactor).")
else:
    print("\n  -> Revisar el modelo.")

# -- Graficas
fig, axes = plt.subplots(3, 1, figsize=(10, 11))
fig.suptitle("Sim A1 — Verificacion Inductor LQW18AN331J (330nH)", fontsize=13)

# Grafica 1: Inductancia efectiva
ax = axes[0]
ax.semilogx(freq, L_eff_nH.real, "b-", linewidth=2, label="L efectiva")
ax.axhline(330,  color="gray",   linestyle="--", alpha=0.7, label="330 nH nominal")
ax.axhline(297,  color="orange", linestyle=":",  alpha=0.8, label="Limite -10%")
ax.axhline(363,  color="orange", linestyle=":",  alpha=0.8, label="Limite +10%")
ax.axvline(10e6, color="green",  linestyle="--", alpha=0.5, label="10 MHz")
if SRF_MHz:
    ax.axvline(SRF_MHz * 1e6, color="red", linestyle="--",
               alpha=0.5, label=f"SRF = {SRF_MHz:.0f} MHz")
ax.set_ylabel("L efectiva (nH)")
ax.set_title("Inductancia efectiva   Im(Z₁₁) / 2πf")
ax.legend(fontsize=8)
ax.grid(True, which="both", alpha=0.3)
ax.set_xlim([1e6, 1e9])
ax.set_ylim([-200, 800])
ax.annotate(f"L = {L_a_10MHz:.0f} nH",
            xy=(10e6, L_a_10MHz),
            xytext=(20e6, L_a_10MHz + 180),
            arrowprops=dict(arrowstyle="->"), fontsize=9)

# Grafica 2: Factor Q del inductor (correcto)
ax = axes[1]
ax.semilogx(freq, Q.real, "r-", linewidth=2, label="Q del inductor")
ax.axhline(40,    color="orange", linestyle="--", alpha=0.8, label="Q = 40 (minimo)")
ax.axhline(60,    color="gray",   linestyle=":",  alpha=0.6, label="Q = 60 (tipico real)")
ax.axvline(100e6, color="green",  linestyle="--", alpha=0.5, label="100 MHz")
ax.set_ylabel("Factor Q")
ax.set_title("Factor de calidad del inductor   Im(Z_ind) / Re(Z_ind)")
ax.legend(fontsize=8)
ax.grid(True, which="both", alpha=0.3)
ax.set_xlim([1e6, 1e9])
ax.set_ylim([0, 350])
ax.annotate(f"Q = {Q_a_100MHz:.0f} (modelo DC)",
            xy=(100e6, Q_a_100MHz),
            xytext=(150e6, Q_a_100MHz + 40),
            arrowprops=dict(arrowstyle="->"), fontsize=9)

# Grafica 3: Modulo de la impedancia del inductor
ax = axes[2]
Z_mag = np.abs(Z_inductor)
ax.loglog(freq, Z_mag, "g-", linewidth=2, label="|Z_inductor|")
ax.axvline(100e6, color="green",  linestyle="--", alpha=0.5, label="100 MHz")
if SRF_MHz:
    ax.axvline(SRF_MHz * 1e6, color="red", linestyle="--",
               alpha=0.5, label=f"SRF = {SRF_MHz:.0f} MHz")
ax.set_xlabel("Frecuencia (Hz)")
ax.set_ylabel("|Z| (ohm)")
ax.set_title("Modulo de la impedancia del inductor")
ax.legend(fontsize=8)
ax.grid(True, which="both", alpha=0.3)
ax.set_xlim([1e6, 1e9])

plt.tight_layout()
ruta = os.path.join(DATA_DIR, "A1_inductor_LQW18.png")
plt.savefig(ruta, dpi=150, bbox_inches="tight")
print(f"\nGrafica guardada: {ruta}")
plt.show()
