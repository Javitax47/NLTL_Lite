"""
============================================================
  ★ SCRIPT DEFINITIVO ★  Experimento A3 — Celda completa
============================================================
  Configuracion v18b/v31 final: V_bias=2V, C0G=0, BB814 dual.

Sim A3 v4: Caracterizacion de la nueva celda optima.
Diseno: V_bias=2V, C0G=0pF (eliminado), BB814 x2, L=330nH.

Cambios respecto a v3 (V_bias=8V, C0G=68pF):
  - El punto de operacion en baja tension maximiza C_var -> mayor Z0
  - Sin C0G: toda la capacidad nodal es C_var(V_bias), maximizando el contraste
  - Resultado: contraste de velocidad ~30-50% vs 7% anterior

Calcula: Z0, f_c, velocidad, contraste vs V_bias y R_term.
"""

import os
import sys
import numpy as np

PROJECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, PROJECT_ROOT)

CJO, VJ, M_exp = 56e-12, 2.0, 1.14
L_H   = 330e-9
d_m   = 4.5e-3
R_DCR = 0.15   # air-core 1D (~0.15 ohm); LQW18 2D ~0.8 ohm

def C_bb814_node(V_rev):
    """Capacidad total por nodo: 2 diodos BB814 en paralelo."""
    return 2.0 * CJO / (1.0 + V_rev / VJ) ** M_exp

def cell_params(V_bias, C0G_F=0.0):
    C_node = C0G_F + C_bb814_node(V_bias)
    Z0     = np.sqrt(L_H / C_node)
    f_c    = 1.0 / (np.pi * np.sqrt(L_H * C_node))
    v      = d_m / np.sqrt(L_H * C_node)
    tau    = np.sqrt(L_H * C_node)
    return C_node, Z0, f_c, v, tau

print("=" * 72)
print("Sim A3 v4 - Celda optima: V_bias=2V, C0G=0pF, BB814x2, L=330nH")
print("=" * 72)

V_BIAS_NEW = 2.0
V_BIAS_OLD = 8.0
C0G_OLD    = 68e-12

C_new, Z0_new, fc_new, v_new, tau_new = cell_params(V_BIAS_NEW, 0.0)
C_old, Z0_old, fc_old, v_old, tau_old = cell_params(V_BIAS_OLD, C0G_OLD)

print(f"\n  {'Parametro':<26}  {'v3 (8V, C0G=68p)':>18}  {'v4 (2V, C0G=0)':>16}  {'Ratio'}")
print("  " + "-" * 70)
print(f"  {'C_node (pF)':<26}  {C_old*1e12:>18.2f}  {C_new*1e12:>16.2f}  {C_new/C_old:.2f}x")
print(f"  {'Z0 (Ohm)':<26}  {Z0_old:>18.2f}  {Z0_new:>16.2f}  {Z0_new/Z0_old:.2f}x")
print(f"  {'f_c (MHz)':<26}  {fc_old/1e6:>18.2f}  {fc_new/1e6:>16.2f}  {fc_new/fc_old:.2f}x")
print(f"  {'v_fase (km/s)':<26}  {v_old/1e3:>18.1f}  {v_new/1e3:>16.1f}  {v_new/v_old:.2f}x")
print(f"  {'tau/celda (ns)':<26}  {tau_old*1e9:>18.3f}  {tau_new*1e9:>16.3f}")
print(f"  {'Delay total N=40 (ns)':<26}  {40*tau_old*1e9:>18.1f}  {40*tau_new*1e9:>16.1f}")

# ── Contraste de velocidad en funcion de R_term y V_sol ──────────────────
print(f"\n  Contraste de velocidad (V_bias=2V, C0G=0, V_sol_source=9V):")
print(f"  Nota: V_at_node = V_sol * Z0/(Z0 + R_term)")
print(f"\n  {'R_term':>8}  {'V_node':>7}  {'V_total':>8}  {'C_sol(pF)':>10}  {'Contraste':>10}  {'R/Z0':>6}")
print("  " + "-" * 60)

V_SOL_SRC = 9.0
for R_t in [50, 80, 100, 150, 200, 300, 500, 1000, 2000, 5000]:
    V_at_node = V_SOL_SRC * Z0_new / (Z0_new + R_t)
    V_total   = V_BIAS_NEW + V_at_node
    C_sol     = C_bb814_node(V_total)
    contrast  = (np.sqrt(C_new / C_sol) - 1) * 100
    ratio_z   = R_t / Z0_new
    flag      = " <-- INESTABLE" if R_t < Z0_new else (" <-- min seguro" if R_t < 1.5 * Z0_new else "")
    print(f"  {R_t:>8}  {V_at_node:>7.3f}  {V_total:>8.3f}  {C_sol*1e12:>10.2f}  "
          f"{contrast:>9.1f}%  {ratio_z:>6.2f}{flag}")

# ── Contraste vs V_sol_source con R_term fijo ────────────────────────────
print(f"\n  Contraste vs V_sol_source (R_term=200 Ohm, V_bias=2V, C0G=0):")
R_T_OPT = 200.0
print(f"\n  {'V_sol_src':>10}  {'V_node':>7}  {'V_total':>8}  {'Contraste':>10}")
print("  " + "-" * 44)
for Vs in [3, 5, 7, 9, 12, 15]:
    V_at = Vs * Z0_new / (Z0_new + R_T_OPT)
    Vt   = V_BIAS_NEW + V_at
    Cs   = C_bb814_node(Vt)
    ct   = (np.sqrt(C_new / Cs) - 1) * 100
    print(f"  {Vs:>10}  {V_at:>7.3f}  {Vt:>8.3f}  {ct:>9.1f}%")

# ── Perdidas estimadas ────────────────────────────────────────────────────
alpha_new = R_DCR / (2 * Z0_new)
gamma_loss_new = -(alpha_new / tau_new) / 1e6
alpha_old = R_DCR / (2 * Z0_old)
gamma_loss_old = -(alpha_old / tau_old) / 1e6

print(f"\n  Perdidas resistivas (modelo lineal):")
print(f"    {'Config':<20}  {'alpha(Np/cell)':>15}  {'Gamma_loss(/us)':>16}")
print(f"    {'v3 (8V, C0G=68p)':<20}  {alpha_old:>15.5f}  {gamma_loss_old:>+16.3f}")
print(f"    {'v4 (2V, C0G=0)':<20}  {alpha_new:>15.5f}  {gamma_loss_new:>+16.3f}")
print(f"    Mejora: {abs(gamma_loss_new - gamma_loss_old):.3f} /us (v4 tiene MAYOR perdida por Z0 mas alto)")

# ── Criterio BHL ─────────────────────────────────────────────────────────
gamma_BHL_v17 = -0.474
print(f"\n  Criterion BHL:")
print(f"    Gamma_BHL v17 (config antigua): {gamma_BHL_v17:+.3f} /us")
print(f"    Gamma_loss v4 estimada:         {gamma_loss_new:+.3f} /us")
print(f"    Gap que debe cubrir el BHL:     {abs(gamma_BHL_v17 + gamma_loss_new):.3f} /us")
print(f"")
print(f"    Con contraste ~30-40% (R_term=200-300 Ohm) la superficie gravitatoria")
print(f"    kappa escala con contraste^2 (factor ~25x en kappa a 35% vs 7%).")
print(f"    Resultado real (viz_B4): el BHL AMPLIFICA (neto +0.33/us) pero queda")
print(f"    SUB-UMBRAL (Gamma_anillo=-0.58/us); el contraste alto no basta para")
print(f"    lasear con inductores air-core reales.")

print("\n" + "=" * 72)
print("CONCLUSION: nueva config (2V, sin C0G, R_term=200-300 Ohm) da")
print("  contraste 30-40% vs 7% anterior. BHL validado en viz_B4 (sub-umbral).")
print("=" * 72)
