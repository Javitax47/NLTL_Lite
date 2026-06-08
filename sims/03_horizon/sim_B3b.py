"""
============================================================
  ★ SCRIPT DEFINITIVO ★  Análisis B3 — Cross-correlación BH/WH
============================================================
  Análisis adicional del experimento B3 (post-procesado).

B3 analisis rapido: mide el retardo de fase BH vs WH vs libre
usando cross-correlacion (correcto para señales CW).
Lee los .raw ya generados por sim_B3_whitehole.py si existen,
o vuelve a simular si no.
"""
import os, sys, subprocess
import numpy as np
from scipy.signal import correlate
from spicelib import RawRead
import matplotlib.pyplot as plt

PROJECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, PROJECT_ROOT)
from config import LTSPICE_PATH

SIM_DIR  = os.path.join(PROJECT_ROOT, "sims", "03_horizon")
DATA_DIR = os.path.join(PROJECT_ROOT, "data")
models_path = os.path.join(PROJECT_ROOT, "models", "BB814.lib").replace("\\","/")

N, C0G, V_BIAS, V_SOL, V_SONDA, F_SONDA = 30, "47p", 6.0, 5.0, 0.1, 20e6
d_m, L_H = 4.5e-3, 330e-9
T_RISE_SOL = "30n"; T_FALL_SOL = "30n"; T_WIDTH_SOL = "100n"
T_SIM = "1500n"; T_STEP = "0.5n"
NODOS = [0, 5, 10, 15, 20, 25, 30]

def gen_netlist(modo, t_sol_ns, t_sonda_ns):
    lines = [f"* B3b analisis: {modo}",
             f".lib {models_path}",
             f"V_bias Vk 0 DC {V_BIAS}", ""]
    if modo != "ref":
        lines += [
            f"V_sol  src_s 0 PULSE(0 {V_SOL} {t_sol_ns}n "
            f"{T_RISE_SOL} {T_FALL_SOL} {T_WIDTH_SOL} 10u)",
            f"V_sonda src_p src_s SIN(0 {V_SONDA} {F_SONDA:.0f} {t_sonda_ns}n)",
            "R_in src_p n0 50",
        ]
    else:
        lines += [
            f"V_sonda src_p 0 SIN(0 {V_SONDA} {F_SONDA:.0f} {t_sonda_ns}n)",
            "R_in src_p n0 50",
        ]
    lines.append(f"R_term n{N} 0 50")
    for i in range(1, N+1):
        p, c = f"n{i-1}", f"n{i}"
        lines += [f"L{i} {p} ti{i} 330n", f"R{i} ti{i} {c} 0.8",
                  f"Cp{i} {p} {c} 0.28p", f"Ccog{i} {c} 0 {C0G}",
                  f"Xbb{i} {c} nc{i} Vk BB814", f"Rnc{i} nc{i} 0 1Meg"]
    save_str = " ".join([f"V(n{n})" for n in NODOS])
    lines += [f".save {save_str}", f".tran {T_STEP} {T_SIM}", ".end"]
    return "\n".join(lines)

def run(label, netlist):
    net = os.path.join(SIM_DIR, f"_tmp_{label}.cir")
    raw = os.path.join(SIM_DIR, f"_tmp_{label}.raw")
    with open(net, "w", encoding="utf-8") as f: f.write(netlist)
    subprocess.run([LTSPICE_PATH, "-b", "-Run", net],
                   capture_output=True, text=True, timeout=600)
    if not os.path.exists(raw): return None, None
    r   = RawRead(raw)
    t_raw = np.array(r.get_trace("time").get_wave()).real * 1e9
    t_max = float(T_SIM.replace("n", ""))
    t_step = float(T_STEP.replace("n", ""))
    t = np.arange(0, t_max + t_step/2, t_step)
    
    d = {}
    for n in NODOS:
        try:
            v_raw = np.array(r.get_trace(f"V(n{n})").get_wave()).real
            d[n] = np.interp(t, t_raw, v_raw)
        except Exception:
            pass
    for ext in [".cir",".raw",".log",".op.raw"]:
        fp = net.replace(".cir", ext)
        if os.path.exists(fp):
            try: os.remove(fp)
            except: pass
    return t, d

def crosscorr_lag(t_ns, v_ref, v_test, t_ini, t_fin):
    """Retardo en ns usando cross-correlacion."""
    mask = (t_ns >= t_ini) & (t_ns <= t_fin)
    vr   = v_ref[mask] - np.mean(v_ref[mask])
    vt   = v_test[mask] - np.mean(v_test[mask])
    dt   = float(t_ns[1] - t_ns[0])
    corr = correlate(vr, vt, mode='full')
    lags = (np.arange(len(corr)) - (len(vr) - 1)) * dt
    return float(lags[np.argmax(corr)])

print("="*55)
print("B3 Analisis - Cross-correlacion BH vs WH vs libre")
print("="*55)

print("Simulando...")
tA, dA   = run("B3a2_A",   gen_netlist("sol",  50, 60))   # solo soliton
tR, dR   = run("B3a2_REF", gen_netlist("ref",  50, 60))   # solo sonda ref
tBH, dBH = run("B3a2_BH",  gen_netlist("BH",   50, 60))   # sonda dentro (BH)
tWH, dWH = run("B3a2_WH",  gen_netlist("WH",   50, 40))   # sonda delante (WH)
print("OK")

# Sondas puras (restar soliton)
def sp(d_total, d_sol):
    if not d_total or not d_sol: return {}
    return {n: d_total[n] - d_sol[n]
            for n in NODOS if n in d_total and n in d_sol}

sp_BH = sp(dBH, dA)
sp_WH = sp(dWH, dA)

print()
print(f"  {'Nodo':>5}  {'Lag BH (ns)':>13}  {'Lag WH (ns)':>13}  "
      f"{'Asimetria (ns)':>16}")
print("  " + "-"*55)

lags_BH, lags_WH = {}, {}
if dR and sp_BH and sp_WH and tR is not None:
    for n in NODOS:
        if n in dR and n in sp_BH and n in sp_WH:
            lb = crosscorr_lag(tR, dR[n], sp_BH[n], 150, 1400)
            lw = crosscorr_lag(tR, dR[n], sp_WH[n], 150, 1400)
            lags_BH[n] = lb
            lags_WH[n] = lw
            print(f"  {n:>5}  {lb:>+13.1f}  {lw:>+13.1f}  {lb-lw:>+16.1f}")

# Promedio en nodos lejanos (10-30) donde la señal es estable
if lags_BH and lags_WH:
    nodos_est = [n for n in [10,15,20,25,30] if n in lags_BH]
    lag_BH_mean = np.mean([lags_BH[n] for n in nodos_est])
    lag_WH_mean = np.mean([lags_WH[n] for n in nodos_est])
    asim = lag_BH_mean - lag_WH_mean

    print()
    print(f"  Lag medio BH (nodos 10-30):  {lag_BH_mean:+.1f} ns")
    print(f"  Lag medio WH (nodos 10-30):  {lag_WH_mean:+.1f} ns")
    print(f"  Asimetria BH-WH:             {asim:+.1f} ns")
    print()
    if abs(lag_BH_mean) > 5 and lag_BH_mean > lag_WH_mean:
        print("  -> ASIMETRIA TEMPORAL CONFIRMADA OK")
        print(f"    BH retarda {lag_BH_mean:.0f} ns, WH retarda {lag_WH_mean:.0f} ns")
    else:
        print("  -> Sin asimetria detectable con estas condiciones")
        print("    (La asimetria es más clara con sondas pulsadas que CW)")

# Grafica: sonda en n20 y n30, BH vs WH vs libre
if tR is not None and dR and sp_BH and sp_WH:
    fig, axes = plt.subplots(1, 2, figsize=(14, 5))
    fig.suptitle("B3 - Retardo de fase BH vs WH (cross-correlacion)", fontsize=12)
    for ax, n in zip(axes, [20, 30]):
        if n in dR and n in sp_BH and n in sp_WH:
            ax.plot(tR, dR[n],    "g-",  lw=1.5, label=f"Libre (ref)")
            ax.plot(tR, sp_BH[n], "b-",  lw=1.5, label=f"BH (lag={lags_BH.get(n,0):+.1f}ns)")
            ax.plot(tR, sp_WH[n], "r--", lw=1.5, label=f"WH (lag={lags_WH.get(n,0):+.1f}ns)")
        ax.set_title(f"Nodo {n}")
        ax.set_xlabel("Tiempo (ns)")
        ax.set_ylabel("Tension (V)")
        ax.legend(fontsize=9)
        ax.grid(True, alpha=0.3)
        ax.set_xlim([150, 600])
        ax.set_ylim([-V_SONDA*2, V_SONDA*2])
    plt.tight_layout()
    ruta = os.path.join(DATA_DIR, "B3b_asimetria_crosscorr.png")
    plt.savefig(ruta, dpi=150)
    print(f"\nGrafica: {ruta}")
    plt.show()
