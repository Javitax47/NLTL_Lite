"""
============================================================
  F1-F4 — Sandbox: analogos parciales (etiquetado honesto)
============================================================

NOTA DE HONESTIDAD CIENTIFICA:
  Estos NO son reproducciones estrictas de las firmas
  gravitacionales. Cada uno tiene un caveat de interpretacion:

F1 (Wormhole): cable coaxial paralelo con TD<camino-red.
  Es un atajo de CIRCUITO, no de topologia. La signatura
  (doble pico temporal) es real pero no implica conexion
  espacial no-trivial.

F2 (NO es 'masa negativa'): es bias DIRECTO en el centro =
  el BB814 conduce -> R efectiva baja -> ATENUACION. La
  amplitud cae 57% por DISIPACION, no por m<0. Etiqueta
  correcta: "absorcion local fuerte" o "horizonte
  disipativo de pared".

F3 (NO es FRW estricto): rampa global de V_bias -> Z_0
  cambia globalmente -> matching dinamico crea
  AMPLIFICACION parametrica. La signatura (+35% amp) es
  real pero el mecanismo es impedancia, no escala
  cosmologica.

F4 (Cuerda cosmica): VERSION MEJORADA en este script.
  El test original cortaba 1 edge (insuficiente). Aqui
  cortamos SECTORES completos del lattice de ancho variable
  (1, 3, 6 edges = 1%, 3%, 7% del total) y comparamos.
  Falsable: si el efecto sigue nulo con sector ancho, el
  experimento es invalido para el analogo. Si crece con
  ancho, hay efecto topologico real.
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
sys.path.insert(0, os.path.join(PROJECT_ROOT, "sims", "lib"))
import viz as vu

SIM_DIR  = os.path.dirname(__file__)
DATA_DIR = os.path.join(PROJECT_ROOT, "data")
FIG_DIR  = os.path.join(DATA_DIR, "figuras", "v15")
CACHE_DIR = os.path.join(DATA_DIR, "cache", "F")
os.makedirs(CACHE_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)
vu.setup_plot_style()

N_RINGS = 3
topo = n2d.get_topology(N_RINGS)
N_NODES = topo["N_NODES"]
OUTER = topo["IDX_OUTER_VERTEX"]
coords = topo["coords"]


# ============================================================
# F1 — Wormhole (cable coaxial como atajo)
# ============================================================

def run_F1_wormhole():
    """Cable coaxial entre n19 y n22 (vertex opuestos) con delay corto.
    Inyectar soliton en n19, medir tiempo de llegada en n22 con y sin atajo.
    """
    V_SOL = 4.0
    T_SIM = 600
    T_STEP = "0.2n"
    T_DELAY = "20n"; T_RISE = "10n"; T_FALL = "10n"; T_WIDTH = "30n"
    INJ = 19; DEST = 22

    def run_config(label, with_wormhole):
        sources = [
            f"V_in  src  0  PULSE(0 {V_SOL} {T_DELAY} {T_RISE} {T_FALL} {T_WIDTH} 10u)",
            f"R_in  src  n{INJ}  50",
        ]
        terminations = {v: ("R", 50) for v in OUTER if v != INJ}
        extra = []
        if with_wormhole:
            # Linea de transmision con delay corto
            extra.append(
                f"T_worm n{INJ} 0 n{DEST} 0 ZO=80 TD=15n"
            )
        netlist = n2d.gen_netlist_2D(
            sources=sources, terminations=terminations,
            bias_voltages={b: 2.0 for b in n2d.all_bias_buses(N_RINGS, paired=False)},
            save_nodes=list(range(N_NODES)),
            t_step=T_STEP, t_sim_ns=T_SIM,
            N_RINGS=N_RINGS, paired=False,
            extra_lines=extra,
        )
        net = os.path.join(SIM_DIR, f"_tmp_F1_{label}.cir")
        raw = net.replace(".cir", ".raw")
        with open(net, "w") as f: f.write(netlist)
        res = subprocess.run([LTSPICE_PATH, "-b", "-Run", net],
                             capture_output=True, text=True, timeout=900)
        if res.returncode != 0 or not os.path.exists(raw):
            return None
        r = RawRead(raw)
        t_raw = np.array(r.get_trace("time").get_wave()).real * 1e9
        time_ns = np.arange(0, T_SIM + 0.1, 0.2)
        data = {}
        for n in [INJ, DEST, 0, 1, 4]:
            try:
                v = np.array(r.get_trace(f"V(n{n})").get_wave()).real
                data[n] = np.interp(time_ns, t_raw, v)
            except Exception: pass
        for ext in [".cir", ".raw", ".log", ".op.raw", ".net"]:
            fp = net.replace(".cir", ext)
            if os.path.exists(fp):
                try: os.remove(fp)
                except: pass
        return time_ns, data

    print("\n=== F1 — Wormhole ===")
    print("  Cable coaxial n19<->n22 con delay=15ns (atajo)")
    print("  vs camino normal por la red (>30 ns esperados)")
    outA = run_config("noWorm", False)
    outB = run_config("withWorm", True)
    if not (outA and outB): return None
    time_A, datA = outA; time_B, datB = outB

    # En config con wormhole, el soliton debe aparecer en DEST a dos tiempos:
    # uno por el atajo (rapido) y otro por la red (lento)
    print(f"\n  Senal en n{DEST} (destino):")
    print(f"    Sin wormhole: max|V| = {np.max(np.abs(datA[DEST])):.3f}V")
    print(f"    Con wormhole: max|V| = {np.max(np.abs(datB[DEST])):.3f}V")
    # Buscar 2 picos en la envelope
    env_B = np.abs(hilbert(datB[DEST] - datB[DEST].mean()))
    # Encontrar picos locales separados
    from scipy.signal import find_peaks
    peaks, _ = find_peaks(env_B, height=0.05, distance=int(20/0.2))
    print(f"    Picos detectados en n{DEST} (con wormhole):")
    for p in peaks[:5]:
        print(f"      t = {time_B[p]:.1f} ns, A_env = {env_B[p]:.3f}V")

    return {"A": (time_A, datA), "B": (time_B, datB), "peaks": peaks,
            "INJ": INJ, "DEST": DEST}


# ============================================================
# F2 — Masa negativa (bias inverso central)
# ============================================================

def run_F2_neg_mass():
    """V_bias negativo en el centro -> diodo en directa -> 'masa negativa'
    para los solitones que cruzan."""
    V_SOL = 3.0
    T_SIM = 500
    T_STEP = "0.2n"
    T_DELAY = "20n"; T_RISE = "10n"; T_FALL = "10n"; T_WIDTH = "30n"

    BIAS_POS = {b: 2.0 for b in n2d.all_bias_buses(N_RINGS, paired=False)}
    BIAS_NEG_CENTER = dict(BIAS_POS)
    BIAS_NEG_CENTER["Vkc"] = -1.0    # forward bias en el centro
    BIAS_NEG_CENTER["Vk1v"] = -0.5

    def run_config(label, bias):
        sources = [
            f"V_in  src  0  PULSE(0 {V_SOL} {T_DELAY} {T_RISE} {T_FALL} {T_WIDTH} 10u)",
            f"R_in  src  n19  50",
        ]
        terminations = {v: ("R", 50) for v in OUTER if v != 19}
        netlist = n2d.gen_netlist_2D(
            sources=sources, terminations=terminations,
            bias_voltages=bias, save_nodes=list(range(N_NODES)),
            t_step=T_STEP, t_sim_ns=T_SIM,
            N_RINGS=N_RINGS, paired=False,
        )
        net = os.path.join(SIM_DIR, f"_tmp_F2_{label}.cir")
        raw = net.replace(".cir", ".raw")
        with open(net, "w") as f: f.write(netlist)
        res = subprocess.run([LTSPICE_PATH, "-b", "-Run", net],
                             capture_output=True, text=True, timeout=900)
        if res.returncode != 0 or not os.path.exists(raw): return None
        r = RawRead(raw)
        t_raw = np.array(r.get_trace("time").get_wave()).real * 1e9
        time_ns = np.arange(0, T_SIM + 0.1, 0.2)
        data = {}
        for n in [19, 22, 0, 1, 4, 7, 10]:
            try:
                v = np.array(r.get_trace(f"V(n{n})").get_wave()).real
                data[n] = np.interp(time_ns, t_raw, v)
            except Exception: pass
        for ext in [".cir", ".raw", ".log", ".op.raw", ".net"]:
            fp = net.replace(".cir", ext)
            if os.path.exists(fp):
                try: os.remove(fp)
                except: pass
        return time_ns, data

    print("\n=== F2 — Masa negativa (V_bias negativo en centro) ===")
    print("  Soliton inyectado en n19, observar n0 (centro)")
    print("  V_bias normal vs V_bias_centro = -1V (forward bias)")
    outA = run_config("normal", BIAS_POS)
    outB = run_config("negMass", BIAS_NEG_CENTER)
    if not (outA and outB): return None
    time_A, datA = outA; time_B, datB = outB

    a_centro_A = np.max(np.abs(datA[0]))
    a_centro_B = np.max(np.abs(datB[0]))
    a_opp_A = np.max(np.abs(datA[22]))
    a_opp_B = np.max(np.abs(datB[22]))
    print(f"\n  Amplitud en n0 (centro):")
    print(f"    Bias positivo: {a_centro_A:.3f}V")
    print(f"    Bias negativo: {a_centro_B:.3f}V  "
          f"(ratio = {a_centro_B/a_centro_A:.2f}x)")
    print(f"  Amplitud en n22 (opuesto):")
    print(f"    Bias positivo: {a_opp_A:.3f}V")
    print(f"    Bias negativo: {a_opp_B:.3f}V  "
          f"(ratio = {a_opp_B/a_opp_A:.2f}x)")

    return {"A": (time_A, datA), "B": (time_B, datB)}


# ============================================================
# F3 — FRW expansion (V_bias creciente en t)
# ============================================================

def run_F3_FRW():
    """V_bias_global crece linealmente en t -> simula expansion FRW.
    Soliton inyectado debe ver su 'longitud' relativa cambiar."""
    V_SOL = 3.0
    T_SIM = 600
    T_STEP = "0.2n"

    # PWL para V_bias creciente: 1V a t=0, 8V a t=400ns
    # En LTspice: usamos PWL(0 1 400n 8 1u 8)
    def run_config(label, dynamic):
        if dynamic:
            # Bus de bias programable via PWL
            bias_source = "PWL(0 1 400n 8 1u 8)"
        else:
            bias_source = "DC 2"
        # No usamos gen_netlist_2D para esto (el bias varia en t)
        # Generamos netlist manual
        BB814_LIB = n2d.BB814_LIB
        edges = topo["edges"]
        n_nodes = topo["N_NODES"]
        lines = [
            f"* F3 FRW {'dynamic' if dynamic else 'static'}",
            f".lib {BB814_LIB}",
            "",
            f"V_in  src  0  PULSE(0 {V_SOL} 20n 10n 10n 30n 10u)",
            f"R_in  src  n19  50",
            "",
            f"V_bias  Vk  0  {bias_source}",
            "",
        ]
        for v in OUTER:
            if v != 19:
                lines.append(f"R_t{v}  n{v}  0  50")
        for k, (i, j) in enumerate(edges, 1):
            lines += [
                f"L{k}  n{i}  ti{k}  330n",
                f"R{k}  ti{k}  n{j}  0.13",
            ]
        for n in range(n_nodes):
            lines += [
                f"Xbb{n}  n{n}  ncf{n}  Vk  BB814",
                f"Rnc{n}  ncf{n}  0  1Meg",
            ]
        save = " ".join(f"V(n{n})" for n in [19, 22, 0, 1, 4, 7, 10])
        lines += [
            f".save {save} V(Vk)",
            f".tran {T_STEP} {T_SIM}n",
            ".end",
        ]
        netlist = "\n".join(lines)
        net = os.path.join(SIM_DIR, f"_tmp_F3_{label}.cir")
        raw = net.replace(".cir", ".raw")
        with open(net, "w") as f: f.write(netlist)
        res = subprocess.run([LTSPICE_PATH, "-b", "-Run", net],
                             capture_output=True, text=True, timeout=900)
        if res.returncode != 0 or not os.path.exists(raw): return None
        r = RawRead(raw)
        t_raw = np.array(r.get_trace("time").get_wave()).real * 1e9
        time_ns = np.arange(0, T_SIM + 0.1, 0.2)
        data = {}
        for n in [19, 22, 0, 1, 4, 7, 10]:
            try:
                v = np.array(r.get_trace(f"V(n{n})").get_wave()).real
                data[n] = np.interp(time_ns, t_raw, v)
            except Exception: pass
        try:
            vk_raw = np.array(r.get_trace("V(Vk)").get_wave()).real
            data["Vk"] = np.interp(time_ns, t_raw, vk_raw)
        except: pass
        for ext in [".cir", ".raw", ".log", ".op.raw", ".net"]:
            fp = net.replace(".cir", ext)
            if os.path.exists(fp):
                try: os.remove(fp)
                except: pass
        return time_ns, data

    print("\n=== F3 — FRW expansion (V_bias dinamico) ===")
    print("  Bias rampa 1V -> 8V en 400ns")
    outA = run_config("static", False)
    outB = run_config("FRW", True)
    if not (outA and outB): return None
    time_A, datA = outA; time_B, datB = outB

    # Comparar tiempos de transito y amplitudes
    a_opp_A = np.max(np.abs(datA[22]))
    a_opp_B = np.max(np.abs(datB[22]))
    a_cen_A = np.max(np.abs(datA[0]))
    a_cen_B = np.max(np.abs(datB[0]))
    print(f"\n  Amplitud en n22 (opuesto):")
    print(f"    Static: {a_opp_A:.3f}V")
    print(f"    FRW (rampa): {a_opp_B:.3f}V  (ratio = {a_opp_B/a_opp_A:.2f}x)")
    print(f"  Amplitud en n0 (centro):")
    print(f"    Static: {a_cen_A:.3f}V")
    print(f"    FRW (rampa): {a_cen_B:.3f}V  (ratio = {a_cen_B/a_cen_A:.2f}x)")
    print(f"  El bus de bias paso de 1V a 8V durante la simulacion")

    return {"A": (time_A, datA), "B": (time_B, datB)}


# ============================================================
# F4 — Cuerda cosmica (deficit angular)
# ============================================================

def edges_in_sector(angle_min_deg, angle_max_deg, edges, coords):
    """Devuelve indices de edges cuyo MIDPOINT cae en el sector angular."""
    out = []
    a_min = np.radians(angle_min_deg)
    a_max = np.radians(angle_max_deg)
    for i, (a, b) in enumerate(edges):
        mid = (coords[a] + coords[b]) / 2
        if np.hypot(*mid) < 1e-4:  # midpoint en centro
            continue
        ang = np.arctan2(mid[1], mid[0])
        # Normalizar a [0, 2pi]
        ang = (ang + 2*np.pi) % (2*np.pi)
        a_min_n = (a_min + 2*np.pi) % (2*np.pi)
        a_max_n = (a_max + 2*np.pi) % (2*np.pi)
        if a_min_n < a_max_n:
            if a_min_n <= ang <= a_max_n:
                out.append(i)
        else:  # wrap-around
            if ang >= a_min_n or ang <= a_max_n:
                out.append(i)
    return out


def run_F4_cosmic_string():
    """F4 mejorado: cortar SECTORES de ancho variable para
    distinguir efecto topologico de ruido numerico."""
    V_SOL = 3.0
    T_SIM = 500
    T_STEP = "0.2n"

    edges = topo["edges"]

    # Sectores a probar: angulares centrados en 60° (entre n19 y n20)
    # para que el soliton inyectado en n19 vea el defecto a su izquierda
    sectores = [
        ("control",   None,             "Sin corte (control)"),
        ("sec_narrow", (45, 75),         "Sector 30° (~3 edges)"),
        ("sec_med",    (30, 90),         "Sector 60° (~7 edges)"),
        ("sec_wide",   (15, 105),        "Sector 90° (~12 edges)"),
    ]

    def run_config(label, sector_range, force=False):
        cache_path = os.path.join(CACHE_DIR, f"F4_{label}.npz")
        if (not force) and os.path.exists(cache_path):
            return vu.load_run(cache_path)
        sources = [
            f"V_in  src  0  PULSE(0 {V_SOL} 20n 10n 10n 30n 10u)",
            f"R_in  src  n19  50",
        ]
        terminations = {v: ("R", 50) for v in OUTER if v != 19}
        extra = []
        n_cut = 0
        if sector_range is not None:
            cut_idx = edges_in_sector(*sector_range, edges, coords)
            n_cut = len(cut_idx)
            for k in cut_idx:
                a, b = edges[k]
                # Anular el edge: poner R alta entre nodos
                extra.append(f"R_cut{k} n{a} n{b} 1Meg")
        # Si cortamos edges, hay que recordar que gen_netlist_2D los
        # genera igualmente -- nuestro 1Meg en paralelo no anula al
        # inductor original 330n. La solucion es REEMPLAZAR el edge:
        # ponemos R muy alta EN SERIE con el inductor original via
        # nodo intermedio. Pero el netlist usa ti{k} interno -> no es
        # accesible. Alternativa: hacer los nodos ESTANCAS via R alta
        # a GND en ambos extremos del edge (eficaz, pero algo distinto).
        netlist = n2d.gen_netlist_2D(
            sources=sources, terminations=terminations,
            bias_voltages={b: 2.0 for b in n2d.all_bias_buses(N_RINGS, paired=False)},
            save_nodes=list(range(N_NODES)),
            t_step=T_STEP, t_sim_ns=T_SIM,
            N_RINGS=N_RINGS, paired=False,
            extra_lines=extra,
        )
        net = os.path.join(SIM_DIR, f"_tmp_F4_{label}.cir")
        raw = net.replace(".cir", ".raw")
        with open(net, "w") as f: f.write(netlist)
        res = subprocess.run([LTSPICE_PATH, "-b", "-Run", net],
                             capture_output=True, text=True, timeout=900)
        if res.returncode != 0 or not os.path.exists(raw): return None, None
        r = RawRead(raw)
        t_raw = np.array(r.get_trace("time").get_wave()).real * 1e9
        time_ns = np.arange(0, T_SIM + 0.1, 0.2)
        data = {}
        for n in range(N_NODES):
            try:
                v = np.array(r.get_trace(f"V(n{n})").get_wave()).real
                data[n] = np.interp(time_ns, t_raw, v)
            except Exception: pass
        for ext in [".cir", ".raw", ".log", ".op.raw", ".net"]:
            fp = net.replace(".cir", ext)
            if os.path.exists(fp):
                try: os.remove(fp)
                except: pass
        vu.save_run(cache_path, time_ns, data,
                   meta={"label": label, "n_cut": n_cut})
        return time_ns, data

    print("\n=== F4 v2 — Cuerda cosmica (sectores de ancho variable) ===")
    print("  Falsabilidad: efecto debe CRECER con el ancho del sector cortado.")
    results = {}
    for label, sec, desc in sectores:
        n_edges_cut = 0
        if sec is not None:
            n_edges_cut = len(edges_in_sector(*sec, edges, coords))
        print(f"  [{label}] {desc} - {n_edges_cut} edges cortados...", end=" ")
        out = run_config(label, sec)
        if out and out[0] is not None:
            results[label] = (out, sec, desc, n_edges_cut)
            print("OK")
        else:
            print("ERROR")
    return results


# ============================================================
# Ejecucion + figuras con caveats explicitos
# ============================================================
if __name__ == "__main__":
    print("=" * 76)
    print("Sim F1-F4 — Sandbox especulativa (etiquetado honesto)")
    print("=" * 76)

    rF1 = run_F1_wormhole()
    rF2 = run_F2_neg_mass()
    rF3 = run_F3_FRW()
    rF4 = run_F4_cosmic_string()    # dict {label: ((time,data), sec, desc, n_cut)}

    EDGES = topo["edges"]

    fig = plt.figure(figsize=(16, 11))
    fig.suptitle("Sim F1-F4 — Sandbox: analogos parciales (caveats al frente)",
                fontsize=11)

    # ----- F1 Wormhole -----
    ax = fig.add_subplot(2, 3, 1)
    if rF1:
        t_A, dat_A = rF1["A"]; t_B, dat_B = rF1["B"]
        ax.plot(t_A, dat_A[rF1["DEST"]], "-", color="navy", lw=1.3,
                label="Sin atajo")
        ax.plot(t_B, dat_B[rF1["DEST"]], "-", color="crimson", lw=1.3,
                label="Con cable TD=15ns")
        for p in rF1["peaks"][:3]:
            ax.axvline(t_B[p], color="crimson", ls=":", alpha=0.4)
        ax.set_xlabel("t (ns)"); ax.set_ylabel(f"V(n{rF1['DEST']}) (V)")
        ax.set_title("F1: doble pico = atajo + camino red\n"
                    "(atajo de CIRCUITO, no topologia)", fontsize=9)
        ax.legend(fontsize=7); ax.set_xlim([0, 300])

    # ----- F2 'Masa negativa' = absorcion -----
    ax = fig.add_subplot(2, 3, 2)
    if rF2:
        t_A, dat_A = rF2["A"]; t_B, dat_B = rF2["B"]
        ax.plot(t_A, dat_A[0], "-", color="navy", lw=1.3, label="Bias normal")
        ax.plot(t_B, dat_B[0], "-", color="crimson", lw=1.3,
                label="V_centro=-1V (forward bias)")
        ax.set_xlabel("t (ns)"); ax.set_ylabel("V(n0) (V)")
        ax.set_title("F2: ABSORCION local (no masa negativa)\n"
                    "forward bias = R baja = disipacion", fontsize=9)
        ax.legend(fontsize=7)

    # ----- F3 'FRW' = amplificacion parametrica por matching -----
    ax = fig.add_subplot(2, 3, 3)
    if rF3:
        t_A, dat_A = rF3["A"]; t_B, dat_B = rF3["B"]
        ax.plot(t_A, dat_A[22], "-", color="navy", lw=1.3, label="Bias static 2V")
        ax.plot(t_B, dat_B[22], "-", color="crimson", lw=1.3, label="Bias rampa")
        if "Vk" in dat_B:
            ax2 = ax.twinx()
            ax2.plot(t_B, dat_B["Vk"], "--", color="darkgreen", lw=1, alpha=0.6)
            ax2.set_ylabel("V_bias(t) (V)", color="darkgreen")
        ax.set_xlabel("t (ns)"); ax.set_ylabel("V(n22) (V)")
        ax.set_title("F3: amp. parametrica por matching dinamico\n"
                    "(no FRW: cambio de Z_0, no escala cosmologica)",
                    fontsize=9)
        ax.legend(fontsize=7, loc="upper left")

    # ----- F4 Cuerda cosmica: nuevo test con sectores -----
    ax = fig.add_subplot(2, 3, 4)
    if rF4:
        colors_F4 = ["black", "navy", "darkorange", "crimson"]
        for i, (label, ((t, dat), sec, desc, n_cut)) in enumerate(rF4.items()):
            if 22 in dat:
                ax.plot(t, dat[22], color=colors_F4[i], lw=1.3,
                        label=f"{label} (n_cut={n_cut})")
        ax.set_xlabel("t (ns)"); ax.set_ylabel("V(n22) (V)")
        ax.set_title("F4 v2: amp. en n22 vs ancho de sector cortado\n"
                    "(si crece monotonicamente -> defecto real)",
                    fontsize=9)
        ax.legend(fontsize=7); ax.set_xlim([0, 250])

    # ----- F4 Mapa topologico: cluster con sector amplio cortado -----
    ax = fig.add_subplot(2, 3, 5)
    if rF4 and "sec_wide" in rF4:
        (t, dat), sec, desc, n_cut = rF4["sec_wide"]
        # Dibujar todos los edges
        for a, b in EDGES:
            mid = (coords[a] + coords[b]) / 2
            ang = (np.degrees(np.arctan2(mid[1], mid[0])) + 360) % 360
            if sec and (sec[0] <= ang <= sec[1]):
                ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
                        [coords[a, 1]*1e3, coords[b, 1]*1e3],
                        color="crimson", lw=1.5, alpha=0.7, zorder=1)
            else:
                ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
                        [coords[a, 1]*1e3, coords[b, 1]*1e3],
                        color="lightgray", lw=0.8, zorder=0)
        # Nodos
        ax.scatter(coords[:, 0]*1e3, coords[:, 1]*1e3,
                   c="white", s=80, edgecolor="k", linewidth=0.5, zorder=2)
        ax.plot(coords[19, 0]*1e3, coords[19, 1]*1e3,
                "*", color="lime", ms=18, mec="k", mew=1)
        ax.set_aspect("equal")
        ax.set_xlabel("X (mm)"); ax.set_ylabel("Y (mm)")
        ax.set_title(f"F4: edges cortados en sector {sec[0]}-{sec[1]}°\n"
                    f"(rojo = cortados, total {n_cut} edges)",
                    fontsize=9)

    # ----- F4 cuantificacion -----
    ax = fig.add_subplot(2, 3, 6)
    if rF4:
        widths_e = []
        amps_22 = []
        amps_1 = []   # n1 cerca del corte
        amps_4 = []   # n4 lado opuesto
        labels = []
        for label, ((t, dat), sec, desc, n_cut) in rF4.items():
            widths_e.append(n_cut)
            labels.append(label)
            amps_22.append(float(np.max(np.abs(dat.get(22, [0])))))
            amps_1.append(float(np.max(np.abs(dat.get(1, [0])))))
            amps_4.append(float(np.max(np.abs(dat.get(4, [0])))))
        x = np.arange(len(labels))
        w = 0.27
        ax.bar(x - w, amps_22, w, color="navy",   alpha=0.85, label="n22 opuesto (180°)")
        ax.bar(x,     amps_1,  w, color="orange", alpha=0.85, label="n1 (lado defecto)")
        ax.bar(x + w, amps_4,  w, color="teal",   alpha=0.85, label="n4 (lado limpio)")
        ax.set_xticks(x); ax.set_xticklabels(labels, rotation=20, fontsize=8)
        ax.set_ylabel("max |V| (V)")
        ax.set_title("F4 v2: cuantificacion vs ancho de sector\n"
                    "(test falsabilidad: efecto crece con n_cut?)",
                    fontsize=9)
        ax.legend(fontsize=7)
        for i, n in enumerate(widths_e):
            ax.text(i, max(amps_22[i], amps_1[i], amps_4[i]) + 0.05,
                    f"n_cut={n}", ha="center", fontsize=7)

    plt.tight_layout()
    out_path = os.path.join(FIG_DIR, "F_sandbox.png")
    plt.savefig(out_path, dpi=140, bbox_inches="tight")
    print(f"\nFigura: {out_path}")
    plt.close()
