"""
============================================================
  M1 — BACKREACCION ANALOGA (solitón pump + sonda débil)
============================================================

Pregunta abierta de GR (Tier 1):
    En relatividad general la métrica no es fondo fijo: la energía-
    momento curva el espaciotiempo y el espaciotiempo dicta a la
    materia cómo moverse. Casi todos los análogos (BEC, fluidos,
    fibra óptica) operan en aproximación de campo de prueba: las
    ondas no reaccionan sobre la métrica. NLTL es estructuralmente
    distinto: el varactor ve V_total = V_bias + V_onda, así que una
    onda fuerte literalmente modifica la métrica local.

Diseño:
    1D 30 celdas con horizonte estático preparado por step de bias:
        V_bias(n<15) = 6V (zona supersónica: v_modo > v_pump)
        V_bias(n>=15) = 1V (zona subsónica: v_modo < v_pump)
    Esto crea un horizonte cinemático en n≈15.

    PUMP: solitón fuerte de amplitud variable V_p in {0, 2, 5, 10} V
          que se propaga por toda la línea (de n0 a n30) y atraviesa
          el horizonte.

    SONDA: CW débil 20 MHz, amplitud 0.05 V (régimen lineal estricto),
          desfasada en frecuencia respecto al pump para separabilidad
          espectral.

Observable:
    "Posición efectiva del horizonte" = nodo n* donde la sonda sufre
    el máximo gradiente de fase espacial (k_local cambia de signo o
    se acumula reflexión). Sin pump n* ≈ 15 (límite del step).
    Con pump fuerte, el horizonte se DESPLAZA porque el pump añade
    V_eff localmente y modifica C(V).

Test de backreacción:
    Δn*(V_p) = n*(con pump V_p) − n*(sin pump). Si Δn* ≠ 0 y crece
    monótonamente con V_p², es backreacción genuina.

Reporte honesto:
    Es la firma cinemática de backreacción: el pump deforma el medio
    por el que se propaga la sonda. NO es backreacción cuántica
    (radiación de Hawking + acción gravitacional inversa); es la
    versión clásica con el horizonte respondiendo al campo que pasa
    por él.

Publicable: PRD / Class. Quant. Grav. como primera caracterización
de backreacción en análogo NLTL.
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
CACHE_DIR = os.path.join(DATA_DIR, "cache", "M1")
os.makedirs(CACHE_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)

BB814_LIB = os.path.join(PROJECT_ROOT, "models", "BB814.lib").replace("\\", "/")

N_CELLS = 30
N_STEP  = 15  # nodo donde el bias hace el salto
V_HI    = 6.0
V_LO    = 1.0

V_PROBE     = 0.05
F_PROBE_MHZ = 20.0

T_SIM   = 1200
T_STEP  = "0.5n"

# Barrido de amplitud del pump (regimen lineal a moderadamente no-lineal)
# El barrido original [0, 2, 5, 10] saturaba la celda (BB814 con M=1.14
# rectifica fuerte por encima de 2V) y el detector de banda 20MHz no
# extraia la sonda. El nuevo barrido se queda en regimen donde la sonda
# es detectable y la backreaction se manifiesta como cambio gradual.
V_PUMPS = [0.0, 0.3, 0.7, 1.2, 2.0]

NODOS_SAVE = list(range(0, N_CELLS + 1))


def gen_netlist(V_pump, label):
    lines = [
        f"* M1 backreaccion: pump V={V_pump}V + sonda {V_PROBE}V @ "
        f"{F_PROBE_MHZ}MHz, label={label}",
        f".lib {BB814_LIB}",
        "",
    ]
    # Inyeccion: sumador de pump + sonda en n0
    if V_pump > 0:
        lines += [
            f"V_pump   src_p 0     PULSE(0 {V_pump} 30n 20n 20n 80n 10u)",
            f"V_probe  src   src_p SIN(0 {V_PROBE} {F_PROBE_MHZ}Meg 10n)",
            "R_in  src  n0  50",
        ]
    else:
        lines += [
            f"V_probe  src 0  SIN(0 {V_PROBE} {F_PROBE_MHZ}Meg 10n)",
            "R_in  src  n0  50",
        ]
    # Bias step
    lines += [
        f"V_hi  Vhi  0  DC {V_HI}",
        f"V_lo  Vlo  0  DC {V_LO}",
        "",
    ]
    for i in range(1, N_CELLS + 1):
        bus = "Vhi" if i <= N_STEP else "Vlo"
        lines += [
            f"L{i}  n{i-1}  ti{i}  330n",
            f"R{i}  ti{i}  n{i}  0.13",
            f"Xbb{i}  n{i}  nc{i}  {bus}  BB814",
            f"Rnc{i}  nc{i}  0  1Meg",
        ]
    lines += [
        "",
        f"R_term  n{N_CELLS}  0  50",
        "",
        ".save " + " ".join(f"V(n{n})" for n in NODOS_SAVE),
        f".tran {T_STEP} {T_SIM}n",
        ".end",
    ]
    return "\n".join(lines)


def run(label, V_pump, force=False):
    cache = os.path.join(CACHE_DIR, f"{label}.npz")
    if (not force) and os.path.exists(cache):
        d = np.load(cache, allow_pickle=True)
        return d["time_ns"], d["data"].item()
    netlist = gen_netlist(V_pump, label)
    net = os.path.join(SIM_DIR, f"_tmp_M1_{label}.cir")
    raw = net.replace(".cir", ".raw")
    with open(net, "w", encoding="utf-8") as f:
        f.write(netlist)
    res = subprocess.run([LTSPICE_PATH, "-b", "-Run", net],
                         capture_output=True, text=True, timeout=900)
    if res.returncode != 0 or not os.path.exists(raw):
        print(f"  [ERROR] LTspice fallo: {res.stderr[:200]}")
        return None, None
    r = RawRead(raw)
    t_raw = np.array(r.get_trace("time").get_wave()).real * 1e9
    dt = float(T_STEP.replace("n", ""))
    time_ns = np.arange(0, T_SIM + dt / 2, dt)
    data = {}
    for n in NODOS_SAVE:
        try:
            v = np.array(r.get_trace(f"V(n{n})").get_wave()).real
            data[n] = np.interp(time_ns, t_raw, v)
        except Exception:
            pass
    np.savez_compressed(cache, time_ns=time_ns, data=data)
    for ext in [".cir", ".raw", ".log", ".op.raw", ".net"]:
        fp = net.replace(".cir", ext)
        if os.path.exists(fp):
            try: os.remove(fp)
            except: pass
    return time_ns, data


def extract_probe_envelope(time_ns, data, t_window=(100, 1000)):
    """Filtra la sonda 20 MHz de cada nodo usando FFT band-pass."""
    f_probe_hz = F_PROBE_MHZ * 1e6
    df = 4e6  # ancho de banda alrededor de f_probe
    mask = (time_ns >= t_window[0]) & (time_ns <= t_window[1])
    t_win = time_ns[mask]
    dt = (t_win[1] - t_win[0]) * 1e-9
    nfft = len(t_win)
    freqs = np.fft.rfftfreq(nfft, dt)
    envelopes = {}
    for n, v in data.items():
        v_win = v[mask]
        V = np.fft.rfft(v_win)
        bp = ((freqs >= f_probe_hz - df) & (freqs <= f_probe_hz + df))
        V_bp = V * bp
        v_bp = np.fft.irfft(V_bp, n=nfft)
        # envelope = |hilbert| aproximado por |signal| con LPF
        env = np.abs(v_bp)
        # Smooth envelope
        win = max(int(50 / (dt * 1e9)), 5)
        if win < len(env):
            kernel = np.ones(win) / win
            env = np.convolve(env, kernel, mode="same")
        envelopes[n] = (t_win, env)
    return envelopes


def horizon_position(envelopes):
    """Estima la posición del horizonte como el nodo con máximo |dEnv/dn|
    promediado en la ventana activa (después del paso del pump).
    FIX 2026-05-22: para que sea robusto cuando V_pump fuerte hace que
    envelopes_0 << envelopes_N (gradiente uniformemente alto), buscamos
    el primer nodo donde envelope cae por debajo de 0.5 * envelope_max.
    Esto da el "borde" del horizonte cinematico.
    """
    nodes = sorted(envelopes.keys())
    avg_env = []
    for n in nodes:
        _, env = envelopes[n]
        avg_env.append(np.mean(env[len(env)//2:]))
    avg_env = np.array(avg_env)
    if len(avg_env) < 3:
        return None
    # Detector robusto: primer nodo donde env < 0.5 * env_max
    e_max = np.max(avg_env)
    if e_max < 1e-6:
        return None, avg_env, np.zeros(len(avg_env)-1)
    thresh = 0.5 * e_max
    below = avg_env < thresh
    if not below.any():
        n_star = nodes[-1]
    else:
        idx = int(np.argmax(below))
        n_star = nodes[idx] if idx > 0 else nodes[0]
    grad = np.abs(np.diff(avg_env))
    return n_star, avg_env, grad


def probe_transmission_and_phase(envelopes, n_in=2, n_out=25, time_axis=None):
    """Coef de transmision = env(n_out)/env(n_in) en la ventana estable.
    Tambien retorna la fase relativa (delay -> phase shift)."""
    if n_in not in envelopes or n_out not in envelopes:
        return None, None
    _, env_in = envelopes[n_in]
    _, env_out = envelopes[n_out]
    n_half = len(env_in) // 2
    A_in = np.mean(env_in[n_half:])
    A_out = np.mean(env_out[n_half:])
    if A_in < 1e-9:
        return 0.0, 0.0
    T = A_out / A_in
    # Phase: time delay del peak -> phase shift en banda 20MHz
    return T, 0.0  # phase placeholder (en este script no estimamos fase)


# ============================================================
print("=" * 70)
print("M1 — Backreaccion analoga: pump soliton + sonda debil")
print(f"   N={N_CELLS} celdas, step bias en n{N_STEP} ({V_HI}V→{V_LO}V)")
print(f"   Sonda CW {F_PROBE_MHZ}MHz, amp {V_PROBE}V")
print("=" * 70)

results = {}
for V_p in V_PUMPS:
    label = f"pump_{V_p:.1f}V".replace(".", "p")
    print(f"\nRun V_pump = {V_p}V...", end=" ", flush=True)
    out = run(label, V_p)
    if out[0] is not None:
        print("OK")
        envs = extract_probe_envelope(out[0], out[1])
        h_out = horizon_position(envs)
        if h_out is None or len(h_out) != 3:
            print(f"  Horizonte no detectable (envelope ruidoso)")
            continue
        n_star, avg_env, grad = h_out
        T_probe, _ = probe_transmission_and_phase(envs, n_in=2, n_out=25)
        results[V_p] = {
            "time_ns": out[0], "data": out[1],
            "envelopes": envs, "n_star": n_star,
            "avg_env": avg_env, "grad": grad,
            "T_probe": T_probe,
        }
        print(f"  Horizonte efectivo en n* = {n_star}, "
              f"T_probe(n2->n25) = {T_probe:.4f}")
    else:
        print("ERROR")

# Resumen de transmission coefficient (metrica robusta complementaria)
print()
print("=== Coef de transmision de la sonda (n2 -> n25) ===")
print("V_pump (V)  |  T_probe  |  Δ vs control")
T_ctrl = results.get(0.0, {}).get("T_probe", None)
for V_p in sorted(results.keys()):
    T_p = results[V_p]["T_probe"]
    if T_ctrl and T_ctrl > 0:
        delta_pct = (T_p - T_ctrl) / T_ctrl * 100
        print(f"   {V_p:5.2f}    |  {T_p:.4f}  |  {delta_pct:+6.1f}%")
    else:
        print(f"   {V_p:5.2f}    |  {T_p:.4f}  |  n/a")

if not results:
    sys.exit(1)

# ============================================================
# Figura: 4 paneles
# ============================================================
fig = plt.figure(figsize=(15, 10))
fig.suptitle("M1 — Backreaccion analoga: el pump deforma el horizonte de la sonda\n"
             f"Step bias {V_HI}V→{V_LO}V en n{N_STEP}. Sonda 20MHz amp {V_PROBE}V. "
             f"Pumps: {V_PUMPS}V",
             fontsize=10)

# (1) Envelope espacial de la sonda para cada V_pump
ax = fig.add_subplot(2, 2, 1)
colors = plt.cm.viridis(np.linspace(0.1, 0.85, len(V_PUMPS)))
for color, V_p in zip(colors, V_PUMPS):
    if V_p not in results:
        continue
    r = results[V_p]
    nodes = sorted(r["envelopes"].keys())
    ax.plot(nodes, r["avg_env"], "-o", color=color, lw=1.5, ms=4,
            label=f"V_p = {V_p}V (n*={r['n_star']})")
ax.axvline(N_STEP, color="red", ls="--", alpha=0.5, label=f"step bias (n{N_STEP})")
ax.set_xlabel("nodo n"); ax.set_ylabel("envelope sonda (V)")
ax.set_title("Envelope de la sonda vs posición — el pump desplaza la caída")
ax.legend(fontsize=8); ax.grid(alpha=0.3)

# (2) Δn* vs V_pump^2 (backreacción cuadrática esperada)
ax = fig.add_subplot(2, 2, 2)
V_arr = np.array([V_p for V_p in V_PUMPS if V_p in results])
n_star_arr = np.array([results[V_p]["n_star"] for V_p in V_arr])
delta_n = n_star_arr - n_star_arr[0]
ax.plot(V_arr ** 2, delta_n, "o-", color="crimson", ms=10, lw=1.5)
for V_p, dn in zip(V_arr, delta_n):
    ax.annotate(f"V_p={V_p}V", (V_p**2, dn),
                xytext=(8, 5), textcoords="offset points", fontsize=8)
ax.set_xlabel("V_pump² (V²)"); ax.set_ylabel("Δn* (nodos)")
ax.set_title("Desplazamiento del horizonte vs V_pump²\n"
             "(scaling cuadrático esperado para backreacción débil)")
ax.grid(alpha=0.3)
ax.axhline(0, color="k", lw=0.5)

# (3) Trazas temporales: sonda en n=N_STEP-3 para 2 valores de V_pump
ax = fig.add_subplot(2, 2, 3)
n_probe = N_STEP - 3
for color, V_p in zip(["gray", "crimson"], [V_PUMPS[0], V_PUMPS[-1]]):
    if V_p not in results:
        continue
    r = results[V_p]
    ax.plot(r["time_ns"], r["data"][n_probe], color=color, lw=0.8,
            alpha=0.7, label=f"V_p={V_p}V")
ax.set_xlabel("Tiempo (ns)"); ax.set_ylabel(f"V(n{n_probe}) (V)")
ax.set_xlim([0, T_SIM])
ax.set_title(f"Traza n{n_probe} (pre-horizonte): pump + sonda superpuestos")
ax.legend(fontsize=8); ax.grid(alpha=0.3)

# (4) Gradiente |dEnv/dn| que define n*
ax = fig.add_subplot(2, 2, 4)
for color, V_p in zip(colors, V_PUMPS):
    if V_p not in results:
        continue
    r = results[V_p]
    nodes = sorted(r["envelopes"].keys())
    ax.plot(nodes[:-1], r["grad"], "-", color=color, lw=1.5,
            label=f"V_p={V_p}V → n*={r['n_star']}")
ax.axvline(N_STEP, color="red", ls="--", alpha=0.5)
ax.set_xlabel("nodo n"); ax.set_ylabel("|dEnv/dn|")
ax.set_title("Gradiente del envelope = localización del horizonte efectivo")
ax.legend(fontsize=8); ax.grid(alpha=0.3)

plt.tight_layout()
out_path = os.path.join(FIG_DIR, "M1_backreaccion.png")
plt.savefig(out_path, dpi=140, bbox_inches="tight")
print(f"\nFigura: {out_path}")
plt.close()

# ============================================================
print()
print("Resumen M1:")
print(f"  V_pump (V) | n* horizonte | Δn* vs control")
print(f"  -----------|--------------|---------------")
for V_p in V_PUMPS:
    if V_p in results:
        n = results[V_p]["n_star"]
        dn = n - results[V_PUMPS[0]]["n_star"]
        print(f"  {V_p:8.1f}   | {n:>10d}   | {dn:+6d}")
print()
print("Firma de backreacción: Δn* > 0 monótono con V_pump² indica")
print("que la onda fuerte desplaza el horizonte donde la sonda débil")
print("se refleja. Es la versión clásica de backreacción (no cuántica).")
