"""
============================================================
  K2 - Kerr GENUINO: bias rotante (la metrica gira, no la fuente)
============================================================

Diferencia critica con K1:
  K1: 6 pulsos secuenciales en outer (CCW/CW). La FUENTE rota,
      la metrica es estatica. Asimetria detectada = drift del
      patron de excitacion en lattice isotropico.
  K2: 6 fuentes de BIAS rotantes en outer ring:
        V_i(t) = V0 + dV * sin(2*pi*f_rot*t + i*60°)
      Cada vertex outer ve su C(V) modulado en fase con offset
      60° = la metrica EFECTIVA C(V_bias(x,y,t)) ROTA realmente.
  Es la analogia mas honesta de la metrica Kerr g_t,phi != 0
  en el sistema discreto NLTL.

Test 1 (firma rigurosa de Kerr): inyectar pulso RADIAL CORTO
desde n19 SIN momento angular del input. El centroide energetico
debe sufrir ARRASTRE AZIMUTAL en el sentido de Omega.

Test 2 (falsabilidad): invertir Omega -> invertir el arrastre.

Test 3 (control con Omega=0): bias estatico igual -> NO hay
arrastre. Confirma que el efecto es de la metrica rotante.

CONFIG:
  - 16 buses bias (paired=True) + per-node override en los 6
    outer vertex para SIN independiente por vertex.
  - Inner rings: bias estatico DC 2.0V (cluster matching).
  - Outer: V_bias_i(t) = 4.0 + 3.0*sin(2*pi*f_rot*t + phi_i)
    con f_rot ~ 25 MHz (periodo 40 ns >> ancho del pulso 8ns).
  - 3 configs: Omega = +25MHz (CCW), 0 (control), -25MHz (CW).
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
CACHE_DIR = os.path.join(DATA_DIR, "cache", "K2")
os.makedirs(CACHE_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)
vu.setup_plot_style()

N_RINGS = 3
topo = n2d.get_topology(N_RINGS)
N_NODES = topo["N_NODES"]
OUTER = topo["IDX_OUTER_VERTEX"]
coords = topo["coords"]
EDGES = topo["edges"]

# Bias background DC para anillos interiores
V0_INNER = 2.0
# Bias en outer: oscila entre V0 +- dV
V0_OUTER = 4.0
DV_OUTER = 3.0   # amplitud de modulacion
F_ROT_MHZ = 25   # frecuencia de rotacion de la metrica
PHI_STEP_DEG = 60  # entre vertex consecutivos del outer ring

# Pulso radial corto inyectado en n19 (sin momento angular del input)
V_AMP   = 1.0
T_DELAY = 30
T_RISE  = "2n"; T_FALL = "2n"; T_WIDTH = "8n"
T_SIM   = 250
T_STEP  = "0.2n"

# Para que el pulso atraviese el cluster durante un periodo de la metrica:
# periodo metrica = 1/25MHz = 40 ns. Pulso ancho ~8 ns << 40 ns.
# Tiempo de cruce del cluster ~50 ns. Asi la metrica rota ~1.25 vueltas
# durante el cruce -> efecto Kerr acumulativo claro.


def gen_rotating_bias_sources(omega_sign):
    """
    Devuelve dict de bias_voltages y dict bias_per_node para que cada outer
    vertex tenga un bias propio rotante.

    omega_sign: +1 (CCW), -1 (CW), 0 (control sin rotacion)
    """
    bias_per_node = {}
    bias_voltages = {}
    # Inner: DC standard (todos los buses interiores)
    for b in n2d.all_bias_buses(N_RINGS, paired=False):
        if b.startswith("Vk3v"):
            continue  # ring-3 vertex: lo reasignamos
        bias_voltages[b] = V0_INNER
    # Vk3m mid: DC alto (parte del pozo, pero estatico)
    bias_voltages["Vk3m"] = V0_OUTER * 0.7  # bias estatico intermedio
    # Outer vertex: 6 buses privados, cada uno SIN con fase distinta
    # Convencion: para que el PICO del bias rote en CCW geometrica (de
    # vertex 0 a vertex 1 a vertex 2...), necesitamos que t_pico_i AUMENTE
    # con i. Con SIN sin(omega*t + phi_i*pi/180), t_pico_i = (90° - phi_i)
    # en grados de fase. Para t_pico creciente con i: phi_i DECRECIENTE
    # con i. Por eso usamos -omega_sign * i * 60°.
    for i, v in enumerate(OUTER):
        bus_name = f"VbiasK2v{i}"
        bias_per_node[v] = bus_name
        phi_deg = -omega_sign * i * PHI_STEP_DEG  # CCW => phi decreciente
        # SIN(VO VA FREQ TD THETA PHI) - en LTspice PHI esta en GRADOS
        # En SPICE estandar PHI esta en grados. Usamos sin(omega*t + phi).
        if omega_sign == 0:
            # Control: bias DC = V0_OUTER (sin modulacion)
            bias_voltages[bus_name] = f"DC {V0_OUTER:.3f}"
        else:
            # SIN(VO=V0, VA=dV, FREQ, TD=0, THETA=0, PHI=phi_deg)
            bias_voltages[bus_name] = (
                f"SIN({V0_OUTER:.3f} {DV_OUTER:.3f} "
                f"{F_ROT_MHZ}Meg 0 0 {phi_deg:g})"
            )
    return bias_voltages, bias_per_node


def run(label, omega_sign, force=False):
    cache_path = os.path.join(CACHE_DIR, f"{label}.npz")
    if (not force) and os.path.exists(cache_path):
        return vu.load_run(cache_path)
    bias_voltages, bias_per_node = gen_rotating_bias_sources(omega_sign)
    sources = [
        f"V_in  src  0  PULSE(0 {V_AMP} {T_DELAY}n {T_RISE} {T_FALL} {T_WIDTH} 10u)",
        f"R_in  src  n{OUTER[0]}  50",
    ]
    # Terminar los otros 5 outer vertex con 50 Ohm
    terminations = {v: ("R", 50) for v in OUTER if v != OUTER[0]}
    netlist = n2d.gen_netlist_2D(
        sources=sources, terminations=terminations,
        bias_voltages=bias_voltages,
        save_nodes=list(range(N_NODES)),
        t_step=T_STEP, t_sim_ns=T_SIM,
        N_RINGS=N_RINGS, paired=False,
        bias_per_node=bias_per_node,
    )
    net = os.path.join(SIM_DIR, f"_tmp_K2_{label}.cir")
    raw = net.replace(".cir", ".raw")
    with open(net, "w", encoding="utf-8") as f:
        f.write(netlist)
    res = subprocess.run([LTSPICE_PATH, "-b", "-Run", net],
                         capture_output=True, text=True, timeout=900)
    if res.returncode != 0 or not os.path.exists(raw):
        print(f"  [ERROR] LTspice fallo. stderr: {res.stderr[:300]}")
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
    vu.save_run(cache_path, time_ns, data, meta={"label": label,
                                                  "omega_sign": omega_sign})
    return time_ns, data


# ============================================================
print("=" * 70)
print("Sim K2 — Kerr GENUINO con bias rotante en outer ring")
print(f"  6 outer vertex con SIN({V0_OUTER}V, dV={DV_OUTER}V, "
      f"f_rot={F_ROT_MHZ}MHz, phi_i=i*{PHI_STEP_DEG}°)")
print(f"  Pulso radial corto en n{OUTER[0]} sin momento angular del input")
print("=" * 70)

print("\nRun control (Omega=0)...", end=" ", flush=True)
out0 = run("static", 0)
print("OK" if out0 else "ERROR")

print("Run CCW (Omega = +25MHz)...", end=" ", flush=True)
outC = run("CCW", +1)
print("OK" if outC else "ERROR")

print("Run CW (Omega = -25MHz)...", end=" ", flush=True)
outW = run("CW", -1)
print("OK" if outW else "ERROR")

if not all([out0, outC, outW]):
    sys.exit(1)

time_0, dat0 = out0
time_C, datC = outC
time_W, datW = outW


# ============================================================
# Analisis: trayectoria del centroide energetico
# ============================================================
# Sustraer el bias DC oscilante de cada nodo restando la media local
# antes de calcular el centroide (queremos la energia del pulso, no
# del bias rotante).

def subtract_oscillating_bias(time_ns, data, t_pulse_start=25):
    """Resta la media oscilante (filtrado low-pass por ventana movil)
    para extraer solo el pulso del fondo rotante del bias."""
    out = {}
    # Ventana de la media oscilante = 1 periodo de la metrica
    T_period_ns = 1000 / F_ROT_MHZ  # 40 ns
    dt_step = float(T_STEP.replace("n", ""))
    win = max(int(T_period_ns / dt_step), 5)
    kernel = np.ones(win) / win
    for n, v in data.items():
        # Media movil = senial baseband (oscilante a 25MHz)
        baseline = np.convolve(v, kernel, mode="same")
        out[n] = v - baseline
    return out


print("\nFiltrado de la oscilacion de bias (ventana = 1 periodo Omega)...")
datC_filt = subtract_oscillating_bias(time_C, datC)
datW_filt = subtract_oscillating_bias(time_W, datW)
dat0_filt = subtract_oscillating_bias(time_0, dat0)


# Trayectorias del centroide
T_WIN_TRAJ = (30, 130)
traj_0 = vu.energy_centroid_trajectory(coords, time_0, dat0_filt,
                                        n_steps=40, t_window=T_WIN_TRAJ)
traj_C = vu.energy_centroid_trajectory(coords, time_C, datC_filt,
                                        n_steps=40, t_window=T_WIN_TRAJ)
traj_W = vu.energy_centroid_trajectory(coords, time_W, datW_filt,
                                        n_steps=40, t_window=T_WIN_TRAJ)


def angular_signature(traj, t_active=(30, 110), r_min_mm=3.0):
    """Firma Kerr robusta:
    Filtra puntos con radio < r_min_mm (cerca del centro, arctan2 ruidoso).
    Retorna phi_unwrap_deg, t_a, deg_per_ns, omega_centroid_mhz.
    """
    valid = ~np.isnan(traj[:, 1])
    if valid.sum() < 3:
        return None, None, 0.0, 0.0
    t_arr = traj[valid, 0]
    xs = traj[valid, 1]; ys = traj[valid, 2]
    r_arr = np.hypot(xs, ys) * 1e3  # mm
    mask = ((t_arr >= t_active[0]) & (t_arr <= t_active[1])
            & (r_arr >= r_min_mm))
    if mask.sum() < 3:
        return None, None, 0.0, 0.0
    t_a = t_arr[mask]; x_a = xs[mask]; y_a = ys[mask]
    phi = np.degrees(np.arctan2(y_a, x_a))
    phi_unwrap = np.unwrap(np.radians(phi))
    phi_unwrap_deg = np.degrees(phi_unwrap - phi_unwrap[0])
    coef = np.polyfit(t_a, phi_unwrap_deg, 1)
    deg_per_ns = coef[0]
    omega_centroid_mhz = deg_per_ns / 360.0 * 1000.0  # MHz
    return phi_unwrap_deg, t_a, deg_per_ns, omega_centroid_mhz

phi_0_arr, t_phi_0, dpdt_0, om_0 = angular_signature(traj_0)
phi_C_arr, t_phi_C, dpdt_C, om_C = angular_signature(traj_C)
phi_W_arr, t_phi_W, dpdt_W, om_W = angular_signature(traj_W)


def signed_area_mm2(traj, t_active=(30, 110), r_min_mm=2.0):
    """Area signada de la trayectoria (shoelace). Mide rotacion sin
    ambiguedad de unwrap: +CCW, -CW, ~0 para linea recta."""
    valid = ~np.isnan(traj[:, 1])
    if valid.sum() < 3:
        return 0.0
    t = traj[valid, 0]
    x = traj[valid, 1] * 1e3  # mm
    y = traj[valid, 2] * 1e3
    r = np.hypot(x, y)
    m = (t >= t_active[0]) & (t <= t_active[1]) & (r >= r_min_mm)
    if m.sum() < 3:
        return 0.0
    xa, ya = x[m], y[m]
    A = 0.5 * np.sum(xa[:-1] * ya[1:] - xa[1:] * ya[:-1])
    return float(A)

area_0 = signed_area_mm2(traj_0)
area_C = signed_area_mm2(traj_C)
area_W = signed_area_mm2(traj_W)

print(f"\nArea signada de la trayectoria (shoelace, mm^2):")
print(f"  Control:  {area_0:+7.1f} mm^2  (debe ser ~ 0 para linea recta)")
print(f"  CCW:      {area_C:+7.1f} mm^2  (positiva = anti-horario)")
print(f"  CW:       {area_W:+7.1f} mm^2  (negativa = horario)")

print()
print("Velocidad angular del centroide (omega_centroide) en la fase activa:")
print(f"  Omega de la metrica:                                "
      f"{F_ROT_MHZ:+6.1f} MHz (CCW)/{-F_ROT_MHZ:+6.1f} MHz (CW)")
print(f"  Control (Omega=0):    omega_centroide = {om_0:+6.2f} MHz "
      f"({dpdt_0:+6.2f}°/ns)")
print(f"  CCW (Omega=+{F_ROT_MHZ}MHz): omega_centroide = {om_C:+6.2f} MHz "
      f"({dpdt_C:+6.2f}°/ns)")
print(f"  CW  (Omega=-{F_ROT_MHZ}MHz): omega_centroide = {om_W:+6.2f} MHz "
      f"({dpdt_W:+6.2f}°/ns)")
print(f"\n  Test de falsabilidad Kerr genuino:")
print(f"    omega(CCW) - omega(CW) = {om_C - om_W:+.2f} MHz "
      f"(esperado: anti-simetrico, comparable a 2*Omega = {2*F_ROT_MHZ} MHz)")
print(f"    Fraccion de arrastre total: {(om_C - om_W) / (2*F_ROT_MHZ) * 100:.1f}%")


# ============================================================
# Figura: 6 paneles
# ============================================================
fig = plt.figure(figsize=(16, 11))
fig.suptitle("K2 — Kerr GENUINO: bias rotante (la METRICA gira, no la fuente)\n"
             f"Pulso radial corto en n{OUTER[0]} sin momento angular del input. "
             f"Omega = +/-{F_ROT_MHZ}MHz. Test: arrastre azimutal del centroide.",
             fontsize=10)

# (1, 2, 3) Trayectorias del centroide
for idx, (traj, label, color, omega) in enumerate([
    (traj_0, "Omega = 0 (control)", "gray", "0"),
    (traj_C, f"Omega = +{F_ROT_MHZ}MHz (CCW)", "crimson", f"+{F_ROT_MHZ}"),
    (traj_W, f"Omega = -{F_ROT_MHZ}MHz (CW)", "royalblue", f"-{F_ROT_MHZ}"),
]):
    ax = fig.add_subplot(2, 3, idx + 1)
    for a, b in EDGES:
        ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
                [coords[a, 1]*1e3, coords[b, 1]*1e3],
                color="lightgray", lw=0.5, zorder=0)
    ax.scatter(coords[:, 0]*1e3, coords[:, 1]*1e3,
               c="lightgray", s=30, edgecolor="k", linewidth=0.2, zorder=1)
    # Marcar outer ring con su angulo inicial
    for i, n in enumerate(OUTER):
        ax.plot(coords[n, 0]*1e3, coords[n, 1]*1e3, "o",
                color=color, ms=12, mec="k", mew=0.5, zorder=2, alpha=0.5)
    # Inyeccion
    ax.plot(coords[OUTER[0], 0]*1e3, coords[OUTER[0], 1]*1e3,
            "*", color="lime", ms=18, mec="k", mew=1, zorder=5)
    # Trayectoria
    vu.plot_trajectory(coords, traj, ax=ax, color_by_time=True)
    # Anotaciones
    ax.set_xlim([-30, 30]); ax.set_ylim([-30, 30])
    ax.set_title(f"{label}\ntrayectoria del centroide energetico",
                 fontsize=9)

# (4) phi(t) acumulada (unwrap) - velocidad angular = pendiente
ax = fig.add_subplot(2, 3, 4)
if phi_0_arr is not None:
    ax.plot(t_phi_0, phi_0_arr, "-", color="gray", lw=2,
            label=f"Omega=0: omega_c={om_0:+.1f} MHz")
if phi_C_arr is not None:
    ax.plot(t_phi_C, phi_C_arr, "-", color="crimson", lw=2,
            label=f"Omega=+{F_ROT_MHZ}: omega_c={om_C:+.1f} MHz")
if phi_W_arr is not None:
    ax.plot(t_phi_W, phi_W_arr, "-", color="royalblue", lw=2,
            label=f"Omega=-{F_ROT_MHZ}: omega_c={om_W:+.1f} MHz")
ax.axhline(0, color="k", lw=0.5, alpha=0.5)
ax.set_xlabel("Tiempo (ns)")
ax.set_ylabel("phi acumulada del centroide (grados)")
frac = (om_C - om_W) / (2*F_ROT_MHZ) * 100
ax.set_title(f"Arrastre angular: pendiente = omega del centroide\n"
             f"Fraccion de arrastre = {frac:.1f}% del Omega de la metrica",
             fontsize=9)
ax.legend(fontsize=8); ax.grid(alpha=0.3)

# (5) Bias C(V) instantaneo a t=50ns: mapa "metrica rotante"
# Usamos formula sin(omega*t + phi_i) para reconstruir el bias en outer ring
t_snap = 50  # ns
ax = fig.add_subplot(2, 3, 5)
for a, b in EDGES:
    ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
            [coords[a, 1]*1e3, coords[b, 1]*1e3],
            color="lightgray", lw=0.5, zorder=0)
omega = 2 * np.pi * F_ROT_MHZ * 1e6  # rad/s
bias_vals = []
for i, n in enumerate(range(N_NODES)):
    if n in OUTER:
        i_outer = OUTER.index(n)
        phi_rad = np.radians(i_outer * PHI_STEP_DEG)
        # CCW config para mostrar
        bias_vals.append(V0_OUTER + DV_OUTER * np.sin(omega * t_snap * 1e-9 + phi_rad))
    elif n == 0:
        bias_vals.append(V0_INNER)
    else:
        # Ring-1, ring-2 vertex/mid: bias estatico
        bias_vals.append(V0_INNER)
bias_vals = np.array(bias_vals)
sc = ax.scatter(coords[:, 0]*1e3, coords[:, 1]*1e3,
                c=bias_vals, s=140, cmap="plasma",
                edgecolor="k", linewidth=0.5,
                vmin=V0_OUTER - DV_OUTER, vmax=V0_OUTER + DV_OUTER)
plt.colorbar(sc, ax=ax, label="V_bias instantaneo (V)", fraction=0.04)
ax.set_aspect("equal")
ax.set_xlabel("X (mm)"); ax.set_ylabel("Y (mm)")
ax.set_title(f"Bias rotante en t={t_snap}ns (config CCW)\n"
            "= la METRICA C(V) rota fisicamente",
            fontsize=9)

# (6) Senal en nodos n14 (90°) y n17 (-90°) - dos puntos a 90° del axis
# pulso inyectado: la senial en n14 vs n17 debe ser ASIMETRICA en Kerr genuino
ax = fig.add_subplot(2, 3, 6)
n_test_up   = 14  # mid ring-2 a ~90°
n_test_down = 17  # mid ring-2 a ~-90°
ax.plot(time_C, datC_filt.get(n_test_up, np.zeros_like(time_C)),
        "-", color="crimson", lw=1.4,
        label=f"n{n_test_up} (+90°) CCW")
ax.plot(time_W, datW_filt.get(n_test_up, np.zeros_like(time_W)),
        "--", color="royalblue", lw=1.4,
        label=f"n{n_test_up} (+90°) CW")
ax.plot(time_C, datC_filt.get(n_test_down, np.zeros_like(time_C)),
        "-", color="darkred", lw=1.4, alpha=0.6,
        label=f"n{n_test_down} (-90°) CCW")
ax.plot(time_W, datW_filt.get(n_test_down, np.zeros_like(time_W)),
        "--", color="navy", lw=1.4, alpha=0.6,
        label=f"n{n_test_down} (-90°) CW")
ax.set_xlabel("Tiempo (ns)"); ax.set_ylabel("V filtrada (V)")
ax.set_title(f"Senal en n{n_test_up}/n{n_test_down} (mids a +/-90° del eje injector)\n"
             "asimetria CCW<->CW = Kerr genuino",
             fontsize=9)
ax.legend(fontsize=7); ax.set_xlim([20, 150])

plt.tight_layout()
out_path = os.path.join(FIG_DIR, "K2_Kerr_genuino.png")
plt.savefig(out_path, dpi=140, bbox_inches="tight")
print(f"\nFigura: {out_path}")
plt.close()


# ============================================================
# Animaciones de los 3 casos
# ============================================================
try:
    for label, time_arr, dat in [
        ("static", time_0, dat0_filt),
        ("CCW", time_C, datC_filt),
        ("CW", time_W, datW_filt)
    ]:
        gif_path = os.path.join(FIG_DIR, f"K2_Kerr_{label}.gif")
        vu.propagation_animation(
            coords, time_arr, dat, EDGES, gif_path,
            fps=18, t_window=(20, 200), sym_clip=V_AMP * 0.4, dpi=80,
            title=f"K2 Kerr genuino - {label}")
        print(f"GIF: {gif_path}")
except Exception as e:
    print(f"GIF fallido (no critico): {e}")


print()
print("Resumen K2 (Kerr genuino):")
print(f"  omega del centroide: CCW {om_C:+.2f} MHz, CW {om_W:+.2f} MHz, "
      f"control {om_0:+.2f} MHz")
print(f"  Asimetria CCW-CW: {om_C - om_W:+.2f} MHz "
      f"(vs 2*Omega = {2*F_ROT_MHZ} MHz)")
print(f"  Firma Kerr genuino solida si:")
print(f"    - |omega(CCW)| y |omega(CW)| > |omega(control)|: SI/NO")
print(f"      {abs(om_C) > abs(om_0)}/{abs(om_W) > abs(om_0)}")
print(f"    - signo(omega(CCW)) = +, signo(omega(CW)) = -: "
      f"{om_C > 0}/{om_W < 0}")
