"""
============================================================
  viz_K4.py — Visualizaciones del overhaul para K4 slingshot
============================================================

Por experimento generamos:

  Pedagógicas (GIF) — 3 modos × 2 velocidades × 2 idiomas = 12 archivos:
    Modos de partícula:
      - 3p     : 3 partículas per-source (sigue cada fuente)
      - cent   : 1 centroide energético global
      - nopart : sin partículas, sólo campo de onda
    Velocidades:
      - real   : fiel a los datos
      - amp    : DIFF clip × 3 más tight, badge "viz × 3"

  Científica (PNG) — 1 multipanel por idioma = 2 archivos

Total: 14 archivos por experimento.

Organización: data/figuras/{ped,sci}/K4/<filename>

Nota sobre la física del K4 (importante para interpretación):
  El "slingshot" se mide como diferencia de energía en receptores
  opuestos: E_co - E_contra = +6 %. La firma cuantitativa está en
  ese balance y en el panel DIFF, no en una trayectoria limpia.
  El paquete de onda no es punto-partícula: tras periastro, parte
  de la energía rebota dentro de la cavidad cerrada antes de escapar
  a receptores, por eso la traza del centroide vuelve hacia el centro.
"""

import os
import sys
import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import hilbert

PROJECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, PROJECT_ROOT)
sys.path.insert(0, os.path.join(PROJECT_ROOT, "sims", "lib"))

import topology as n2d
import viz as vu

vu.setup_plot_style()

EXP_ID = "K4"
DATA = os.path.join(PROJECT_ROOT, "data")
PED_DIR = os.path.join(DATA, "figuras", "ped", EXP_ID)
SCI_DIR = os.path.join(DATA, "figuras", "sci", EXP_ID)
os.makedirs(PED_DIR, exist_ok=True)
os.makedirs(SCI_DIR, exist_ok=True)

# Topología
N_RINGS = 3
topo = n2d.get_topology(N_RINGS)
N_NODES = topo["N_NODES"]
OUTER = topo["IDX_OUTER_VERTEX"]
coords = topo["coords"]
EDGES = topo["edges"]

F_ROT_MHZ = 25
DT_VIS = 6.67
INJ_TRIPLET_CCW = [OUTER[0], OUTER[1], OUTER[2]]
INJ_TRIPLET_CW = [OUTER[0], OUTER[5], OUTER[4]]
RECV_FOR_CCW = [OUTER[3], OUTER[4], OUTER[5]]


# ============================================================
#   Strings i18n K4
# ============================================================

STRINGS_K4 = {
    "es": {
        "title": "K4 — Slingshot de Kerr",
        "subtitle": ("El pulso gana energía si rota en el mismo sentido "
                     "que la métrica"),
        "panel_co": "CO-rotante\npulso CCW + Ω = +25 MHz",
        "panel_contra": "CONTRA-rotante\npulso CCW + Ω = −25 MHz",
        "panel_diff": ("DIFERENCIA env(CO) − env(CONTRA)\n"
                       "ROJO = CO gana   AZUL = CONTRA gana"),
        "ann_30": "3 fuentes phased CCW disparan: pulso con J neto",
        "ann_55": "El pulso entra en la zona de arrastre rotacional",
        "ann_80": "Periastro: máxima transferencia con la métrica",
        "ann_110": "Llegando a receptores: CO gana, CONTRA pierde",
        "ann_145": "Diferencia acumulada en receptores = SLINGSHOT",
        "ev_55": "entra arrastre",
        "ev_85": "periastro",
        "ev_120": "slingshot final",
        "energy_co": "CO-rotante (E recibida)",
        "energy_contra": "CONTRA-rotante (E recibida)",
        "verdict_real": ("CO-rotante recibe +{gain:.1f} % más energía "
                          "que CONTRA-rotante\nSlingshot de Kerr confirmado"),
        "verdict_amp": ("CO-rotante {Eco:.1f} V²·ns  vs  CONTRA {Ec:.1f} V²·ns\n"
                         "Ganancia +{gain:.1f} %   (diferencia amplificada × 3)"),
        "sci_title": "K4 — Slingshot Kerr: transfer de energía rotacional métrica → pulso",
        "sci_subtitle": "Pulso phased 3-vertex con dt = {dt:.2f} ns, comparativa co vs contra-rotante",
        "sci_gain_curve_title": "Ganancia (%) vs ω del pulso",
        "sci_gain_curve_note": "máx slingshot en matching ω_pulso ≈ ω_metric",
        "sci_signal_title": "Señal recibida en n{n} (receptor axial)",
        "sci_signal_note": "dt_phase = {dt:.2f} ns (matching ω)",
        "sci_tof_co_title": "TOF: A — pulso CCW + Ω CCW (CO-rotante)",
        "sci_tof_contra_title": "TOF: B — pulso CCW + Ω CW (CONTRA-rotante)",
        "sci_de_title": ("Mapa ΔE = E_corotante − E_contrarotante\n"
                         "rojo = el slingshot deposita energía ahí"),
        "sci_e_vs_omega_title": ("Energía recibida vs ω_pulso\n"
                                  "co-rotante (rojo) vs contra-rotante (azul)"),
        "label_omega_pulse": "ω del pulso (MHz)",
        "label_omega_metric": "Ω métrica = {f} MHz",
        "label_gain_pct": "Ganancia slingshot (%)",
        "label_voltage": "V en n{n} (V)",
        "label_time": "Tiempo (ns)",
        "label_xy_mm": ("X (mm)", "Y (mm)"),
        "label_e_out": "E_out (V²·ns)",
        "label_E_static": "<E_static> = {v:.2f}",
        "lbl_co_avg": "<E_co>",
        "lbl_contra_avg": "<E_contra>",
        "lbl_co_short": "co-rotante",
        "lbl_contra_short": "contra-rotante",
        "lbl_static_ctrl": "control estático",
        "lbl_de_cbar": "ΔE = E_co − E_contra (V²·ns)",
        "amp_badge_x3": "viz × 3 (clip ΔE)",
    },
    "en": {
        "title": "K4 — Kerr slingshot",
        "subtitle": ("The pulse gains energy when co-rotating with the "
                     "metric"),
        "panel_co": "CO-rotating\npulse CCW + Ω = +25 MHz",
        "panel_contra": "CONTRA-rotating\npulse CCW + Ω = −25 MHz",
        "panel_diff": ("DIFFERENCE env(CO) − env(CONTRA)\n"
                       "RED = CO wins   BLUE = CONTRA wins"),
        "ann_30": "3 phased CCW sources fire: pulse with net J",
        "ann_55": "Pulse enters the dragging region",
        "ann_80": "Periastron: maximum coupling with the metric",
        "ann_110": "Reaching receivers: CO wins, CONTRA loses",
        "ann_145": "Accumulated difference at receivers = SLINGSHOT",
        "ev_55": "drag on",
        "ev_85": "periastron",
        "ev_120": "final slingshot",
        "energy_co": "CO-rotating (E received)",
        "energy_contra": "CONTRA-rotating (E received)",
        "verdict_real": ("CO-rotating receives +{gain:.1f} % more energy "
                          "than CONTRA-rotating\nKerr slingshot confirmed"),
        "verdict_amp": ("CO-rotating {Eco:.1f} V²·ns  vs  CONTRA {Ec:.1f} V²·ns\n"
                         "Gain +{gain:.1f} %   (difference amplified × 3)"),
        "sci_title": "K4 — Kerr slingshot: rotational energy transfer metric → pulse",
        "sci_subtitle": "Phased 3-vertex pulse with dt = {dt:.2f} ns, co vs contra-rotating",
        "sci_gain_curve_title": "Gain (%) vs pulse ω",
        "sci_gain_curve_note": "max slingshot at matching ω_pulse ≈ ω_metric",
        "sci_signal_title": "Signal received at n{n} (axial receiver)",
        "sci_signal_note": "dt_phase = {dt:.2f} ns (ω matching)",
        "sci_tof_co_title": "TOF: A — pulse CCW + Ω CCW (CO-rotating)",
        "sci_tof_contra_title": "TOF: B — pulse CCW + Ω CW (CONTRA-rotating)",
        "sci_de_title": ("Map ΔE = E_corotating − E_contrarotating\n"
                         "red = slingshot deposits energy there"),
        "sci_e_vs_omega_title": ("Received energy vs ω_pulse\n"
                                  "co-rotating (red) vs contra-rotating (blue)"),
        "label_omega_pulse": "Pulse ω (MHz)",
        "label_omega_metric": "Metric Ω = {f} MHz",
        "label_gain_pct": "Slingshot gain (%)",
        "label_voltage": "V at n{n} (V)",
        "label_time": "Time (ns)",
        "label_xy_mm": ("X (mm)", "Y (mm)"),
        "label_e_out": "E_out (V²·ns)",
        "label_E_static": "<E_static> = {v:.2f}",
        "lbl_co_avg": "<E_co>",
        "lbl_contra_avg": "<E_contra>",
        "lbl_co_short": "co-rotating",
        "lbl_contra_short": "contra-rotating",
        "lbl_static_ctrl": "static control",
        "lbl_de_cbar": "ΔE = E_co − E_contra (V²·ns)",
        "amp_badge_x3": "viz × 3 (ΔE clip)",
    },
}


# ============================================================
#   Data loading & processing
# ============================================================

def load_cache(name):
    p = os.path.join(DATA, "cache", EXP_ID, f"{name}.npz")
    if not os.path.exists(p):
        raise FileNotFoundError(p)
    return vu.load_run(p)


def subtract_osc(time_ns, data, f_rot=F_ROT_MHZ):
    T = 1000.0 / f_rot
    dt = time_ns[1] - time_ns[0]
    win = max(int(T / dt), 5)
    kernel = np.ones(win) / win
    return {n: v - np.convolve(v, kernel, mode="same")
            for n, v in data.items()}


def integrate_energy_at_node(time_ns, v, t_window=(35, 200)):
    mask = (time_ns >= t_window[0]) & (time_ns <= t_window[1])
    if not mask.any():
        return 0.0
    dt = time_ns[1] - time_ns[0]
    return float(np.sum(v[mask] ** 2) * dt)


def integrate_energy(time_ns, data, recv_nodes):
    data_f = subtract_osc(time_ns, data)
    return sum(integrate_energy_at_node(time_ns, data_f[n]) for n in recv_nodes)


def bias_overlay_func(omega_sign, f_rot=F_ROT_MHZ, V0=4.0, dV=3.0,
                      V0_INNER=2.0):
    def f(t_ns):
        bias = np.full(N_NODES, V0_INNER)
        omega = 2 * np.pi * f_rot * 1e6
        t_s = t_ns * 1e-9
        for i, vn in enumerate(OUTER):
            phi = -omega_sign * i * np.pi / 3
            if omega_sign == 0:
                bias[vn] = V0
            else:
                bias[vn] = V0 + dV * np.sin(omega * t_s + phi)
        return bias
    return f


# ============================================================
#   Pre-compute energies once
# ============================================================

print(f"[{EXP_ID}] Cargando caches y computando energías...")
DT_SWEEP = [2.00, 4.00, 6.67, 10.00, 15.00]
CONFIG_NAMES = {dt: {"A": f"A_dt{dt:.2f}_CCW_CCW",
                     "B": f"B_dt{dt:.2f}_CCW_CW",
                     "C": f"C_dt{dt:.2f}_CW_CCW",
                     "D": f"D_dt{dt:.2f}_CW_CW"}
                for dt in DT_SWEEP}

energies_per_dt = {}
sweep_rows = []
for dt in DT_SWEEP:
    Es = {}
    for tag_letter, name in CONFIG_NAMES[dt].items():
        time_ns, data = load_cache(name)
        recv = RECV_FOR_CCW if "CCW_CCW" in name or "CCW_CW" in name else \
               [OUTER[1], OUTER[2], OUTER[3]]
        Es[tag_letter] = integrate_energy(time_ns, data, recv)
    energies_per_dt[dt] = Es
    E_co = 0.5 * (Es["A"] + Es["D"])
    E_contra = 0.5 * (Es["B"] + Es["C"])
    gain = 100 * (E_co - E_contra) / max(0.5 * (E_co + E_contra), 1e-6)
    omega_p_mhz = (60.0 / dt) / 360.0 * 1000
    sweep_rows.append((dt, omega_p_mhz, E_co, E_contra, gain))

E_static = {}
for name, label in [("E_static_CCWpulse", "E_static_CCW"),
                    ("F_static_CWpulse", "F_static_CW")]:
    time_ns, data = load_cache(name)
    recv = RECV_FOR_CCW if "CCW" in label else [OUTER[1], OUTER[2], OUTER[3]]
    E_static[label] = integrate_energy(time_ns, data, recv)

dt_vis_row = next(r for r in sweep_rows if abs(r[0] - DT_VIS) < 0.01)
E_CO_VIS = dt_vis_row[2]
E_CONTRA_VIS = dt_vis_row[3]
GAIN_VIS = dt_vis_row[4]


# ============================================================
#   make_ped(lang, velocity_mode, particle_mode)
# ============================================================

PARTICLE_MODES = ["3p", "cent", "nopart"]


def make_ped(lang, velocity_mode, particle_mode):
    """Render one pedagogical GIF for K4.

    particle_mode:
      "3p"     -> 3 per-source particles (one per phased source)
      "cent"   -> 1 energy centroid (global)
      "nopart" -> no particles, wave field only
    """
    S = STRINGS_K4[lang]
    out_name = f"K4_{particle_mode}_{velocity_mode}_{lang}.gif"
    print(f"  -> Render {out_name}")

    # Load + filter CO and CONTRA
    tA, datA = load_cache(CONFIG_NAMES[DT_VIS]["A"])
    _, datB = load_cache(CONFIG_NAMES[DT_VIS]["B"])
    datA_f = subtract_osc(tA, datA)
    datB_f = subtract_osc(tA, datB)
    datEnvA = {n: np.abs(hilbert(datA_f[n])) for n in datA_f}
    datEnvB = {n: np.abs(hilbert(datB_f[n])) for n in datB_f}
    datDiff = {n: datEnvA[n] - datEnvB[n] for n in datEnvA if n in datEnvB}

    # Velocity mode: amp tightens DIFF clip + adds badge + numeric verdict
    if velocity_mode == "amp":
        run_sym_clips = [0.10, 0.10, 0.012]
        amp_badge = S["amp_badge_x3"]
        verdict_text = S["verdict_amp"].format(
            Eco=E_CO_VIS, Ec=E_CONTRA_VIS, gain=GAIN_VIS)
        slow_mo = [(55, 130, 3.5)]
        ghost_alpha = 0.65
        ghost_lw = 3.4
        field_alpha = 0.32 if particle_mode != "nopart" else 1.0
    else:
        run_sym_clips = [0.18, 0.18, 0.04]
        amp_badge = None
        verdict_text = S["verdict_real"].format(gain=GAIN_VIS)
        slow_mo = [(60, 120, 3.0)]
        ghost_alpha = 0.45
        ghost_lw = 2.6
        field_alpha = 0.42 if particle_mode != "nopart" else 1.0

    # Particle config per mode
    if particle_mode == "3p":
        show_particles = True
        trajectory_mode = "per_source"
        fires_ccw = [30.0, 30.0 + DT_VIS, 30.0 + 2 * DT_VIS]
        per_source_nodes = [INJ_TRIPLET_CCW, INJ_TRIPLET_CCW, []]
        per_source_fire_times = [fires_ccw, fires_ccw, []]
        kwargs_particles = dict(
            trajectory_mode="per_source",
            per_source_nodes=per_source_nodes,
            per_source_fire_times=per_source_fire_times,
            per_source_sigma_mm=6.5,
            per_source_growth_mm_per_ns=0.55,
        )
    elif particle_mode == "cent":
        show_particles = True
        kwargs_particles = dict(
            trajectory_mode="centroid",
            particle_filter_data=[datA_f, datB_f, datDiff],
        )
    else:  # "nopart"
        show_particles = False
        kwargs_particles = {}

    out_path = os.path.join(PED_DIR,
                            f"K4_{particle_mode}_{velocity_mode}_{lang}.gif")
    title = f"{S['title']}\n{S['subtitle']}"

    vu.cinematic_animation(
        coords, EDGES, tA,
        runs=[
            {"label": S["panel_co"], "data": datA_f},
            {"label": S["panel_contra"], "data": datB_f},
            {"label": S["panel_diff"], "data": datDiff},
        ],
        out_path=out_path,
        fig_title=title,
        fig_title_fontsize=15,
        titles=[S["panel_co"], S["panel_contra"], S["panel_diff"]],
        source_nodes=[OUTER[0], OUTER[1], OUTER[2]],
        receiver_nodes=RECV_FOR_CCW,
        well_node=0,
        bias_overlay_funcs=[
            bias_overlay_func(+1), bias_overlay_func(-1), None,
        ],
        rotation_arrows=[+1, -1, 0],
        run_display_modes=["envelope", "envelope", "signed"],
        fps=10, t_window=(25, 160), sym_clip=0.18, dpi=72,
        n_frames=85,
        run_sym_clips=run_sym_clips,
        annotations=[
            (30, S["ann_30"]),
            (55, S["ann_55"]),
            (80, S["ann_80"]),
            (110, S["ann_110"]),
            (145, S["ann_145"]),
        ],
        event_marks=[(55, S["ev_55"]), (85, S["ev_85"]),
                     (120, S["ev_120"])],
        slow_mo=slow_mo,
        field_alpha=field_alpha,
        show_particles=show_particles,
        ghost_path=show_particles,
        ghost_alpha=ghost_alpha,
        ghost_lw=ghost_lw,
        particle_trail=14,
        particle_trail_mode="comet",
        trail_threshold=0.06,
        wave_focus_field=True,
        energy_trace=True,
        energy_trace_nodes=RECV_FOR_CCW,
        energy_trace_labels=[S["energy_co"], S["energy_contra"]],
        energy_trace_diff=True,
        energy_trace_emphasis=True,
        verdict_text=verdict_text,
        verdict_hold_frames=18,
        amp_badge=amp_badge,
        lang=lang,
        **kwargs_particles,
    )
    sz_mb = os.path.getsize(out_path) / 1024**2 if os.path.exists(out_path) else -1
    print(f"     {sz_mb:.2f} MB")
    return out_path


# ============================================================
#   make_sci(lang) — scientific multipanel PNG
# ============================================================

def make_sci(lang):
    S = STRINGS_K4[lang]
    out_name = f"K4_sci_{lang}.png"
    print(f"  -> Render {out_name}")

    fig = plt.figure(figsize=(16, 11))
    title = (f"{S['sci_title']}\n"
             f"{S['sci_subtitle'].format(dt=DT_VIS)}")
    fig.suptitle(title, fontsize=11)

    # (1) Gain vs ω_pulse
    ax = fig.add_subplot(2, 3, 1)
    omegas_p = np.array([r[1] for r in sweep_rows])
    gains = np.array([r[4] for r in sweep_rows])
    ax.plot(omegas_p, gains, "o-", color="crimson", lw=2, ms=10,
            mfc="white", mec="crimson")
    for r in sweep_rows:
        ax.annotate(f"dt={r[0]:.1f}", (r[1], r[4]), xytext=(5, 5),
                    textcoords="offset points", fontsize=7)
    ax.axhline(0, color="k", lw=0.5)
    ax.axvline(F_ROT_MHZ, color="green", lw=2, ls="--",
               label=S["label_omega_metric"].format(f=F_ROT_MHZ))
    ax.set_xlabel(S["label_omega_pulse"])
    ax.set_ylabel(S["label_gain_pct"])
    ax.set_title(f"{S['sci_gain_curve_title']}\n{S['sci_gain_curve_note']}",
                 fontsize=9)
    ax.legend(fontsize=8); ax.grid(alpha=0.3)

    # (2) Signal at n22
    ax = fig.add_subplot(2, 3, 2)
    nm_22 = OUTER[3]
    tA, datA = load_cache(CONFIG_NAMES[DT_VIS]["A"])
    _, datB = load_cache(CONFIG_NAMES[DT_VIS]["B"])
    _, datE = load_cache("E_static_CCWpulse")
    datA_f = subtract_osc(tA, datA)
    datB_f = subtract_osc(tA, datB)
    datE_f = subtract_osc(tA, datE)
    for d, color, ls, lbl in [
        (datA_f, "crimson", "-", S["lbl_co_short"]),
        (datB_f, "royalblue", "-", S["lbl_contra_short"]),
        (datE_f, "gray", "--", S["lbl_static_ctrl"]),
    ]:
        ax.plot(tA, d[nm_22], ls, color=color, lw=1.2, alpha=0.85, label=lbl)
    ax.set_xlabel(S["label_time"])
    ax.set_ylabel(S["label_voltage"].format(n=nm_22))
    ax.set_title(f"{S['sci_signal_title'].format(n=nm_22)}\n"
                 f"{S['sci_signal_note'].format(dt=DT_VIS)}",
                 fontsize=9)
    ax.set_xlim([30, 180]); ax.legend(fontsize=8)

    # (3) TOF CO
    ax = fig.add_subplot(2, 3, 3)
    for a, b in EDGES:
        ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
                [coords[a, 1]*1e3, coords[b, 1]*1e3],
                color="lightgray", lw=0.5, zorder=0)
    vu.time_of_flight_map(coords, tA, datA_f, ax=ax, threshold_rel=0.3,
                          t_min=32, title=S["sci_tof_co_title"],
                          vmin=30, vmax=130, baseline_window=(0, 25))
    for n in INJ_TRIPLET_CCW:
        ax.plot(coords[n, 0]*1e3, coords[n, 1]*1e3,
                "*", color="lime", ms=14, mec="k", mew=0.8, zorder=5)
    ax.set_xlabel(S["label_xy_mm"][0]); ax.set_ylabel(S["label_xy_mm"][1])

    # (4) TOF CONTRA
    ax = fig.add_subplot(2, 3, 4)
    for a, b in EDGES:
        ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
                [coords[a, 1]*1e3, coords[b, 1]*1e3],
                color="lightgray", lw=0.5, zorder=0)
    vu.time_of_flight_map(coords, tA, datB_f, ax=ax, threshold_rel=0.3,
                          t_min=32, title=S["sci_tof_contra_title"],
                          vmin=30, vmax=130, baseline_window=(0, 25))
    for n in INJ_TRIPLET_CCW:
        ax.plot(coords[n, 0]*1e3, coords[n, 1]*1e3,
                "*", color="lime", ms=14, mec="k", mew=0.8, zorder=5)
    ax.set_xlabel(S["label_xy_mm"][0]); ax.set_ylabel(S["label_xy_mm"][1])

    # (5) ΔE map
    ax = fig.add_subplot(2, 3, 5)
    for a, b in EDGES:
        ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
                [coords[a, 1]*1e3, coords[b, 1]*1e3],
                color="lightgray", lw=0.5, zorder=0)
    E_A_node = np.array([integrate_energy_at_node(tA, datA_f[i])
                          if i in datA_f else 0 for i in range(N_NODES)])
    E_B_node = np.array([integrate_energy_at_node(tA, datB_f[i])
                          if i in datB_f else 0 for i in range(N_NODES)])
    dE = E_A_node - E_B_node
    vmax = float(np.percentile(np.abs(dE), 95))
    sc = ax.scatter(coords[:, 0]*1e3, coords[:, 1]*1e3,
                    c=dE, s=160, cmap="RdBu_r",
                    edgecolor="k", linewidth=0.4, vmin=-vmax, vmax=+vmax)
    plt.colorbar(sc, ax=ax, label=S["lbl_de_cbar"], fraction=0.04)
    for n in INJ_TRIPLET_CCW:
        ax.plot(coords[n, 0]*1e3, coords[n, 1]*1e3,
                "*", color="lime", ms=14, mec="k", mew=0.8, zorder=5)
    ax.set_aspect("equal"); ax.set_xlabel(S["label_xy_mm"][0])
    ax.set_ylabel(S["label_xy_mm"][1])
    ax.set_title(S["sci_de_title"], fontsize=9)

    # (6) E_co vs E_contra over sweep
    ax = fig.add_subplot(2, 3, 6)
    E_cos = [r[2] for r in sweep_rows]
    E_contras = [r[3] for r in sweep_rows]
    ax.plot(omegas_p, E_cos, "o-", color="crimson", lw=2, ms=10,
            label=S["lbl_co_avg"])
    ax.plot(omegas_p, E_contras, "s-", color="royalblue", lw=2, ms=10,
            label=S["lbl_contra_avg"])
    E_st_avg = 0.5 * (E_static["E_static_CCW"] + E_static["F_static_CW"])
    ax.axhline(E_st_avg, color="gray", lw=1, ls=":",
               label=S["label_E_static"].format(v=E_st_avg))
    ax.axvline(F_ROT_MHZ, color="green", lw=2, ls="--",
               label=S["label_omega_metric"].format(f=F_ROT_MHZ))
    ax.set_xlabel(S["label_omega_pulse"])
    ax.set_ylabel(S["label_e_out"])
    ax.set_title(S["sci_e_vs_omega_title"], fontsize=9)
    ax.legend(fontsize=7); ax.grid(alpha=0.3)

    plt.tight_layout()
    out_path = os.path.join(SCI_DIR, f"K4_sci_{lang}.png")
    plt.savefig(out_path, dpi=140, bbox_inches="tight")
    plt.close(fig)
    sz_kb = os.path.getsize(out_path) / 1024 if os.path.exists(out_path) else -1
    print(f"     {sz_kb:.1f} KB")
    return out_path


# ============================================================
#   Main: render 12 GIFs + 2 PNGs
# ============================================================

if __name__ == "__main__":
    print(f"[{EXP_ID}] Rendering 12 GIFs + 2 PNGs...\n")
    for lang in ["es", "en"]:
        print(f"\n--- Language: {lang} ---")
        for particle_mode in PARTICLE_MODES:
            for velocity_mode in ["real", "amp"]:
                make_ped(lang, velocity_mode, particle_mode)
        make_sci(lang)
    print(f"\n[{EXP_ID}] Overhaul render completed.")
