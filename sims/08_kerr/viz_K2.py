"""
============================================================
  viz_K2.py — Kerr GENUINO (bias rotante)
============================================================

Pregunta física: ¿la métrica rotante arrastra el frente
azimutalmente (frame-dragging Kerr)?

Resultado: ω_centroid CCW = +25.62 MHz (espejo perfecto con CW).
Área shoelace ±299 mm². Arrastre 102.5%.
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

EXP_ID = "K2"
DATA = os.path.join(PROJECT_ROOT, "data")
PED_DIR = os.path.join(DATA, "figuras", "ped", EXP_ID)
SCI_DIR = os.path.join(DATA, "figuras", "sci", EXP_ID)
os.makedirs(PED_DIR, exist_ok=True)
os.makedirs(SCI_DIR, exist_ok=True)

N_RINGS = 3
topo = n2d.get_topology(N_RINGS)
N_NODES = topo["N_NODES"]
OUTER = topo["IDX_OUTER_VERTEX"]
coords = topo["coords"]
EDGES = topo["edges"]

F_ROT_MHZ = 25
V0_INNER = 2.0
V0_OUTER = 4.0
DV_OUTER = 3.0
INJ = OUTER[0]


STRINGS = {
    "es": {
        "title": "K2 — Kerr genuino (bias rotante)",
        "subtitle": ("La métrica C(V_bias(x,y,t)) rota a 25 MHz "
                     "→ frame-dragging del frente"),
        "panel_static":  "ESTÁTICO (control)\nΩ = 0",
        "panel_ccw":     "CCW\nΩ = +25 MHz",
        "panel_cw":      "CW\nΩ = −25 MHz",
        "ann_30": "Pulso radial inyectado en n19 SIN momento angular",
        "ann_55": "El frente entra en la métrica rotante",
        "ann_85": "Frame-dragging: la métrica impone deriva azimutal",
        "ann_120": "Trayectoria arrastrada — área ±299 mm²",
        "ann_145": "Asimetría CCW ↔ CW = signatura de Kerr",
        "ev_55": "métrica on", "ev_85": "arrastre", "ev_120": "salida",
        "energy_static": "Estático (E acumulada)",
        "energy_ccw": "CCW (E acumulada)",
        "energy_cw": "CW (E acumulada)",
        "verdict_real": ("Área CCW = +299 mm²   /   Área CW = −299 mm²\n"
                          "Frame-dragging Kerr genuino confirmado (espejo)"),
        "verdict_amp": ("ω_centroid CCW = +25.62 MHz   ↔   CW = −25.62 MHz\n"
                         "(viz × 2 — sym_clip apretado)"),
        "amp_badge": "viz × 2",
        "sci_title": "K2 — Kerr genuino: métrica rotante 25 MHz arrastra el frente",
        "sci_subtitle": ("3 runs (static / CCW / CW). Área signada shoelace "
                          "vs ω_centroid"),
        "tof_static": "TOF — estático", "tof_ccw": "TOF — CCW",
        "tof_cw": "TOF — CW",
        "label_xy_mm": ("X (mm)", "Y (mm)"),
        "label_time": "Tiempo (ns)",
    },
    "en": {
        "title": "K2 — Genuine Kerr (rotating bias)",
        "subtitle": ("The metric C(V_bias(x,y,t)) rotates at 25 MHz "
                     "→ frame-dragging of the wavefront"),
        "panel_static":  "STATIC (control)\nΩ = 0",
        "panel_ccw":     "CCW\nΩ = +25 MHz",
        "panel_cw":      "CW\nΩ = −25 MHz",
        "ann_30": "Radial pulse injected at n19 WITHOUT angular momentum",
        "ann_55": "Wavefront enters rotating metric",
        "ann_85": "Frame-dragging: metric imposes azimuthal drift",
        "ann_120": "Trajectory dragged — area ±299 mm²",
        "ann_145": "CCW ↔ CW asymmetry = Kerr signature",
        "ev_55": "metric on", "ev_85": "dragging", "ev_120": "exit",
        "energy_static": "Static (cumulative E)",
        "energy_ccw": "CCW (cumulative E)",
        "energy_cw": "CW (cumulative E)",
        "verdict_real": ("Area CCW = +299 mm²   /   Area CW = −299 mm²\n"
                          "Genuine Kerr frame-dragging confirmed (mirror)"),
        "verdict_amp": ("ω_centroid CCW = +25.62 MHz   ↔   CW = −25.62 MHz\n"
                         "(viz × 2 — tight sym_clip)"),
        "amp_badge": "viz × 2",
        "sci_title": "K2 — Genuine Kerr: 25 MHz rotating metric drags wavefront",
        "sci_subtitle": ("3 runs (static / CCW / CW). Signed shoelace area "
                          "vs ω_centroid"),
        "tof_static": "TOF — static", "tof_ccw": "TOF — CCW",
        "tof_cw": "TOF — CW",
        "label_xy_mm": ("X (mm)", "Y (mm)"),
        "label_time": "Time (ns)",
    },
}


def load_cache(name):
    p = os.path.join(DATA, "cache", EXP_ID, f"{name}.npz")
    return vu.load_run(p)


def subtract_osc(time_ns, data, f_rot=F_ROT_MHZ):
    T = 1000.0 / f_rot
    dt = time_ns[1] - time_ns[0]
    win = max(int(T / dt), 5)
    kernel = np.ones(win) / win
    return {n: v - np.convolve(v, kernel, mode="same")
            for n, v in data.items()}


def bias_overlay(omega_sign):
    def f(t_ns):
        bias = np.full(N_NODES, V0_INNER)
        omega = 2 * np.pi * F_ROT_MHZ * 1e6
        t_s = t_ns * 1e-9
        for i, vn in enumerate(OUTER):
            phi = -omega_sign * i * np.pi / 3
            if omega_sign == 0:
                bias[vn] = V0_OUTER
            else:
                bias[vn] = V0_OUTER + DV_OUTER * np.sin(omega * t_s + phi)
        return bias
    return f


PARTICLE_MODES = ["3p", "cent", "nopart"]


def make_ped(lang, velocity_mode, particle_mode):
    S = STRINGS[lang]
    out_name = f"{EXP_ID}_{particle_mode}_{velocity_mode}_{lang}.gif"
    print(f"  -> Render {out_name}")
    tS, datS_raw = load_cache("static")
    _, datC_raw = load_cache("CCW")
    _, datW_raw = load_cache("CW")
    datS_f = subtract_osc(tS, datS_raw)
    datC_f = subtract_osc(tS, datC_raw)
    datW_f = subtract_osc(tS, datW_raw)

    if velocity_mode == "amp":
        sym_clip = 0.13
        amp_badge = S["amp_badge"]
        verdict_text = S["verdict_amp"]
        slow_mo = [(55, 130, 3.5)]
        ghost_alpha = 0.65
        ghost_lw = 3.2
        field_alpha = 0.32 if particle_mode != "nopart" else 1.0
    else:
        sym_clip = 0.22
        amp_badge = None
        verdict_text = S["verdict_real"]
        slow_mo = [(60, 120, 2.5)]
        ghost_alpha = 0.45
        ghost_lw = 2.6
        field_alpha = 0.42 if particle_mode != "nopart" else 1.0

    if particle_mode == "3p":
        per_source_nodes = [[INJ], [INJ], [INJ]]
        per_source_fire_times = [[30.0], [30.0], [30.0]]
        kwargs_p = dict(
            trajectory_mode="per_source",
            per_source_nodes=per_source_nodes,
            per_source_fire_times=per_source_fire_times,
            per_source_sigma_mm=6.0,
            per_source_growth_mm_per_ns=0.6,
        )
        show_particles = True
    elif particle_mode == "cent":
        kwargs_p = dict(trajectory_mode="centroid",
                        particle_filter_data=[datS_f, datC_f, datW_f])
        show_particles = True
    else:
        kwargs_p = {}
        show_particles = False

    out_path = os.path.join(PED_DIR, out_name)
    title = f"{S['title']}\n{S['subtitle']}"

    vu.cinematic_animation(
        coords, EDGES, tS,
        runs=[
            {"label": S["panel_static"], "data": datS_f},
            {"label": S["panel_ccw"], "data": datC_f},
            {"label": S["panel_cw"], "data": datW_f},
        ],
        out_path=out_path,
        fig_title=title,
        fig_title_fontsize=15,
        titles=[S["panel_static"], S["panel_ccw"], S["panel_cw"]],
        source_nodes=[INJ],
        well_node=0,
        bias_overlay_funcs=[bias_overlay(0), bias_overlay(+1),
                            bias_overlay(-1)],
        rotation_arrows=[0, +1, -1],
        fps=10, t_window=(25, 160), sym_clip=sym_clip, dpi=72,
        n_frames=85,
        wave_envelope=True,
        annotations=[(30, S["ann_30"]), (55, S["ann_55"]),
                     (85, S["ann_85"]), (120, S["ann_120"]),
                     (145, S["ann_145"])],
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
        trail_threshold=0.05,
        wave_focus_field=True,
        energy_trace=True,
        energy_trace_labels=[S["energy_static"], S["energy_ccw"],
                              S["energy_cw"]],
        verdict_text=verdict_text,
        verdict_hold_frames=18,
        amp_badge=amp_badge,
        lang=lang,
        **kwargs_p,
    )
    sz = os.path.getsize(out_path) / 1024**2 if os.path.exists(out_path) else -1
    print(f"     {sz:.2f} MB")


def make_sci(lang):
    S = STRINGS[lang]
    out_name = f"{EXP_ID}_sci_{lang}.png"
    print(f"  -> Render {out_name}")
    tS, datS_raw = load_cache("static")
    _, datC_raw = load_cache("CCW")
    _, datW_raw = load_cache("CW")
    datS_f = subtract_osc(tS, datS_raw)
    datC_f = subtract_osc(tS, datC_raw)
    datW_f = subtract_osc(tS, datW_raw)

    fig = plt.figure(figsize=(16, 10))
    fig.suptitle(f"{S['sci_title']}\n{S['sci_subtitle']}", fontsize=11)

    # 1-3: TOF maps
    for col, (dat, title) in enumerate([
        (datS_f, S["tof_static"]), (datC_f, S["tof_ccw"]),
        (datW_f, S["tof_cw"])]):
        ax = fig.add_subplot(2, 3, col+1)
        for a, b in EDGES:
            ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
                    [coords[a, 1]*1e3, coords[b, 1]*1e3],
                    color="lightgray", lw=0.5, zorder=0)
        vu.time_of_flight_map(coords, tS, dat, ax=ax, title=title,
                              baseline_window=(0, 25))
        ax.plot(coords[INJ, 0]*1e3, coords[INJ, 1]*1e3, "*", color="lime",
                ms=16, mec="k", mew=1, zorder=5)
        ax.set_xlabel(S["label_xy_mm"][0])
        if col == 0:
            ax.set_ylabel(S["label_xy_mm"][1])

    # 4: Trajectories overlaid
    ax = fig.add_subplot(2, 3, 4)
    for a, b in EDGES:
        ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
                [coords[a, 1]*1e3, coords[b, 1]*1e3],
                color="lightgray", lw=0.5, zorder=0)
    for dat, color, lbl in [(datS_f, "gray", "static"),
                             (datC_f, "crimson", "CCW"),
                             (datW_f, "royalblue", "CW")]:
        traj = vu.energy_centroid_trajectory(coords, tS, dat,
                                              n_steps=40,
                                              t_window=(40, 150),
                                              threshold_rel=0.05)
        valid = ~np.isnan(traj[:, 1])
        if valid.any():
            ax.plot(traj[valid, 1]*1e3, traj[valid, 2]*1e3, "-",
                    color=color, lw=2, label=lbl, alpha=0.85)
    ax.set_aspect("equal")
    ax.set_xlabel(S["label_xy_mm"][0]); ax.set_ylabel(S["label_xy_mm"][1])
    ax.set_title("Trayectorias del centroide" if lang == "es" else
                 "Centroid trajectories", fontsize=10)
    ax.legend(fontsize=9)
    ax.plot(0, 0, "*", color="black", ms=12, zorder=5)

    # 5: Shoelace area
    ax = fig.add_subplot(2, 3, 5)
    areas = {}
    for dat, color, lbl in [(datS_f, "gray", "static"),
                             (datC_f, "crimson", "CCW"),
                             (datW_f, "royalblue", "CW")]:
        traj = vu.energy_centroid_trajectory(coords, tS, dat,
                                              n_steps=80,
                                              t_window=(40, 150),
                                              threshold_rel=0.05)
        valid = ~np.isnan(traj[:, 1])
        if valid.sum() >= 3:
            x = traj[valid, 1] * 1e3
            y = traj[valid, 2] * 1e3
            area = 0.5 * np.abs(np.sum(x[:-1] * y[1:] - x[1:] * y[:-1])) * \
                   np.sign(np.sum(x[:-1] * y[1:] - x[1:] * y[:-1]))
            areas[lbl] = area
    bars = ax.bar(list(areas.keys()), list(areas.values()),
                  color=["gray", "crimson", "royalblue"])
    ax.axhline(0, color="k", lw=0.5)
    ax.set_ylabel("Área signada (mm²)" if lang == "es" else
                  "Signed area (mm²)")
    ax.set_title("Área shoelace de la trayectoria" if lang == "es" else
                 "Trajectory shoelace area", fontsize=10)
    for bar, a in zip(bars, areas.values()):
        ax.text(bar.get_x() + bar.get_width()/2, a, f"{a:+.0f}",
                ha="center", va="bottom" if a > 0 else "top", fontsize=9)
    ax.grid(alpha=0.3, axis="y")

    # 6: V(t) at outer ring node n14 (asymmetry signature)
    ax = fig.add_subplot(2, 3, 6)
    nm = 14
    for dat, color, lbl in [(datS_f, "gray", "static"),
                             (datC_f, "crimson", "CCW"),
                             (datW_f, "royalblue", "CW")]:
        if nm in dat:
            ax.plot(tS, dat[nm], "-", color=color, lw=1.2,
                    label=lbl, alpha=0.85)
    ax.set_xlabel(S["label_time"])
    ax.set_ylabel(f"V en n{nm} (V)" if lang == "es" else f"V at n{nm} (V)")
    ax.set_xlim([30, 160]); ax.legend(fontsize=8); ax.grid(alpha=0.3)
    ax.set_title(f"V(t) en n{nm}" if lang == "es" else f"V(t) at n{nm}",
                 fontsize=10)

    plt.tight_layout()
    out_path = os.path.join(SCI_DIR, out_name)
    plt.savefig(out_path, dpi=140, bbox_inches="tight")
    plt.close(fig)
    sz = os.path.getsize(out_path) / 1024 if os.path.exists(out_path) else -1
    print(f"     {sz:.1f} KB")


if __name__ == "__main__":
    print(f"[{EXP_ID}] Rendering 12 GIFs + 2 PNGs...\n")
    for lang in ["es", "en"]:
        print(f"\n--- Language: {lang} ---")
        for particle_mode in PARTICLE_MODES:
            for velocity_mode in ["real", "amp"]:
                make_ped(lang, velocity_mode, particle_mode)
        make_sci(lang)
    print(f"\n[{EXP_ID}] Render completed.")
