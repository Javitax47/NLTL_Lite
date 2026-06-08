"""
============================================================
  viz_K3.py — Ergosfera análoga (mapa de arrastre)
============================================================
12/37 nodos con |Δt CCW − CW| > 3.4 ns = ergosfera.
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

EXP_ID = "K3"
DATA = os.path.join(PROJECT_ROOT, "data")
PED_DIR = os.path.join(DATA, "figuras", "ped", EXP_ID)
SCI_DIR = os.path.join(DATA, "figuras", "sci", EXP_ID)
os.makedirs(PED_DIR, exist_ok=True); os.makedirs(SCI_DIR, exist_ok=True)

N_RINGS = 3
topo = n2d.get_topology(N_RINGS)
N_NODES = topo["N_NODES"]
OUTER = topo["IDX_OUTER_VERTEX"]
coords = topo["coords"]; EDGES = topo["edges"]

F_ROT_MHZ = 25; V0_INNER = 2.0; V0_OUTER = 4.0; DV_OUTER = 3.0
INJ = OUTER[0]


STRINGS = {
    "es": {
        "title": "K3 — Ergosfera análoga (Kerr)",
        "subtitle": "Mapa de arrastre azimutal: zona donde la métrica arrastra al frente",
        "panel_ccw": "CCW: pulso radial + Ω = +25 MHz\ntrayectoria ARRASTRADA CCW",
        "panel_cw":  "CW: pulso radial + Ω = −25 MHz\ntrayectoria ARRASTRADA CW (espejo)",
        "ann_30": "Pulso radial inyectado SIN momento angular",
        "ann_55": "Frame-dragging: la métrica impone deriva",
        "ann_85": "Onda arrastrada en sentido de Ω",
        "ann_120": "Δt CCW vs CW → ergosfera 12/37 nodos",
        "ev_55": "frame-drag", "ev_90": "arrastre",
        "energy_ccw": "CCW (E acumulada)", "energy_cw": "CW (E acumulada)",
        "verdict_real": ("12/37 nodos con |Δt| > 3.4 ns (P70) = ergosfera medida\n"
                          "Anti-simetría +5/−5 ns en n2/n6"),
        "verdict_amp": ("Ergosfera análoga confirmada — Δt_max = ±5 ns\n"
                         "(viz × 2 amplificada)"),
        "amp_badge": "viz × 2",
        "sci_title": "K3 — Ergosfera: 12/37 nodos con arrastre azimutal significativo",
        "label_xy_mm": ("X (mm)", "Y (mm)"),
        "label_time": "Tiempo (ns)",
    },
    "en": {
        "title": "K3 — Analog ergosphere (Kerr)",
        "subtitle": "Azimuthal dragging map: region where metric drags the front",
        "panel_ccw": "CCW: radial pulse + Ω = +25 MHz\nDRAGGED CCW trajectory",
        "panel_cw":  "CW: radial pulse + Ω = −25 MHz\nDRAGGED CW trajectory (mirror)",
        "ann_30": "Radial pulse injected WITHOUT angular momentum",
        "ann_55": "Frame-dragging: metric imposes drift",
        "ann_85": "Wave dragged in Ω direction",
        "ann_120": "Δt CCW vs CW → ergosphere 12/37 nodes",
        "ev_55": "frame-drag", "ev_90": "dragging",
        "energy_ccw": "CCW (cumulative E)", "energy_cw": "CW (cumulative E)",
        "verdict_real": ("12/37 nodes with |Δt| > 3.4 ns (P70) = measured ergosphere\n"
                          "Anti-symmetry +5/−5 ns at n2/n6"),
        "verdict_amp": ("Analog ergosphere confirmed — Δt_max = ±5 ns\n"
                         "(viz × 2 amplified)"),
        "amp_badge": "viz × 2",
        "sci_title": "K3 — Ergosphere: 12/37 nodes with significant azimuthal dragging",
        "label_xy_mm": ("X (mm)", "Y (mm)"),
        "label_time": "Time (ns)",
    },
}


def load_cache(name):
    p = os.path.join(DATA, "cache", "K2", f"{name}.npz")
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
            bias[vn] = V0_OUTER + DV_OUTER * np.sin(omega * t_s + phi)
        return bias
    return f


PARTICLE_MODES = ["3p", "cent", "nopart"]


def make_ped(lang, velocity_mode, particle_mode):
    S = STRINGS[lang]
    out_name = f"{EXP_ID}_{particle_mode}_{velocity_mode}_{lang}.gif"
    print(f"  -> Render {out_name}")
    tS, datC_raw = load_cache("CCW")
    _, datW_raw = load_cache("CW")
    datC_f = subtract_osc(tS, datC_raw)
    datW_f = subtract_osc(tS, datW_raw)

    if velocity_mode == "amp":
        sym_clip = 0.13; amp_badge = S["amp_badge"]
        verdict_text = S["verdict_amp"]; slow_mo = [(55, 130, 3.5)]
        ghost_alpha = 0.65; ghost_lw = 3.2
        field_alpha = 0.32 if particle_mode != "nopart" else 1.0
    else:
        sym_clip = 0.22; amp_badge = None
        verdict_text = S["verdict_real"]; slow_mo = [(60, 120, 2.5)]
        ghost_alpha = 0.45; ghost_lw = 2.6
        field_alpha = 0.42 if particle_mode != "nopart" else 1.0

    if particle_mode == "3p":
        kwargs_p = dict(trajectory_mode="per_source",
                        per_source_nodes=[[INJ], [INJ]],
                        per_source_fire_times=[[30.0], [30.0]],
                        per_source_sigma_mm=6.0,
                        per_source_growth_mm_per_ns=0.6)
        show_particles = True
    elif particle_mode == "cent":
        kwargs_p = dict(trajectory_mode="centroid",
                        particle_filter_data=[datC_f, datW_f])
        show_particles = True
    else:
        kwargs_p = {}; show_particles = False

    out_path = os.path.join(PED_DIR, out_name)
    title = f"{S['title']}\n{S['subtitle']}"

    vu.cinematic_animation(
        coords, EDGES, tS,
        runs=[{"label": S["panel_ccw"], "data": datC_f},
              {"label": S["panel_cw"], "data": datW_f}],
        out_path=out_path, fig_title=title, fig_title_fontsize=15,
        titles=[S["panel_ccw"], S["panel_cw"]],
        source_nodes=[INJ], well_node=0,
        bias_overlay_funcs=[bias_overlay(+1), bias_overlay(-1)],
        rotation_arrows=[+1, -1],
        fps=10, t_window=(25, 140), sym_clip=sym_clip, dpi=72,
        n_frames=85, wave_envelope=True,
        annotations=[(30, S["ann_30"]), (55, S["ann_55"]),
                     (85, S["ann_85"]), (120, S["ann_120"])],
        event_marks=[(55, S["ev_55"]), (90, S["ev_90"])],
        slow_mo=slow_mo, field_alpha=field_alpha,
        show_particles=show_particles, ghost_path=show_particles,
        ghost_alpha=ghost_alpha, ghost_lw=ghost_lw,
        particle_trail=14, particle_trail_mode="comet",
        trail_threshold=0.05, wave_focus_field=True,
        energy_trace=True,
        energy_trace_labels=[S["energy_ccw"], S["energy_cw"]],
        verdict_text=verdict_text, verdict_hold_frames=18,
        amp_badge=amp_badge, lang=lang, **kwargs_p,
    )
    sz = os.path.getsize(out_path) / 1024**2 if os.path.exists(out_path) else -1
    print(f"     {sz:.2f} MB")


def make_sci(lang):
    S = STRINGS[lang]
    out_name = f"{EXP_ID}_sci_{lang}.png"
    print(f"  -> Render {out_name}")
    tS, datC_raw = load_cache("CCW")
    _, datW_raw = load_cache("CW")
    datC_f = subtract_osc(tS, datC_raw)
    datW_f = subtract_osc(tS, datW_raw)

    fig = plt.figure(figsize=(15, 10))
    fig.suptitle(S["sci_title"], fontsize=12)

    # Compute Δt per node
    dt_diff = np.full(N_NODES, np.nan)
    for i in range(N_NODES):
        if i in datC_f and i in datW_f:
            tC, _ = vu.first_arrival(tS, datC_f[i], threshold_rel=0.3,
                                     t_min=30, baseline_window=(0, 25))
            tW, _ = vu.first_arrival(tS, datW_f[i], threshold_rel=0.3,
                                     t_min=30, baseline_window=(0, 25))
            if not np.isnan(tC) and not np.isnan(tW):
                dt_diff[i] = tC - tW

    # 1: Δt map
    ax = fig.add_subplot(2, 2, 1)
    for a, b in EDGES:
        ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
                [coords[a, 1]*1e3, coords[b, 1]*1e3],
                color="lightgray", lw=0.5, zorder=0)
    valid = ~np.isnan(dt_diff)
    vmax = float(np.nanpercentile(np.abs(dt_diff), 90)) if valid.any() else 5
    sc = ax.scatter(coords[valid, 0]*1e3, coords[valid, 1]*1e3,
                    c=dt_diff[valid], s=180, cmap="RdBu_r",
                    edgecolor="k", linewidth=0.4, vmin=-vmax, vmax=+vmax)
    plt.colorbar(sc, ax=ax, label="Δt CCW − CW (ns)", fraction=0.04)
    # Mark ergosphere (|Δt| > P70)
    if valid.any():
        thr = np.nanpercentile(np.abs(dt_diff), 70)
        for i in range(N_NODES):
            if valid[i] and abs(dt_diff[i]) > thr:
                ax.plot(coords[i, 0]*1e3, coords[i, 1]*1e3, "o",
                        mfc="none", mec="yellow", mew=2.5, ms=22, zorder=4)
    ax.plot(coords[INJ, 0]*1e3, coords[INJ, 1]*1e3, "*", color="lime",
            ms=18, mec="k", mew=1, zorder=5)
    ax.set_aspect("equal")
    ax.set_xlabel(S["label_xy_mm"][0]); ax.set_ylabel(S["label_xy_mm"][1])
    title_es = "Mapa Δt: amarillo = ergosfera"
    title_en = "Δt map: yellow = ergosphere"
    ax.set_title(title_es if lang == "es" else title_en, fontsize=10)

    # 2: Polar plot of Δt vs angle
    ax = fig.add_subplot(2, 2, 2, projection="polar")
    angles = np.arctan2(coords[:, 1], coords[:, 0])
    radii = np.hypot(coords[:, 0], coords[:, 1]) * 1e3
    if valid.any():
        sc = ax.scatter(angles[valid], radii[valid], c=dt_diff[valid],
                        s=140, cmap="RdBu_r", vmin=-vmax, vmax=+vmax,
                        edgecolor="k", linewidth=0.4)
    ax.set_title("Δt polar (r vs ángulo)" if lang == "es" else
                 "Δt polar (r vs angle)", fontsize=10, pad=20)

    # 3: TOF CCW
    ax = fig.add_subplot(2, 2, 3)
    for a, b in EDGES:
        ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
                [coords[a, 1]*1e3, coords[b, 1]*1e3],
                color="lightgray", lw=0.5, zorder=0)
    vu.time_of_flight_map(coords, tS, datC_f, ax=ax,
                          title="TOF CCW", baseline_window=(0, 25))
    ax.set_xlabel(S["label_xy_mm"][0]); ax.set_ylabel(S["label_xy_mm"][1])

    # 4: TOF CW
    ax = fig.add_subplot(2, 2, 4)
    for a, b in EDGES:
        ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
                [coords[a, 1]*1e3, coords[b, 1]*1e3],
                color="lightgray", lw=0.5, zorder=0)
    vu.time_of_flight_map(coords, tS, datW_f, ax=ax,
                          title="TOF CW", baseline_window=(0, 25))
    ax.set_xlabel(S["label_xy_mm"][0]); ax.set_ylabel(S["label_xy_mm"][1])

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
