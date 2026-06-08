"""
============================================================
  viz_S1.py — Schwarzschild estático 2D
============================================================

14 outputs por experimento. Pregunta física: ¿el gradiente radial
de bias crea un pozo donde la propagación se ralentiza?

Resultados clave:
  - Ralentización en pozo: 1.11x
  - Aceleración saliendo: 0.65x (slingshot)
  - Focusing en centro: +13%
"""

import os
import sys
import numpy as np
import matplotlib.pyplot as plt

PROJECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, PROJECT_ROOT)
sys.path.insert(0, os.path.join(PROJECT_ROOT, "sims", "lib"))

import topology as n2d
import viz as vu

vu.setup_plot_style()

EXP_ID = "S1"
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

INJ = OUTER[0]
OPP = OUTER[3]
CAMINO_DIAM = [INJ, 7, 1, 0, 4, 10, OPP]


STRINGS = {
    "es": {
        "title": "S1 — Pozo gravitacional análogo (Schwarzschild)",
        "subtitle": "El pulso se ralentiza al cruzar el pozo central",
        "panel_uniforme": "Bias UNIFORME 2 V\n(referencia: pulso cruza recto)",
        "panel_schwarz":  "Bias SCHWARZSCHILD\n(centro 0 V, perímetro 8 V)",
        "ann_20": "Pulso 2 V inyectado en n19 (vertex exterior 0°)",
        "ann_50": "Cruzando ring-2: en Schwarzschild se ralentiza",
        "ann_75": "En r = 0: ralentización máxima 1.11×",
        "ann_110": "Saliendo: slingshot 0.65× (más rápido)",
        "ann_140": "Llegada a n22: focusing +13 % en Schwarzschild",
        "ev_50": "ring-2",
        "ev_75": "centro",
        "ev_110": "salida",
        "verdict_real": ("Ralentización en pozo 1.11×   /   "
                          "focusing en centro +13 %\nHorizonte BH estático "
                          "detectable"),
        "verdict_amp": ("Δt₍cruce₎ = +0.8 ns en Schwarzschild vs uniforme\n"
                         "(viz amplificada × 2 — diferencia real subtle)"),
        "amp_badge": "viz × 2 (clip onda)",
        "energy_uniforme": "Uniforme (E acumulada)",
        "energy_schwarz": "Schwarzschild (E acumulada)",
        "sci_title": "S1 — Schwarzschild estático: pozo gravitacional análogo",
        "sci_subtitle": ("Bias uniforme 2 V vs Schwarzschild (0–8 V radial). "
                          "Pulso 2 V en n19 → n22 diametral"),
        "label_time": "Tiempo (ns)",
        "label_xy_mm": ("X (mm)", "Y (mm)"),
        "tof_uniforme": "TOF llegada — uniforme",
        "tof_schwarz": "TOF llegada — Schwarzschild",
        "spacetime_unif": "Spacetime diametral — uniforme",
        "spacetime_schw": "Spacetime diametral — Schwarzschild",
        "diff_arrival": "Δt llegada (Schwarzschild − uniforme)",
        "label_v_volt": "V (V)",
    },
    "en": {
        "title": "S1 — Analog gravitational well (Schwarzschild)",
        "subtitle": "The pulse slows down as it crosses the central well",
        "panel_uniforme": "UNIFORM bias 2 V\n(reference: pulse crosses straight)",
        "panel_schwarz":  "SCHWARZSCHILD bias\n(center 0 V, perimeter 8 V)",
        "ann_20": "Pulse 2 V injected at n19 (outer vertex 0°)",
        "ann_50": "Crossing ring-2: Schwarzschild slows it",
        "ann_75": "At r = 0: maximum slowdown 1.11×",
        "ann_110": "Exiting: slingshot 0.65× (faster)",
        "ann_140": "Reaching n22: focusing +13 % in Schwarzschild",
        "ev_50": "ring-2",
        "ev_75": "center",
        "ev_110": "exit",
        "verdict_real": ("Slowdown in well 1.11×   /   "
                          "focusing at center +13 %\nStatic BH horizon "
                          "detected"),
        "verdict_amp": ("Δt₍crossing₎ = +0.8 ns Schwarzschild vs uniform\n"
                         "(viz amplified × 2 — real difference is subtle)"),
        "amp_badge": "viz × 2 (wave clip)",
        "energy_uniforme": "Uniform (cumulative E)",
        "energy_schwarz": "Schwarzschild (cumulative E)",
        "sci_title": "S1 — Static Schwarzschild: analog gravitational well",
        "sci_subtitle": ("Uniform 2 V vs Schwarzschild (0–8 V radial) bias. "
                          "Pulse 2 V at n19 → n22 diametral"),
        "label_time": "Time (ns)",
        "label_xy_mm": ("X (mm)", "Y (mm)"),
        "tof_uniforme": "TOF arrival — uniform",
        "tof_schwarz": "TOF arrival — Schwarzschild",
        "spacetime_unif": "Diametral spacetime — uniform",
        "spacetime_schw": "Diametral spacetime — Schwarzschild",
        "diff_arrival": "Δt arrival (Schwarzschild − uniform)",
        "label_v_volt": "V (V)",
    },
}


def load_cache(name):
    p = os.path.join(DATA, "cache", EXP_ID, f"{name}.npz")
    if not os.path.exists(p):
        raise FileNotFoundError(p)
    return vu.load_run(p)


def bias_overlay_uniforme():
    def f(t_ns):
        return np.full(N_NODES, 2.0)
    return f


def bias_overlay_schwarz():
    """Pozo Schwarzschild radial — bias estático según r."""
    def f(t_ns):
        bias = np.zeros(N_NODES)
        for i in range(N_NODES):
            r = float(np.hypot(coords[i, 0], coords[i, 1])) * 1e3  # mm
            if r < 1.0:        # centro
                bias[i] = 0.0
            elif r < 10.0:     # ring-1
                bias[i] = 1.0
            elif r < 14.5:     # ring-2 mid
                bias[i] = 2.0
            elif r < 17.0:     # ring-2 vertex
                bias[i] = 3.0
            elif r < 22.0:     # ring-3 mid
                bias[i] = 6.0
            else:              # ring-3 vertex
                bias[i] = 8.0
        return bias
    return f


# ============================================================
#   Energy at exit node
# ============================================================

def integrate_energy_at(time_ns, v, t_window=(30, 200)):
    mask = (time_ns >= t_window[0]) & (time_ns <= t_window[1])
    dt = time_ns[1] - time_ns[0]
    return float(np.sum(v[mask] ** 2) * dt)


PARTICLE_MODES = ["3p", "cent", "nopart"]


def make_ped(lang, velocity_mode, particle_mode):
    S = STRINGS[lang]
    out_name = f"{EXP_ID}_{particle_mode}_{velocity_mode}_{lang}.gif"
    print(f"  -> Render {out_name}")
    tU, datU = load_cache("uniforme")
    tS, datS = load_cache("schwarzschild")

    if velocity_mode == "amp":
        sym_clip = 0.35  # tighter so wave pops
        amp_badge = S["amp_badge"]
        verdict_text = S["verdict_amp"]
        slow_mo = [(60, 130, 3.5)]
        ghost_alpha = 0.55
        ghost_lw = 3.0
        field_alpha = 0.40 if particle_mode != "nopart" else 1.0
    else:
        sym_clip = 0.6
        amp_badge = None
        verdict_text = S["verdict_real"]
        slow_mo = [(60, 120, 2.5)]
        ghost_alpha = 0.40
        ghost_lw = 2.4
        field_alpha = 0.55 if particle_mode != "nopart" else 1.0

    if particle_mode == "3p":
        # Sólo 1 fuente en S1 → "3p" = 1 partícula por panel (per_source con
        # un solo node). El nombre "3p" se mantiene por consistencia con
        # otros experimentos.
        per_source_nodes = [[INJ], [INJ]]
        per_source_fire_times = [[30.0], [30.0]]
        kwargs_p = dict(
            trajectory_mode="per_source",
            per_source_nodes=per_source_nodes,
            per_source_fire_times=per_source_fire_times,
            per_source_sigma_mm=6.0,
            per_source_growth_mm_per_ns=0.6,
        )
        show_particles = True
    elif particle_mode == "cent":
        kwargs_p = dict(trajectory_mode="centroid")
        show_particles = True
    else:
        kwargs_p = {}
        show_particles = False

    out_path = os.path.join(PED_DIR, out_name)
    title = f"{S['title']}\n{S['subtitle']}"

    vu.cinematic_animation(
        coords, EDGES, tU,
        runs=[
            {"label": S["panel_uniforme"], "data": datU},
            {"label": S["panel_schwarz"], "data": datS},
        ],
        out_path=out_path,
        fig_title=title,
        fig_title_fontsize=15,
        titles=[S["panel_uniforme"], S["panel_schwarz"]],
        source_nodes=[INJ],
        receiver_nodes=[OPP],
        well_node=0,
        bias_overlay_funcs=[bias_overlay_uniforme(),
                            bias_overlay_schwarz()],
        fps=10, t_window=(15, 180), sym_clip=sym_clip, dpi=72,
        n_frames=85,
        annotations=[
            (20, S["ann_20"]),
            (50, S["ann_50"]),
            (75, S["ann_75"]),
            (110, S["ann_110"]),
            (140, S["ann_140"]),
        ],
        event_marks=[(50, S["ev_50"]), (75, S["ev_75"]),
                     (110, S["ev_110"])],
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
        wave_envelope=True,
        energy_trace=True,
        energy_trace_labels=[S["energy_uniforme"], S["energy_schwarz"]],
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
    tU, datU = load_cache("uniforme")
    tS, datS = load_cache("schwarzschild")

    fig = plt.figure(figsize=(15, 10))
    fig.suptitle(f"{S['sci_title']}\n{S['sci_subtitle']}", fontsize=11)

    # (1) TOF uniforme
    ax = fig.add_subplot(2, 3, 1)
    for a, b in EDGES:
        ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
                [coords[a, 1]*1e3, coords[b, 1]*1e3],
                color="lightgray", lw=0.5, zorder=0)
    vu.time_of_flight_map(coords, tU, datU, ax=ax, title=S["tof_uniforme"],
                          baseline_window=(0, 18))
    ax.plot(coords[INJ, 0]*1e3, coords[INJ, 1]*1e3, "*", color="lime",
            ms=18, mec="k", mew=1, zorder=5)
    ax.plot(coords[OPP, 0]*1e3, coords[OPP, 1]*1e3, "s", color="dodgerblue",
            ms=14, mec="k", mew=1, zorder=5)
    ax.set_xlabel(S["label_xy_mm"][0]); ax.set_ylabel(S["label_xy_mm"][1])

    # (2) TOF schwarzschild
    ax = fig.add_subplot(2, 3, 2)
    for a, b in EDGES:
        ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
                [coords[a, 1]*1e3, coords[b, 1]*1e3],
                color="lightgray", lw=0.5, zorder=0)
    vu.time_of_flight_map(coords, tS, datS, ax=ax, title=S["tof_schwarz"],
                          baseline_window=(0, 18))
    ax.plot(coords[INJ, 0]*1e3, coords[INJ, 1]*1e3, "*", color="lime",
            ms=18, mec="k", mew=1, zorder=5)
    ax.plot(coords[OPP, 0]*1e3, coords[OPP, 1]*1e3, "s", color="dodgerblue",
            ms=14, mec="k", mew=1, zorder=5)
    ax.set_xlabel(S["label_xy_mm"][0]); ax.set_ylabel(S["label_xy_mm"][1])

    # (3) Diff Δt
    ax = fig.add_subplot(2, 3, 3)
    for a, b in EDGES:
        ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
                [coords[a, 1]*1e3, coords[b, 1]*1e3],
                color="lightgray", lw=0.5, zorder=0)
    # Compute Δt per node
    dt_diff = np.full(N_NODES, np.nan)
    for i in range(N_NODES):
        if i in datU and i in datS:
            tU_arr, _ = vu.first_arrival(tU, datU[i], threshold_rel=0.3,
                                         t_min=20, baseline_window=(0, 18))
            tS_arr, _ = vu.first_arrival(tS, datS[i], threshold_rel=0.3,
                                         t_min=20, baseline_window=(0, 18))
            if not np.isnan(tU_arr) and not np.isnan(tS_arr):
                dt_diff[i] = tS_arr - tU_arr
    valid = ~np.isnan(dt_diff)
    if valid.any():
        vmax = float(np.nanpercentile(np.abs(dt_diff), 95))
        sc = ax.scatter(coords[valid, 0]*1e3, coords[valid, 1]*1e3,
                        c=dt_diff[valid], s=160, cmap="RdBu_r",
                        edgecolor="k", linewidth=0.4,
                        vmin=-vmax, vmax=+vmax)
        if (~valid).any():
            ax.scatter(coords[~valid, 0]*1e3, coords[~valid, 1]*1e3,
                       c="lightgray", s=120, edgecolor="k", linewidth=0.3)
        plt.colorbar(sc, ax=ax, label=S["diff_arrival"], fraction=0.04)
    ax.plot(coords[INJ, 0]*1e3, coords[INJ, 1]*1e3, "*", color="lime",
            ms=18, mec="k", mew=1, zorder=5)
    ax.plot(coords[OPP, 0]*1e3, coords[OPP, 1]*1e3, "s", color="dodgerblue",
            ms=14, mec="k", mew=1, zorder=5)
    ax.set_aspect("equal")
    ax.set_xlabel(S["label_xy_mm"][0]); ax.set_ylabel(S["label_xy_mm"][1])
    ax.set_title(S["diff_arrival"], fontsize=9)

    # (4) Spacetime uniforme (diametral)
    ax = fig.add_subplot(2, 3, 4)
    vu.spacetime_diagram(tU, datU, CAMINO_DIAM, ax=ax,
                         title=S["spacetime_unif"], t_max=180,
                         labels=[f"n{n}" for n in CAMINO_DIAM])

    # (5) Spacetime schwarzschild
    ax = fig.add_subplot(2, 3, 5)
    vu.spacetime_diagram(tS, datS, CAMINO_DIAM, ax=ax,
                         title=S["spacetime_schw"], t_max=180,
                         labels=[f"n{n}" for n in CAMINO_DIAM])

    # (6) V(t) en n0 (centro) — focusing
    ax = fig.add_subplot(2, 3, 6)
    ax.plot(tU, datU[0], "-", color="gray", lw=1.5,
            label=S["energy_uniforme"], alpha=0.85)
    ax.plot(tS, datS[0], "-", color="crimson", lw=1.5,
            label=S["energy_schwarz"], alpha=0.85)
    ax.set_xlabel(S["label_time"])
    ax.set_ylabel(S["label_v_volt"] + " — n0 (centro)")
    ax.set_xlim([15, 180])
    ax.legend(fontsize=8); ax.grid(alpha=0.3)
    ax.set_title("V(t) en n0 (centro)", fontsize=9)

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
