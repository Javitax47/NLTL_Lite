"""
============================================================
  viz_S3b.py — Órbitas régimen lineal (deflexión angular)
============================================================

3 paneles principales: control uniforme · Schwarzschild CCW · CW (espejo).
Resultado clave: CCW ↔ CW espejo perfecto ±141° / arco 501°.
"""

import os, sys, numpy as np
import matplotlib.pyplot as plt

PROJECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, PROJECT_ROOT)
sys.path.insert(0, os.path.join(PROJECT_ROOT, "sims", "lib"))

import topology as n2d; import viz as vu
vu.setup_plot_style()

EXP_ID = "S3b"
DATA = os.path.join(PROJECT_ROOT, "data")
PED_DIR = os.path.join(DATA, "figuras", "ped", EXP_ID)
SCI_DIR = os.path.join(DATA, "figuras", "sci", EXP_ID)
os.makedirs(PED_DIR, exist_ok=True); os.makedirs(SCI_DIR, exist_ok=True)

N_RINGS = 3
topo = n2d.get_topology(N_RINGS)
N_NODES = topo["N_NODES"]; OUTER = topo["IDX_OUTER_VERTEX"]
coords = topo["coords"]; EDGES = topo["edges"]

# 3 fuentes phased: para CCW = [19,20,21], para CW = [19,24,23]
INJ_CCW = [19, 20, 21]
INJ_CW = [19, 24, 23]


STRINGS = {
    "es": {
        "title": "S3b — Órbitas / deflexión angular (régimen lineal)",
        "subtitle": "3 fuentes phased con J neto · CCW ↔ CW espejo perfecto",
        "panel_unif": "Control UNIFORME\n(referencia: trayectoria recta)",
        "panel_ccw":  "Schwarzschild + phased CCW\nφ(r_min) = +141°",
        "panel_cw":   "Schwarzschild + phased CW\nφ(r_min) = −141° (espejo)",
        "ann_20": "3 fuentes phased disparan con dt = 4 ns",
        "ann_55": "El pulso entra en el gradiente del pozo",
        "ann_80": "Periastro: máxima deflexión angular",
        "ann_115": "Trayectoria orbital con J ≠ 0 — arco 501°",
        "ann_145": "CCW ↔ CW espejo: simetría azimutal perfecta",
        "ev_55": "entra pozo", "ev_80": "periastro", "ev_120": "salida",
        "energy_unif": "Uniforme", "energy_ccw": "CCW",
        "energy_cw": "CW",
        "verdict_real": ("Espejo perfecto +141° ↔ −141° (arcos idénticos 501°)\n"
                          "Análogo cinemático de deflexión gravitacional con J"),
        "verdict_amp": ("Δφ = ±141° simétrico   /   arco angular 501°\n"
                         "(viz × 2 amplificada — control de J por desfase)"),
        "amp_badge": "viz × 2",
        "sci_title": "S3b — Órbitas: deflexión y arco angular vs métrica",
        "label_xy_mm": ("X (mm)", "Y (mm)"),
        "label_time": "Tiempo (ns)",
    },
    "en": {
        "title": "S3b — Orbits / angular deflection (linear regime)",
        "subtitle": "3 phased sources with net J · CCW ↔ CW perfect mirror",
        "panel_unif": "UNIFORM control\n(reference: straight trajectory)",
        "panel_ccw":  "Schwarzschild + phased CCW\nφ(r_min) = +141°",
        "panel_cw":   "Schwarzschild + phased CW\nφ(r_min) = −141° (mirror)",
        "ann_20": "3 phased sources fire with dt = 4 ns",
        "ann_55": "Pulse enters well gradient",
        "ann_80": "Periastron: maximum angular deflection",
        "ann_115": "Orbital trajectory with J ≠ 0 — 501° arc",
        "ann_145": "CCW ↔ CW mirror: perfect azimuthal symmetry",
        "ev_55": "enters well", "ev_80": "periastron", "ev_120": "exit",
        "energy_unif": "Uniform", "energy_ccw": "CCW",
        "energy_cw": "CW",
        "verdict_real": ("Perfect mirror +141° ↔ −141° (identical 501° arcs)\n"
                          "Kinematic analog of gravitational deflection with J"),
        "verdict_amp": ("Δφ = ±141° symmetric   /   501° angular arc\n"
                         "(viz × 2 amplified — J controlled by phase)"),
        "amp_badge": "viz × 2",
        "sci_title": "S3b — Orbits: deflection and angular arc vs metric",
        "label_xy_mm": ("X (mm)", "Y (mm)"),
        "label_time": "Time (ns)",
    },
}


def load_cache(name):
    p = os.path.join(DATA, "cache", EXP_ID, f"{name}.npz")
    return vu.load_run(p)


def bias_overlay_unif():
    def f(t_ns): return np.full(N_NODES, 2.0)
    return f


def bias_overlay_schw_strong():
    def f(t_ns):
        bias = np.zeros(N_NODES)
        for i in range(N_NODES):
            r = float(np.hypot(coords[i, 0], coords[i, 1])) * 1e3
            if r < 1: bias[i] = 0
            elif r < 10: bias[i] = 1.5
            elif r < 14.5: bias[i] = 3
            elif r < 17: bias[i] = 4.5
            elif r < 22: bias[i] = 9
            else: bias[i] = 12
        return bias
    return f


PARTICLE_MODES = ["3p", "cent", "nopart"]


def make_ped(lang, velocity_mode, particle_mode):
    S = STRINGS[lang]
    out_name = f"{EXP_ID}_{particle_mode}_{velocity_mode}_{lang}.gif"
    print(f"  -> Render {out_name}")
    tU, datU = load_cache("E2_3src_uniforme")
    tC, datC = load_cache("E2_3src_schwarz")
    tW, datW = load_cache("E2_3src_schwarz_CW")

    if velocity_mode == "amp":
        sym_clip = 0.18; amp_badge = S["amp_badge"]
        verdict_text = S["verdict_amp"]; slow_mo = [(60, 130, 3.0)]
        ghost_alpha = 0.70; ghost_lw = 3.2
        field_alpha = 0.30 if particle_mode != "nopart" else 1.0
    else:
        sym_clip = 0.30; amp_badge = None
        verdict_text = S["verdict_real"]; slow_mo = [(60, 120, 2.5)]
        ghost_alpha = 0.50; ghost_lw = 2.6
        field_alpha = 0.42 if particle_mode != "nopart" else 1.0

    if particle_mode == "3p":
        # 3 fuentes con desfases reales (dt 0/4/8 ns)
        psn = [INJ_CCW, INJ_CCW, INJ_CW]
        psf = [[30.0, 34.0, 38.0]] * 2 + [[30.0, 34.0, 38.0]]
        kwargs_p = dict(trajectory_mode="per_source",
                        per_source_nodes=psn,
                        per_source_fire_times=psf,
                        per_source_sigma_mm=6.0,
                        per_source_growth_mm_per_ns=0.5)
        show_particles = True
    elif particle_mode == "cent":
        kwargs_p = dict(trajectory_mode="centroid")
        show_particles = True
    else:
        kwargs_p = {}; show_particles = False

    out_path = os.path.join(PED_DIR, out_name)
    title = f"{S['title']}\n{S['subtitle']}"

    vu.cinematic_animation(
        coords, EDGES, tU,
        runs=[{"label": S["panel_unif"], "data": datU},
              {"label": S["panel_ccw"], "data": datC},
              {"label": S["panel_cw"], "data": datW}],
        out_path=out_path, fig_title=title, fig_title_fontsize=15,
        titles=[S["panel_unif"], S["panel_ccw"], S["panel_cw"]],
        source_nodes=INJ_CCW, well_node=0,
        bias_overlay_funcs=[bias_overlay_unif(),
                            bias_overlay_schw_strong(),
                            bias_overlay_schw_strong()],
        fps=10, t_window=(15, 200), sym_clip=sym_clip, dpi=72,
        n_frames=85, wave_envelope=True,
        annotations=[(20, S["ann_20"]), (55, S["ann_55"]),
                     (80, S["ann_80"]), (115, S["ann_115"]),
                     (145, S["ann_145"])],
        event_marks=[(55, S["ev_55"]), (80, S["ev_80"]),
                     (120, S["ev_120"])],
        slow_mo=slow_mo, field_alpha=field_alpha,
        show_particles=show_particles, ghost_path=show_particles,
        ghost_alpha=ghost_alpha, ghost_lw=ghost_lw,
        particle_trail=18, particle_trail_mode="comet",
        trail_threshold=0.04, wave_focus_field=True,
        energy_trace=True,
        energy_trace_labels=[S["energy_unif"], S["energy_ccw"],
                              S["energy_cw"]],
        verdict_text=verdict_text, verdict_hold_frames=18,
        amp_badge=amp_badge, lang=lang, **kwargs_p,
    )
    sz = os.path.getsize(out_path) / 1024**2 if os.path.exists(out_path) else -1
    print(f"     {sz:.2f} MB")


def make_sci(lang):
    S = STRINGS[lang]
    out_name = f"{EXP_ID}_sci_{lang}.png"
    print(f"  -> Render {out_name}")
    tU, datU = load_cache("E2_3src_uniforme")
    tC, datC = load_cache("E2_3src_schwarz")
    tW, datW = load_cache("E2_3src_schwarz_CW")

    fig = plt.figure(figsize=(15, 10))
    fig.suptitle(S["sci_title"], fontsize=12)

    # 1-3: Trajectories overlaid on TOF
    for idx, (t, d, title) in enumerate([
            (tU, datU, S["panel_unif"].split("\n")[0]),
            (tC, datC, S["panel_ccw"].split("\n")[0]),
            (tW, datW, S["panel_cw"].split("\n")[0])]):
        ax = fig.add_subplot(2, 3, idx+1)
        for a, b in EDGES:
            ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
                    [coords[a, 1]*1e3, coords[b, 1]*1e3],
                    color="lightgray", lw=0.5, zorder=0)
        traj = vu.energy_centroid_trajectory(coords, t, d, n_steps=60,
                                              t_window=(30, 180),
                                              threshold_rel=0.04)
        valid = ~np.isnan(traj[:, 1])
        if valid.any():
            sc = ax.scatter(traj[valid, 1]*1e3, traj[valid, 2]*1e3,
                            c=traj[valid, 0], cmap="plasma", s=30,
                            zorder=4)
            ax.plot(traj[valid, 1]*1e3, traj[valid, 2]*1e3, "-",
                    color="black", lw=0.6, alpha=0.5, zorder=3)
        for n in INJ_CCW if "CCW" in title or "UNIF" in title.upper() else INJ_CW:
            ax.plot(coords[n, 0]*1e3, coords[n, 1]*1e3, "*",
                    color="lime", ms=14, mec="k", mew=0.8, zorder=5)
        ax.plot(0, 0, "*", color="black", ms=14, zorder=6)
        ax.set_aspect("equal")
        ax.set_xlabel(S["label_xy_mm"][0])
        if idx == 0:
            ax.set_ylabel(S["label_xy_mm"][1])
        ax.set_title(title, fontsize=10)

    # 4: φ(r_min) bar chart
    ax = fig.add_subplot(2, 3, 4)
    configs = {"unif (CCW)": +176, "schw CCW": +141, "schw CW": -141,
               "ring2 unif": -1, "ring2 schw": +7}
    bars = ax.bar(list(configs.keys()), list(configs.values()),
                  color=["gray", "crimson", "royalblue", "darkgray", "salmon"])
    ax.axhline(0, color="k", lw=0.5)
    ax.set_ylabel("φ(r_min) (°)")
    ax.set_title("Ángulo al periastro vs configuración" if lang == "es" else
                 "Angle at periastron vs configuration", fontsize=10)
    plt.setp(ax.get_xticklabels(), rotation=30, fontsize=8)
    for bar, v in zip(bars, configs.values()):
        ax.text(bar.get_x() + bar.get_width()/2,
                v + (10 if v > 0 else -15), f"{v:+d}", ha="center",
                fontsize=9, fontweight="bold")
    ax.grid(alpha=0.3, axis="y")

    # 5: Arc angular bar
    ax = fig.add_subplot(2, 3, 5)
    arcs = {"unif": 536, "schw CCW": 501, "schw CW": 501,
            "ring2 unif": 387, "ring2 schw": 389}
    bars = ax.bar(list(arcs.keys()), list(arcs.values()),
                  color=["gray", "crimson", "royalblue", "darkgray", "salmon"])
    ax.set_ylabel("Arco angular (°)" if lang == "es" else "Angular arc (°)")
    ax.set_title("Arco recorrido por el centroide" if lang == "es" else
                 "Centroid angular arc", fontsize=10)
    plt.setp(ax.get_xticklabels(), rotation=30, fontsize=8)
    for bar, v in zip(bars, arcs.values()):
        ax.text(bar.get_x() + bar.get_width()/2, v + 8, f"{v:d}",
                ha="center", fontsize=9, fontweight="bold")
    ax.grid(alpha=0.3, axis="y")

    # 6: r(t) for CCW vs CW
    ax = fig.add_subplot(2, 3, 6)
    for t, d, color, lbl in [(tU, datU, "gray", S["energy_unif"]),
                              (tC, datC, "crimson", S["energy_ccw"]),
                              (tW, datW, "royalblue", S["energy_cw"])]:
        traj = vu.energy_centroid_trajectory(coords, t, d, n_steps=80,
                                              t_window=(30, 180),
                                              threshold_rel=0.04)
        valid = ~np.isnan(traj[:, 1])
        if valid.any():
            r_t = np.hypot(traj[valid, 1], traj[valid, 2]) * 1e3
            ax.plot(traj[valid, 0], r_t, "-", color=color, lw=1.8,
                    label=lbl, alpha=0.9)
    ax.set_xlabel(S["label_time"])
    ax.set_ylabel("r centroide (mm)" if lang == "es" else "Centroid r (mm)")
    ax.legend(fontsize=8); ax.grid(alpha=0.3)
    ax.set_title("Radio del centroide vs tiempo" if lang == "es" else
                 "Centroid radius vs time", fontsize=10)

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
