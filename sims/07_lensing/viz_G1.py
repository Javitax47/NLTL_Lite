"""
============================================================
  viz_G1.py — Lensing de imagen (Einstein arc análogo)
============================================================
3 fuentes coherentes en n19+n20+n24 forman frente plano radial.
Curvatura del isócrono diametral: -0.20 ns (unif) → +1.30 ns (Schw).
"""

import os, sys, numpy as np
import matplotlib.pyplot as plt

PROJECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, PROJECT_ROOT)
sys.path.insert(0, os.path.join(PROJECT_ROOT, "sims", "lib"))

import topology as n2d; import viz as vu
vu.setup_plot_style()

EXP_ID = "G1"
DATA = os.path.join(PROJECT_ROOT, "data")
PED_DIR = os.path.join(DATA, "figuras", "ped", EXP_ID)
SCI_DIR = os.path.join(DATA, "figuras", "sci", EXP_ID)
os.makedirs(PED_DIR, exist_ok=True); os.makedirs(SCI_DIR, exist_ok=True)

N_RINGS = 3
topo = n2d.get_topology(N_RINGS)
N_NODES = topo["N_NODES"]; OUTER = topo["IDX_OUTER_VERTEX"]
coords = topo["coords"]; EDGES = topo["edges"]

INJ_NODES = [OUTER[0], OUTER[1], OUTER[5]]  # n19, n20, n24
RECV = [OUTER[3]]  # n22 axial


STRINGS = {
    "es": {
        "title": "G1 — Lensing de imagen (Einstein arc análogo)",
        "subtitle": "Frente plano de 3 fuentes coherentes deflectado por el pozo",
        "panel_unif": "Bias UNIFORME 2 V\n(frente cruza recto)",
        "panel_schw": ("Bias SCHWARZSCHILD fuerte\n(centro 0 V, perímetro 12 V — "
                       "frente DOBLADO)"),
        "ann_20": "3 fuentes coherentes inyectan frente plano radial",
        "ann_55": "El frente entra en el gradiente del pozo",
        "ann_80": "En r=0: curvatura del isócrono +1.5 ns (lensing)",
        "ann_110": "Frente cóncavo emerge — focusing +15 %",
        "ann_140": "Reconstrucción al lado opuesto: análogo Einstein arc",
        "ev_55": "entra pozo", "ev_80": "lensing", "ev_120": "salida",
        "energy_unif": "Uniforme", "energy_schw": "Schwarzschild fuerte",
        "verdict_real": ("Curvatura isócrono +1.5 ns   /   focusing axial/lat +15 %\n"
                          "Einstein arc análogo confirmado"),
        "verdict_amp": ("Δcurvatura = +1.5 ns (unif −0.20 → Schw +1.30)\n"
                         "(viz × 2 amplificada)"),
        "amp_badge": "viz × 2",
        "sci_title": "G1 — Lensing de imagen: frente plano deflectado",
        "label_xy_mm": ("X (mm)", "Y (mm)"),
        "label_time": "Tiempo (ns)",
    },
    "en": {
        "title": "G1 — Image lensing (analog Einstein arc)",
        "subtitle": "Plane wavefront from 3 coherent sources deflected by the well",
        "panel_unif": "UNIFORM bias 2 V\n(wavefront crosses straight)",
        "panel_schw": ("Strong SCHWARZSCHILD bias\n(center 0 V, perimeter 12 V — "
                       "BENT wavefront)"),
        "ann_20": "3 coherent sources inject radial plane front",
        "ann_55": "Wavefront enters the well gradient",
        "ann_80": "At r=0: isochrone curvature +1.5 ns (lensing)",
        "ann_110": "Concave front emerges — focusing +15 %",
        "ann_140": "Reconstruction on opposite side: analog Einstein arc",
        "ev_55": "enters well", "ev_80": "lensing", "ev_120": "exit",
        "energy_unif": "Uniform", "energy_schw": "Strong Schwarzschild",
        "verdict_real": ("Isochrone curvature +1.5 ns   /   axial/lat focusing +15 %\n"
                          "Analog Einstein arc confirmed"),
        "verdict_amp": ("Δcurvature = +1.5 ns (unif −0.20 → Schw +1.30)\n"
                         "(viz × 2 amplified)"),
        "amp_badge": "viz × 2",
        "sci_title": "G1 — Image lensing: plane wavefront deflected",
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
    tU, datU = load_cache("uniforme")
    tS, datS = load_cache("schwarzschild")

    if velocity_mode == "amp":
        sym_clip = 0.18; amp_badge = S["amp_badge"]
        verdict_text = S["verdict_amp"]; slow_mo = [(60, 130, 3.5)]
        ghost_alpha = 0.65; ghost_lw = 3.0
        field_alpha = 0.32 if particle_mode != "nopart" else 1.0
    else:
        sym_clip = 0.30; amp_badge = None
        verdict_text = S["verdict_real"]; slow_mo = [(60, 120, 2.5)]
        ghost_alpha = 0.45; ghost_lw = 2.4
        field_alpha = 0.42 if particle_mode != "nopart" else 1.0

    if particle_mode == "3p":
        psn = [INJ_NODES, INJ_NODES]
        psf = [[30.0]*3, [30.0]*3]
        kwargs_p = dict(trajectory_mode="per_source",
                        per_source_nodes=psn, per_source_fire_times=psf,
                        per_source_sigma_mm=6.0,
                        per_source_growth_mm_per_ns=0.6)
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
              {"label": S["panel_schw"], "data": datS}],
        out_path=out_path, fig_title=title, fig_title_fontsize=15,
        titles=[S["panel_unif"], S["panel_schw"]],
        source_nodes=INJ_NODES, receiver_nodes=RECV,
        well_node=0,
        bias_overlay_funcs=[bias_overlay_unif(),
                            bias_overlay_schw_strong()],
        fps=10, t_window=(15, 180), sym_clip=sym_clip, dpi=72,
        n_frames=85, wave_envelope=True,
        annotations=[(20, S["ann_20"]), (55, S["ann_55"]),
                     (80, S["ann_80"]), (110, S["ann_110"]),
                     (140, S["ann_140"])],
        event_marks=[(55, S["ev_55"]), (80, S["ev_80"]),
                     (120, S["ev_120"])],
        slow_mo=slow_mo, field_alpha=field_alpha,
        show_particles=show_particles, ghost_path=show_particles,
        ghost_alpha=ghost_alpha, ghost_lw=ghost_lw,
        particle_trail=14, particle_trail_mode="comet",
        trail_threshold=0.05, wave_focus_field=True,
        energy_trace=True,
        energy_trace_labels=[S["energy_unif"], S["energy_schw"]],
        verdict_text=verdict_text, verdict_hold_frames=18,
        amp_badge=amp_badge, lang=lang, **kwargs_p,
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
    fig.suptitle(S["sci_title"], fontsize=12)

    # 1-2: TOF maps
    for idx, (t, d, title) in enumerate([
            (tU, datU, S["panel_unif"].split("\n")[0]),
            (tS, datS, S["panel_schw"].split("\n")[0])]):
        ax = fig.add_subplot(2, 3, idx+1)
        for a, b in EDGES:
            ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
                    [coords[a, 1]*1e3, coords[b, 1]*1e3],
                    color="lightgray", lw=0.5, zorder=0)
        vu.time_of_flight_map(coords, t, d, ax=ax, title=title,
                              baseline_window=(0, 18))
        for n in INJ_NODES:
            ax.plot(coords[n, 0]*1e3, coords[n, 1]*1e3, "*",
                    color="lime", ms=14, mec="k", mew=0.8, zorder=5)
        ax.set_xlabel(S["label_xy_mm"][0])
        if idx == 0:
            ax.set_ylabel(S["label_xy_mm"][1])

    # 3: ΔTOF map
    ax = fig.add_subplot(2, 3, 3)
    for a, b in EDGES:
        ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
                [coords[a, 1]*1e3, coords[b, 1]*1e3],
                color="lightgray", lw=0.5, zorder=0)
    dt_diff = np.full(N_NODES, np.nan)
    for i in range(N_NODES):
        if i in datU and i in datS:
            tU_a, _ = vu.first_arrival(tU, datU[i], 0.3, 20,
                                        baseline_window=(0, 18))
            tS_a, _ = vu.first_arrival(tS, datS[i], 0.3, 20,
                                        baseline_window=(0, 18))
            if not np.isnan(tU_a) and not np.isnan(tS_a):
                dt_diff[i] = tS_a - tU_a
    valid = ~np.isnan(dt_diff)
    if valid.any():
        vmax = float(np.nanpercentile(np.abs(dt_diff), 95))
        sc = ax.scatter(coords[valid, 0]*1e3, coords[valid, 1]*1e3,
                        c=dt_diff[valid], s=160, cmap="RdBu_r",
                        edgecolor="k", linewidth=0.4,
                        vmin=-vmax, vmax=+vmax)
        plt.colorbar(sc, ax=ax, label="Δt llegada (ns)" if lang == "es" else
                     "Δt arrival (ns)", fraction=0.04)
    for n in INJ_NODES:
        ax.plot(coords[n, 0]*1e3, coords[n, 1]*1e3, "*",
                color="lime", ms=14, mec="k", mew=0.8, zorder=5)
    ax.set_aspect("equal")
    ax.set_xlabel(S["label_xy_mm"][0]); ax.set_ylabel(S["label_xy_mm"][1])
    ax.set_title("Δt Schwarzschild − uniforme" if lang == "es" else
                 "Δt Schwarzschild − uniform", fontsize=10)

    # 4: V(t) at n22 (axial receiver) — focusing comparison
    ax = fig.add_subplot(2, 3, 4)
    nm = OUTER[3]
    ax.plot(tU, datU[nm], "-", color="gray", lw=1.5,
            label=S["energy_unif"])
    ax.plot(tS, datS[nm], "-", color="crimson", lw=1.5,
            label=S["energy_schw"])
    ax.set_xlabel(S["label_time"])
    ax.set_ylabel(f"V en n{nm} (V)" if lang == "es" else f"V at n{nm} (V)")
    ax.legend(fontsize=8); ax.grid(alpha=0.3); ax.set_xlim([15, 180])
    ax.set_title("Receptor axial — focusing", fontsize=10)

    # 5: Isochrone diametral curve
    ax = fig.add_subplot(2, 3, 5)
    CAMINO = [OUTER[0], 7, 1, 0, 4, 10, OUTER[3]]
    t_arr_U, t_arr_S = [], []
    for n in CAMINO:
        if n in datU:
            ta, _ = vu.first_arrival(tU, datU[n], 0.3, 20,
                                      baseline_window=(0, 18))
            t_arr_U.append(ta)
        if n in datS:
            ta, _ = vu.first_arrival(tS, datS[n], 0.3, 20,
                                      baseline_window=(0, 18))
            t_arr_S.append(ta)
    positions = list(range(len(CAMINO)))
    ax.plot(positions, t_arr_U, "o-", color="gray", lw=2, ms=8,
            label=S["energy_unif"])
    ax.plot(positions, t_arr_S, "s-", color="crimson", lw=2, ms=8,
            label=S["energy_schw"])
    ax.set_xticks(positions)
    ax.set_xticklabels([f"n{n}" for n in CAMINO], rotation=30,
                       fontsize=8)
    ax.set_ylabel("t llegada (ns)" if lang == "es" else "Arrival t (ns)")
    ax.legend(fontsize=8); ax.grid(alpha=0.3)
    ax.set_title("Isócrono diametral" if lang == "es" else
                 "Diametral isochrone", fontsize=10)

    # 6: Energy at n22 vs time
    ax = fig.add_subplot(2, 3, 6)
    dt = tU[1] - tU[0]
    e_unif = np.cumsum(datU[nm]**2) * dt
    e_schw = np.cumsum(datS[nm]**2) * dt
    ax.plot(tU, e_unif, "-", color="gray", lw=2,
            label=S["energy_unif"])
    ax.plot(tS, e_schw, "-", color="crimson", lw=2,
            label=S["energy_schw"])
    ax.set_xlabel(S["label_time"])
    ax.set_ylabel(f"E acumulada en n{nm}" if lang == "es" else
                  f"Cumulative E at n{nm}")
    ax.legend(fontsize=8); ax.grid(alpha=0.3); ax.set_xlim([15, 180])
    ax.set_title("Energía recibida (focusing)" if lang == "es" else
                 "Received energy (focusing)", fontsize=10)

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
