"""
============================================================
  viz_remaining_batch.py — Resto de experimentos del overhaul
============================================================

Genera ped + sci para los 17 experimentos restantes con cache:
  S2, K1, F, M1, M2, M3, M4, M5, M6, M7, N2, N3, N4, S3, D2, D4, D5.

Cada experimento sigue el mismo patrón compacto. Para los que necesitan
visualizaciones especiales (M3 phase diagram, M2 sweep grande,
M4 single config, N2 1D), se aplican variantes en la función específica.

Uso:  python sims/viz_remaining_batch.py [--only <IDs>]
"""

import os, sys, argparse
import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import hilbert

PROJECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, PROJECT_ROOT)
sys.path.insert(0, os.path.join(PROJECT_ROOT, "sims", "lib"))
import topology as n2d
# Force-load sims/lib/viz.py even if another "viz.py" was cached earlier.
import importlib.util as _ilu
_VIZ_PATH = os.path.join(os.path.dirname(__file__), "viz.py")
_spec = _ilu.spec_from_file_location("nltl_viz_lib", _VIZ_PATH)
vu = _ilu.module_from_spec(_spec)
sys.modules["nltl_viz_lib"] = vu
_spec.loader.exec_module(vu)
vu.setup_plot_style()

DATA = os.path.join(PROJECT_ROOT, "data")
N_RINGS = 3
topo = n2d.get_topology(N_RINGS)
N_NODES = topo["N_NODES"]
OUTER = topo["IDX_OUTER_VERTEX"]
coords = topo["coords"]
EDGES = topo["edges"]

PARTICLE_MODES = ["3p", "cent", "nopart"]


def load_cache(exp_id, name):
    p = os.path.join(DATA, "cache", exp_id, f"{name}.npz")
    return vu.load_run(p)


def out_paths(exp_id):
    ped = os.path.join(DATA, "figuras", "ped", exp_id)
    sci = os.path.join(DATA, "figuras", "sci", exp_id)
    os.makedirs(ped, exist_ok=True)
    os.makedirs(sci, exist_ok=True)
    return ped, sci


def bias_radial(values_by_ring):
    """Build bias_overlay func from {ring_idx: V}.
    ring_idx 0..3 for the 4 ring regions."""
    def f(t_ns):
        bias = np.zeros(N_NODES)
        for i in range(N_NODES):
            r = float(np.hypot(coords[i, 0], coords[i, 1])) * 1e3
            if r < 1:
                bias[i] = values_by_ring.get(0, 2.0)
            elif r < 10:
                bias[i] = values_by_ring.get(1, 2.0)
            elif r < 17:
                bias[i] = values_by_ring.get(2, 2.0)
            else:
                bias[i] = values_by_ring.get(3, 2.0)
        return bias
    return f


def bias_uniform(v=2.0):
    def f(t_ns):
        return np.full(N_NODES, v)
    return f


def subtract_osc(time_ns, data, f_rot=25):
    T = 1000.0 / f_rot
    dt = time_ns[1] - time_ns[0]
    win = max(int(T / dt), 5)
    kernel = np.ones(win) / win
    return {n: v - np.convolve(v, kernel, mode="same")
            for n, v in data.items()}


def render_ped(exp_id, lang, velocity_mode, particle_mode,
               runs, fig_title, panel_titles, source_nodes,
               receiver_nodes, ann_list, event_marks,
               verdict_real, verdict_amp, amp_badge,
               energy_labels, bias_overlay_funcs=None,
               rotation_arrows=None, well_node=0,
               absorber_node=None, t_window=(15, 200),
               sym_clip=0.30, slow_mo_window=(60, 130),
               sources_per_panel=None, fires_per_panel=None,
               use_envelope=True):
    ped, _ = out_paths(exp_id)
    out_name = f"{exp_id}_{particle_mode}_{velocity_mode}_{lang}.gif"
    out_path = os.path.join(ped, out_name)
    print(f"  -> Render {out_name}")

    n_runs = len(runs)
    time_ns = runs[0]["time"]

    if velocity_mode == "amp":
        sc_clip = sym_clip * 0.55
        badge = amp_badge
        v_text = verdict_amp
        slow_mo = [(slow_mo_window[0], slow_mo_window[1], 3.0)]
        ghost_a = 0.65; ghost_lw = 3.0
        field_a = 0.32 if particle_mode != "nopart" else 1.0
    else:
        sc_clip = sym_clip
        badge = None
        v_text = verdict_real
        slow_mo = [(slow_mo_window[0], slow_mo_window[1], 2.5)]
        ghost_a = 0.45; ghost_lw = 2.4
        field_a = 0.42 if particle_mode != "nopart" else 1.0

    if particle_mode == "3p":
        if sources_per_panel is None:
            sources_per_panel = [list(source_nodes)] * n_runs
        if fires_per_panel is None:
            fires_per_panel = [[30.0] * len(s) for s in sources_per_panel]
        kwargs_p = dict(trajectory_mode="per_source",
                        per_source_nodes=sources_per_panel,
                        per_source_fire_times=fires_per_panel,
                        per_source_sigma_mm=6.0,
                        per_source_growth_mm_per_ns=0.55)
        show_p = True
    elif particle_mode == "cent":
        kwargs_p = dict(trajectory_mode="centroid")
        show_p = True
    else:
        kwargs_p = {}; show_p = False

    vu.cinematic_animation(
        coords, EDGES, time_ns,
        runs=[{"label": panel_titles[i], "data": r["data"]}
              for i, r in enumerate(runs)],
        out_path=out_path, fig_title=fig_title, fig_title_fontsize=14,
        titles=panel_titles,
        source_nodes=list(source_nodes),
        receiver_nodes=receiver_nodes,
        well_node=well_node,
        absorber_node=absorber_node,
        bias_overlay_funcs=bias_overlay_funcs,
        rotation_arrows=rotation_arrows,
        fps=10, t_window=t_window, sym_clip=sc_clip, dpi=72,
        n_frames=85, wave_envelope=use_envelope,
        annotations=ann_list, event_marks=event_marks,
        slow_mo=slow_mo, field_alpha=field_a,
        show_particles=show_p, ghost_path=show_p,
        ghost_alpha=ghost_a, ghost_lw=ghost_lw,
        particle_trail=14, particle_trail_mode="comet",
        trail_threshold=0.05, wave_focus_field=True,
        energy_trace=True, energy_trace_labels=energy_labels,
        verdict_text=v_text, verdict_hold_frames=18,
        amp_badge=badge, lang=lang, **kwargs_p,
    )
    sz = os.path.getsize(out_path) / 1024**2 if os.path.exists(out_path) else -1
    print(f"     {sz:.2f} MB")


def render_sci_simple(exp_id, lang, title, runs, panel_titles,
                       source_nodes, summary_text):
    """Generic 6-panel sci: TOF maps + per-panel V(t) + summary."""
    _, sci = out_paths(exp_id)
    out_name = f"{exp_id}_sci_{lang}.png"
    out_path = os.path.join(sci, out_name)
    print(f"  -> Render {out_name}")

    n_runs = min(len(runs), 4)
    fig = plt.figure(figsize=(15, 10))
    fig.suptitle(title, fontsize=12)

    for i in range(n_runs):
        ax = fig.add_subplot(2, 3, i + 1)
        for a, b in EDGES:
            ax.plot([coords[a, 0]*1e3, coords[b, 0]*1e3],
                    [coords[a, 1]*1e3, coords[b, 1]*1e3],
                    color="lightgray", lw=0.5, zorder=0)
        try:
            vu.time_of_flight_map(
                coords, runs[i]["time"], runs[i]["data"], ax=ax,
                title=panel_titles[i].split("\n")[0],
                baseline_window=(0, min(20, runs[i]["time"][len(runs[i]["time"])//20])))
        except Exception:
            pass
        for n in source_nodes:
            ax.plot(coords[n, 0]*1e3, coords[n, 1]*1e3, "*",
                    color="lime", ms=12, mec="k", mew=0.6, zorder=5)
        ax.set_xlabel("X (mm)" if lang == "es" else "X (mm)")
        if i % 3 == 0:
            ax.set_ylabel("Y (mm)" if lang == "es" else "Y (mm)")

    # Last 2 panels: V(t) at center + summary
    if n_runs < 5:
        ax = fig.add_subplot(2, 3, 5)
        colors = ["crimson", "royalblue", "darkgray", "darkgreen", "purple"]
        for i, r in enumerate(runs[:5]):
            if 0 in r["data"]:
                ax.plot(r["time"], r["data"][0], "-",
                        color=colors[i % len(colors)],
                        lw=1.0, label=panel_titles[i].split("\n")[0],
                        alpha=0.85)
        ax.set_xlabel("Tiempo (ns)" if lang == "es" else "Time (ns)")
        ax.set_ylabel("V en n0 (V)" if lang == "es" else "V at n0 (V)")
        ax.legend(fontsize=7); ax.grid(alpha=0.3)
        ax.set_title("V(t) en centro" if lang == "es" else "V(t) at center",
                     fontsize=9)

        ax = fig.add_subplot(2, 3, 6)
        ax.axis("off")
        ax.text(0.02, 0.95, summary_text, ha="left", va="top",
                family="monospace", fontsize=9,
                transform=ax.transAxes,
                bbox=dict(boxstyle="round,pad=0.5", facecolor="#fffacd",
                          edgecolor="black"))

    plt.tight_layout()
    plt.savefig(out_path, dpi=140, bbox_inches="tight")
    plt.close(fig)
    sz = os.path.getsize(out_path) / 1024 if os.path.exists(out_path) else -1
    print(f"     {sz:.1f} KB")


# ============================================================
#   Per-experiment configurations
# ============================================================

def viz_S2(lang_set=("es", "en")):
    """Atrapamiento gravitacional — 4 gradientes de bias."""
    exp_id = "S2"
    for lang in lang_set:
        print(f"\n[{exp_id}] lang={lang}")
        runs_raw = [(name, label_es, label_en) for name, label_es, label_en in [
            ("G0_uniforme", "Uniforme (51%)", "Uniform (51%)"),
            ("G1_moderado", "Moderado (45%)", "Moderate (45%)"),
            ("G2_fuerte", "Fuerte (37%)", "Strong (37%)"),
            ("G3_anti_pozo", "Anti-pozo (44%)", "Anti-well (44%)")]]
        runs = []
        for name, lE, lN in runs_raw:
            t, d = load_cache(exp_id, name)
            runs.append({"time": t, "data": d, "label": lE if lang == "es" else lN})
        panel_titles = [r["label"] for r in runs[:4]]
        title_es = "S2 — Atrapamiento gravitacional análogo\nSolitón cae en pozo fuerte: 30 % menos transmisión"
        title_en = "S2 — Analog gravitational trapping\nSoliton falls into strong well: 30 % less transmission"
        title = title_es if lang == "es" else title_en
        source_nodes = [7]  # n7 inyección
        biases = [bias_uniform(2.0), bias_radial({0: 1, 1: 1.5, 2: 2.5, 3: 4}),
                   bias_radial({0: 0, 1: 1, 2: 3, 3: 8}),
                   bias_radial({0: 4, 1: 3, 2: 2, 3: 1})]
        ann_es = [(20, "Solitón 6 V inyectado en n7"),
                   (60, "Uniforme: cruza limpio / Pozo: dispersión"),
                   (90, "En el pozo: gradiente desfasa el frente"),
                   (140, "Transmisión final: −30 % en gradiente fuerte")]
        ann_en = [(20, "6 V soliton injected at n7"),
                   (60, "Uniform: clean cross / Well: dispersion"),
                   (90, "In the well: gradient dephases front"),
                   (140, "Final transmission: −30 % in strong gradient")]
        ev_es = [(60, "entra ring-2"), (90, "centro")]
        ev_en = [(60, "enters ring-2"), (90, "center")]
        verdict_real_es = "Atrapamiento parcial: 51% → 37% transmisión (gradiente fuerte vs uniforme)"
        verdict_real_en = "Partial trapping: 51% → 37% transmission (strong vs uniform)"
        verdict_amp_es = "Δtransmisión = −14 % en pozo fuerte (viz × 2)"
        verdict_amp_en = "Δtransmission = −14 % in strong well (viz × 2)"
        amp_badge_es = "viz × 2"
        energy_labels_es = ["Uniforme", "Moderado", "Fuerte", "Anti-pozo"]
        energy_labels_en = ["Uniform", "Moderate", "Strong", "Anti-well"]
        for pm in PARTICLE_MODES:
            for vm in ["real", "amp"]:
                render_ped(exp_id, lang, vm, pm, runs,
                            fig_title=title, panel_titles=panel_titles,
                            source_nodes=source_nodes,
                            receiver_nodes=[10],
                            ann_list=ann_es if lang == "es" else ann_en,
                            event_marks=ev_es if lang == "es" else ev_en,
                            verdict_real=verdict_real_es if lang == "es" else verdict_real_en,
                            verdict_amp=verdict_amp_es if lang == "es" else verdict_amp_en,
                            amp_badge=amp_badge_es,
                            energy_labels=energy_labels_es if lang == "es" else energy_labels_en,
                            bias_overlay_funcs=biases,
                            sym_clip=0.5, use_envelope=True)
        summary = ("★ Atrapamiento confirmado\n"
                   "  Uniforme: 51 % trans.\n"
                   "  Fuerte: 37 % (-30 %)\n"
                   "  Anti-pozo: 44 % (control)\n\n"
                   "Caveat: dispersión del frente,\nno modo bound en centro.")
        render_sci_simple(exp_id, lang, title, runs, panel_titles,
                           source_nodes, summary)


def viz_K1(lang_set=("es", "en")):
    """Phased array directional test (relabel)."""
    exp_id = "K1"
    for lang in lang_set:
        print(f"\n[{exp_id}] lang={lang}")
        runs = []
        for name in ["OFF", "CCW", "CW"]:
            t, d = load_cache(exp_id, name)
            runs.append({"time": t, "data": d})
        if lang == "es":
            panels = ["1 fuente solo n19\n(OFF: control)",
                       "6 fuentes phased CCW\n(dt=6ns secuencial)",
                       "6 fuentes phased CW\n(espejo de CCW)"]
            title = "K1 — Array phased direccional (no es Kerr genuino)\nAsimetría Δt ≈ 26 ns por orden de inyección"
            ann = [(15, "Pulso o array secuencial"),
                    (40, "CCW: 6 pulsos en orden CCW"),
                    (80, "Centro: frente convergente"),
                    (130, "n14: Δt CCW vs CW = 26 ns")]
            v_real = "Asimetría direccional Δt ≈ 26 ns\nNO es Kerr genuino (gira la fuente, no la métrica)"
            v_amp = "Δt = 26 ns con array secuencial\n(viz × 2 amplificada)"
            e_lbls = ["OFF", "CCW", "CW"]
        else:
            panels = ["1 source only n19\n(OFF: control)",
                       "6 phased sources CCW\n(dt=6ns sequential)",
                       "6 phased sources CW\n(CCW mirror)"]
            title = "K1 — Directional phased array (NOT genuine Kerr)\nAsymmetry Δt ≈ 26 ns from injection order"
            ann = [(15, "Single pulse or sequential array"),
                    (40, "CCW: 6 pulses in CCW order"),
                    (80, "Center: convergent front"),
                    (130, "n14: Δt CCW vs CW = 26 ns")]
            v_real = "Directional asymmetry Δt ≈ 26 ns\nNOT genuine Kerr (source rotates, not metric)"
            v_amp = "Δt = 26 ns with sequential array\n(viz × 2 amplified)"
            e_lbls = ["OFF", "CCW", "CW"]
        ev = [(40, "fire"), (80, "convergente"), (130, "n14")]
        biases = [bias_uniform(2.0)] * 3
        for pm in PARTICLE_MODES:
            for vm in ["real", "amp"]:
                render_ped(exp_id, lang, vm, pm, runs,
                            fig_title=title, panel_titles=panels,
                            source_nodes=list(OUTER), receiver_nodes=[14],
                            ann_list=ann, event_marks=ev,
                            verdict_real=v_real, verdict_amp=v_amp,
                            amp_badge="viz × 2",
                            energy_labels=e_lbls,
                            bias_overlay_funcs=biases, sym_clip=0.5,
                            use_envelope=True, t_window=(0, 150),
                            slow_mo_window=(40, 110))
        summary = ("Reetiquetado honesto:\n"
                   "  NO es frame-dragging\n"
                   "  Es asimetría del array\n\n"
                   "Δt(n14) = 26 ns CCW vs CW\n"
                   "Mide:\n"
                   "  - Simetría azimutal\n"
                   "  - Coherencia del array\n\n"
                   "Kerr genuino → K2")
        render_sci_simple(exp_id, lang, title, runs, panels,
                           list(OUTER), summary)


def viz_F(lang_set=("es", "en")):
    """Sandbox F4 — cuerda cósmica original (sectores variables)."""
    exp_id = "F"
    for lang in lang_set:
        print(f"\n[{exp_id}] lang={lang}")
        runs = []
        for name in ["F4_control", "F4_sec_narrow", "F4_sec_med", "F4_sec_wide"]:
            t, d = load_cache(exp_id, name)
            runs.append({"time": t, "data": d})
        if lang == "es":
            panels = ["Control (0 edges cortados)", "Sector ±5° (1 edge)",
                       "Sector ±15° (3 edges)", "Sector ±25° (5 edges)"]
            title = "F (legacy) — Defecto angular: sectores variables\nF4 superseded por M6"
            ann = [(20, "Pulso 2 V en n19"),
                    (60, "Atraviesa el cluster"),
                    (110, "Llegada a n22"),
                    (160, "Amplitud según defecto angular")]
            v_real = "F4 legacy — pequeñas perturbaciones, M6 da resultado limpio"
            v_amp = "Δ amplitud subtle — el lattice tiene muchos caminos alt. (viz × 2)"
            e_lbls = ["Ctl", "±5°", "±15°", "±25°"]
        else:
            panels = ["Control (0 edges cut)", "Sector ±5° (1 edge)",
                       "Sector ±15° (3 edges)", "Sector ±25° (5 edges)"]
            title = "F (legacy) — Angular defect: variable sectors\nF4 superseded by M6"
            ann = [(20, "Pulse 2 V at n19"),
                    (60, "Crosses cluster"),
                    (110, "Arrival at n22"),
                    (160, "Amplitude per angular defect")]
            v_real = "F4 legacy — small perturbations, M6 gives cleaner result"
            v_amp = "Subtle Δ amplitude — lattice has many alt paths (viz × 2)"
            e_lbls = ["Ctl", "±5°", "±15°", "±25°"]
        ev = [(60, "cluster"), (110, "n22")]
        biases = [bias_uniform(2.0)] * 4
        for pm in PARTICLE_MODES:
            for vm in ["real", "amp"]:
                render_ped(exp_id, lang, vm, pm, runs,
                            fig_title=title, panel_titles=panels,
                            source_nodes=[OUTER[0]],
                            receiver_nodes=[OUTER[3]],
                            ann_list=ann, event_marks=ev,
                            verdict_real=v_real, verdict_amp=v_amp,
                            amp_badge="viz × 2",
                            energy_labels=e_lbls,
                            bias_overlay_funcs=biases, sym_clip=0.5)
        summary = ("Legacy F4 — superseded por M6\n"
                   "  Cortes 1, 3, 5 edges\n"
                   "  Perturbación pequeña\n\n"
                   "M6 v2 corta wedges enteros\n"
                   "(±15°/±30°/±45°)\n"
                   "→ desconexión a ±30°")
        render_sci_simple(exp_id, lang, title, runs, panels,
                           [OUTER[0]], summary)


def viz_M1(lang_set=("es", "en")):
    """Backreacción análoga — sweep V_pump."""
    exp_id = "M1"
    for lang in lang_set:
        print(f"\n[{exp_id}] lang={lang}")
        # Use 4 representative pump levels
        configs = [("pump_0p0V", "0.0 V", "0.0 V", "+0%", "+0%"),
                    ("pump_0p7V", "0.7 V", "0.7 V", "−25%", "−25%"),
                    ("pump_2p0V", "2.0 V", "2.0 V", "−38%", "−38%"),
                    ("pump_5p0V", "5.0 V", "5.0 V", "+más", "+more")]
        runs = []
        for name, _, _, _, _ in configs:
            t, d = load_cache(exp_id, name)
            runs.append({"time": t, "data": d})
        if lang == "es":
            panels = [f"V_pump = {c[1]}\nT_probe {c[3]}" for c in configs]
            title = "M1 — Backreacción análoga (Tier 1)\nPump fuerte modifica métrica → atenúa la sonda débil"
            ann = [(40, "Sonda débil 0.05 V a 20 MHz (siempre activa)"),
                    (80, "Pump fuerte modula C(V) localmente"),
                    (130, "T_probe cae monotonicamente con V_pump"),
                    (180, "−38 % a V_pump = 2 V → backreacción confirmada")]
            v_real = "T_probe: 1.50 (0V) → 0.93 (2V) → backreacción cinemática"
            v_amp = "Δ T_probe = −38 % monotónico (viz × 2)"
            e_lbls = ["0.0V", "0.7V", "2.0V", "5.0V"]
        else:
            panels = [f"V_pump = {c[1]}\nT_probe {c[4]}" for c in configs]
            title = "M1 — Analog backreaction (Tier 1)\nStrong pump modifies metric → attenuates weak probe"
            ann = [(40, "Weak 0.05 V probe at 20 MHz (always on)"),
                    (80, "Strong pump modulates C(V) locally"),
                    (130, "T_probe falls monotonically with V_pump"),
                    (180, "−38 % at V_pump = 2 V → backreaction confirmed")]
            v_real = "T_probe: 1.50 (0V) → 0.93 (2V) → kinematic backreaction"
            v_amp = "Δ T_probe = −38 % monotonic (viz × 2)"
            e_lbls = ["0.0V", "0.7V", "2.0V", "5.0V"]
        ev = [(80, "pump on"), (130, "atten"), (180, "−38%")]
        biases = [bias_uniform(2.0)] * 4
        for pm in PARTICLE_MODES:
            for vm in ["real", "amp"]:
                render_ped(exp_id, lang, vm, pm, runs,
                            fig_title=title, panel_titles=panels,
                            source_nodes=[2],
                            receiver_nodes=[25],
                            ann_list=ann, event_marks=ev,
                            verdict_real=v_real, verdict_amp=v_amp,
                            amp_badge="viz × 2",
                            energy_labels=e_lbls,
                            bias_overlay_funcs=biases, sym_clip=0.4,
                            t_window=(20, 250),
                            slow_mo_window=(100, 200))
        summary = ("★ Publicable PRD/CQG:\n"
                   "T_probe cae monotonicamente\n\n"
                   "  V_pump  T_probe   Δ\n"
                   "  0.0V    1.50     0%\n"
                   "  0.3V    1.31   -13%\n"
                   "  0.7V    1.12   -25%\n"
                   "  1.2V    1.02   -32%\n"
                   "  2.0V    0.93   -38%\n\n"
                   "Backreacción cinemática\nen NLTL pasiva — primero\nde su tipo cuantitativo.")
        render_sci_simple(exp_id, lang, title, runs, panels,
                           [2], summary)


def viz_M5(lang_set=("es", "en")):
    """Memoria gravitacional DC."""
    exp_id = "M5"
    for lang in lang_set:
        print(f"\n[{exp_id}] lang={lang}")
        configs = [("vamp_p0p00", "+0 V", "0.0 mV"),
                    ("vamp_p0p50", "+0.5 V", "−0.22 mV"),
                    ("vamp_p2p00", "+2.0 V", "−0.87 mV"),
                    ("vamp_p5p00", "+5.0 V", "−2.35 mV")]
        runs = []
        for name, _, _ in configs:
            t, d = load_cache(exp_id, name)
            runs.append({"time": t, "data": d})
        if lang == "es":
            panels = [f"V_amp = {c[1]}\nV_residual = {c[2]}" for c in configs]
            title = "M5 — Memoria gravitacional análoga\nPulso cruza → línea de base DC queda desplazada"
            ann = [(50, "Pulso inyectado en n22"),
                    (150, "Atraviesa el cluster"),
                    (500, "Línea de base mide V_residual"),
                    (700, "V_residual escala LINEALMENTE con V_amp")]
            v_real = "V_residual ∝ V_amp (LINEAL, no cuadrático) — signo invertible"
            v_amp = "±2.35 mV en V_amp ±5V → desplazamiento DC permanente (viz × 2)"
            e_lbls = ["+0V", "+0.5V", "+2V", "+5V"]
        else:
            panels = [f"V_amp = {c[1]}\nV_residual = {c[2]}" for c in configs]
            title = "M5 — Analog gravitational memory\nPulse crosses → DC baseline permanently shifted"
            ann = [(50, "Pulse injected at n22"),
                    (150, "Crosses cluster"),
                    (500, "Baseline measures V_residual"),
                    (700, "V_residual scales LINEARLY with V_amp")]
            v_real = "V_residual ∝ V_amp (LINEAR, not quadratic) — sign invertible"
            v_amp = "±2.35 mV at V_amp ±5V → permanent DC shift (viz × 2)"
            e_lbls = ["+0V", "+0.5V", "+2V", "+5V"]
        ev = [(150, "cross"), (500, "DC shift")]
        biases = [bias_uniform(2.0)] * 4
        for pm in PARTICLE_MODES:
            for vm in ["real", "amp"]:
                render_ped(exp_id, lang, vm, pm, runs,
                            fig_title=title, panel_titles=panels,
                            source_nodes=[OUTER[3]],
                            receiver_nodes=[0],
                            ann_list=ann, event_marks=ev,
                            verdict_real=v_real, verdict_amp=v_amp,
                            amp_badge="viz × 2",
                            energy_labels=e_lbls,
                            bias_overlay_funcs=biases, sym_clip=0.4,
                            t_window=(20, 900),
                            slow_mo_window=(100, 250))
        summary = ("★ Publicable LIGO/Virgo:\n"
                   "V_residual lineal con V_amp\n\n"
                   "  V_amp  V_residual\n"
                   "  +5V    -2.35 mV\n"
                   "  +2V    -0.87 mV\n"
                   "  +0.5V  -0.22 mV\n"
                   "  -0.5V  +0.22 mV\n"
                   "  -2V    +0.87 mV\n"
                   "  -5V    +2.23 mV\n\n"
                   "★ Signo INVERTIBLE\nMecanismo: asimetría rise/fall\n del solitón en BB814 M=1.14")
        render_sci_simple(exp_id, lang, title, runs, panels,
                           [OUTER[3]], summary)


def viz_M6(lang_set=("es", "en")):
    """Cuerda cósmica con cuña excluida."""
    exp_id = "M6"
    for lang in lang_set:
        print(f"\n[{exp_id}] lang={lang}")
        configs = [("wedge_0", "±0° (sin defecto)", "0 edges"),
                    ("wedge_15", "±15° (3 edges)", "perturbación"),
                    ("wedge_30", "±30° (13 edges)", "DESCONEXIÓN"),
                    ("wedge_45", "±45° (17 edges)", "redistribución")]
        runs = []
        for name, _, _ in configs:
            t, d = load_cache(exp_id, name)
            runs.append({"time": t, "data": d})
        if lang == "es":
            panels = [f"{c[1]}\n{c[2]}" for c in configs]
            title = "M6 — Cuerda cósmica con cuña excluida (Tier 2)\nDesconexión topológica a wedge ≥ ±30°"
            ann = [(20, "Pulso en n22, cortes en sector angular"),
                    (60, "wedge ±15°: el lattice rutea alrededor"),
                    (90, "wedge ±30°: DESCONEXIÓN total"),
                    (140, "Confirmado defecto topológico a ≥30°")]
            v_real = "Desconexión topológica a wedge ≥±30°\nlattice hexagonal tiene paths alternativos hasta ±15°"
            v_amp = "A(n19) cae de 224 mV → 0 mV a ±30° (viz × 2)"
            e_lbls = ["±0°", "±15°", "±30°", "±45°"]
        else:
            panels = [f"{c[1]}\n{c[2]}" for c in configs]
            title = "M6 — Cosmic string with excluded wedge (Tier 2)\nTopological disconnection at wedge ≥ ±30°"
            ann = [(20, "Pulse at n22, cuts in angular sector"),
                    (60, "wedge ±15°: lattice routes around"),
                    (90, "wedge ±30°: total DISCONNECTION"),
                    (140, "Confirmed topological defect ≥30°")]
            v_real = "Topological disconnection at wedge ≥±30°\nhexagonal lattice has alt paths up to ±15°"
            v_amp = "A(n19) falls 224 mV → 0 mV at ±30° (viz × 2)"
            e_lbls = ["±0°", "±15°", "±30°", "±45°"]
        ev = [(60, "wedge cut"), (90, "disconnect")]
        biases = [bias_uniform(2.0)] * 4
        for pm in PARTICLE_MODES:
            for vm in ["real", "amp"]:
                render_ped(exp_id, lang, vm, pm, runs,
                            fig_title=title, panel_titles=panels,
                            source_nodes=[OUTER[3]],
                            receiver_nodes=[OUTER[0]],
                            ann_list=ann, event_marks=ev,
                            verdict_real=v_real, verdict_amp=v_amp,
                            amp_badge="viz × 2",
                            energy_labels=e_lbls,
                            bias_overlay_funcs=biases, sym_clip=0.4)
        summary = ("★ Publicable:\nWedge angular → defecto topo\n\n"
                   "  Wedge  A(n19)   Notas\n"
                   "  ±0°    224 mV   control\n"
                   "  ±15°   221 mV   alt-paths\n"
                   "  ±30°     0 mV   ROTO\n"
                   "  ±45°     0 mV   ROTO\n\n"
                   "Falsifica F4: 1 edge\nNO basta; lattice hexagonal\nrequiere wedge entero.")
        render_sci_simple(exp_id, lang, title, runs, panels,
                           [OUTER[3]], summary)


def viz_M7(lang_set=("es", "en")):
    """FRW inflación + tensores primordiales."""
    exp_id = "M7"
    for lang in lang_set:
        print(f"\n[{exp_id}] lang={lang}")
        runs = []
        for name in ["control_static", "inflation"]:
            t, d = load_cache(exp_id, name)
            runs.append({"time": t, "data": d})
        if lang == "es":
            panels = ["Control ESTÁTICO\n(amp_post/pre = 0.22 — decae)",
                       "INFLACIÓN adiabática\n(amp_post/pre = 498× ★)"]
            title = "M7 — FRW inflación + amplificación paramétrica\nFluctuaciones pequeñas → crecen ×498 durante 'expansión'"
            ann = [(40, "Ruido inicial: 30 pulsos de 1 mV"),
                    (200, "Bias rampea 4V→3V (≈ a(t) cósmico)"),
                    (1000, "Inflación: fluctuaciones se AMPLIFICAN"),
                    (1800, "Confirmado: ×498 vs ×0.22 control")]
            v_real = "Amplificación ×498 en inflación vs ×0.22 control\nRatio ×2300 — paramétrico claro"
            v_amp = "Fluctuaciones se hinchan ×498 — análogo FRW (viz × 2)"
            e_lbls = ["Estático", "Inflación"]
        else:
            panels = ["STATIC control\n(amp_post/pre = 0.22 — decays)",
                       "Adiabatic INFLATION\n(amp_post/pre = 498× ★)"]
            title = "M7 — FRW inflation + parametric amplification\nSmall fluctuations → grow ×498 during 'expansion'"
            ann = [(40, "Initial noise: 30 pulses of 1 mV"),
                    (200, "Bias ramps 4V→3V (≈ cosmic a(t))"),
                    (1000, "Inflation: fluctuations AMPLIFY"),
                    (1800, "Confirmed: ×498 vs ×0.22 control")]
            v_real = "×498 amplification in inflation vs ×0.22 control\nRatio ×2300 — clear parametric"
            v_amp = "Fluctuations swell ×498 — FRW analog (viz × 2)"
            e_lbls = ["Static", "Inflation"]
        ev = [(200, "ramp on"), (1000, "amplify")]
        biases = [bias_uniform(4.0), bias_uniform(3.5)]
        for pm in PARTICLE_MODES:
            for vm in ["real", "amp"]:
                render_ped(exp_id, lang, vm, pm, runs,
                            fig_title=title, panel_titles=panels,
                            source_nodes=[0],
                            receiver_nodes=[OUTER[3]],
                            ann_list=ann, event_marks=ev,
                            verdict_real=v_real, verdict_amp=v_amp,
                            amp_badge="viz × 2",
                            energy_labels=e_lbls,
                            bias_overlay_funcs=biases, sym_clip=0.04,
                            t_window=(0, 2000),
                            slow_mo_window=(500, 1500))
        summary = ("★ Publicable cosmológico:\nAmp paramétrica clara\n\n"
                   "  control   ×0.22 (decae)\n"
                   "  inflation ×498  (crece)\n"
                   "  ratio     ×2300\n\n"
                   "Caveat: factor absoluto\nsensible a detalle de rampa\nPWL en LTspice.\n"
                   "Firma cualitativa robusta.")
        render_sci_simple(exp_id, lang, title, runs, panels,
                           [0], summary)


def viz_M4(lang_set=("es", "en")):
    """Binary horizon ringdown — hallazgo NEGATIVO."""
    exp_id = "M4"
    for lang in lang_set:
        print(f"\n[{exp_id}] lang={lang}")
        t, d = load_cache(exp_id, "merger")
        runs = [{"time": t, "data": d}]
        if lang == "es":
            panels = ["Merger 'binary horizon' análogo\nRinging POST-merger (broadband)"]
            title = "M4 — Binary horizon merger / LIGO ringdown (Tier 2)\nNO hay QNMs discretas — hallazgo NEGATIVO informativo"
            ann = [(100, "2 pozos de bias se aproximan al centro"),
                    (300, "Merger: cluster con horizonte unificado"),
                    (500, "Impulso post-merger excita ringing"),
                    (800, "FFT: respuesta broadband (Q≈10) — NO QNMs discretas")]
            v_real = "NO QNMs discretas (Q≈10 broadband)\ncluster 37 nodos NO reproduce ringdown LIGO"
            v_amp = "Ringing broadband sin tono discreto — Q≈10 vs ~100 esperado (viz × 2)"
            e_lbls = ["Merger"]
        else:
            panels = ["Analog 'binary horizon' merger\nPOST-merger ringing (broadband)"]
            title = "M4 — Binary horizon merger / LIGO ringdown (Tier 2)\nNO discrete QNMs — NEGATIVE informative finding"
            ann = [(100, "2 bias wells approach center"),
                    (300, "Merger: unified-horizon cluster"),
                    (500, "Post-merger impulse excites ringing"),
                    (800, "FFT: broadband response (Q≈10) — NO discrete QNMs")]
            v_real = "NO discrete QNMs (Q≈10 broadband)\n37-node cluster does NOT reproduce LIGO ringdown"
            v_amp = "Broadband ringing without discrete tone — Q≈10 vs ~100 expected (viz × 2)"
            e_lbls = ["Merger"]
        ev = [(300, "merger"), (500, "ringing")]
        biases = [bias_uniform(2.0)]
        for pm in PARTICLE_MODES:
            for vm in ["real", "amp"]:
                render_ped(exp_id, lang, vm, pm, runs,
                            fig_title=title, panel_titles=panels,
                            source_nodes=[1],
                            receiver_nodes=[OUTER[3]],
                            ann_list=ann, event_marks=ev,
                            verdict_real=v_real, verdict_amp=v_amp,
                            amp_badge="viz × 2",
                            energy_labels=e_lbls,
                            bias_overlay_funcs=biases, sym_clip=0.4,
                            t_window=(0, 1500),
                            slow_mo_window=(200, 600))
        summary = ("Hallazgo NEGATIVO informativo:\n"
                   "f_QNM = 59 MHz pegado al borde\nQ ≈ 10-237 broadband\n\n"
                   "NO hay modo discreto tipo BH\n"
                   "Cluster es medio dispersivo,\nno resonador con QNMs aisladas.\n\n"
                   "Publicable como límite:\nnecesario higher-Q topology\npara reproducir LIGO.")
        render_sci_simple(exp_id, lang, title, runs, panels,
                           [1], summary)


def viz_M2(lang_set=("es", "en")):
    """Trans-Planckiano UV — 3 escalas × 1 freq."""
    exp_id = "M2"
    for lang in lang_set:
        print(f"\n[{exp_id}] lang={lang}")
        # 3 escalas UV a f=30 MHz (donde hay UV-sensitivity)
        runs = []
        for name in ["UV1_f30MHz", "UV1_2_f30MHz", "UV1_3_f30MHz"]:
            t, d = load_cache(exp_id, name)
            runs.append({"time": t, "data": d})
        if lang == "es":
            panels = ["UV ×1 (pitch normal)\n25 mV @ 30 MHz",
                       "UV ×2 (pitch 2x)\n74 mV ×3",
                       "UV ×3 (pitch 3x)\n55 mV ×2"]
            title = "M2 — Sensibilidad trans-Planckiana (Tier 1)\nKnee f≈15 MHz: UV-robust → UV-sensitive"
            ann = [(20, "Sonda 30 MHz inyectada"),
                    (60, "Lattice con pitch x1/x2/x3 (escala UV)"),
                    (100, "A baja f: amplitudes similares (UV-robust)"),
                    (140, "A alta f: divergen ×3 (UV-sensitive)")]
            v_real = "Knee UV-robust → UV-sensitive en f≈15 MHz\nf=30: spread ×3   f=60: spread ×36"
            v_amp = "Divergencia a 30 MHz: 25 vs 74 mV (factor ×3) (viz × 2)"
            e_lbls = ["UV×1", "UV×2", "UV×3"]
        else:
            panels = ["UV ×1 (normal pitch)\n25 mV @ 30 MHz",
                       "UV ×2 (2x pitch)\n74 mV ×3",
                       "UV ×3 (3x pitch)\n55 mV ×2"]
            title = "M2 — Trans-Planckian sensitivity (Tier 1)\nKnee f≈15 MHz: UV-robust → UV-sensitive"
            ann = [(20, "30 MHz probe injected"),
                    (60, "Lattice with pitch x1/x2/x3 (UV scale)"),
                    (100, "At low f: similar amplitudes (UV-robust)"),
                    (140, "At high f: diverge ×3 (UV-sensitive)")]
            v_real = "Knee UV-robust → UV-sensitive at f≈15 MHz\nf=30: spread ×3   f=60: spread ×36"
            v_amp = "Divergence at 30 MHz: 25 vs 74 mV (factor ×3) (viz × 2)"
            e_lbls = ["UV×1", "UV×2", "UV×3"]
        ev = [(60, "lattice on"), (100, "compare")]
        biases = [bias_uniform(2.0)] * 3
        for pm in PARTICLE_MODES:
            for vm in ["real", "amp"]:
                render_ped(exp_id, lang, vm, pm, runs,
                            fig_title=title, panel_titles=panels,
                            source_nodes=[1],
                            receiver_nodes=[OUTER[3]],
                            ann_list=ann, event_marks=ev,
                            verdict_real=v_real, verdict_amp=v_amp,
                            amp_badge="viz × 2",
                            energy_labels=e_lbls,
                            bias_overlay_funcs=biases, sym_clip=0.05)
        summary = ("★ Publicable trans-Planck:\nKnee a f≈15 MHz\n\n"
                   "  f(MHz)  Spread\n"
                   "  5       13%   ★ UV-robust\n"
                   "  10      15%   UV-robust\n"
                   "  15      50%   knee\n"
                   "  30      ×3    UV-sensitive\n"
                   "  60      ×36   ★★ UV-sens\n\n"
                   "Contribución empírica al\ndebate Jacobson 1991 /\nUnruh 1995.")
        render_sci_simple(exp_id, lang, title, runs, panels,
                           [1], summary)


def viz_M3(lang_set=("es", "en")):
    """Diagrama de fases Penrose — mostly sci with heatmap."""
    exp_id = "M3"
    for lang in lang_set:
        print(f"\n[{exp_id}] lang={lang}")
        # 4 representative runs from sweep
        runs = []
        for name in ["S1_om10_dt0", "S1_om25_dt0", "S1_om25_dt12",
                      "S1_om40_dt0"]:
            t, d = load_cache(exp_id, name)
            runs.append({"time": t, "data": d})
        if lang == "es":
            panels = ["Ω=10 dt=0\nMáx ganancia 4.05×",
                       "Ω=25 dt=0\nResonancia central",
                       "Ω=25 dt=12\nAsim máx +45.8%",
                       "Ω=40 dt=0\nfuera de banda"]
            title = "M3 — Diagrama de fases Penrose (Tier 1, extensión Torres 2017)\nSweep Ω × dt: ganancia 4.05× y asimetría +45.8 %"
            ann = [(30, "Sweep en (Ω, dt) explora el diagrama Penrose"),
                    (80, "Pico de resonancia cerca de Ω=25 MHz"),
                    (130, "Asimetría máxima en dt=12 ns (+45.8 %)"),
                    (180, "Contraintuitivo: dV grande → MENOR asimetría")]
            v_real = "Sweep Penrose 5×5: gain 4.05×   asimetría +45.8 %"
            v_amp = "Pico Ω=25 / dt=12: +45.8 % asimetría direccional (viz × 2)"
            e_lbls = ["Ω10 dt0", "Ω25 dt0", "Ω25 dt12", "Ω40 dt0"]
        else:
            panels = ["Ω=10 dt=0\nMax gain 4.05×",
                       "Ω=25 dt=0\nCentral resonance",
                       "Ω=25 dt=12\nMax asym +45.8%",
                       "Ω=40 dt=0\nout of band"]
            title = "M3 — Penrose phase diagram (Tier 1, Torres 2017 extension)\nΩ × dt sweep: gain 4.05× and asymmetry +45.8 %"
            ann = [(30, "Sweep (Ω, dt) explores Penrose diagram"),
                    (80, "Resonance peak near Ω=25 MHz"),
                    (130, "Maximum asymmetry at dt=12 ns (+45.8 %)"),
                    (180, "Counter-intuitive: large dV → SMALLER asym")]
            v_real = "Penrose 5×5 sweep: gain 4.05×   asymmetry +45.8 %"
            v_amp = "Peak Ω=25 / dt=12: +45.8 % directional asym (viz × 2)"
            e_lbls = ["Ω10 dt0", "Ω25 dt0", "Ω25 dt12", "Ω40 dt0"]
        ev = [(80, "resonance"), (130, "max asym")]
        biases = [bias_uniform(2.0)] * 4
        for pm in PARTICLE_MODES:
            for vm in ["real", "amp"]:
                render_ped(exp_id, lang, vm, pm, runs,
                            fig_title=title, panel_titles=panels,
                            source_nodes=[OUTER[0], OUTER[1], OUTER[2]],
                            receiver_nodes=[OUTER[3], OUTER[4], OUTER[5]],
                            ann_list=ann, event_marks=ev,
                            verdict_real=v_real, verdict_amp=v_amp,
                            amp_badge="viz × 2",
                            energy_labels=e_lbls,
                            bias_overlay_funcs=biases, sym_clip=0.4,
                            t_window=(20, 200))
        summary = ("★ Tier 1 publicable:\nExtensión Torres 2017\n\n"
                   "Sweep Ω × dt (5×5):\n  gain máx  = 4.05×\n  asim máx  = +45.8%\n\n"
                   "Sweep dV × inj (4×4):\n  asim máx  = +63.9%\n  asim DECRECE con dV\n  (contraintuitivo)\n\n"
                   "Pico Ω=25 = baseline K5 3.66×")
        render_sci_simple(exp_id, lang, title, runs, panels,
                           [OUTER[0], OUTER[1], OUTER[2]], summary)


def viz_N3(lang_set=("es", "en")):
    """Bremsstrahlung análogo."""
    exp_id = "N3"
    for lang in lang_set:
        print(f"\n[{exp_id}] lang={lang}")
        runs = []
        for name in ["uniform", "step_soft", "step_strong"]:
            t, d = load_cache(exp_id, name)
            runs.append({"time": t, "data": d})
        if lang == "es":
            panels = ["Uniforme (control)\nB/S = 1.21",
                       "Step suave\nB/S = 1.50",
                       "Step fuerte\nB/S = 1.71 (+41%)"]
            title = "N3 — Bremsstrahlung análogo\nSolitón decelera en step → radia broadband (+41 %)"
            ann = [(20, "Solitón 4V en n22"),
                    (60, "Atraviesa el gradiente de bias"),
                    (100, "Deceleración → radiación 40-100 MHz"),
                    (150, "Ratio B/S monotónico con fuerza del step")]
            v_real = "Bremsstrahlung análogo +41% en step fuerte\nratio E_high/E_low: 1.21 → 1.71"
            v_amp = "+41 % radiación broadband por deceleración (viz × 2)"
            e_lbls = ["unif", "step suave", "step fuerte"]
        else:
            panels = ["Uniform (control)\nB/S = 1.21",
                       "Soft step\nB/S = 1.50",
                       "Strong step\nB/S = 1.71 (+41%)"]
            title = "N3 — Analog bremsstrahlung\nSoliton decelerates in step → broadband emission (+41 %)"
            ann = [(20, "4V soliton at n22"),
                    (60, "Crosses bias gradient"),
                    (100, "Deceleration → 40-100 MHz emission"),
                    (150, "B/S ratio monotonic with step strength")]
            v_real = "Analog bremsstrahlung +41% in strong step\nratio E_high/E_low: 1.21 → 1.71"
            v_amp = "+41 % broadband emission from deceleration (viz × 2)"
            e_lbls = ["unif", "soft step", "strong step"]
        ev = [(60, "step"), (100, "radiate")]
        biases = [bias_uniform(3.0),
                   bias_radial({0: 2, 1: 2, 2: 3, 3: 4}),
                   bias_radial({0: 0.5, 1: 1, 2: 3, 3: 6})]
        for pm in PARTICLE_MODES:
            for vm in ["real", "amp"]:
                render_ped(exp_id, lang, vm, pm, runs,
                            fig_title=title, panel_titles=panels,
                            source_nodes=[OUTER[3]],
                            receiver_nodes=[0, 1, 4, 7],
                            ann_list=ann, event_marks=ev,
                            verdict_real=v_real, verdict_amp=v_amp,
                            amp_badge="viz × 2",
                            energy_labels=e_lbls,
                            bias_overlay_funcs=biases, sym_clip=0.5)
        summary = ("★ Publicable:\nBremsstrahlung análogo +41%\n\n"
                   "  Config       B/S\n"
                   "  uniforme     1.21\n"
                   "  step soft    1.50\n"
                   "  step strong  1.71\n\n"
                   "Solitón decelerado emite\nfracción mayor en banda alta\n(40-100 MHz vs 5-30 MHz).\n\n"
                   "Análogo cinemático de\nbremsstrahlung gravitatorio.")
        render_sci_simple(exp_id, lang, title, runs, panels,
                           [OUTER[3]], summary)


def viz_N4(lang_set=("es", "en")):
    """Cherenkov análogo — NEGATIVO."""
    exp_id = "N4"
    for lang in lang_set:
        print(f"\n[{exp_id}] lang={lang}")
        runs = []
        for name in ["V0p5", "V1p5", "V3p0", "V7p0"]:
            t, d = load_cache(exp_id, name)
            runs.append({"time": t, "data": d})
        if lang == "es":
            panels = ["V=0.5V (HWHM 120°)",
                       "V=1.5V (HWHM 120°)",
                       "V=3.0V (HWHM 120°)",
                       "V=7.0V (HWHM 120°)"]
            title = "N4 — Cherenkov análogo (resultado NEGATIVO informativo)\nNo se forma cono — cluster demasiado pequeño"
            ann = [(20, "Solitón con V_amp creciente"),
                    (60, "Propagación isotropica desde n22"),
                    (100, "HWHM angular = 120° constante (NO cono)"),
                    (150, "Cluster 3-anillos: ≤ 3 longitudes de formación")]
            v_real = "HWHM=120° constante (todos los V_amp)\nNO cono Cherenkov detectable en 3 anillos"
            v_amp = "Patrón isotrópico (no direccional) en todos los V_amp (viz × 2)"
            e_lbls = ["0.5V", "1.5V", "3.0V", "7.0V"]
        else:
            panels = ["V=0.5V (HWHM 120°)",
                       "V=1.5V (HWHM 120°)",
                       "V=3.0V (HWHM 120°)",
                       "V=7.0V (HWHM 120°)"]
            title = "N4 — Analog Cherenkov (NEGATIVE informative finding)\nNo cone forms — cluster too small"
            ann = [(20, "Soliton with increasing V_amp"),
                    (60, "Isotropic propagation from n22"),
                    (100, "Angular HWHM = 120° constant (NO cone)"),
                    (150, "3-ring cluster: ≤ 3 formation lengths")]
            v_real = "HWHM=120° constant (all V_amp)\nNO Cherenkov cone detectable in 3 rings"
            v_amp = "Isotropic pattern (non-directional) for all V_amp (viz × 2)"
            e_lbls = ["0.5V", "1.5V", "3.0V", "7.0V"]
        ev = [(60, "propagate"), (100, "isotropy")]
        biases = [bias_uniform(2.0)] * 4
        for pm in PARTICLE_MODES:
            for vm in ["real", "amp"]:
                render_ped(exp_id, lang, vm, pm, runs,
                            fig_title=title, panel_titles=panels,
                            source_nodes=[OUTER[3]],
                            receiver_nodes=list(OUTER),
                            ann_list=ann, event_marks=ev,
                            verdict_real=v_real, verdict_amp=v_amp,
                            amp_badge="viz × 2",
                            energy_labels=e_lbls,
                            bias_overlay_funcs=biases, sym_clip=1.0)
        summary = ("Hallazgo NEGATIVO informativo:\n"
                   "HWHM=120° en todos los V_amp\n\n"
                   "  V_amp  A(0°)  A(±60°) HWHM\n"
                   "  0.5V   1.02V  0.90V   120°\n"
                   "  7.0V   1.35V  1.19V   120°\n\n"
                   "Cluster es DEMASIADO pequeño\n(≤ 3 longitudes de formación).\n\n"
                   "Futuro: ≥5 anillos para\nresolver el cono.")
        render_sci_simple(exp_id, lang, title, runs, panels,
                           [OUTER[3]], summary)


def viz_S3(lang_set=("es", "en")):
    """Órbitas v1 (legacy 6 tiros)."""
    exp_id = "S3"
    for lang in lang_set:
        print(f"\n[{exp_id}] lang={lang}")
        runs = []
        for name in ["T1_radial_uniforme", "T1_radial_schwarz",
                      "T2_tang_schwarz_CCW", "T4_tang_schwarz_CW"]:
            t, d = load_cache(exp_id, name)
            runs.append({"time": t, "data": d})
        if lang == "es":
            panels = ["T1 radial uniforme",
                       "T1 radial Schwarzschild",
                       "T2 tangencial Schw CCW",
                       "T4 tangencial Schw CW"]
            title = "S3 — Órbitas (legacy v1: 6 tiros básicos)\nDeflexión angular pequeña; ver S3b para versión limpia"
            ann = [(20, "Pulso radial o tangencial"),
                    (60, "Métrica afecta la trayectoria"),
                    (100, "S3b extiende con régimen lineal"),
                    (140, "Asimetría CCW vs CW: análoga deflexión")]
            v_real = "Órbitas legacy — para análisis riguroso ver S3b"
            v_amp = "Asimetría dirección pulso ≈ 0.09V (viz × 2)"
            e_lbls = ["T1 unif", "T1 Schw", "T2 CCW", "T4 CW"]
        else:
            panels = ["T1 radial uniform", "T1 radial Schwarzschild",
                       "T2 tangential Schw CCW", "T4 tangential Schw CW"]
            title = "S3 — Orbits (legacy v1: 6 basic shots)\nSmall angular deflection; see S3b for clean version"
            ann = [(20, "Radial or tangential pulse"),
                    (60, "Metric affects trajectory"),
                    (100, "S3b extends with linear regime"),
                    (140, "CCW vs CW asymmetry: analog deflection")]
            v_real = "Legacy orbits — for rigorous analysis see S3b"
            v_amp = "Pulse direction asymmetry ≈ 0.09V (viz × 2)"
            e_lbls = ["T1 unif", "T1 Schw", "T2 CCW", "T4 CW"]
        ev = [(60, "metric"), (100, "deflection")]
        biases = [bias_uniform(2.0)] * 4
        for pm in PARTICLE_MODES:
            for vm in ["real", "amp"]:
                render_ped(exp_id, lang, vm, pm, runs,
                            fig_title=title, panel_titles=panels,
                            source_nodes=[OUTER[0]], well_node=0,
                            receiver_nodes=[OUTER[3]],
                            ann_list=ann, event_marks=ev,
                            verdict_real=v_real, verdict_amp=v_amp,
                            amp_badge="viz × 2",
                            energy_labels=e_lbls,
                            bias_overlay_funcs=biases, sym_clip=0.4)
        summary = ("S3 legacy v1 (6 tiros)\n"
                   "Resultados modestos; S3b\ntiene 10 exp y métrica\nlimpia con 3 fuentes phased.\n\n"
                   "Mantener S3 como referencia\nhistórica del análogo #5.")
        render_sci_simple(exp_id, lang, title, runs, panels,
                           [OUTER[0]], summary)


def viz_D2(lang_set=("es", "en")):
    """Difracción 2D (Huygens)."""
    exp_id = "D2"
    for lang in lang_set:
        print(f"\n[{exp_id}] lang={lang}")
        t, d = load_cache(exp_id, "D2")
        runs = [{"time": t, "data": d}]
        if lang == "es":
            panels = ["Pulso central n0\nFrente isotropico (CV=0%)"]
            title = "D2 — Difracción 2D (principio de Huygens)\nPulso central → anillos concéntricos perfectos"
            ann = [(20, "Pulso 5 ns en n0 (centro)"),
                    (40, "Frente se expande radialmente"),
                    (75, "Anillos atraviesan ring-1, 2, 3"),
                    (110, "Simetría C6 perfecta: CV=0%")]
            v_real = "Isotropía perfecta CV=0% — cluster actúa como medio 2D ideal"
            v_amp = "Velocidad efectiva 1932 km/s (70% de v_DC teórica)"
            e_lbls = ["Huygens"]
        else:
            panels = ["Central pulse n0\nIsotropic front (CV=0%)"]
            title = "D2 — 2D diffraction (Huygens principle)\nCentral pulse → perfect concentric rings"
            ann = [(20, "5 ns pulse at n0 (center)"),
                    (40, "Front expands radially"),
                    (75, "Rings cross ring-1, 2, 3"),
                    (110, "Perfect C6 symmetry: CV=0%")]
            v_real = "Perfect isotropy CV=0% — cluster acts as ideal 2D medium"
            v_amp = "Effective velocity 1932 km/s (70% of theoretical v_DC)"
            e_lbls = ["Huygens"]
        ev = [(40, "ring-1"), (75, "outer")]
        biases = [bias_uniform(2.0)]
        for pm in PARTICLE_MODES:
            for vm in ["real", "amp"]:
                render_ped(exp_id, lang, vm, pm, runs,
                            fig_title=title, panel_titles=panels,
                            source_nodes=[0],
                            receiver_nodes=list(OUTER),
                            ann_list=ann, event_marks=ev,
                            verdict_real=v_real, verdict_amp=v_amp,
                            amp_badge="viz × 2",
                            energy_labels=e_lbls,
                            bias_overlay_funcs=biases, sym_clip=0.4,
                            t_window=(0, 150),
                            slow_mo_window=(30, 90))
        summary = ("Isotropía: CV = 0.00%\n"
                   "Velocidad efectiva: 1932 km/s\n"
                   "(70 % de v_DC teórica)\n\n"
                   "Cluster funciona como\nmedio isotrópico 2D ideal\npara todos los experimentos\ngeométricos posteriores.")
        render_sci_simple(exp_id, lang, title, runs, panels,
                           [0], summary)


def viz_D4(lang_set=("es", "en")):
    """Lensing focusing — D4."""
    exp_id = "D4"
    for lang in lang_set:
        print(f"\n[{exp_id}] lang={lang}")
        runs = []
        for name in ["uniforme", "schwarzschild"]:
            t, d = load_cache(exp_id, name)
            runs.append({"time": t, "data": d})
        if lang == "es":
            panels = ["Uniforme (ratio 1.19)",
                       "Schwarzschild (ratio 1.25 +5%)"]
            title = "D4 — Lensing radial (focusing modesto +5 %)\nVer G1 para resultado fuerte de lensing"
            ann = [(20, "Inyección radial frontal en n19"),
                    (75, "Cruza el pozo (Schwarzschild)"),
                    (140, "Concentración axial vs lateral: +5%")]
            v_real = "Focusing modesto +5% — D4 es complemento, G1 es resultado fuerte"
            v_amp = "Ratio axial/lat: 1.19 → 1.25 (+5%)"
            e_lbls = ["Uniforme", "Schwarzschild"]
        else:
            panels = ["Uniform (ratio 1.19)",
                       "Schwarzschild (ratio 1.25 +5%)"]
            title = "D4 — Radial lensing (modest +5 % focusing)\nSee G1 for strong lensing result"
            ann = [(20, "Radial frontal injection at n19"),
                    (75, "Crosses well (Schwarzschild)"),
                    (140, "Axial vs lateral concentration: +5%")]
            v_real = "Modest +5% focusing — D4 is complement, G1 is strong result"
            v_amp = "Axial/lat ratio: 1.19 → 1.25 (+5%)"
            e_lbls = ["Uniform", "Schwarzschild"]
        ev = [(75, "well"), (140, "focus")]
        biases = [bias_uniform(2.0),
                   bias_radial({0: 0, 1: 1, 2: 3, 3: 8})]
        for pm in PARTICLE_MODES:
            for vm in ["real", "amp"]:
                render_ped(exp_id, lang, vm, pm, runs,
                            fig_title=title, panel_titles=panels,
                            source_nodes=[OUTER[0]],
                            receiver_nodes=[OUTER[3]],
                            ann_list=ann, event_marks=ev,
                            verdict_real=v_real, verdict_amp=v_amp,
                            amp_badge="viz × 2",
                            energy_labels=e_lbls,
                            bias_overlay_funcs=biases, sym_clip=0.5)
        summary = ("Lensing radial: +5%\n"
                   "  Uniforme: ratio 1.19\n"
                   "  Schwarz:  ratio 1.25\n\n"
                   "D4 confirma focusing por\ncompletitud. El experimento\nFUERTE de lensing es S3\n(deflexión orbital) y G1\n(Einstein arc).")
        render_sci_simple(exp_id, lang, title, runs, panels,
                           [OUTER[0]], summary)


def viz_D5(lang_set=("es", "en")):
    """Redshift gravitatorio — D5."""
    exp_id = "D5"
    for lang in lang_set:
        print(f"\n[{exp_id}] lang={lang}")
        runs = []
        for name in ["uniforme", "schwarzschild"]:
            t, d = load_cache(exp_id, name)
            runs.append({"time": t, "data": d})
        if lang == "es":
            panels = ["Uniforme\nλ(0)/λ(outer) = 0.50",
                       "Schwarzschild\nλ(0)/λ(outer) = 0.74"]
            title = "D5 — Redshift gravitatorio análogo (factor 1.49)\nλ_local cambia al entrar al pozo"
            ann = [(20, "Sonda CW 30 MHz en n19 (siempre activa)"),
                    (100, "Atraviesa el pozo Schwarzschild"),
                    (200, "λ local medida vía fase compleja"),
                    (300, "λ(centro)/λ(outer) factor 1.49 vs uniforme")]
            v_real = "Redshift relativo 1.49 — λ_local cambia con r en Schwarzschild"
            v_amp = "λ_local en centro: 0.50 (unif) → 0.74 (Schw) — factor 1.49"
            e_lbls = ["Uniforme", "Schwarzschild"]
        else:
            panels = ["Uniform\nλ(0)/λ(outer) = 0.50",
                       "Schwarzschild\nλ(0)/λ(outer) = 0.74"]
            title = "D5 — Analog gravitational redshift (factor 1.49)\nλ_local changes entering the well"
            ann = [(20, "30 MHz CW probe at n19 (always on)"),
                    (100, "Crosses Schwarzschild well"),
                    (200, "λ local measured via complex phase"),
                    (300, "λ(center)/λ(outer) factor 1.49 vs uniform")]
            v_real = "Relative redshift 1.49 — λ_local changes with r in Schwarzschild"
            v_amp = "λ_local at center: 0.50 (unif) → 0.74 (Schw) — factor 1.49"
            e_lbls = ["Uniform", "Schwarzschild"]
        ev = [(100, "well"), (300, "redshift")]
        biases = [bias_uniform(2.0),
                   bias_radial({0: 0, 1: 1, 2: 3, 3: 8})]
        for pm in PARTICLE_MODES:
            for vm in ["real", "amp"]:
                render_ped(exp_id, lang, vm, pm, runs,
                            fig_title=title, panel_titles=panels,
                            source_nodes=[OUTER[0]],
                            receiver_nodes=[0],
                            ann_list=ann, event_marks=ev,
                            verdict_real=v_real, verdict_amp=v_amp,
                            amp_badge="viz × 2",
                            energy_labels=e_lbls,
                            bias_overlay_funcs=biases, sym_clip=0.05,
                            t_window=(20, 400))
        summary = ("Redshift relativo: 1.49\n"
                   "  Uniforme: 0.50\n"
                   "  Schwarz:  0.74\n\n"
                   "Caveat: cluster termina en\nR=50Ω (no matched a Z₀≈114Ω)\n→ reflexiones internas.\n\n"
                   "Cambio entre uniforme y\nSchw es real y significativo.")
        render_sci_simple(exp_id, lang, title, runs, panels,
                           [OUTER[0]], summary)


def viz_N2(lang_set=("es", "en")):
    """KdV scattering / integrability — 1D experiment.
    Genera GIFs animados con reveal progresivo de los 4 spacetime panels.
    """
    from matplotlib import animation
    exp_id = "N2"
    print(f"\n[{exp_id}] (1D experimento — render animado)\n")
    for lang in lang_set:
        print(f"  lang={lang}")
        configs = [("V1p0", "+0.78%", "I=0.95"),
                    ("V2p0", "-1.48%", "I=0.94"),
                    ("V4p0", "-7.83%", "I=0.50"),
                    ("V5p0", "-10.38%", "I=0.34")]
        runs = []
        for name, delta, integ in configs:
            t, d = load_cache(exp_id, f"{name}_col")
            runs.append({"time": t, "data": d, "delta": delta,
                          "integ": integ})
        title_es = ("N2 — KdV scattering / integrabilidad ★★★\n"
                    "I cae de 0.95 (V=1V) a 0.34 (V=5V): integrabilidad rota")
        title_en = ("N2 — KdV scattering / integrability ★★★\n"
                    "I drops from 0.95 (V=1V) to 0.34 (V=5V): integrability broken")
        verdict_es = ("KdV preservado a V=1V (I=0.95) → ROTO a V=5V (I=0.34)\n"
                       "Mecanismo: BB814 M=1.14 ≠ M=2 del KdV puro")
        verdict_en = ("KdV preserved at V=1V (I=0.95) → BROKEN at V=5V (I=0.34)\n"
                       "Mechanism: BB814 M=1.14 ≠ M=2 of pure KdV")

        for vm in ["real", "amp"]:
            for pm in PARTICLE_MODES:
                out_name = f"{exp_id}_{pm}_{vm}_{lang}.gif"
                print(f"  -> Render {out_name} (1D variant)")
                fig, axes = plt.subplots(1, 4, figsize=(15, 5.2))
                fig.suptitle(title_es if lang == "es" else title_en,
                              fontsize=12, fontweight="bold")
                if vm == "amp":
                    vu.render_amp_badge(fig, "viz × 2")
                verdict_artist = vu.render_verdict_text(
                    fig, verdict_es if lang == "es" else verdict_en,
                    fontsize=14)

                # Compute spacetimes
                spacetimes = []
                for r in runs:
                    keys = sorted(r["data"].keys())
                    V = np.stack([r["data"][n] for n in keys])
                    spacetimes.append((r["time"], V, keys))

                # Set up imshow per panel + overlays per particle_mode
                ims = []
                overlays_per_panel = []
                for ax, (t_arr, V, keys), (name, delta, integ) in \
                        zip(axes, spacetimes, configs):
                    clip = np.percentile(np.abs(V), 99)
                    V_init = np.full_like(V, np.nan)
                    im = ax.imshow(V_init.T, aspect="auto", origin="lower",
                                    cmap="RdBu_r",
                                    extent=[0, V.shape[0],
                                             t_arr[0], t_arr[-1]],
                                    vmin=-clip, vmax=+clip,
                                    interpolation="bilinear")
                    ax.set_title(f"V={name.replace('p','.').replace('V','')}V"
                                  f"  Δ={delta}\n{integ}", fontsize=10)
                    ax.set_xlabel("nodo")
                    ims.append((im, V))

                    ov = {}
                    if pm == "cent":
                        N_x = V.shape[0]
                        E = V ** 2
                        x_arr = np.arange(N_x)
                        with np.errstate(invalid="ignore", divide="ignore"):
                            x_cen = (E * x_arr[:, None]).sum(0) / np.maximum(E.sum(0), 1e-12)
                        ln, = ax.plot([], [], "-", color="gold",
                                      lw=2.5, alpha=0.85, zorder=10)
                        ov["centroid"] = (ln, x_cen, t_arr)
                    elif pm == "3p":
                        N_x = V.shape[0]
                        probes = [N_x // 4, N_x // 2, 3 * N_x // 4]
                        colors = ["#FFD700", "#FF4FFF", "#00E5FF"]
                        probe_lines = []
                        for nm, c in zip(probes, colors):
                            ln, = ax.plot([], [], "-", color=c,
                                          lw=1.4, alpha=0.85, zorder=10)
                            probe_lines.append((ln, nm))
                        ov["probes"] = probe_lines
                    overlays_per_panel.append(ov)
                axes[0].set_ylabel("t (ns)")

                # Animation: reveal time progressively
                n_frames = 60
                t_max = max(st[0][-1] for st in spacetimes)
                t_min = min(st[0][0] for st in spacetimes)
                ts = np.linspace(t_min, t_max, n_frames)
                verdict_hold = 15
                total_frames = n_frames + verdict_hold

                def update(fi):
                    if fi < n_frames:
                        t_cur = ts[fi]
                        if verdict_artist is not None and verdict_artist.get_visible():
                            verdict_artist.set_visible(False)
                    else:
                        t_cur = t_max
                        if verdict_artist is not None and not verdict_artist.get_visible():
                            verdict_artist.set_visible(True)
                    for (im, V), (t_arr, _, _), ov in zip(
                            ims, spacetimes, overlays_per_panel):
                        idx = int(np.argmin(np.abs(t_arr - t_cur)))
                        V_show = V.copy()
                        V_show[:, idx+1:] = np.nan
                        im.set_data(V_show.T)
                        if "centroid" in ov:
                            ln, x_cen, t_arr_ov = ov["centroid"]
                            ln.set_data(x_cen[:idx+1], t_arr_ov[:idx+1])
                        if "probes" in ov:
                            v_scale = 3.0 / max(np.abs(V).max(), 1e-6)
                            for ln, nm in ov["probes"]:
                                v_trace = V[nm, :idx+1]
                                t_trace = t_arr[:idx+1]
                                v_scaled = nm + v_trace * v_scale
                                ln.set_data(v_scaled, t_trace)
                    return [im for im, _ in ims]

                ani = animation.FuncAnimation(fig, update,
                                                frames=total_frames,
                                                interval=120, blit=False)
                plt.tight_layout()
                out_path = os.path.join(out_paths(exp_id)[0], out_name)
                ani.save(out_path, writer="pillow", fps=10, dpi=70)
                plt.close(fig)
                try:
                    script = os.path.join(PROJECT_ROOT, "sims", "lib",
                                            "compress_gif.py")
                    if os.path.exists(script):
                        import subprocess
                        subprocess.run(["python", script, out_path, "3.5"],
                                        check=False)
                except Exception:
                    pass
        # Sci PNG
        out_name_sci = f"{exp_id}_sci_{lang}.png"
        out_path_sci = os.path.join(out_paths(exp_id)[1], out_name_sci)
        print(f"  -> Render {out_name_sci}")
        fig, axes = plt.subplots(2, 2, figsize=(12, 8))
        title = title_es if lang == "es" else title_en
        fig.suptitle(title, fontsize=11)
        for ax, r, cfg in zip(axes.flat, runs, configs):
            name, delta, integ = cfg
            V = np.stack([r["data"][n] for n in sorted(r["data"].keys())])
            clip = np.percentile(np.abs(V), 99)
            ax.imshow(V.T, aspect="auto", origin="lower",
                       cmap="RdBu_r",
                       extent=[0, V.shape[0],
                                r["time"][0], r["time"][-1]],
                       vmin=-clip, vmax=+clip)
            ax.set_title(f"V_amp = {name.replace('p','.').replace('V','')} V"
                          f"  Δ={delta}  {integ}",
                          fontsize=10)
            ax.set_xlabel("nodo"); ax.set_ylabel("t (ns)")
        plt.tight_layout()
        plt.savefig(out_path_sci, dpi=140)
        plt.close(fig)


# ============================================================
#   Main entry
# ============================================================

VIZ_FNS = {
    "S2": viz_S2, "K1": viz_K1, "F": viz_F,
    "M1": viz_M1, "M2": viz_M2, "M3": viz_M3, "M4": viz_M4,
    "M5": viz_M5, "M6": viz_M6, "M7": viz_M7,
    "N2": viz_N2, "N3": viz_N3, "N4": viz_N4,
    "S3": viz_S3, "D2": viz_D2, "D4": viz_D4, "D5": viz_D5,
}


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--only", help="IDs separados por comas")
    args = p.parse_args()
    only = set(args.only.split(",")) if args.only else None
    for exp_id, fn in VIZ_FNS.items():
        if only and exp_id not in only:
            continue
        print(f"\n{'='*40}\n  {exp_id}\n{'='*40}")
        try:
            fn()
        except Exception as e:
            print(f"  ERROR: {e}")
            import traceback
            traceback.print_exc()
