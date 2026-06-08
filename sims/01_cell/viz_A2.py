"""
============================================================
  viz_A2.py — Varactor BB814 curva C-V sci-only
============================================================

Modelo SPICE: CJO=56pF, VJ=2.0V, M=1.14, BV=20V, RS=2Ω, TT=1ns
"""

import os, sys, numpy as np
import matplotlib.pyplot as plt

PROJECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(PROJECT_ROOT, "sims", "lib"))
import viz as vu
vu.setup_plot_style()

EXP_ID = "A2"
DATA = os.path.join(PROJECT_ROOT, "data")
SCI_DIR = os.path.join(DATA, "figuras", "sci", EXP_ID)
os.makedirs(SCI_DIR, exist_ok=True)

CJO = 56e-12
VJ = 2.0
M = 1.14
BV = 20.0
DATASHEET = [(0, 56), (1, 35), (2, 25.4), (3, 19),
              (4, 16), (6, 11.5), (8, 9), (12, 7)]


STRINGS = {
    "es": {
        "title": "A2 — Varactor BB814 curva C-V",
        "subtitle": ("Modelo SPICE: CJO=56pF, VJ=2.0V, M=1.14   ·   "
                     "ambos diodos al mismo nodo RF, cátodo a Vbias"),
        "label_v": "V_bias (V)",
        "label_c": "Capacitancia (pF)",
        "label_c_total": "C total (2 diodos paralelo) (pF)",
        "panel_cv": "Curva C(V) modelo vs datasheet",
        "panel_cv_log": "C(V) escala log",
        "panel_dcdv": "dC/dV (nolinealidad → KdV)",
        "panel_summary": "Parámetros y decisiones",
    },
    "en": {
        "title": "A2 — Varactor BB814 C-V curve",
        "subtitle": ("SPICE model: CJO=56pF, VJ=2.0V, M=1.14   ·   "
                     "both diodes to same RF node, cathode to Vbias"),
        "label_v": "V_bias (V)",
        "label_c": "Capacitance (pF)",
        "label_c_total": "C total (2 diodes parallel) (pF)",
        "panel_cv": "C(V) model vs datasheet",
        "panel_cv_log": "C(V) log scale",
        "panel_dcdv": "dC/dV (nonlinearity → KdV)",
        "panel_summary": "Parameters and decisions",
    },
}


def C_model(V):
    return CJO / (1 + V / VJ) ** M * 1e12  # pF


def make_sci(lang):
    S = STRINGS[lang]
    out_path = os.path.join(SCI_DIR, f"{EXP_ID}_sci_{lang}.png")
    print(f"  -> {out_path}")

    V_arr = np.linspace(0, 15, 500)
    C_arr = C_model(V_arr)
    V_ds = np.array([d[0] for d in DATASHEET])
    C_ds = np.array([d[1] for d in DATASHEET])

    fig = plt.figure(figsize=(13, 9))
    fig.suptitle(f"{S['title']}\n{S['subtitle']}", fontsize=11)

    # 1: C(V) lineal
    ax = fig.add_subplot(2, 2, 1)
    ax.plot(V_arr, C_arr, "-", color="royalblue", lw=2, label="modelo SPICE")
    ax.plot(V_ds, C_ds, "o", color="crimson", ms=10, mfc="white",
            mec="crimson", mew=2, label="datasheet")
    ax.set_xlabel(S["label_v"]); ax.set_ylabel(S["label_c"])
    ax.set_title(S["panel_cv"], fontsize=10)
    ax.legend(fontsize=9); ax.grid(alpha=0.3)
    ax.set_xlim([0, 12])

    # 2: log
    ax = fig.add_subplot(2, 2, 2)
    ax.semilogy(V_arr, C_arr, "-", color="royalblue", lw=2)
    ax.semilogy(V_ds, C_ds, "o", color="crimson", ms=10, mfc="white",
                 mec="crimson", mew=2, label="datasheet")
    ax.set_xlabel(S["label_v"]); ax.set_ylabel(S["label_c"])
    ax.set_title(S["panel_cv_log"], fontsize=10)
    ax.grid(alpha=0.3, which="both")

    # 3: dC/dV
    ax = fig.add_subplot(2, 2, 3)
    dCdV = np.gradient(C_arr, V_arr)
    ax.plot(V_arr, -dCdV, "-", color="darkgreen", lw=2)
    ax.axvline(2.0, color="red", lw=1, ls="--", label="V_bias=2V (NLTL final)")
    ax.set_xlabel(S["label_v"]); ax.set_ylabel("−dC/dV (pF/V)")
    ax.set_title(S["panel_dcdv"], fontsize=10)
    ax.legend(fontsize=8); ax.grid(alpha=0.3)
    ax.set_xlim([0, 8])

    # 4: Summary
    ax = fig.add_subplot(2, 2, 4)
    ax.axis("off")
    if lang == "es":
        text = ("Modelo SPICE BB814:\n"
                "  CJO = 56 pF\n"
                "  VJ  = 2.0 V\n"
                "  M   = 1.14\n"
                "  BV  = 20 V\n"
                "  RS  = 2 Ω\n"
                "  TT  = 1 ns\n\n"
                "Config NLTL: 2 diodos\nen paralelo (package SOT-23)\n"
                f"al mismo nodo RF.\nC(2V) = {2 * C_model(2):.1f} pF\n\n"
                "Caveat: M=1.14 ≠ 2 (KdV puro)\n"
                "→ N2 integrabilidad rota a alto V")
    else:
        text = ("BB814 SPICE model:\n"
                "  CJO = 56 pF\n"
                "  VJ  = 2.0 V\n"
                "  M   = 1.14\n"
                "  BV  = 20 V\n"
                "  RS  = 2 Ω\n"
                "  TT  = 1 ns\n\n"
                "NLTL config: 2 diodes\nin parallel (SOT-23 package)\n"
                f"at same RF node.\nC(2V) = {2 * C_model(2):.1f} pF\n\n"
                "Caveat: M=1.14 ≠ 2 (pure KdV)\n"
                "→ N2 integrability broken at high V")
    ax.text(0.05, 0.95, text, ha="left", va="top",
            family="monospace", fontsize=10, transform=ax.transAxes,
            bbox=dict(boxstyle="round,pad=0.5", facecolor="#fffacd",
                       edgecolor="black"))

    plt.tight_layout()
    plt.savefig(out_path, dpi=140, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    print(f"[{EXP_ID}] Rendering sci PNGs (analytical)...")
    for lang in ["es", "en"]:
        make_sci(lang)
    print(f"[{EXP_ID}] Done.")
