#!/usr/bin/env python3
"""04_make_fig4_hydro_matched_decoy.py — Figure 4 (v1.1.0): hydropathy-matched
shuffle falsification test (three-way comparison, 15 models).

Panels (one point per model, 5 models per run):
  A  ipTM
  B  peptide-chain pLDDT (C-alpha mean; open diamonds = helix window 11-33)
  C  cross-chain PAE minimum (A->B and B->A pooled, Angstrom; lower = better)
  D  contacts with the SERCA M2-M6-M9 groove (dashed line = >= 5 = groove entry)

Runs:
  DECOY  first shuffle (composition-matched only; 11-33 mean KD 1.6609; seed 25006)
  HYDRO  second shuffle (block hydropathy-matched; 11-33 mean KD 2.9652 = original; seed 25007)
  LINC2b LINC03112 42-aa peptide (original; 11-33 mean KD 2.9652; seed 25003)

Reads results/af3_25model_table.csv and writes
figures/fig4_hydro_matched_decoy_falsification.png (300 dpi) and .pdf.
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.dirname(HERE)
RES = os.path.join(PKG, "results")
FIG = os.path.join(PKG, "figures")
os.makedirs(FIG, exist_ok=True)

df = pd.read_csv(os.path.join(RES, "af3_25model_table.csv"))

ORDER = ["DECOY", "HYDRO", "LINC2b"]
SHORT = {"DECOY": "shuffle #1\ncomposition-only\nseed 25006",
         "HYDRO": "shuffle #2\nhydropathy-matched\nseed 25007",
         "LINC2b": "LINC03112\noriginal\nseed 25003"}
COL = {"DECOY": "#7B4FA0", "HYDRO": "#2A9D8F", "LINC2b": "#1B7837"}


def strip_panel(ax, values, title, ylabel, ylim, hline=None, hline_label=None,
                hline_x=0.5, extra=None, annotate=None, fmt="{:.2f}"):
    rng = np.random.default_rng(11)
    for i, run in enumerate(ORDER):
        v = np.asarray(values[run], dtype=float)
        x = i + rng.uniform(-0.13, 0.13, len(v))
        ax.scatter(x, v, s=34, color=COL[run], edgecolors="white", linewidths=0.6, zorder=3)
        ax.plot([i - 0.22, i + 0.22], [np.mean(v), np.mean(v)], color=COL[run], lw=1.7, zorder=2)
        if extra is not None:
            ax.scatter(x, extra[run], s=26, marker="D", facecolors="none", edgecolors=COL[run],
                       linewidths=1.2, zorder=4)
    if hline is not None:
        ax.axhline(hline, color="#888888", ls="--", lw=0.9)
        if hline_label:
            ax.text(hline_x, hline, " " + hline_label, transform=ax.get_yaxis_transform(),
                    ha="left", va="bottom", fontsize=6.8, color="#666666")
    ax.set_xticks(range(len(ORDER)))
    ax.set_xticklabels([f"{SHORT[r]}\n{fmt.format(values[r].min())}–{fmt.format(values[r].max())}" for r in ORDER],
                       fontsize=7.0)
    ax.set_title(title, loc="left", fontweight="bold", fontsize=9.4)
    ax.set_ylabel(ylabel, fontsize=8.3)
    ax.set_ylim(*ylim)
    if annotate:
        ax.text(0.015, 0.985, annotate, transform=ax.transAxes, va="top", ha="left", fontsize=6.9,
                color="#333333")
    ax.grid(axis="y", alpha=0.16)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


fig, axes = plt.subplots(2, 2, figsize=(11.6, 7.9))
ax = axes[0, 0]
strip_panel(ax, {r: df[df.run == r]["iptm"].values for r in ORDER},
            "A  Interface confidence (ipTM)", "ipTM", ylim=(0, 0.60),
            hline=0.5, hline_label="0.5 (low-confidence below)", hline_x=0.73,
            annotate="LINC03112 − shuffle #1: mean +0.112 (5/5 higher)\n"
                     "LINC03112 − shuffle #2: mean +0.056 (2/5 higher, 2 tied, 1 lower)\n"
                     "→ most of the v1.0.0 ipTM gap is a hydrophobicity effect")

ax = axes[0, 1]
strip_panel(ax, {r: df[df.run == r]["plddt_A_mean"].values for r in ORDER},
            "B  Peptide-chain pLDDT (Cα mean; ◇ = helix window 11–33)", "pLDDT", ylim=(25, 72),
            hline=50, hline_label="50 (very low)", hline_x=0.03,
            extra={r: df[df.run == r]["plddt_A_helix_11_33"].values for r in ORDER},
            annotate="Δ vs LINC03112: shuffle #1 +17.6 → shuffle #2 +4.5 (5/5)\n"
                     "helix 11–33: +22.5 → +7.0 (5/5)  ·  filled = chain A, ◇ = 11–33")

ax = axes[1, 0]
strip_panel(ax, {r: df[df.run == r]["pae_cross_min"].values for r in ORDER},
            "C  Cross-chain PAE minimum (A→B and B→A pooled)", "PAE min (Å)", ylim=(10, 28),
            annotate="lower = better; Δ vs LINC03112: −3.1 Å (5/5) → −1.5 Å (3/5)\n"
                     "shuffle #2 m0–m3: 15.1, 16.3, 16.5, 16.4 Å (same range as original)")

ax = axes[1, 1]
strip_panel(ax, {r: df[df.run == r]["n_groove_M2M6M9"].values for r in ORDER},
            "D  Contacts with the SERCA M2–M6–M9 groove", "groove residues contacted (≤ 4.5 Å)",
            ylim=(0, 21), hline=5, hline_label="≥ 5 = groove entry", hline_x=0.40, fmt="{:.0f}",
            annotate="groove entry: shuffle #1 3/5 · shuffle #2 4/5 · LINC03112 5/5\n"
                     "shuffle #2 groove counts 10, 10, 10, 16, 0 (m4: C-terminal surface 920–1041)\n"
                     "C-term acidic–K328 salt bridge: shuffle #2 2/5 (D40) vs LINC03112 3/5 (D37)")

fig.suptitle("Figure 4 · Hydropathy-matched shuffle falsification test — 3 runs × 5 models = 15 AF3 models (SERCA2b)\n"
             "shuffle #2 matches block hydropathy (11–33 mean KD 2.9652; GRAVY 1.5214) and reproduces most of the v1.0.0 gap",
             fontsize=9.8, fontweight="bold", x=0.01, ha="left", y=0.995)
fig.tight_layout(rect=(0, 0, 1, 0.935))
out_png = os.path.join(FIG, "fig4_hydro_matched_decoy_falsification.png")
out_pdf = os.path.join(FIG, "fig4_hydro_matched_decoy_falsification.pdf")
fig.savefig(out_png, dpi=300)
fig.savefig(out_pdf)
plt.close(fig)
print("wrote", out_png, out_pdf)
