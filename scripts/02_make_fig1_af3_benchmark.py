#!/usr/bin/env python3
"""02_make_fig1_af3_benchmark.py — Figure 1: four-run, 20-model AF3 benchmark.

Panels (one point per model, 5 models per run):
  A  ipTM (interface confidence)
  B  peptide-chain pLDDT (C-alpha mean; open diamonds = hydrophobic helix window 11-33)
  C  cross-chain PAE minimum (A->B and B->A pooled, Angstrom; lower = better)
  D  contacts with the SERCA M2-M6-M9 groove (TM2 90-110, TM6 787-807, TM9 930-948);
     dashed line = groove-entry criterion (>= 5 residues at <= 4.5 A)

Reads results/af3_20model_table.csv and writes
figures/fig1_af3_4run_20model_benchmark.png (300 dpi) and .pdf.
"""
import json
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

df = pd.read_csv(os.path.join(RES, "af3_20model_table.csv"))

ORDER = ["SLN", "LINC2b", "LINC2a", "DECOY"]
SHORT = {"SLN": "SLN", "LINC2b": "LINC03112×2b", "LINC2a": "LINC03112×2a", "DECOY": "shuffle×2b"}
COL = {"SLN": "#4C78A8", "LINC2b": "#1B7837", "LINC2a": "#E08214", "DECOY": "#7B4FA0"}


def strip_panel(ax, values, title, ylabel, ylim, hline=None, hline_label=None,
                hline_x=0.5, extra=None, annotate=None):
    rng = np.random.default_rng(7)
    for i, run in enumerate(ORDER):
        v = np.asarray(values[run], dtype=float)
        x = i + rng.uniform(-0.14, 0.14, len(v))
        ax.scatter(x, v, s=30, color=COL[run], edgecolors="white", linewidths=0.6, zorder=3)
        ax.plot([i - 0.22, i + 0.22], [np.mean(v), np.mean(v)], color=COL[run], lw=1.6, zorder=2)
        if extra is not None:
            ax.scatter(x, extra[run], s=24, marker="D", facecolors="none", edgecolors=COL[run],
                       linewidths=1.2, zorder=4)
    if hline is not None:
        ax.axhline(hline, color="#888888", ls="--", lw=0.9)
        if hline_label:
            ax.text(hline_x, hline, " " + hline_label, transform=ax.get_yaxis_transform(),
                    ha="left", va="bottom", fontsize=6.8, color="#666666")
    ax.set_xticks(range(4))
    ax.set_xticklabels([f"{SHORT[r]}\n{values[r].min():.2f}–{values[r].max():.2f}" for r in ORDER], fontsize=7.2)
    ax.set_title(title, loc="left", fontweight="bold", fontsize=9.4)
    ax.set_ylabel(ylabel, fontsize=8.3)
    ax.set_ylim(*ylim)
    if annotate:
        ax.text(0.015, 0.985, annotate, transform=ax.transAxes, va="top", ha="left", fontsize=6.9,
                color="#333333")
    ax.grid(axis="y", alpha=0.16)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


fig, axes = plt.subplots(2, 2, figsize=(11.0, 7.8))
ax = axes[0, 0]
strip_panel(ax, {r: df[df.run == r]["iptm"].values for r in ORDER},
            "A  Interface confidence (ipTM)", "ipTM", ylim=(0, 0.70),
            hline=0.5, hline_label="0.5 (low-confidence below)", hline_x=0.18,
            annotate="LINC03112×2b − shuffle×2b: mean +0.112 (5/5 models higher)\n"
                     "SLN positive-control peak 0.56 (model 0)")

ax = axes[0, 1]
strip_panel(ax, {r: df[df.run == r]["plddt_A_mean"].values for r in ORDER},
            "B  Peptide-chain pLDDT (Cα mean; ◇ = helix window 11–33)", "pLDDT", ylim=(25, 76),
            hline=50, hline_label="50 (very low)", hline_x=0.57,
            extra={r: df[df.run == r]["plddt_A_helix_11_33"].values for r in ORDER},
            annotate="filled circles = whole chain A; open diamonds = residues 11–33\n"
                     "LINC03112×2b − shuffle×2b: mean +17.6 (5/5)")

ax = axes[1, 0]
strip_panel(ax, {r: df[df.run == r]["pae_cross_min"].values for r in ORDER},
            "C  Cross-chain PAE minimum (A→B and B→A pooled)", "PAE min (Å)", ylim=(5, 26),
            annotate="lower = better; LINC03112×2b − shuffle×2b: mean −3.1 Å (5/5 lower)")

ax = axes[1, 1]
strip_panel(ax, {r: df[df.run == r]["n_groove_M2M6M9"].values for r in ORDER},
            "D  Contacts with the SERCA M2–M6–M9 groove", "groove residues contacted (≤ 4.5 Å)",
            ylim=(0, 21), hline=5, hline_label="≥ 5 = groove entry", hline_x=0.40,
            annotate="SLN 1/5 · LINC03112×2b 5/5 · LINC03112×2a 3/5 · shuffle 3/5\n"
                     "→ groove placement alone is NOT sequence-specific")

fig.suptitle("Figure 1 · Four-run, 20-model AlphaFold Server benchmark — LINC03112 42-aa peptide vs SERCA2b / SERCA2a\n"
             "with positive (SLN, 31 aa) and negative (composition-matched shuffle, 42 aa) controls",
             fontsize=10.2, fontweight="bold", x=0.01, ha="left", y=0.995)
fig.tight_layout(rect=(0, 0, 1, 0.945))
out_png = os.path.join(FIG, "fig1_af3_4run_20model_benchmark.png")
out_pdf = os.path.join(FIG, "fig1_af3_4run_20model_benchmark.pdf")
fig.savefig(out_png, dpi=300)
fig.savefig(out_pdf)
plt.close(fig)
print("wrote", out_png, out_pdf)
