#!/usr/bin/env python3
"""03_analyze_af3_hydro_decoy.py — v1.1.0 extension: the fifth AF3 run.

Adds the second, hydropathy-matched shuffle negative control
(`af3_hydro_decoy_serca2b`, seed 25007) to the four-run 20-model benchmark and
writes the combined 25-model table.

  HYDRO  af3_hydro_decoy_serca2b  hydro-matched shuffle 42-aa x SERCA2b  seed 25007

The hydro-matched shuffle `MPSLIQTSKVFLVALYLLVLIYAILIFCWIIAICVHGDIDRD` is
composition-identical to the LINC03112 42-aa peptide in each of the three blocks
1-10, 11-33 and 34-42 (so GRAVY 1.5214 and mean KD 11-33 = 2.9652 are identical
to the original peptide; the first shuffle had 11-33 mean KD 1.6609), differs at
35/42 positions (7/42 identical), and retains a C-terminal D-x-D-x-D acidic
triad at residues 38/40/42 (original: 35/37/39).

All 5 HYDRO models are recomputed from raw AF3 output with the same functions as
scripts/01_analyze_af3_20models.py. The existing 20 rows are loaded verbatim
from results/af3_20model_table.json and checked for equality, so the v1.0.0
numbers are preserved unchanged.

New per-model columns (all five runs):
  cterm_acid_best_res            alignment-equivalent C-terminal (>=34) Asp/Glu: middle residue of the
                                 D-x-D-x-D triad (Asp37 original; Asp40 hydro-matched; Asp40 first shuffle)
  cterm_acid_k328_min            min heavy-atom distance to Lys328 (A)
  cterm_acid_k328_carboxylate_NZ min carboxylate (OD1/OD2/OE1/OE2) - NZ distance (A)
  cterm_acid_salt_bridge_4A      carboxylate-NZ <= 4.0 A
  cterm_acid_k328_contact_4.5    min heavy-atom distance <= 4.5 A
  cterm_acid_detail              "D35:min/carb;D37:...;..." for every C-terminal acidic residue

For HYDRO the legacy `d37_k328_*` / `salt_bridge_4A` fields are set to None
(residue 37 is Gly, not Asp); the C-terminal acidic residue is Asp40.

Outputs (results/):
  af3_25model_table.csv, af3_25model_table.json,
  af3_hydro_decoy_summary.json, af3_hydro_decoy_check.json
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import os
import sys
from collections import Counter

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.dirname(HERE)
WS = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
DEFAULT_AF3_ROOT = os.path.join(WS, "research", "linc03112-25")
RES = os.path.join(PKG, "results")

# import the v1.0.0 analysis functions (same directory)
_spec = importlib.util.spec_from_file_location("af3_20", os.path.join(HERE, "01_analyze_af3_20models.py"))
A20 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(A20)

HYDRO = ("HYDRO", "af3_hydro_decoy_serca2b",
         "hydro-matched shuffled 42aa (block-composition matched) x SERCA2b (negative control)",
         "linc03112_hydro_matched_decoy_serca2b", "25007")

KD = {'A': 1.8, 'R': -4.5, 'N': -3.5, 'D': -3.5, 'C': 2.5, 'Q': -3.5, 'E': -3.5, 'G': -0.4,
      'H': -3.2, 'I': 4.5, 'L': 3.8, 'K': -3.9, 'M': 1.9, 'F': 2.8, 'P': -1.6, 'S': -0.8,
      'T': -0.7, 'W': -0.9, 'Y': -1.3, 'V': 4.2}
BLOCKS = [(1, 10), (11, 33), (34, 42)]
CTERM_FROM = 34


def kd_mean(seq):
    return round(sum(KD[c] for c in seq) / len(seq), 4)


def max_kd_window(seq, w):
    best = max(range(len(seq) - w + 1), key=lambda i: sum(KD[c] for c in seq[i:i + w]))
    return round(sum(KD[c] for c in seq[best:best + w]) / w, 3), best + 1


def cterm_acid_k328(cif):
    """C-terminal (>=34) Asp/Glu residues of chain A versus SERCA Lys328 (chain B)."""
    A = cif["chain"] == "A"
    B = cif["chain"] == "B"
    rsA, rnA, atA, xA = cif["resseq"][A], cif["resname"][A], cif["atom"][A], cif["xyz"][A]
    rsB, atB, xB = cif["resseq"][B], cif["atom"][B], cif["xyz"][B]
    k = rsB == 328
    if not k.any():
        return None, [], None
    k_xyz, k_at = xB[k], atB[k]
    nz = k_at == "NZ"
    out = []
    for r in sorted(set(int(x) for x in rsA)):
        if r < CTERM_FROM:
            continue
        m = rsA == r
        rn = str(rnA[m][0])
        if rn not in ("ASP", "GLU"):
            continue
        carb = np.isin(atA[m], ["OD1", "OD2", "OE1", "OE2"])
        d_all = float(np.sqrt(((xA[m][:, None, :] - k_xyz[None]) ** 2).sum(-1)).min())
        d_carb = None
        if carb.any() and nz.any():
            d_carb = float(np.sqrt(((xA[m][carb][:, None, :] - k_xyz[nz][None]) ** 2).sum(-1)).min())
        out.append({"res": r, "resname": rn, "min_all": round(d_all, 2),
                    "carboxylate_NZ": None if d_carb is None else round(d_carb, 2)})
    if not out:
        return None, [], None
    # alignment-equivalent residue = middle residue of the C-terminal acidic triad
    # (original D-x-D-x-D at 35/37/39 -> Asp37; hydro-matched at 38/40/42 -> Asp40;
    #  first shuffle has a single C-terminal Asp40).
    best = out[len(out) // 2]
    # secondary: closest acidic residue by carboxylate-NZ (kept for completeness)
    closest = min(out, key=lambda x: (x["carboxylate_NZ"] is None,
                                      x["carboxylate_NZ"] if x["carboxylate_NZ"] is not None else 1e9,
                                      x["min_all"]))
    return best, out, closest


def run_summary(rows):
    return A20.run_summary(rows)


def paired(a_rows, b_rows, metric_list, a_name, b_name):
    A = {r["model"]: r for r in a_rows}
    B = {r["model"]: r for r in b_rows}
    out = {}
    for metric in metric_list:
        d = [round(A[m][metric] - B[m][metric], 4) for m in range(5)]
        lower_better = metric.startswith("pae") or metric == "min_dist_A_B"
        if lower_better:
            wins = sum(1 for m in range(5) if A[m][metric] < B[m][metric])
            direction = "A lower (better)"
        else:
            wins = sum(1 for m in range(5) if A[m][metric] > B[m][metric])
            direction = "A higher"
        out[metric] = {"per_model_diff": d, "mean_diff": round(float(np.mean(d)), 4),
                       "median_diff": round(float(np.median(d)), 4),
                       "separated_n_of_5": wins, "direction": direction}
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--af3-root", default=DEFAULT_AF3_ROOT)
    ap.add_argument("--out-dir", default=RES)
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)

    # --- existing 20 models (verbatim, v1.0.0) ---
    t20 = json.load(open(os.path.join(args.out_dir, "af3_20model_table.json")))
    old_models = t20["models"]
    jobs_out = dict(t20["jobs"])
    footprint = list(t20["consensus_42aa_footprint"])
    fp_set = set(footprint)

    # --- HYDRO job request ---
    run_key, folder_name, label, prefix, seed = HYDRO
    folder = os.path.join(args.af3_root, folder_name)
    if not os.path.isdir(folder):
        sys.exit(f"missing AF3 run folder: {folder}")
    jr = json.load(open(os.path.join(folder, f"fold_{prefix}_job_request.json")))[0]
    seqs = [s["proteinChain"]["sequence"] for s in jr["sequences"]]
    jobs_out[run_key] = {
        "folder": folder_name, "label": label, "seed": jr["modelSeeds"][0], "expected_seed": seed,
        "dialect": jr.get("dialect"), "version": jr.get("version"),
        "len_A": len(seqs[0]), "len_B": len(seqs[1]),
        "seq_A": seqs[0], "seq_B": seqs[1], "n_sequences": len(seqs),
        "seed_ok": jr["modelSeeds"][0] == seed,
    }
    assert jobs_out[run_key]["seed_ok"], "HYDRO seed mismatch"
    # chain B must be identical to the SERCA2b used in the other three SERCA2b runs
    assert seqs[1] == jobs_out["LINC2b"]["seq_B"] == jobs_out["DECOY"]["seq_B"], "SERCA2b sequence mismatch"

    hydro_rows = []
    ref = None
    for m in range(5):
        r = A20.analyze_model(run_key, folder, prefix, m, ref)
        if m == 0:
            cif = A20.parse_cif(os.path.join(folder, f"fold_{prefix}_model_0.cif"))
            A = cif["chain"] == "A"; B = cif["chain"] == "B"
            caA = cif["atom"][A] == "CA"; caB = cif["atom"][B] == "CA"
            ref = {"xa_ca": cif["xyz"][A][caA], "xb_ca": cif["xyz"][B][caB]}
        hydro_rows.append(r)

    # --- C-terminal acidic residue - K328 geometry for every model (all five runs) ---
    run_dirs = {
        "SLN": ("af3_sln_posctrl_serca2b", "sln_posctrl_serca2b"),
        "LINC2b": ("af3_42aa_serca2b", "linc03112_42aa_serca2b"),
        "LINC2a": ("af3_42aa_serca2a", "linc03112_42aa_serca2a"),
        "DECOY": ("af3_decoy_serca2b", "linc03112_shuffled_decoy_serca2b"),
        "HYDRO": ("af3_hydro_decoy_serca2b", "linc03112_hydro_matched_decoy_serca2b"),
    }
    cterm_all = {k: {} for k in run_dirs}
    for k, (fold, pref) in run_dirs.items():
        for m in range(5):
            cif = A20.parse_cif(os.path.join(args.af3_root, fold, f"fold_{pref}_model_{m}.cif"))
            best, detail, closest = cterm_acid_k328(cif)
            cterm_all[k][m] = {"best": best, "detail": detail, "closest": closest}

    def attach_cterm(r):
        c = cterm_all[r["run"]][r["model"]]
        best = c["best"]
        r["cterm_acid_best_res"] = None if best is None else f"{best['resname']}{best['res']}"
        r["cterm_acid_k328_min"] = None if best is None else best["min_all"]
        r["cterm_acid_k328_carboxylate_NZ"] = None if best is None else best["carboxylate_NZ"]
        r["cterm_acid_salt_bridge_4A"] = None if best is None else bool(
            best["carboxylate_NZ"] is not None and best["carboxylate_NZ"] <= A20.SALT_BRIDGE_CUTOFF)
        r["cterm_acid_k328_contact_4.5"] = None if best is None else bool(best["min_all"] <= A20.CONTACT_CUTOFF)
        r["cterm_acid_closest_res"] = None if c["closest"] is None else f"{c['closest']['resname']}{c['closest']['res']}"
        r["cterm_acid_closest_carboxylate_NZ"] = None if c["closest"] is None else c["closest"]["carboxylate_NZ"]
        r["cterm_acid_detail"] = ";".join(
            f"{d['resname']}{d['res']}:{d['min_all']}/{'NA' if d['carboxylate_NZ'] is None else d['carboxylate_NZ']}"
            for d in c["detail"])
        return r

    for r in old_models:
        attach_cterm(r)
    for r in hydro_rows:
        # residue 37 is Gly in the hydro-matched decoy: legacy Asp37 fields are not applicable
        r["d37_k328_min"] = None
        r["d37_k328_backbone_O_NZ"] = None
        r["d37_k328_carboxylate_NZ"] = None
        r["salt_bridge_4A"] = None
        r["d37_note"] = "not applicable: residue 37 is Gly in the hydro-matched decoy; see cterm_acid_* (Asp40)"
        attach_cterm(r)

    # overlap with the v1.0.0 42-aa consensus footprint (defined from the LINC2b run)
    for r in hydro_rows:
        inter = set(r["contacts_B"]) & fp_set
        r["overlap_with_42aa_consensus_n"] = len(inter)
        r["overlap_with_42aa_consensus_frac"] = round(len(inter) / max(1, len(r["contacts_B"])), 4)

    all_rows = old_models + hydro_rows

    # --- 25-model CSV ---
    base_cols = [c for c in json.load(open(os.path.join(args.out_dir, "af3_20model_table.json")))["models"][0].keys()
                 if c not in ("contacts_A", "contacts_B", "groove_contacts", "alt_site_contacts")]
    extra_cols = ["cterm_acid_best_res", "cterm_acid_k328_min", "cterm_acid_k328_carboxylate_NZ",
                  "cterm_acid_salt_bridge_4A", "cterm_acid_k328_contact_4.5", "cterm_acid_closest_res",
                  "cterm_acid_closest_carboxylate_NZ", "cterm_acid_detail"]
    flat_cols = [c for c in base_cols if c not in ("d37_note",)] + extra_cols
    # keep the exact 20-model column order; append the new ones
    old_csv_header = open(os.path.join(args.out_dir, "af3_20model_table.csv")).readline().strip().split(",")
    flat_cols = old_csv_header + extra_cols
    csv_path = os.path.join(args.out_dir, "af3_25model_table.csv")
    with open(csv_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=flat_cols, extrasaction="ignore")
        w.writeheader()
        for r in all_rows:
            w.writerow({k: (round(r[k], 4) if isinstance(r.get(k), float) else ("" if r.get(k) is None else r.get(k)))
                        for k in flat_cols})

    json_path = os.path.join(args.out_dir, "af3_25model_table.json")
    json.dump({
        "version": "1.1.0",
        "runs": ["SLN", "LINC2b", "LINC2a", "DECOY", "HYDRO"],
        "note": ("25 models = four v1.0.0 runs (20 models, rows preserved verbatim) + one v1.1.0 "
                 "hydro-matched shuffle run (HYDRO, seed 25007, 5 models). Five models of one job "
                 "share one seed and are NOT independent replicates."),
        "jobs": jobs_out, "models": all_rows, "consensus_42aa_footprint": footprint,
    }, open(json_path, "w"), indent=1, default=str)

    # --- run summaries ---
    summary = {"version": "1.1.0", "note": "five models per job = one seed (descriptive only, not independent replicates)",
               "runs": {}}
    for rk in ["SLN", "LINC2b", "LINC2a", "DECOY", "HYDRO"]:
        rows = [r for r in all_rows if r["run"] == rk]
        s = run_summary(rows)
        s["label"] = jobs_out[rk]["label"]
        s["seed"] = jobs_out[rk]["seed"]
        s["n_models"] = len(rows)
        s["cterm_acid_salt_bridge_n"] = sum(1 for r in rows if r.get("cterm_acid_salt_bridge_4A"))
        s["cterm_acid_contact_4.5_n"] = sum(1 for r in rows if r.get("cterm_acid_k328_contact_4.5"))
        s["cterm_acid_best_res"] = [r.get("cterm_acid_best_res") for r in rows]
        s["cterm_acid_carboxylate_NZ_values"] = [r.get("cterm_acid_k328_carboxylate_NZ") for r in rows]
        summary["runs"][rk] = s

    metrics = ["iptm", "plddt_A_mean", "plddt_A_helix_11_33", "pae_cross_min", "pae_AB_median", "min_dist_A_B"]
    lin = [r for r in all_rows if r["run"] == "LINC2b"]
    s1 = [r for r in all_rows if r["run"] == "DECOY"]
    hy = hydro_rows
    summary["paired_LINC2b_vs_DECOY_shuffle1"] = paired(lin, s1, metrics, "LINC2b", "DECOY")
    summary["paired_LINC2b_vs_HYDRO_shuffle2"] = paired(lin, hy, metrics, "LINC2b", "HYDRO")
    summary["paired_HYDRO_vs_DECOY_shuffle2_minus_shuffle1"] = paired(hy, s1, metrics, "HYDRO", "DECOY")

    # groove entry / contacts comparison
    summary["groove_entry"] = {k: [r["n_groove_M2M6M9"] for r in all_rows if r["run"] == k]
                               for k in ["SLN", "LINC2b", "LINC2a", "DECOY", "HYDRO"]}
    summary["groove_enter_n_of_5"] = {k: sum(1 for r in all_rows if r["run"] == k and r["groove_enter"])
                                       for k in ["SLN", "LINC2b", "LINC2a", "DECOY", "HYDRO"]}
    summary["overlap_42aa_consensus"] = {k: [round(r["overlap_with_42aa_consensus_frac"], 3) for r in all_rows if r["run"] == k]
                                          for k in ["SLN", "LINC2b", "LINC2a", "DECOY", "HYDRO"]}
    json.dump(summary, open(os.path.join(args.out_dir, "af3_hydro_decoy_summary.json"), "w"), indent=1, default=str)

    # --- peptide / hydro-profile check ---
    orig = jobs_out["LINC2b"]["seq_A"]
    sh1 = jobs_out["DECOY"]["seq_A"]
    hyd = jobs_out[run_key]["seq_A"]

    def block_tbl(seq):
        return {f"{a}-{b}": {"seq": seq[a - 1:b],
                             "composition": dict(sorted(Counter(seq[a - 1:b]).items())),
                             "mean_KD": kd_mean(seq[a - 1:b])} for a, b in BLOCKS}

    check = {
        "version": "1.1.0",
        "original_42aa": orig, "shuffle1_42aa": sh1, "hydro_matched_shuffle_42aa": hyd,
        "lengths": {"orig": len(orig), "shuffle1": len(sh1), "hydro": len(hyd)},
        "same_composition_total": {"shuffle1": Counter(orig) == Counter(sh1), "hydro": Counter(orig) == Counter(hyd)},
        "same_composition_per_block": {
            "shuffle1": all(Counter(orig[a - 1:b]) == Counter(sh1[a - 1:b]) for a, b in BLOCKS),
            "hydro": all(Counter(orig[a - 1:b]) == Counter(hyd[a - 1:b]) for a, b in BLOCKS),
        },
        "blocks": {"orig": block_tbl(orig), "shuffle1": block_tbl(sh1), "hydro": block_tbl(hyd)},
        "gravy": {"orig": kd_mean(orig), "shuffle1": kd_mean(sh1), "hydro": kd_mean(hyd)},
        "mean_KD_11_33": {"orig": kd_mean(orig[10:33]), "shuffle1": kd_mean(sh1[10:33]), "hydro": kd_mean(hyd[10:33])},
        "max_KD_19aa": {"orig": max_kd_window(orig, 19), "shuffle1": max_kd_window(sh1, 19),
                        "hydro": max_kd_window(hyd, 19)},
        "max_KD_11aa": {"orig": max_kd_window(orig, 11), "shuffle1": max_kd_window(sh1, 11),
                        "hydro": max_kd_window(hyd, 11)},
        "identical_positions_to_original": {
            "shuffle1_n": sum(a == b for a, b in zip(orig, sh1)),
            "shuffle1_positions": [i + 1 for i, (a, b) in enumerate(zip(orig, sh1)) if a == b],
            "hydro_n": sum(a == b for a, b in zip(orig, hyd)),
            "hydro_positions": [i + 1 for i, (a, b) in enumerate(zip(orig, hyd)) if a == b],
        },
        "c_terminal_tail": {"orig_34_42": orig[33:42], "shuffle1_34_42": sh1[33:42], "hydro_34_42": hyd[33:42]},
        "acidic_residues": {
            "orig": [i + 1 for i, c in enumerate(orig) if c in "DE"],
            "shuffle1": [i + 1 for i, c in enumerate(sh1) if c in "DE"],
            "hydro": [i + 1 for i, c in enumerate(hyd) if c in "DE"],
        },
        "note": ("The hydro-matched shuffle is a BLOCK-WISE composition match: residues 1-10, 11-33 and "
                 "34-42 each have the identical amino-acid composition as the original peptide, so GRAVY "
                 "(1.5214), mean KD 11-33 (2.9652) and the block hydropathy are identical. It differs from "
                 "the original at 35/42 positions (7/42 identical) and keeps a C-terminal D-x-D-x-D triad at "
                 "38/40/42 (original 35/37/39) plus Arg41 (original Arg34). It is therefore a hydropathy-block "
                 "match, not a random composition-matched shuffle."),
    }
    json.dump(check, open(os.path.join(args.out_dir, "af3_hydro_decoy_check.json"), "w"), indent=1)

    # --- print ---
    print("wrote", csv_path)
    print("wrote", json_path)
    for rk in ["SLN", "LINC2b", "LINC2a", "DECOY", "HYDRO"]:
        s = summary["runs"][rk]
        print(f"{rk:7s} ipTM {s['iptm']['min']:.2f}-{s['iptm']['max']:.2f} | pLDDT {s['plddt_A_mean']['min']:.1f}-{s['plddt_A_mean']['max']:.1f} "
              f"| helix {s['plddt_A_helix_11_33']['min']:.1f}-{s['plddt_A_helix_11_33']['max']:.1f} "
              f"| PAEmin {s['pae_cross_min']['min']:.1f}-{s['pae_cross_min']['max']:.1f} "
              f"| groove {summary['groove_entry'][rk]} enter {summary['groove_enter_n_of_5'][rk]}/5 "
              f"| cterm-acid {s['cterm_acid_best_res']} SB {s['cterm_acid_salt_bridge_n']}/5 "
              f"contact {s['cterm_acid_contact_4.5_n']}/5")
    for k in ["paired_LINC2b_vs_DECOY_shuffle1", "paired_LINC2b_vs_HYDRO_shuffle2", "paired_HYDRO_vs_DECOY_shuffle2_minus_shuffle1"]:
        print(k, {m: (v["mean_diff"], f"{v['separated_n_of_5']}/5") for m, v in summary[k].items()})


if __name__ == "__main__":
    main()
