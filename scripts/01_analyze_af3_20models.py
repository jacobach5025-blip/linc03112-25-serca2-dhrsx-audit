#!/usr/bin/env python3
"""01_analyze_af3_20models.py — independent recomputation of the four-run, 20-model
AlphaFold Server (AF3) benchmark for Claude Conjecture #25 (LINC03112 42-aa peptide).

Runs (each 5 models, 0-4):
  SLN      af3_sln_posctrl_serca2b   SLN (O00631, 31 aa)            x SERCA2b (P16615-1)  seed 25005
  LINC2b   af3_42aa_serca2b          LINC03112 42-aa peptide        x SERCA2b              seed 25003
  LINC2a   af3_42aa_serca2a          LINC03112 42-aa peptide        x SERCA2a (P16615-2)  seed 25004
  DECOY    af3_decoy_serca2b         composition-matched shuffle    x SERCA2b              seed 25006

All metrics are recomputed from the raw AF3 output (summary_confidences_*.json,
full_data_*.json PAE/pLDDT, model_*.cif coordinates).  The raw AF3 outputs are NOT
redistributed (AlphaFold Server Output Terms of Use); point --af3-root at the folder
that holds the four run directories (default: ../../../research/linc03112-25).

Definitions
-----------
* ipTM / pTM / ranking_score / has_clash / fraction_disordered: read verbatim from
  summary_confidences_*.json.
* Cross-chain PAE: the 42 x N_B (A->B) and N_B x 42 (B->A) blocks of the token-level
  PAE matrix in full_data_*.json.  min / median over the block; the undirected
  "cross-chain PAE minimum" is min(PAE_AB min, PAE_BA min).
* pLDDT: mean over C-alpha atoms (B_iso_or_equiv in the mmCIF).  Chain A "helix window"
  = peptide residues 11-33 (the predicted single hydrophobic helix, Phase 1).
* SERCA transmembrane helices (UniProt P16615-1 feature table, 1-1042 numbering):
  TM1 49-69, TM2 90-110, TM3 254-273, TM4 296-313, TM5 757-776, TM6 787-807,
  TM7 828-850, TM8 897-916, TM9 930-948, TM10 964-984.  SERCA2a (P16615-2, 997 aa)
  shares residues 1-993 identically with SERCA2b, so the same ranges apply.
* M2-M6-M9 groove: TM2 U TM6 U TM9 = 90-110, 787-807, 930-948 (the PLN/SLN/DWORF
  micropeptide-binding groove in SERCA1a crystal structures 3W5A / 4H1W).
  groove_enter is True when a model contacts >= 5 groove residues at <= 4.5 A.
* 42-aa consensus footprint: union of SERCA residues contacted (<= 4.5 A) in any of
  the five LINC2b models; overlap = |contacts & footprint| / |contacts|.
* D37-K328: the LINC03112 peptide Asp37 (index 37 of the 42-aa chain) versus SERCA2b
  Lys328.  Reported: minimum heavy-atom distance; backbone O - NZ; carboxylate
  (OD1/OD2) - NZ minimum; a salt bridge is scored when OD1/OD2-NZ <= 4.0 A.
* Pose consistency: Kabsch superposition of SERCA C-alpha atoms (all residues) of a
  model onto model 0 of the same run, then C-alpha RMSD of the peptide chain.

Outputs (results/): af3_20model_table.csv, af3_20model_table.json, af3_summary.json,
af3_model_contacts.json, verified_numbers.json
"""
from __future__ import annotations

import argparse
import csv
import glob
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.dirname(HERE)
WS = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
DEFAULT_AF3_ROOT = os.path.join(WS, "research", "linc03112-25")

RUNS = [
    # key, folder, label, file prefix, seed
    ("SLN", "af3_sln_posctrl_serca2b", "SLN 31aa x SERCA2b (positive control)", "sln_posctrl_serca2b", "25005"),
    ("LINC2b", "af3_42aa_serca2b", "LINC03112 42aa x SERCA2b (brain)", "linc03112_42aa_serca2b", "25003"),
    ("LINC2a", "af3_42aa_serca2a", "LINC03112 42aa x SERCA2a (heart)", "linc03112_42aa_serca2a", "25004"),
    ("DECOY", "af3_decoy_serca2b", "shuffled 42aa (M1 fixed) x SERCA2b (negative control)", "linc03112_shuffled_decoy_serca2b", "25006"),
]

# UniProt P16615-1 (SERCA2b, 1042 aa) transmembrane helices
TM = [("TM1", 49, 69), ("TM2", 90, 110), ("TM3", 254, 273), ("TM4", 296, 313),
      ("TM5", 757, 776), ("TM6", 787, 807), ("TM7", 828, 850), ("TM8", 897, 916),
      ("TM9", 930, 948), ("TM10", 964, 984)]
GROOVE = {"TM2": (90, 110), "TM6": (787, 807), "TM9": (930, 948)}
HELIX_A = (11, 33)   # peptide hydrophobic helix window (1-based, chain A)
CONTACT_CUTOFF = 4.5
GROOVE_ENTER_MIN = 5
SALT_BRIDGE_CUTOFF = 4.0
PEPTIDE_D37 = 37
SERCA_K328 = 328


def parse_cif(path):
    """Minimal mmCIF atom_site parser (ATOM records only)."""
    cols, rows, started = [], [], False
    with open(path) as fh:
        for line in fh:
            if line.startswith("_atom_site."):
                cols.append(line.strip().split(".")[1])
                continue
            if line.startswith(("ATOM", "HETATM")):
                started = True
                rows.append(line.split())
            elif started:
                break
    idx = {c: i for i, c in enumerate(cols)}
    rec = {"chain": [], "resseq": [], "resname": [], "atom": [], "xyz": [], "b": []}
    for p in rows:
        rec["chain"].append(p[idx["label_asym_id"]])
        rec["resseq"].append(int(p[idx["label_seq_id"]]))
        rec["resname"].append(p[idx["label_comp_id"]])
        rec["atom"].append(p[idx["label_atom_id"]].strip('"'))
        rec["xyz"].append([float(p[idx["Cartn_x"]]), float(p[idx["Cartn_y"]]),
                           float(p[idx["Cartn_z"]])])
        rec["b"].append(float(p[idx["B_iso_or_equiv"]]))
    for k in ("chain", "resseq", "resname", "atom"):
        rec[k] = np.array(rec[k])
    rec["xyz"] = np.array(rec["xyz"], dtype=float)
    rec["b"] = np.array(rec["b"], dtype=float)
    return rec


def kabsch(P, Q):
    """Rotation R and translation t mapping P onto Q (both N x 3)."""
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    t = qc - R @ pc
    return R, t


def analyze_model(run_key, folder, prefix, model, ref=None):
    sc_path = os.path.join(folder, f"fold_{prefix}_summary_confidences_{model}.json")
    fd_path = os.path.join(folder, f"fold_{prefix}_full_data_{model}.json")
    cif_path = os.path.join(folder, f"fold_{prefix}_model_{model}.cif")
    sc = json.load(open(sc_path))
    fd = json.load(open(fd_path))
    cif = parse_cif(cif_path)

    A = cif["chain"] == "A"
    B = cif["chain"] == "B"
    xa, xb = cif["xyz"][A], cif["xyz"][B]
    rsA, rsB = cif["resseq"][A], cif["resseq"][B]
    atA, atB = cif["atom"][A], cif["atom"][B]

    D = np.sqrt(((xa[:, None, :] - xb[None, :, :]) ** 2).sum(-1))
    mind = float(D.min())
    ai, bi = np.unravel_index(int(D.argmin()), D.shape)
    min_pair = f"A:{int(rsA[ai])}{cif['resname'][A][ai]}.{atA[ai]}-B:{int(rsB[bi])}{cif['resname'][B][bi]}.{atB[bi]}"

    contactA, contactB = set(), set()
    ci, cj = np.where(D <= CONTACT_CUTOFF)
    for x, y in zip(ci, cj):
        contactA.add(int(rsA[x]))
        contactB.add(int(rsB[y]))
    contactA, contactB = sorted(contactA), sorted(contactB)

    caA = atA == "CA"
    caB = atB == "CA"
    plddtA = cif["b"][A][caA]
    plddtB = cif["b"][B][caB]
    rsA_ca, rsB_ca = rsA[caA], rsB[caB]
    helix_mask = (rsA_ca >= HELIX_A[0]) & (rsA_ca <= HELIX_A[1])

    tm_mask = np.zeros(len(rsB_ca), dtype=bool)
    for _, s, e in TM:
        tm_mask |= (rsB_ca >= s) & (rsB_ca <= e)
    groove_mask = np.zeros(len(rsB_ca), dtype=bool)
    for s, e in GROOVE.values():
        groove_mask |= (rsB_ca >= s) & (rsB_ca <= e)
    groove_set_all = set(int(r) for r in rsB_ca[groove_mask])
    groove_contacts = sorted(set(contactB) & groove_set_all)
    n_tm2 = len(set(contactB) & set(range(90, 111)))
    n_tm4 = len(set(contactB) & set(range(296, 314)))
    n_tm6 = len(set(contactB) & set(range(787, 808)))
    n_tm9 = len(set(contactB) & set(range(930, 949)))
    # alternative site seen in the SLN control (TM3 / TM5 / TM7)
    alt_site_set = set(range(254, 274)) | set(range(757, 777)) | set(range(828, 851))
    alt_contacts = sorted(set(contactB) & alt_site_set)
    if len(groove_contacts) >= GROOVE_ENTER_MIN:
        site_class = "M2-M6-M9 groove"
    elif len(alt_contacts) >= GROOVE_ENTER_MIN:
        site_class = "TM3-TM5-TM7 site"
    else:
        site_class = "other/unassigned"

    # PAE cross-chain blocks
    pae = np.asarray(fd["pae"], dtype=float)
    tc = fd["token_chain_ids"]
    ia = [j for j, c in enumerate(tc) if c == "A"]
    ib = [j for j, c in enumerate(tc) if c == "B"]
    pae_ab = pae[np.ix_(ia, ib)]
    pae_ba = pae[np.ix_(ib, ia)]
    pae_cross = np.concatenate([pae_ab.ravel(), pae_ba.ravel()])

    # D37-K328 geometry
    d37 = rsA == PEPTIDE_D37
    k328 = rsB == SERCA_K328
    d37_k328_min = d37_o_nz = d37_sc_nz = None
    if d37.any() and k328.any():
        Dk = np.sqrt(((xa[d37][:, None, :] - xb[k328][None, :, :]) ** 2).sum(-1))
        d37_k328_min = float(Dk.min())
        aat, abt = atA[d37], atB[k328]
        o_nz = [(i, j) for i in range(len(aat)) for j in range(len(abt)) if aat[i] == "O" and abt[j] == "NZ"]
        sc_nz = [(i, j) for i in range(len(aat)) for j in range(len(abt))
                 if aat[i] in ("OD1", "OD2") and abt[j] == "NZ"]
        if o_nz:
            d37_o_nz = float(min(Dk[i, j] for i, j in o_nz))
        if sc_nz:
            d37_sc_nz = float(min(Dk[i, j] for i, j in sc_nz))

    # pose consistency vs model 0 (Kabsch on SERCA CA)
    rmsd = None
    if ref is not None:
        xb_ca = cif["xyz"][B][caB]
        R, t = kabsch(xb_ca, ref["xb_ca"])
        xa_ca = cif["xyz"][A][caA]
        xa_ca_al = xa_ca @ R.T + t
        rmsd = float(np.sqrt(((xa_ca_al - ref["xa_ca"]) ** 2).sum(1).mean()))

    return dict(
        run=run_key, model=model,
        iptm=sc["iptm"], ptm=sc["ptm"], ranking_score=sc["ranking_score"],
        has_clash=sc["has_clash"], fraction_disordered=sc["fraction_disordered"],
        chain_ptm_A=sc["chain_ptm"][0], chain_ptm_B=sc["chain_ptm"][1],
        chain_iptm_A=sc["chain_iptm"][0], chain_iptm_B=sc["chain_iptm"][1],
        chain_pair_iptm_A_B=sc["chain_pair_iptm"][0][1],
        chain_pair_pae_min_A_B=sc["chain_pair_pae_min"][0][1],
        chain_pair_pae_min_B_A=sc["chain_pair_pae_min"][1][0],
        pae_AB_min=float(pae_ab.min()), pae_AB_median=float(np.median(pae_ab)),
        pae_BA_min=float(pae_ba.min()), pae_BA_median=float(np.median(pae_ba)),
        pae_cross_min=float(pae_cross.min()), pae_cross_median=float(np.median(pae_cross)),
        plddt_A_mean=float(plddtA.mean()),
        plddt_A_helix_11_33=float(plddtA[helix_mask].mean()),
        plddt_B_mean=float(plddtB.mean()),
        plddt_B_TM_all=float(plddtB[tm_mask].mean()),
        plddt_B_M2M6M9=float(plddtB[groove_mask].mean()),
        min_dist_A_B=mind, min_dist_pair=min_pair,
        n_contacts_A=len(contactA), n_contacts_B=len(contactB),
        n_groove_M2M6M9=len(groove_contacts),
        n_TM2=n_tm2, n_TM4=n_tm4, n_TM6=n_tm6, n_TM9=n_tm9,
        groove_enter=bool(len(groove_contacts) >= GROOVE_ENTER_MIN),
        n_alt_site=len(alt_contacts), alt_site_contacts=alt_contacts, site_class=site_class,
        contacts_A=contactA, contacts_B=contactB, groove_contacts=groove_contacts,
        d37_k328_min=d37_k328_min, d37_k328_backbone_O_NZ=d37_o_nz,
        d37_k328_carboxylate_NZ=d37_sc_nz,
        salt_bridge_4A=bool(d37_sc_nz is not None and d37_sc_nz <= SALT_BRIDGE_CUTOFF),
        peptide_rmsd_to_model0=None if rmsd is None else rmsd,
        n_atoms_A=int(A.sum()), n_atoms_B=int(B.sum()),
        n_res_A=int(len(set(rsA))), n_res_B=int(len(set(rsB))),
    )


def run_summary(rows):
    out = {}
    keys = ["iptm", "ptm", "ranking_score", "fraction_disordered", "pae_AB_min", "pae_AB_median",
            "pae_BA_min", "pae_BA_median", "pae_cross_min", "pae_cross_median",
            "plddt_A_mean", "plddt_A_helix_11_33", "plddt_B_mean", "plddt_B_TM_all",
            "plddt_B_M2M6M9", "min_dist_A_B", "n_contacts_A", "n_contacts_B",
            "n_groove_M2M6M9", "d37_k328_min", "d37_k328_backbone_O_NZ",
            "d37_k328_carboxylate_NZ", "peptide_rmsd_to_model0"]
    for k in keys:
        vals = [r[k] for r in rows if r[k] is not None]
        if vals:
            out[k] = {"min": round(float(min(vals)), 4), "max": round(float(max(vals)), 4),
                      "mean": round(float(np.mean(vals)), 4),
                      "median": round(float(np.median(vals)), 4), "n": len(vals)}
    out["has_clash_all_zero"] = all(float(r["has_clash"]) == 0.0 for r in rows)
    out["groove_enter_n"] = sum(1 for r in rows if r["groove_enter"])
    out["site_class_counts"] = {c: sum(1 for r in rows if r["site_class"] == c) for c in sorted(set(r["site_class"] for r in rows))}
    out["n_alt_site_values"] = [r["n_alt_site"] for r in rows]
    out["salt_bridge_4A_n"] = sum(1 for r in rows if r["salt_bridge_4A"])
    out["d37_k328_contact_lt_4.5_n"] = sum(1 for r in rows if r["d37_k328_min"] is not None and r["d37_k328_min"] <= 4.5)
    out["iptm_values"] = [r["iptm"] for r in rows]
    out["pae_cross_min_values"] = [round(r["pae_cross_min"], 2) for r in rows]
    out["plddt_A_values"] = [round(r["plddt_A_mean"], 2) for r in rows]
    out["n_groove_values"] = [r["n_groove_M2M6M9"] for r in rows]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--af3-root", default=DEFAULT_AF3_ROOT)
    ap.add_argument("--out-dir", default=os.path.join(PKG, "results"))
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)

    all_rows = []
    contacts_out = {}
    jobs_out = {}

    for run_key, folder_name, label, prefix, seed in RUNS:
        folder = os.path.join(args.af3_root, folder_name)
        if not os.path.isdir(folder):
            sys.exit(f"missing AF3 run folder: {folder}")
        jr = json.load(open(os.path.join(folder, f"fold_{prefix}_job_request.json")))[0]
        seqs = [s["proteinChain"]["sequence"] for s in jr["sequences"]]
        jobs_out[run_key] = {
            "folder": folder_name, "label": label, "seed": jr["modelSeeds"][0],
            "expected_seed": seed, "dialect": jr.get("dialect"), "version": jr.get("version"),
            "len_A": len(seqs[0]), "len_B": len(seqs[1]),
            "seq_A": seqs[0], "seq_B": seqs[1], "n_sequences": len(seqs),
            "seed_ok": jr["modelSeeds"][0] == seed,
        }
        rows = []
        ref = None
        for m in range(5):
            r = analyze_model(run_key, folder, prefix, m, ref)
            if m == 0:
                cif = parse_cif(os.path.join(folder, f"fold_{prefix}_model_0.cif"))
                A = cif["chain"] == "A"; B = cif["chain"] == "B"
                caA = cif["atom"][A] == "CA"; caB = cif["atom"][B] == "CA"
                ref = {"xa_ca": cif["xyz"][A][caA], "xb_ca": cif["xyz"][B][caB]}
            rows.append(r)
        # consensus 42-aa footprint from the LINC2b run (union over 5 models)
        all_rows.extend(rows)
        contacts_out[run_key] = {
            f"model_{r['model']}": {
                "contacts_A": r["contacts_A"], "contacts_B": r["contacts_B"],
                "groove_contacts_M2M6M9": r["groove_contacts"],
                "n_contacts_A": r["n_contacts_A"], "n_contacts_B": r["n_contacts_B"],
                "n_groove_M2M6M9": r["n_groove_M2M6M9"],
                "n_TM2": r["n_TM2"], "n_TM4": r["n_TM4"], "n_TM6": r["n_TM6"], "n_TM9": r["n_TM9"],
                "groove_enter": r["groove_enter"], "site_class": r["site_class"],
                "n_alt_site": r["n_alt_site"], "alt_site_contacts": r["alt_site_contacts"],
            } for r in rows
        }

    # consensus 42-aa footprint (union over the five LINC2b models) and overlap for every model
    footprint = sorted(set().union(*[set(r["contacts_B"]) for r in all_rows if r["run"] == "LINC2b"]))
    for r in all_rows:
        inter = set(r["contacts_B"]) & set(footprint)
        r["overlap_with_42aa_consensus_n"] = len(inter)
        r["overlap_with_42aa_consensus_frac"] = round(len(inter) / max(1, len(r["contacts_B"])), 4)

    # per-model CSV (flat only)
    flat_cols = [k for k in all_rows[0].keys() if not isinstance(all_rows[0][k], (list,)) and k not in ("contacts_A", "contacts_B", "groove_contacts", "alt_site_contacts")]
    csv_path = os.path.join(args.out_dir, "af3_20model_table.csv")
    with open(csv_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=flat_cols)
        w.writeheader()
        for r in all_rows:
            w.writerow({k: (round(r[k], 4) if isinstance(r[k], float) else r[k]) for k in flat_cols})

    # JSON table (with contact lists)
    json_path = os.path.join(args.out_dir, "af3_20model_table.json")
    json.dump({"jobs": jobs_out, "models": all_rows, "consensus_42aa_footprint": footprint},
              open(json_path, "w"), indent=1)

    # per-run summaries
    summary = {"definitions": {
        "groove_M2_M6_M9": GROOVE, "groove_enter_min_residues": GROOVE_ENTER_MIN,
        "contact_cutoff_A": CONTACT_CUTOFF, "salt_bridge_cutoff_A": SALT_BRIDGE_CUTOFF,
        "helix_window_A": HELIX_A, "SERCA_TM_helices_P16615-1": TM,
        "pae_cross": "concatenated A->B and B->A cross-chain PAE blocks",
        "plddt": "C-alpha B_iso_or_equiv",
    }, "runs": {}}
    for run_key, _, label, _, seed in RUNS:
        rows = [r for r in all_rows if r["run"] == run_key]
        s = run_summary(rows)
        s["label"] = label
        s["seed"] = seed
        s["n_models"] = len(rows)
        summary["runs"][run_key] = s

    # paired LINC2b vs DECOY separation (same model index)
    lin = {r["model"]: r for r in all_rows if r["run"] == "LINC2b"}
    dec = {r["model"]: r for r in all_rows if r["run"] == "DECOY"}
    paired = {}
    for metric in ["iptm", "plddt_A_mean", "plddt_A_helix_11_33", "pae_cross_min",
                   "pae_AB_min", "pae_AB_median", "min_dist_A_B"]:
        d = [round(lin[m][metric] - dec[m][metric], 4) for m in range(5)]
        if metric.startswith("pae") or metric in ("min_dist_A_B",):
            wins = sum(1 for m in range(5) if lin[m][metric] < dec[m][metric])
            direction = "LINC2b lower (better) in n/5 models"
        else:
            wins = sum(1 for m in range(5) if lin[m][metric] > dec[m][metric])
            direction = "LINC2b higher in n/5 models"
        paired[metric] = {"per_model_diff_LINC2b_minus_DECOY": d,
                          "mean_diff": round(float(np.mean(d)), 4),
                          "median_diff": round(float(np.median(d)), 4),
                          "separated_n_of_5": wins, "direction": direction}
    summary["paired_LINC2b_vs_DECOY"] = paired

    # same for LINC2b vs LINC2a and LINC2a vs DECOY
    lin2a = {r["model"]: r for r in all_rows if r["run"] == "LINC2a"}
    paired_2a = {}
    for metric in ["iptm", "plddt_A_mean", "pae_cross_min"]:
        d = [round(lin[m][metric] - lin2a[m][metric], 4) for m in range(5)]
        paired_2a[metric] = {"per_model_diff_LINC2b_minus_LINC2a": d,
                             "mean_diff": round(float(np.mean(d)), 4)}
    summary["paired_LINC2b_vs_LINC2a"] = paired_2a
    summary["paired_LINC2a_vs_DECOY"] = {
        metric: {"per_model_diff_LINC2a_minus_DECOY": [round(lin2a[m][metric] - dec[m][metric], 4) for m in range(5)],
                 "mean_diff": round(float(np.mean([lin2a[m][metric] - dec[m][metric] for m in range(5)])), 4)}
        for metric in ["iptm", "plddt_A_mean", "pae_cross_min"]}

    json.dump(summary, open(os.path.join(args.out_dir, "af3_summary.json"), "w"), indent=1)
    json.dump(contacts_out, open(os.path.join(args.out_dir, "af3_model_contacts.json"), "w"), indent=1)

    # --- composition-matched shuffle check (peptide properties, not AF3) ---
    from collections import Counter
    kd = {'A': 1.8, 'R': -4.5, 'N': -3.5, 'D': -3.5, 'C': 2.5, 'Q': -3.5, 'E': -3.5, 'G': -0.4,
          'H': -3.2, 'I': 4.5, 'L': 3.8, 'K': -3.9, 'M': 1.9, 'F': 2.8, 'P': -1.6, 'S': -0.8,
          'T': -0.7, 'W': -0.9, 'Y': -1.3, 'V': 4.2}
    def _gravy(s): return round(sum(kd[c] for c in s) / len(s), 3)
    def _maxwin(s, w): return round(max(sum(kd[c] for c in s[i:i + w]) / w for i in range(len(s) - w + 1)), 3)
    seqs = {k: jobs_out[k]["seq_A"] for k in jobs_out}
    decoy_check = {
        "peptide_42aa": seqs["LINC2b"], "shuffle_42aa": seqs["DECOY"], "sln_31aa": seqs["SLN"],
        "same_length": len(seqs["LINC2b"]) == len(seqs["DECOY"]) == 42,
        "same_composition": Counter(seqs["LINC2b"]) == Counter(seqs["DECOY"]),
        "m1_fixed": seqs["LINC2b"][0] == seqs["DECOY"][0] == "M",
        "identical_positions": sum(a == b for a, b in zip(seqs["LINC2b"], seqs["DECOY"])),
        "gravy": {"LINC2b": _gravy(seqs["LINC2b"]), "DECOY": _gravy(seqs["DECOY"]), "SLN": _gravy(seqs["SLN"])},
        "max_KD19": {"LINC2b": _maxwin(seqs["LINC2b"], 19), "DECOY": _maxwin(seqs["DECOY"], 19), "SLN": _maxwin(seqs["SLN"], 19)},
        "max_KD11": {"LINC2b": _maxwin(seqs["LINC2b"], 11), "DECOY": _maxwin(seqs["DECOY"], 11), "SLN": _maxwin(seqs["SLN"], 11)},
        "mean_KD_11_33": {"LINC2b": round(sum(kd[c] for c in seqs["LINC2b"][10:33]) / 23, 3),
                          "DECOY": round(sum(kd[c] for c in seqs["DECOY"][10:33]) / 23, 3)},
        "interpretation": "identical composition and GRAVY (1.521) but the shuffle does not preserve the contiguous hydrophobicity of residues 11-33 (mean KD 1.66 vs 2.97); the shuffle is composition-matched, not hydrophobicity-profile-matched",
    }
    json.dump(decoy_check, open(os.path.join(args.out_dir, "decoy_composition_check.json"), "w"), indent=1)
    summary["decoy_check"] = decoy_check
    summary["sign_test_note"] = ("per-model-index paired separation 5/5 gives a two-sided sign-test p = 2*(1/2)^5 = 0.0625 "
                                 "(one-sided 0.03125) under an independence assumption; the five AF3 models of a run are not "
                                 "independent seeds but five samples of one job/seed, so this is descriptive only")
    json.dump(summary, open(os.path.join(args.out_dir, "af3_summary.json"), "w"), indent=1)

    # verified numbers (flat list of key claims, recomputed here)
    def rng(run, k, nd=2):
        if k not in summary["runs"][run]:
            return "n/a"
        v = summary["runs"][run][k]
        return f"{round(v['min'], nd)}-{round(v['max'], nd)}"
    vn = {
        "update": "recomputed by scripts/01_analyze_af3_20models.py",
        "seeds_ok": {k: jobs_out[k]["seed_ok"] for k in jobs_out},
        "len_A": {k: jobs_out[k]["len_A"] for k in jobs_out},
        "len_B": {k: jobs_out[k]["len_B"] for k in jobs_out},
        "iptm": {k: [r["iptm"] for r in all_rows if r["run"] == k] for k in summary["runs"]},
        "pae_cross_min": {k: [round(r["pae_cross_min"], 2) for r in all_rows if r["run"] == k] for k in summary["runs"]},
        "plddt_A_mean": {k: [round(r["plddt_A_mean"], 2) for r in all_rows if r["run"] == k] for k in summary["runs"]},
        "n_groove": {k: [r["n_groove_M2M6M9"] for r in all_rows if r["run"] == k] for k in summary["runs"]},
        "groove_enter": {k: [r["groove_enter"] for r in all_rows if r["run"] == k] for k in summary["runs"]},
        "d37_k328_min": {k: [None if r["d37_k328_min"] is None else round(r["d37_k328_min"], 2) for r in all_rows if r["run"] == k] for k in summary["runs"]},
        "d37_k328_carboxylate_NZ": {k: [None if r["d37_k328_carboxylate_NZ"] is None else round(r["d37_k328_carboxylate_NZ"], 2) for r in all_rows if r["run"] == k] for k in summary["runs"]},
        "salt_bridge_4A_n": {k: summary["runs"][k]["salt_bridge_4A_n"] for k in summary["runs"]},
        "has_clash": {k: [r["has_clash"] for r in all_rows if r["run"] == k] for k in summary["runs"]},
        "overlap_with_42aa_consensus": {k: [round(r["overlap_with_42aa_consensus_frac"], 3) for r in all_rows if r["run"] == k] for k in summary["runs"]},
        "overlap_with_42aa_consensus_n": {k: [r["overlap_with_42aa_consensus_n"] for r in all_rows if r["run"] == k] for k in summary["runs"]},
        "paired_LINC2b_vs_DECOY": paired,
    }
    json.dump(vn, open(os.path.join(args.out_dir, "verified_numbers.json"), "w"), indent=1)

    print("wrote:", csv_path, json_path)
    for k in summary["runs"]:
        s = summary["runs"][k]
        print(k, "ipTM", rng(k, "iptm"), "| PAE cross min", rng(k, "pae_cross_min"),
              "| A pLDDT", rng(k, "plddt_A_mean"), "| helix", rng(k, "plddt_A_helix_11_33"),
              "| groove n", [r["n_groove_M2M6M9"] for r in all_rows if r["run"] == k],
              "| enter", s["groove_enter_n"], "/5 | saltbridge", s["salt_bridge_4A_n"],
              "| D37K min", rng(k, "d37_k328_min"))
    print("paired LINC2b-DECOY:", {m: (v["mean_diff"], f'{v["separated_n_of_5"]}/5') for m, v in paired.items()})


if __name__ == "__main__":
    main()
