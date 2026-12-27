# #25 LINC03112 — four-run, 20-model AF3 benchmark + fish *dhrsx*-loss audit (public preprint, Zenodo DOI 10.5281/zenodo.25674651)

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25674651-blue.svg)](https://doi.org/10.5281/zenodo.25674651)
[![Concept DOI](https://img.shields.io/badge/Concept%20DOI-10.5281%2Fzenodo.25674650-blue.svg)](https://doi.org/10.5281/zenodo.25674650)

**업데이트: 2026-12-27 12:34 KST** · **Version 1.0.0** · **Resource type: Preprint** · **DOI: [10.5281/zenodo.25674651](https://doi.org/10.5281/zenodo.25674651)** (Concept DOI [10.5281/zenodo.25674650](https://doi.org/10.5281/zenodo.25674650))
**Author:** Gilboda (@gilboda1), Ph.D. · ORCID [0009-0007-7658-6561](https://orcid.org/0009-0007-7658-6561)
**Status:** public preprint — GitHub [jacobach5025-blip/linc03112-25-serca2-dhrsx-audit](https://github.com/jacobach5025-blip/linc03112-25-serca2-dhrsx-audit) · Release `v1.0.0` · Zenodo record [25674651](https://zenodo.org/records/25674651)
**Licence:** code MIT (`LICENSE`) · text, tables, figures CC BY 4.0 (`LICENSE-DATA`) · AF3-derived data under AlphaFold Server Output Terms of Use (`terms_of_use.md`)
**English manuscript:** [`MANUSCRIPT.md`](MANUSCRIPT.md) · **Korean PDF:** [`MANUSCRIPT_KO.pdf`](MANUSCRIPT_KO.pdf)

> **AlphaFold Server Output Terms of Use** apply to all AF3-derived numbers and figures (<https://alphafoldserver.com/output-terms>). No AF3 coordinates (CIF), full_data JSON, PAE matrices or MSAs are redistributed.

---

## 1. What this package is (and is not)

An independent computational audit of **Claude Conjecture #25** (*The human noncoding RNA LINC03112 may encode a peptide conserved across jawed vertebrates*, Version 1, 2026-12-17, <https://conjectures.claude.com/genome-gazing/25>).

Conjecture #25 was already audited by **six independent groups within nine days** (P1–P6: Kosakovsky Pond, Hubbs, Pinho, shubh24, González-Paz, Motilal — DOIs/URLs in `MANUSCRIPT.md` Table 1 and `results/phase1/novelty_ledger.json`). **This package does not claim a "first audit".** It covers two gaps none of the six addressed:

1. **Four AlphaFold Server (AF3) jobs / 20 models** — the first AF3 complex benchmark for #25, with a positive (SLN) and a composition-matched negative (shuffle) control and a SERCA2a comparison.
2. **The fish *dhrsx*-loss selection test** — the first public-API reconstruction of the conjecture's most distinctive original evidence (290 NCBI Gene fish *dhrsx* records, 284 species).

Plus a consolidated **prior-audit novelty ledger** and a Phase 1 molecular re-verification (locus, conservation, gnomAD, external databases).

**It does NOT claim** that the 42-aa peptide binds SERCA2b/SERCA2a; that M2–M6–M9 groove occupancy is sequence-specific; or that the fish *dhrsx*-loss claim is refuted. See `NOTICE.md` §5.

---

## 2. Headline results (all recomputed by `scripts/01_analyze_af3_20models.py`)

### 2.1 AF3 four-run, 20-model benchmark

| Run (5 models each) | Seed | ipTM | PAE min, cross-chain (Å) | Peptide pLDDT (helix 11–33) | M2–M6–M9 groove | D37–K328 | Salt bridge ≤4 Å |
| --- | --- | --- | --- | --- | --- | --- | --- |
| **SLN** 31 aa × SERCA2b (positive) | 25005 | 0.16–0.56 | 9.8–20.2 | 44.3–60.4 (43.5–61.6) | 1/5 (m4) | — | 0/5 |
| **LINC03112 42-aa × SERCA2b** | 25003 | **0.33–0.34** | **15.4–16.8** | **50.2–51.5 (57.6–58.4)** | **5/5** (9–12 residues) | 2.24–2.70 Å, 5/5 contact | **3/5** |
| **LINC03112 42-aa × SERCA2a** | 25004 | 0.16–0.34 | 14.5–22.2 | 38.5–47.4 (42.7–53.5) | 3/5 (m0–m2) | 2.62–55.69 Å | 2/5 |
| **shuffle 42-aa × SERCA2b** (negative) | 25006 | 0.20–0.24 | 18.1–20.1 | 31.7–34.6 (34.1–37.5) | **3/5** (m0, m1, m3) | 34.45–57.20 Å | 0/5 |

- **Surviving sequence-specific signal:** 5/5 model-wise separation LINC03112×SERCA2b vs shuffle — **ipTM +0.112**, **peptide pLDDT +17.6** (helix +22.5), **PAE minimum −3.1 Å**, PAE median (A→B) −1.6 Å. (Sign test p = 0.0625 under an independence assumption that does not hold; descriptive only.)
- **Self-falsification:** the composition-matched shuffle also enters the **same M2–M6–M9 groove in 3/5 models** (10, 11, 7 groove residues; 67–79 % of its contacts inside the 42-aa consensus footprint). `LINC03112 × SERCA2a` enters it in 3/5 — and its two low-ipTM models (0.16–0.17) sit at the same TM3–TM5–TM7 surface as 4/5 SLN models. **Groove placement per se is not sequence-specific evidence.**
- **Positive control is weak:** SLN's highest-ipTM model (0.56) sits at the non-canonical TM3–TM5–TM7 site; only m4 (ipTM 0.16) enters the canonical groove.
- **Do not claim binding:** ipTM 0.33–0.34 (<0.5), peptide pLDDT 50–51 (<60, very low), static prediction without membrane / lipids / Ca²⁺ / ATP. `has_clash = 0.0` in all 20 models even at a 1.83 Å contact (shuffle m3).
- The shuffle is composition-matched (identical 42-residue composition, GRAVY 1.521, M1 fixed) but not hydrophobicity-profile-matched (residues 11–33 mean KD 1.66 vs 2.97) — see `results/decoy_composition_check.json`.

**Figure 1** — `figures/fig1_af3_4run_20model_benchmark.png` (3300 × 2280 px, 300 dpi): (A) ipTM, (B) peptide pLDDT with helix-window diamonds, (C) cross-chain PAE minimum, (D) M2–M6–M9 groove contacts.

### 2.2 Fish *dhrsx*-loss selection test (public-API reconstruction)

- **290 NCBI Gene fish *dhrsx* records (284 species, 63 taxonomic labels)**; 6-frame ORF scan (5-mer seed + Smith–Waterman BLOSUM62) upstream 60 kb (expanded 200 kb for no-hit records); 400-kb downstream human DHRSX (330 aa) protein coverage.
- **`intact42` 111/290 (38.3 %)** — 59/111 (53.2 %) identical to the human 42-aa peptide; all 111 have downstream DHRSX coverage **≥58.5 %** (median 88.8 %).
- **0 records with an intact ORF and *dhrsx* coverage <40 %**; the 22 records <40 % are all antisense weak matches (21 weak_antisense + 1 disrupted-like).
- **Direct contradictions with the conjecture:** cod (*Gadus morhua* 0.894; *G. chalcogrammus* 0.997) and eel (*Anguilla anguilla* 0.897; *A. rostrata* 0.852) loci retain *dhrsx* and an intact ORF; 19 NCBI cichlid records contain **0** intact42 ORFs (conjecture: 162 cichlid species).
- **dN/dS (Nei–Gojobori 1986 + Jukes–Cantor):** 31 congeneric pairs, 18 genera — dN = 0 in 30/31; one amino-acid change in total (*Centroberyx gerrardi*/*C. affinis*, dN/dS 0.318); nucleotide differences 4/1/25 (83 % third position); human vs intact42 fish median dN 0.0318 / dS 0.737 (≈0.043).
- **Self-falsifying sampling limit:** the query is anchored on species that *have* a NCBI *dhrsx* gene record, so species that lost *dhrsx* entirely are structurally excluded. This is a **reproduction failure and a challenge to the published numbers, not a refutation** of the conjecture.

**Figures 2–3** — `figures/fig2_fish_orf_dhrsx_overview.png` and `figures/fig3_dnds_and_peptide_divergence.png` (both 300 dpi), re-rendered after fixing the low-coverage annotation (22/22 antisense, not 21/21).

---

## 3. Package layout

```
publish/linc03112-25-serca2-dhrsx-audit/
├── MANUSCRIPT.md                      English manuscript (v1.0.0, Zenodo DOI 10.5281/zenodo.25674651)
├── MANUSCRIPT_KO.pdf                  Korean PDF (identical numbers; byte-identical copy in reports/)
├── README.md · CITATION.cff · NOTICE.md · LICENSE · LICENSE-DATA · terms_of_use.md · .gitignore · requirements.txt
├── figures/
│   ├── fig1_af3_4run_20model_benchmark.png / .pdf   4-panel 20-model AF3 benchmark (300 dpi)
│   ├── fig2_fish_orf_dhrsx_overview.png / .pdf      fish ORF × dhrsx coverage; order composition (300 dpi)
│   └── fig3_dnds_and_peptide_divergence.png / .pdf  congeneric dN–dS; peptide differences (300 dpi)
├── inputs/
│   ├── af3_sln_posctrl_serca2b.json                 SLN × SERCA2b (seed 25005)
│   ├── af3_linc03112_42aa_serca2b_complex.json      LINC03112 42-aa × SERCA2b (25003)
│   ├── af3_linc03112_42aa_serca2a_complex.json      LINC03112 42-aa × SERCA2a (25004)
│   ├── af3_linc03112_decoy_serca2b.json             shuffle × SERCA2b (25006)
│   ├── LINC03112_sequences_verified.fasta           verified sequences (peptide, uORF73, SERCA2b/2a, DWORF, PLN, SLN, pTUNAR)
│   ├── LINC03112_sequence_metadata.json             lengths, SHA-256, biophysics, checks
│   └── README_inputs.md
├── scripts/
│   ├── 01_analyze_af3_20models.py                   recompute all 20 models from raw AF3 output
│   ├── 02_make_fig1_af3_benchmark.py                Figure 1
│   ├── phase1/01–05                                 Phase 1 re-verification (Ensembl, UCSC, gnomAD, external DBs, inputs)
│   └── phase2_fish/01–09 + ens_client.py, orf_scan.py   fish dhrsx audit pipeline
└── results/
    ├── af3_20model_table.csv / .json                per-model metrics (20 rows)
    ├── af3_summary.json                             run summaries, paired diffs, definitions
    ├── af3_model_contacts.json                      per-model contact residue lists
    ├── decoy_composition_check.json                 shuffle = composition-matched (GRAVY 1.521), not profile-matched
    ├── verified_numbers.json                        flat list of headline recomputed numbers
    ├── phase1/                                      locus, conservation, gnomAD, external DBs, novelty ledger, zebrafish/Xenopus
    └── phase2_fish/                                 fish ORF table (290), summaries, dN/dS pairs, claim extraction, scans
```

**Not redistributed:** raw AF3 outputs (mmCIF, full-data JSON, PAE matrices, MSAs) — AlphaFold Server Output Terms of Use; NCBI EFetch FASTA cache (41 MB) and Ensembl/NCBI API caches — regenerable.

---

## 4. Reproduce

Requirements: Python 3.12, `numpy`, `pandas`, `matplotlib` (see `requirements.txt`). No network is needed to recompute the AF3 metrics, provided the four AF3 output folders exist (as delivered by AlphaFold Server).

```bash
cd publish/linc03112-25-serca2-dhrsx-audit
# 1) AF3 recomputation (needs the raw AF3 output folders; default ../../../research/linc03112-25)
python3 scripts/01_analyze_af3_20models.py --af3-root /path/to/research/linc03112-25
#    -> results/af3_20model_table.csv, af3_20model_table.json, af3_summary.json,
#       af3_model_contacts.json, decoy_composition_check.json, verified_numbers.json
# 2) Figure 1 (reads results/af3_20model_table.csv)
python3 scripts/02_make_fig1_af3_benchmark.py
# 3) Fish figures from the shipped results (results/phase2_fish/)
python3 scripts/phase2_fish/09_figures.py
```

The Phase 1 and Phase 2 fish scripts are unchanged copies of the working scripts (`research/linc03112-25/`) and expect their original directory layout (`data/` API caches, `results/`) — see `scripts/README.md`.

---

## 5. Data sources and dates (all 2026-12-26/27 KST)

| Source | Use |
| --- | --- |
| AlphaFold Server (alphafoldserver.com) | 4 jobs × 5 models = 20 models (seeds 25005/25003/25004/25006) |
| Ensembl REST r116 | LINC03112 locus/transcripts, zebrafish/Xenopus ORFs, fish assemblies |
| UCSC hg38 | phyloP100way/phastCons100way, multiz100way |
| gnomAD v4 (GraphQL) | 25 ORF SNVs, neutral-expectation tests |
| NCBI Gene / E-utilities / EFetch | 290 fish *dhrsx* records, genomic regions, DHRSX protein `NP_660160.2` |
| UniProt | `P16615-1/-2` (SERCA2b/2a), `O00631` (SLN), `A0AAV1H1H8`, `P0DN84`, `P26678`, `A0A1B0GTB2` |
| GTEx v10, Open Targets, GWAS Catalog v2, ClinVar | expression and association context (Phase 1) |
| Prior audits | Zenodo 25456726 · 25466704 · 25549631 · 25664378 · 25508590; GitHub shubh24, rpinho, lgonzalezpaz, jedhubbsBCH; Kosakovsky Pond blog |

---

## 6. Citation (Zenodo DOI) and licence

**Version DOI (v1.0.0):** [**10.5281/zenodo.25674651**](https://doi.org/10.5281/zenodo.25674651) · **Concept DOI:** [10.5281/zenodo.25674650](https://doi.org/10.5281/zenodo.25674650) · **Zenodo record:** <https://zenodo.org/records/25674651> · **GitHub:** <https://github.com/jacobach5025-blip/linc03112-25-serca2-dhrsx-audit> (Release `v1.0.0`). Cite as:

> Gilboda (@gilboda1), Ph.D. "An independent audit of Claude Conjecture #25 (LINC03112): a four-run, 20-model AlphaFold Server benchmark of the 42-aa micropeptide against SERCA2b/SERCA2a, a failed reproduction of the fish *dhrsx*-loss selection test, and a ledger of six prior audits." Version 1.0.0, 2026-12-27 (업데이트: 2026-12-27 12:34 KST). Zenodo. https://doi.org/10.5281/zenodo.25674651. ORCID 0009-0007-7658-6561.

See `CITATION.cff` (CFF 1.2.0). Licence: MIT (code) / CC BY 4.0 (text, derived results, figures) / AlphaFold Server Output Terms of Use (AF3-derived data). Not medical advice. Not peer reviewed.
