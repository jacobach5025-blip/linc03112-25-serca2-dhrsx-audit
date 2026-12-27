# NOTICE — attribution, AF3 terms, prior-work respect and licence scope

**Version 1.0.0 · 업데이트: 2026-12-27 12:34 KST**

> **Status note (업데이트: 2026-12-27 12:34 KST; v1.0.0).** This is the **public preprint package** — GitHub [jacobach5025-blip/linc03112-25-serca2-dhrsx-audit](https://github.com/jacobach5025-blip/linc03112-25-serca2-dhrsx-audit) (Release `v1.0.0`), archived on Zenodo at record [25674651](https://zenodo.org/records/25674651): **Version DOI [10.5281/zenodo.25674651](https://doi.org/10.5281/zenodo.25674651)** (Concept DOI [10.5281/zenodo.25674650](https://doi.org/10.5281/zenodo.25674650)). Four AlphaFold Server inputs were executed by the author: (i) `af3_sln_posctrl_serca2b.json` — SLN 31 aa (`O00631`) × SERCA2b (`P16615-1`), seed 25005, 5 models; (ii) `af3_linc03112_42aa_serca2b_complex.json` — LINC03112 42-aa peptide × SERCA2b, seed 25003, 5 models; (iii) `af3_linc03112_42aa_serca2a_complex.json` — LINC03112 42-aa peptide × SERCA2a (`P16615-2`), seed 25004, 5 models; and (iv) `af3_linc03112_decoy_serca2b.json` — composition-matched shuffled 42-aa peptide (Met1 fixed) × SERCA2b, seed 25006, 5 models — **20 models in total**. Two Phase-1 monomer inputs (42-aa monomer seed 25001; uORF73 monomer seed 25002) were prepared but **not submitted**.

## 1. Scope

This package is the public record of a computational preprint prepared on 2026-12-27 (KST) that independently audits Claude Conjecture #25 (LINC03112, PAR1; 42-aa peptide) after a Phase 1 locus/conservation audit and a Phase 2 fish *dhrsx*-loss reconstruction. It contains no new wet-lab data and has not been peer reviewed. **Author:** Gilboda (@gilboda1), Ph.D. · **ORCID:** [0009-0007-7658-6561](https://orcid.org/0009-0007-7658-6561). **Version DOI (v1.0.0):** [10.5281/zenodo.25674651](https://doi.org/10.5281/zenodo.25674651) (Concept DOI [10.5281/zenodo.25674650](https://doi.org/10.5281/zenodo.25674650); Zenodo record <https://zenodo.org/records/25674651>).

## 2. AI collaboration notice

The analysis scripts, figures, manuscript text and this notice were prepared by Gilboda (@gilboda1), Ph.D., working with an AI research assistant (Claude-based agent, Anthropic) in the Gilboda one-person laboratory as a computational and editorial aid. All quantitative statements are traceable to the scripts in `scripts/` and the JSON/CSV files in `results/` and can be recomputed from public data. The author is responsible for all scientific claims, interpretations and errors. AI tools were not authors and are not listed as such.

## 3. Prior independent work — respect and citation

Conjecture #25 attracted at least six independent groups within nine days of release. Their work is prior to this package and is cited throughout; **this package does not claim a "first audit"**. We explicitly acknowledge:

- **Sergei L. Kosakovsky Pond** (Temple University) — blog, 2026-12-18, <https://spond.github.io/CV.js/blog/2026-12-18-linc03112-microprotein-conjecture-25.html> (no DOI); EvoMeter leaderboard. HyPhy 3 FEL/RELAX/BUSTED-PH/WALRUS; 57× purifying filter; PAR1 GC-biased gene conversion; cartilaginous fish 41–42/42 (~450 Myr).
- **Jed Hubbs** — Zenodo **10.5281/zenodo.25456726** (concept 10.5281/zenodo.25456725), 2026-12-20; GitHub `jedhubbsBCH/claude-conjectures-audit` v1.0.0. "Worth Testing (Prior Disclosure)"; prior conserved uORF HG0215; gnomAD v4 CpG-adjusted null (P = 0.106–0.149); raw Ribo-seq slices; GTEx/FANTOM5/CZ CELLxGENE.
- **Ricardo Pinho** — Zenodo **10.5281/zenodo.25466704** (concept 10.5281/zenodo.25466703), 2026-12-21; leaderboard **10.5281/zenodo.25508590**; GitHub `rpinho/claude-conjectures`. PARTIALLY_CONFIRMED; 31-species dN/dS; rat and human Ribo-seq raw reanalysis; Ensembl variation.
- **shubh24** — GitHub `shubh24/genome-gazing-LINC03112` (no DOI; 1,791 files, E001–E128), 2026-12-20/21. 127 exploratory analyses; multiz100way 38 species; phyloP; MS spectrum searches.
- **Lenin González-Paz** — Zenodo **10.5281/zenodo.25549631** (concept 10.5281/zenodo.25549630), 2026-12-23; GitHub `lgonzalezpaz/LINC03112_PAR1` v1.0.0. Dual-gate translational brake hypothesis; phyloP/phastCons; biophysics; population SNV enrichment.
- **Shastri Motilal** (The University of the West Indies) — Zenodo **10.5281/zenodo.25664378** (prior version 10.5281/zenodo.25570118), 2026-12-26; EXCLI Journal supplement; PostPrint. ENCODE long-read reanalysis; human brain DIA proteomics reanalysis; ideal-helix docking to SERCA2b.
- **Anthropic** — *Claude Conjectures — Conjecture #25: The human noncoding RNA LINC03112 may encode a peptide conserved across jawed vertebrates*, Version 1, 17 Dec 2026, <https://conjectures.claude.com/genome-gazing/25>.

Prior-team files were read for comparison only; their content remains under their authors' terms, and nothing from them is relicensed here.

## 4. AlphaFold terms and AF3 status

- **AlphaFold Server output (four completed jobs: `SLN_posctrl_SERCA2b`, seed 25005, 5 models; `LINC03112_42aa_SERCA2b`, seed 25003, 5 models; `LINC03112_42aa_SERCA2a`, seed 25004, 5 models; `LINC03112_shuffled_decoy_SERCA2b`, seed 25006, 5 models).** The summary confidence metrics (ipTM/pTM, chain pTM, chain-pair ipTM, chain-pair PAE minimum, fraction_disordered, has_clash), PAE-derived statistics, pLDDT values, contacts and distances reported in `MANUSCRIPT.md`, `results/af3_20model_table.csv`, `results/af3_20model_table.json`, `results/af3_summary.json`, `results/af3_model_contacts.json`, `results/verified_numbers.json` and `figures/fig1_af3_4run_20model_benchmark.png` are derived from AlphaFold Server output and remain subject to the **AlphaFold Server Output Terms of Use** (`terms_of_use.md`; <https://alphafoldserver.com/output-terms>). Our use is non-commercial academic research with open publication; no commercial use, no automated ligand-docking, no model training. **No AF3 output coordinates (CIF), full_data JSON, PAE matrices or MSAs are redistributed.** AF3 reports neither ΔΔG nor binding affinity; all four jobs are **low-confidence** for a static 1:1 interface (LINC03112 42-aa × SERCA2b ipTM 0.33–0.34; SLN positive control 0.16–0.56 with its peak at a non-canonical site; shuffle negative control 0.20–0.24) and are **not** evidence of binding. The shuffle also enters the M2–M6–M9 groove in 3/5 models; groove placement alone is not sequence-specific.
- **AlphaFold Server inputs.** The four job-request JSONs in `inputs/` match the submitted `job_request.json` files (names, seeds 25005/25003/25004/25006, chain sequences and lengths 31+1042, 42+1042, 42+997, 42+1042). Submitting AF3 jobs requires compliance with the AlphaFold Server Output Terms of Use.
- **Public databases.** Ensembl REST, UCSC hg38 (phyloP/phastCons, multiz100way), gnomAD v4, UniProt (`P16615`, `O00631`), NCBI Gene/E-utilities/EFetch, GTEx v10, Open Targets, GWAS Catalog, ClinVar were queried on 2026-12-26/27; records remain subject to their providers' terms. No individual-level human data are redistributed.

## 5. What this package does NOT claim

1. No claim of a "first audit" of Conjecture #25.
2. No claim that LINC03112 42-aa binds SERCA2b (or SERCA2a); no affinity, ΔΔG or functional claim.
3. No claim that M2–M6–M9 groove occupancy is sequence-specific (shuffle 3/5).
4. No refutation of the conjecture's fish *dhrsx*-loss claim (the sampling is anchored on species with a *dhrsx* record); only a reproduction failure from public data and a challenge to specific published numbers.
5. No wet-lab or clinical claim; not medical advice.

## 6. Licences

- **Code** (`scripts/`): MIT Licence — `LICENSE`.
- **Manuscript, derived results, figures and AF3 input JSONs** (`MANUSCRIPT.md`, `MANUSCRIPT_KO.pdf`, `results/`, `figures/`, `inputs/`): Creative Commons Attribution 4.0 International — `LICENSE-DATA`, except that AlphaFold Server output (and derivatives thereof) remains subject to the AlphaFold Server Output Terms of Use (§4).
- **Source data** remain subject to their providers' terms. No individual-level human data are redistributed.
