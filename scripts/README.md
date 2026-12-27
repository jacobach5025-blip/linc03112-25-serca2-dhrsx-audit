# scripts/ — execution notes

**업데이트: 2026-12-27 12:15 KST** · Version 1.0.0

## AF3 benchmark (this paper, §3.1–§3.3)

| Script | Reads | Writes (`results/`) |
| --- | --- | --- |
| `01_analyze_af3_20models.py` | The four AF3 output folders (`af3_sln_posctrl_serca2b`, `af3_42aa_serca2b`, `af3_42aa_serca2a`, `af3_decoy_serca2b`): `summary_confidences_*.json`, `full_data_*.json` (PAE, pLDDT lists, chain ids), `model_*.cif`, `*_job_request.json`. Default root: `../../../research/linc03112-25` (override `--af3-root`). | `af3_20model_table.csv`, `af3_20model_table.json`, `af3_summary.json`, `af3_model_contacts.json`, `decoy_composition_check.json`, `verified_numbers.json` |
| `02_make_fig1_af3_benchmark.py` | `results/af3_20model_table.csv` | `figures/fig1_af3_4run_20model_benchmark.png` (300 dpi) + `.pdf` |

Raw AF3 outputs are **not redistributed** (AlphaFold Server Output Terms of Use). The script cross-checks the job name, seed and chain sequences of every run against its `job_request.json` (seeds 25005, 25003, 25004, 25006; chain lengths 31+1042, 42+1042, 42+997, 42+1042).

Metric definitions are in the docstring of `01_analyze_af3_20models.py` and in `MANUSCRIPT.md` §2.2: TM helices from UniProt `P16615-1` (TM2 90–110, TM4 296–313, TM6 787–807, TM9 930–948); groove = TM2 ∪ TM6 ∪ TM9; groove entry = ≥5 groove residues contacted ≤4.5 Å; contact cutoff 4.5 Å; salt bridge = Asp37 OD1/OD2–Lys328 NZ ≤4.0 Å; Kabsch superposition on SERCA Cα for peptide pose RMSD.

## Phase 1 (`phase1/`) — locus / conservation / gnomAD / external DBs

Unchanged copies of the working scripts in `research/linc03112-25/scripts/`. They expect the original directory layout (`research/linc03112-25/data/` API cache — not redistributed; results in `results/phase1/`).

| Script | Writes (`results/phase1/`) |
| --- | --- |
| `01_locus_ensembl.py` | `locus_verification.json` — ORF, uORF73, Kozak, splice/NMD, NCBI protein records |
| `02_conservation_ucsc.py` | `conservation_verification.json` — phyloP/phastCons, multiz100way |
| `03_gnomad_variants.py` | `gnomad_variant_analysis.json` — 25 ORF SNVs, neutral-expectation tests |
| `04_external_dbs.py` | `external_db_queries.json` — UniProt, GTEx v10, Open Targets, GWAS Catalog, ClinVar |
| `05_make_inputs.py` | `inputs/` — verified FASTA, metadata, AF3 JSON job files |

## Phase 2 fish (`phase2_fish/`) — *dhrsx*-loss selection test reconstruction

Unchanged copies (with the working-directory paths adapted only in `09_figures.py`, which reads `results/phase2_fish/` and writes `figures/` in this package) of the working scripts in `research/linc03112-25/phase2-fish-dhrsx/scripts/`. Execution order:

```bash
python3 01_species_taxonomy.py          # Ensembl r116 vertebrates -> 97 fish assemblies
python3 02_dhrsx_symbol_survey.py 240   # Ensembl dhrsx symbol survey (interrupted at 44/97; API instability recorded)
python3 03_ncbi_gene_survey.py          # NCBI Gene fish dhrsx: 290 records, 284 species
python3 03b_extract_claims.py           # verbatim claim extraction from conjecture HTML
python3 04_fetch_scan_ncbi.py 240       # upstream 60 kb ORF scan + downstream 400 kb DHRSX coverage
python3 05_orf_reanalysis.py            # ORF classification (intact42 etc.)
python3 06_wide_rescan_absent.py 240    # 200 kb expanded scan for no-hit records
python3 07_stats_dnds.py                # Fisher / permutation / Nei-Gojobori dN/dS
python3 08_final_summary.py             # final classification (+strand), summaries
python3 09_figures.py                   # Figure 2 and Figure 3 (300 dpi)
```

- Caches `data/ncbi_regions/` (gzip FASTA, 41 MB) and `data/cache/` (Ensembl) are not redistributed; scripts re-fetch from public APIs.
- `ens_client.py` — retrying Ensembl REST client; `orf_scan.py` — 6-frame translation, Smith–Waterman (BLOSUM62), ORF reconstruction.
- `09_figures.py` in this package reads `results/phase2_fish/fish_orf_table_final.json`, `dnds_congeneric_pairs.json`, `final_summary.json` and writes `figures/fig2_fish_orf_dhrsx_overview.{png,pdf}` and `figures/fig3_dnds_and_peptide_divergence.{png,pdf}`. The annotation was corrected to "22/22 low-coverage hits are antisense-strand: 21 weak + 1 disrupted-like" (previously 21/21).

## Requirements

Python 3.12, `numpy>=1.24`, `pandas`, `matplotlib>=3.7`. The Korean PDF builder lives outside the package at `reports/source/linc25_build_pdf.py` (ReportLab + Noto Sans/Serif KR).
