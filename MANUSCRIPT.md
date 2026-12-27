# An independent audit of Claude Conjecture #25 (LINC03112): a five-run, 25-model AlphaFold Server benchmark of the 42-aa micropeptide against SERCA2b/SERCA2a with a hydropathy-matched shuffle falsification test, a failed reproduction of the fish *dhrsx*-loss selection test, and a ledger of six prior audits

**Author:** Gilboda (@gilboda1), Ph.D. · **ORCID:** 0009-0007-7658-6561
**Version:** 1.1.0 · **Resource type:** Preprint (computational; not peer reviewed; no wet-lab data)
**DOI:** v1.1.0 — [10.5281/zenodo.25675323](https://doi.org/10.5281/zenodo.25675323) · v1.0.0 — [10.5281/zenodo.25674651](https://doi.org/10.5281/zenodo.25674651) (retained) · **Concept DOI (all versions):** [10.5281/zenodo.25674650](https://doi.org/10.5281/zenodo.25674650) · Zenodo record (v1.1.0) <https://zenodo.org/records/25675323> · Zenodo record (v1.0.0) <https://zenodo.org/records/25674651>
**업데이트: 2026-12-27 13:05 KST**
**Document status:** computational preprint — public on GitHub (jacobach5025-blip/linc03112-25-serca2-dhrsx-audit, Release `v1.1.0`) and archived on Zenodo (v1.1.0 Version DOI 10.5281/zenodo.25675323; Concept DOI 10.5281/zenodo.25674650; v1.0.0 Version DOI 10.5281/zenodo.25674651)
**Licence:** code MIT; manuscript, tables and figures CC BY 4.0

> **AlphaFold Server Output Terms of Use.** Confidence metrics, PAE-derived statistics, pLDDT values, contact maps and distances reported here are derived from AlphaFold Server outputs and remain subject to the AlphaFold Server Output Terms of Use at <https://alphafoldserver.com/output-terms>. No AF3 output coordinates (mmCIF), full-data JSON, PAE matrices or MSAs are redistributed in this package.

> **Honest-scope notice (업데이트: 2026-12-27 13:05 KST).** Conjecture #25 was independently audited by at least six groups within nine days of release (18–26 December 2026; §1.2, Table 1). This paper does **not** claim a "first audit". It addresses two gaps none of the six covered — (i) an AlphaFold Server controlled docking benchmark of the 42-aa peptide against SERCA2b/SERCA2a with a positive control (SLN) and **two** negative controls: a composition-matched shuffle (v1.0.0; 4 jobs, 20 models) and a **hydropathy-matched shuffle** added in v1.1.0 (5 jobs, 25 models) — and (ii) a public-API reconstruction of the fish *dhrsx*-loss selection test. v1.1.0 reports a **self-falsification**: the hydropathy-matched shuffle reproduces most of the v1.0.0 confidence separation (Abstract; §3.3; Figure 4), so that separation is largely a transmembrane-hydrophobicity effect rather than sequence specificity.

---

## Abstract

**Background.** Claude Conjecture #25 (Version 1, 17 December 2026) proposes that the human lncRNA **LINC03112** (PAR1, chrX:2,584,026–2,584,154, minus strand) encodes a **42-aa peptide** (`MQSLISPVTKAILVALFIFAILLILYVILWYICRDVDCDHGI`) conserved across jawed vertebrates, that its conservation persists even at fish loci that have lost the adjacent *dhrsx* gene (0 amino-acid changes versus 43 expected in six cod pairs; 3 versus 46 in six eel pairs), and asks whether the peptide regulates **SERCA2** (DWORF/pTUNAR-like micropeptide). Within nine days of release, six independent groups (Kosakovsky Pond; Hubbs; Pinho; shubh24; González-Paz; Motilal) had audited its conservation, population variation, RNA-seq, Ribo-seq and proteomics; none performed an AlphaFold 3/SERVER (AF3) complex prediction, and none independently reconstructed the fish *dhrsx*-loss selection test.

**Methods.** We submitted five AlphaFold Server jobs (each 5 models, 25 models total; the four v1.0.0 jobs are retained unchanged): (i) **SLN** 31 aa (`O00631`) × **SERCA2b** (`P16615-1`), seed 25005 (positive control); (ii) **LINC03112 42-aa** × SERCA2b, seed 25003 (brain/ubiquitous isoform); (iii) **LINC03112 42-aa** × **SERCA2a** (`P16615-2`), seed 25004 (cardiac isoform); (iv) a **composition-matched shuffle** of the 42-aa peptide (Met1 fixed; identical 42-residue composition; GRAVY 1.521; residues 11–33 mean Kyte–Doolittle 1.661) × SERCA2b, seed 25006 (negative control #1); and (v) a **hydropathy-matched shuffle** (v1.1.0; identical amino-acid composition in each block 1–10, 11–33 and 34–42; GRAVY 1.5214; residues 11–33 mean KD 2.9652, identical to the original; 7/42 positions identical; retains a C-terminal D-x-D-x-D triad at 38/40/42) × SERCA2b, seed 25007 (negative control #2). All metrics (ipTM, pTM, cross-chain PAE, pLDDT, transmembrane (TM) pLDDT, minimum heavy-atom distance, ≤4.5 Å contact residues, M2–M6–M9 groove contacts, has_clash, Asp37–Lys328 geometry and, for all 42-aa peptides, the alignment-equivalent C-terminal acidic residue–Lys328 geometry) were recomputed directly from raw AF3 outputs in Python. Separately, we reconstructed the fish *dhrsx*-loss test from public APIs: 290 NCBI Gene fish *dhrsx* records (284 species; 63 taxonomic labels), a 6-frame ORF scan (5-mer seed + Smith–Waterman BLOSUM62), downstream 400-kb DHRSX protein coverage, and Nei–Gojobori/Jukes–Cantor dN/dS for 31 congeneric pairs.

**Results.** (1) **AF3.** `LINC03112 42-aa × SERCA2b` gives **ipTM 0.33–0.34 in 5/5 models** (mean 0.332; pTM 0.71–0.72), peptide pLDDT 50.2–51.5 (helix 11–33: 57.6–58.4), cross-chain PAE minimum 15.4–16.8 Å, minimum heavy-atom distance 2.24–2.55 Å, and contacts 9–12 residues of the canonical micropeptide-binding groove formed by **TM2 (90–110), TM6 (787–807) and TM9 (930–948)** in 5/5 models (plus the M4/S4–S5 helix 313–328 and luminal loop 952–956); **Asp37–Lys328** is in contact in 5/5 (backbone O–NZ 2.24–2.70 Å) with a carboxylate–NZ salt-bridge geometry (≤4.0 Å) in 3/5 (m0 3.01, m2 3.36, m3 3.09 Å). The positive control was **weak**: SLN ipTM 0.16–0.56 (peak 0.56, model 0) and, in 4/5 models, SLN was placed at a *different* surface (TM3/TM5/TM7 site) rather than the crystallographic M2–M6–M9 groove. The first **shuffle** (composition-matched only) collapsed to ipTM 0.20–0.24 (mean 0.220), peptide pLDDT 31.7–34.6 and PAE minimum 18.1–20.1 Å, giving a **5/5 model-wise separation** for LINC03112×SERCA2b versus shuffle #1 (+0.112 ipTM, +17.6 pLDDT, +22.5 helix pLDDT, −3.1 Å PAE minimum; two-sided sign test p = 0.0625 under an independence assumption, descriptive only), yet it nevertheless entered the same M2–M6–M9 groove in **3/5 models** (m0 10, m1 11, m3 7 groove residues; 67–79 % of their contacts fall inside the 42-aa consensus footprint). **v1.1.0 self-falsification:** the **hydropathy-matched shuffle** (seed 25007; 11–33 mean KD 2.9652 = original) gave ipTM **0.15–0.35** (m0 0.35, m1 0.33, m2 0.33, m3 0.22, m4 0.15; mean 0.276), peptide pLDDT **39.9–51.0** (m0 51.0), helix pLDDT 42.4–57.2, cross-chain PAE minimum **15.1–23.6 Å** (m0–m3: 15.1, 16.3, 16.5, 16.4), and entered the M2–M6–M9 groove in **4/5 models** (10, 10, 10, 16, 0 groove residues; 74–92 % of the contacts of m0–m3 fall inside the 42-aa consensus footprint; m4 sits at the C-terminal surface 920–1041). In m0–m2 the hydropathy-matched shuffle is indistinguishable from the original peptide (ipTM 0.35/0.33/0.33 vs 0.34/0.33/0.33; pLDDT 51.0/49.5/48.5 vs 51.5/50.5/50.2; PAE minimum 15.1/16.3/16.5 vs 15.8/15.4/16.8 Å); its alignment-equivalent C-terminal acidic residue **Asp40** contacts Lys328 in 2/5 and forms a carboxylate–NZ salt bridge in 2/5 (m0 2.77, m1 2.47 Å; original Asp37 3/5). Across models, the v1.0.0 separation shrinks from +0.112 to **+0.056 ipTM** (2/5 higher, 2/5 tied, 1/5 lower), from +17.6 to **+4.5 pLDDT** (5/5), from +22.5 to **+7.0 helix pLDDT** (5/5) and from −3.1 to **−1.5 Å PAE minimum** (3/5 lower). **Most of the v1.0.0 confidence gap is therefore a transmembrane-hydrophobicity (KD 2.9652) effect, not sequence specificity.** What remains is a modest, same-seed (non-independent) residual: a 5/5 pLDDT gap of +4.5, a 4/5 PAE-median gap of −0.84 Å, groove consistency 5/5 vs 4/5, and the C-terminal acidic–Lys328 contact in 5/5 (original) vs 2/5 (shuffle #2). `LINC03112 × SERCA2a` entered the groove in 3/5 (m3–m4 at the TM3/TM5/TM7 site); with `has_clash = 0.0` in all 25 models even at a 1.79 Å contact (shuffle #2 m4), groove placement and contact geometry alone are **not** sequence-specific evidence. **We therefore do not claim binding**: ipTM is below any high-confidence threshold (0.6–0.8), peptide pLDDT stays <60 (very low), and the static prediction lacks membrane, lipids, Ca²⁺/ATP and lipid-leaflet context. (2) **Fish *dhrsx*.** Of 290 NCBI Gene fish *dhrsx* records, **111 (38.3 %) carry an intact 42-codon ORF** (ATG start, no internal stop, exactly 42 codons; 59/111 = 53.2 % identical to the human peptide) **and all 111 have downstream DHRSX protein coverage ≥58.5 %** (median 88.8 %); **0 records show an intact ORF with *dhrsx* coverage <40 %**. The 22 records with <40 % coverage are all antisense-strand weak matches (21 weak antisense + 1 disrupted-like; 0 intact). Directly contrary to the conjecture, the named cod (*Gadus morhua*, *G. chalcogrammus*) and eel (*Anguilla anguilla*, *A. rostrata*) loci retain *dhrsx* (coverage 0.852–0.997) and an intact ORF, and the 19 NCBI cichlid records contain **0** intact 42-codon ORFs. Congeneric intact42 pairs (31 pairs, 18 genera): dN = 0 in 30/31 pairs, one amino-acid change in total (*Centroberyx gerrardi*/*C. affinis*, dN/dS = 0.318), nucleotide differences by codon position 4/1/25 (83 % third position); human versus intact42 fish ORF median dN = 0.0318, dS = 0.737 (dN/dS ≈ 0.043) — strong purifying selection. Because the sample is anchored on species that *have* a NCBI *dhrsx* gene record, species that lost *dhrsx* entirely are structurally excluded: our result is a **reproduction failure and a challenge to the published numbers, not a refutation of the conjecture**. (3) **Novelty ledger.** Table 1 records the six prior audits with DOIs/URLs, methods and gaps; Zenodo DOIs 10.5281/zenodo.25456726 (Hubbs), 25466704 (Pinho), 25549631 (González-Paz), 25664378 (Motilal); GitHub shubh24/genome-gazing-LINC03112; blog by Kosakovsky Pond.

**Conclusion.** The 42-aa ORF remains a sequence-level evolutionary signal (phase 1 re-verification: 40/40 multiz100way species terminate in TGA with no internal stop; 89.0 % of nucleotide differences at third codon positions; phyloP100way codon means 2.364/2.685/1.083). Its placement in the SERCA2b M2–M6–M9 groove is reproducible across 5/5 AF3 models, but so is a hydropathy-matched shuffle in 4/5 models (m0–m2 with the same confidence as the original), and the SLN positive control reaches the groove in only 1/5 models — so groove placement cannot be used as binding evidence. The v1.0.0 confidence separation from a composition-matched shuffle (+0.112 ipTM, +17.6 pLDDT) largely disappears when the shuffle also matches the 11–33 hydrophobicity (KD 2.9652): +0.056 ipTM (2/5 higher, 2 tied, 1 lower), +4.5 pLDDT (5/5), +7.0 helix pLDDT, −1.5 Å PAE minimum (3/5). The fish *dhrsx*-loss selection test — the conjecture's most distinctive original evidence — could not be reproduced from public data. A modest residual pLDDT/PAE gap is the only AF3 signal that survives, and the five models of each job are one seed, not independent replicates. Binding, translation and function remain **unestablished** and require wet-lab work.

**Keywords:** LINC03112, HG0215, micropeptide, SERCA2b, SERCA2a, sarcolipin, DWORF, dhrsx, PAR1, AlphaFold 3, AlphaFold Server, hydropathy-matched shuffle, Claude Conjecture #25, dN/dS, comparative genomics

---

### Document information

| Item | Value |
| --- | --- |
| Title | An independent audit of Claude Conjecture #25 (LINC03112): a five-run, 25-model AlphaFold Server benchmark of the 42-aa micropeptide against SERCA2b/SERCA2a with a hydropathy-matched shuffle falsification test, a failed reproduction of the fish *dhrsx*-loss selection test, and a ledger of six prior audits |
| Author | Gilboda (@gilboda1), Ph.D. · ORCID 0009-0007-7658-6561 |
| Version · resource type | v1.1.0 · **Preprint** (computational; not peer reviewed) |
| **DOI** | v1.1.0 — **[10.5281/zenodo.25675323](https://doi.org/10.5281/zenodo.25675323)** (Version DOI) · v1.0.0 — [10.5281/zenodo.25674651](https://doi.org/10.5281/zenodo.25674651) (Version DOI, retained) · **Concept DOI 10.5281/zenodo.25674650** (all versions) |
| **업데이트** | **업데이트: 2026-12-27 13:05 KST** |
| Data date | 2026-12-27 (KST): AF3 outputs of 5 jobs (25 models); NCBI Gene/EFetch; Ensembl REST r116; UCSC hg38; gnomAD v4; UniProt P16615/O00631 |
| AF3 inputs | 5 submitted jobs (`inputs/`, 5 JSON files): SLN × SERCA2b (seed 25005), LINC03112 42-aa × SERCA2b (25003), LINC03112 42-aa × SERCA2a (25004), composition-matched shuffle × SERCA2b (25006), hydropathy-matched shuffle × SERCA2b (25007) |
| Status | computational preprint; no wet-lab data; medical advice not given |
| Licence | code MIT; text, tables, figures CC BY 4.0; AF3-derived data under AlphaFold Server Output Terms of Use |

**Version history**

| Version | Date · update | Changes |
| --- | --- | --- |
| **v1.0.0** | 2026-12-27 · **업데이트: 2026-12-27 12:34 KST** | First release (public GitHub repository `jacobach5025-blip/linc03112-25-serca2-dhrsx-audit`, Release `v1.0.0`; Zenodo archive <https://zenodo.org/records/25674651>, Version DOI **10.5281/zenodo.25674651**, Concept DOI 10.5281/zenodo.25674650). Four AF3 jobs / 20 models recomputed from raw output (`scripts/01_analyze_af3_20models.py`, `results/af3_20model_table.csv`); Figure 1 (4-panel benchmark); fish *dhrsx* audit (290 NCBI Gene records, 284 species; `results/phase2_fish/`); phase 1 re-verification results (`results/phase1/`); prior-audit novelty ledger P1–P6; version history and `업데이트` stamps in all documents. |
| **v1.1.0** | 2026-12-27 · **업데이트: 2026-12-27 13:05 KST** | Fifth AF3 job — **hydropathy-matched shuffle × SERCA2b** (seed 25007, 5 models; block-composition matched in 1–10/11–33/34–42; 11–33 mean KD 2.9652 = original) — added; cumulative **5 jobs / 25 models**. New scripts `scripts/03_analyze_af3_hydro_decoy.py`, `scripts/04_make_fig4_hydro_matched_decoy.py`; new inputs `inputs/af3_linc03112_hydro_decoy_serca2b.json`; new results `results/af3_25model_table.csv/.json` (20 v1.0.0 rows preserved unchanged + 5 new), `af3_hydro_decoy_summary.json`, `af3_hydro_decoy_check.json`; new **Figure 4** (`figures/fig4_hydro_matched_decoy_falsification.png/.pdf`, 300 dpi, 3-way comparison: shuffle #1 vs shuffle #2 vs original); MANUSCRIPT, README, CITATION.cff, NOTICE, Korean PDF (MANUSCRIPT_KO.pdf, DOI resolved to v1.0.0 DOI 10.5281/zenodo.25674651 + Concept DOI 10.5281/zenodo.25674650) updated. **Self-falsification:** the hydropathy-matched shuffle reproduces most of the v1.0.0 confidence gap (ipTM +0.112 → +0.056; pLDDT +17.6 → +4.5; groove 4/5; C-terminal Asp40–Lys328 salt bridge 2/5). v1.0.0 record/DOI retained. Zenodo archive (v1.1.0): <https://zenodo.org/records/25675323>, Version DOI **10.5281/zenodo.25675323**. |

**How to read this paper.** Numbers are recomputed from raw files by the scripts in `scripts/` and stored in `results/`. Statements are labelled where evidence is indirect. "5/5" always refers to AF3 model indices 0–4 of one job (one seed) and is descriptive, not a formal replicate count: the five models of a job are **not independent replicates**. v1.1.0 adds a fifth job (HYDRO, seed 25007) and re-checks that the 20 v1.0.0 rows are unchanged in `results/af3_25model_table.csv` (25 rows).

---

## 1. Introduction

### 1.1 The conjecture

Claude Conjecture #25 (Anthropic, 17 December 2026) states that the human long non-coding RNA **LINC03112** may encode a 42-amino-acid peptide conserved across jawed vertebrates [1]. The core claims are:

1. **An alternative first exon** carries a 42-codon ORF (GRCh38 chrX:2,584,026–2,584,154, minus strand; PAR1, also on chrY) encoding `MQSLISPVTKAILVALFIFAILLILYVILWYICRDVDCDHGI`. In 706 non-primate species with an intact ORF, 595 encode exactly this peptide; the zebrafish copy differs by 29 codons, all synonymous.
2. **A second, overlapping upstream ORF (uORF73)** starts 106 nt upstream in the +2 frame; a stop-to-last-junction distance of 182 nt would make the transcript NMD-competent if translated.
3. **Independent of *dhrsx*.** The conjecture's most distinctive evidence is comparative: in 464 ray-finned fish genera, 73 carry a copy without intact *dhrsx* downstream yet "still encode nearly the same peptide"; six cod species pairs show **0** amino-acid changes versus **43** expected from neighbouring DNA, and six eel pairs **3** versus **46**, using a separate set of 128 fish assemblies (a copy is scored as lacking *dhrsx* if <40 % of the DHRSX protein aligns within 400 kb downstream).
4. **Expression and function.** The exon is spliced into a transcript separate from DHRSX mRNA, mostly brain/retina; the peptide is predicted to be a single hydrophobic helix (aa 11–33) and is proposed as a possible SERCA2 regulator (DWORF/pTUNAR-like) [1].

### 1.2 What six prior independent audits already established (novelty ledger)

Conjecture #25 attracted at least six independent groups within nine days. Table 1 summarises them (full ledger: `results/phase1/novelty_ledger.json`). The ledger was compiled from Zenodo, GitHub, Europe PMC, OpenAlex, Crossref, web search and the prior deposits themselves on 2026-12-27.

**Table 1. Prior independent audits of Conjecture #25 (P1–P6) and what they did not cover.**

| ID | Who · date | Where (DOI / URL) | Methods (short) | Key findings (short) | Not covered by this team |
| --- | --- | --- | --- | --- | --- |
| **P1** | Sergei L. Kosakovsky Pond · 2026-12-18 | Blog, no DOI: `spond.github.io/CV.js/blog/2026-12-18-linc03112-microprotein-conjecture-25.html`; EvoMeter leaderboard | HyPhy 3 FEL/RELAX/BUSTED-PH/WALRUS on multiz100way/470way/cactus447way; gnomAD v4; TOGA2 824 mammals; cartilaginous fish genomes | 57× purifying filter (230 mammals); PAR1 GC-biased gene conversion (GC3 92.9–100 %); RELAX K = 50.0 (p = 0.0007) mammals vs K = 0.92 primates; WALRUS core ω = 0.054; cartilaginous fish 41–42/42 → origin ~450 Myr; EvoMeter 75 % FRESH | no structural modelling / AF3; no raw Ribo-seq; no MS; no fish *dhrsx*-loss test |
| **P2** | Jed Hubbs · 2026-12-20 | Zenodo **10.5281/zenodo.25456726** (concept 25456725); GitHub `jedhubbsBCH/claude-conjectures-audit` v1.0.0 | gnomAD v4 CpG-adjusted; GTEx v2 junction reads; CZ CELLxGENE; FANTOM5 CAGE; 14 raw Ribo-seq FASTQ slices; literature | C25 = "Worth Testing (Prior Disclosure)"; exact peptide = prior conserved uORF **HG0215** (Takahashi et al. 2020); PAR1; uORF73 weak Kozak vs 42-aa strong Kozak; GTEx brain exon switch 91.5–95.9 %; macaque Ribo-seq favours +2 frame (11/15); human adult brain/H9 too sparse; CpG-adjusted **no** detectable purifying selection (13 nonsyn vs 10 syn, P = 0.106–0.149); MS none | no AF3; no fish *dhrsx*-loss test; no new sequence/structure |
| **P3** | Ricardo Pinho · 2026-12-21 | Zenodo **10.5281/zenodo.25466704** (concept 25466703); leaderboard **10.5281/zenodo.25508590**; GitHub `rpinho/claude-conjectures` | 31-species alignment; Nei–Gojobori dN/dS; rat Ribo-seq (18.8 M reads); human Ribo-seq (20.7 M reads); Ensembl variation | PARTIALLY_CONFIRMED; 14/15 non-rat species 42/42; zebrafish 29 codon diffs 0 AA (p < 1e−15); rat ortholog dN/dS = 0.131; rat Ribo-seq 9/14 = 64.3 % frame 0 (p = 0.0174); human footprint n = 3 → UNRESOLVED; Ensembl variation syn 17 / mis 24 / nonsense 2 | no AF3; no MS; no fish *dhrsx*-loss test |
| **P4** | shubh24 · 2026-12-20/21 | GitHub `shubh24/genome-gazing-LINC03112` (no DOI; 1,791 files, E001–E128) | 127 exploratory analyses: multiz100way 38 species, phyloP, codon substitutions, long-read RNA-seq, MS spectrum searches (90,564 neuron; ~2 M brain) | DNA evidence strong (450/460 changes preserve AA); phyloP codon means 2.36/2.69/1.08; no convincing peptide in MS; rat Ribo-seq frame inference is length-sensitive; proposes natural-variant test in 19 mouse strains | no AF3; no formal gnomAD CpG-adjusted constraint; no fish *dhrsx*-loss test |
| **P5** | Lenin González-Paz · 2026-12-23 | Zenodo **10.5281/zenodo.25549631** (concept 25549630); GitHub `lgonzalezpaz/LINC03112_PAR1` v1.0.0 | Ensembl REST; phyloP/phastCons; ENCODE cCRE; CpG; gnomAD SNVs; UniProt comparators; 10,000-shuffle kinetic model | Proposes a primate-specific "dual-gate translational brake" (uORF73 + 5′ G-quadruplex + 182-nt NMD geometry); phyloP ORF 2.044; phastCons 0.986; SNV syn enrichment P = 0.0133 (all) / 0.0376 (gnomAD-only); GRAVY 1.521, KD19 3.337 at 11–29 | no AF3; no Ribo-seq raw reanalysis; no MS; no fish *dhrsx*-loss test; dual-gate model untested |
| **P6** | Shastri Motilal · 2026-12-26 | Zenodo **10.5281/zenodo.25664378** (prior version 25570118); EXCLI Journal supplement; PostPrint | ENCODE cortical long-read BAMs; extended screens; DIA-NN reanalysis of 4 human brain DIA acquisitions (2.4 M spectra); ideal-helix docking to SERCA2b; OLGenie | Exact 129-nt ORF + splice reproducible (65 reads, 8/9 experiments); no convincing endogenous peptide in DIA (candidate isobar shared with PSAP); docking to SERCA2b is hypothesis-generating only; states no endogenous expression/interaction/function established | no AF3; no fish *dhrsx*-loss test; no population constraint reanalysis |

*Non-audit mentions (not counted): Kingy AI, freedom250observatory, MedicalVentureNews, Tokenstrom, AGI Hunt, atomgrants; Martin Danner (LinkedIn, 2026-12-18, Relome Browser mention only).* Europe PMC (LINC03112: 0), Crossref (0) and OpenAlex returned no peer-reviewed or preprint record for LINC03112 beyond the prior Zenodo deposits (searched 2026-12-27).

### 1.3 The two gaps addressed here

1. **No AF3 complex prediction existed.** P6 docked an ideal helix to SERCA2b; no team reported an AlphaFold 3/SERVER prediction of the 42-aa peptide with SERCA2b or SERCA2a, with controls. We asked: (a) does AF3 place the peptide in the canonical SERCA micropeptide-binding groove (TM2–TM6–TM9; [10,11])? (b) is any such placement specific to the LINC03112 sequence compared with (i) a known SERCA micropeptide (sarcolipin, SLN) and (ii) a composition-matched shuffle of the same 42 residues? (c) is the peptide-isoform preference (brain SERCA2b vs cardiac SERCA2a) encoded in the prediction confidence? (d) is there a sequence-specific contact (e.g. Asp37–Lys328)? (e) v1.1.0: does any confidence separation from a composition-matched shuffle survive when the shuffle also matches the **11–33 hydropathy** (KD 2.9652)?
2. **The fish *dhrsx*-loss selection test had never been reconstructed.** P1–P6 cited the original numbers (464 genera; 73 *dhrsx*-less; cod 0 vs 43; eel 3 vs 46; 128 assemblies) but nobody re-ran them. We asked: from public data, is there any fish record with an intact 42-codon ORF and no intact *dhrsx* within 400 kb downstream, and are the named cod and eel loci *dhrsx*-less as stated?

### 1.4 Pre-specified verdicts we set before seeing the AF3 controls

We pre-specified that (i) binding would **not** be claimed at any confidence because AF3 reports no affinity and a static prediction omits membrane, Ca²⁺/ATP and lipid context; (ii) "the peptide sits in the M2–M6–M9 groove" would count as sequence-specific evidence **only** if the composition-matched shuffle did not do the same and a positive control (SLN) did; (iii) any fish result would be reported as a *reproduction failure* rather than a refutation because species without a *dhrsx* record cannot be sampled by a *dhrsx*-anchored query; and (iv) v1.1.0 — we stated in v1.0.0 that the composition-matched shuffle was not hydrophobicity-profile-matched, so we pre-specified that if a hydropathy-matched shuffle reproduced the groove placement and the confidence range of the original peptide, the "sequence-specific confidence separation" claim would be **withdrawn as a hydrophobicity effect**.

---

## 2. Methods

### 2.1 Verified sequences and AF3 job design

All sequences were verified against GRCh38/Ensembl/UniProt in Phase 1 (`inputs/LINC03112_sequences_verified.fasta`, `inputs/LINC03112_sequence_metadata.json`):

- **LINC03112 42-aa peptide** (42 aa): `MQSLISPVTKAILVALFIFAILLILYVILWYICRDVDCDHGI` (MW 4,793.9 Da; GRAVY +1.521; 19-aa Kyte–Doolittle maximum 3.337 at aa 11–29).
- **SERCA2b** (ATP2A2 isoform 1, `P16615-1`, 1,042 aa) and **SERCA2a** (`P16615-2`, 997 aa; residues 1–993 identical to SERCA2b).
- **SLN** (sarcolipin, `O00631`, 31 aa): `MGINTRELFLNFTIVLITVILMWLLVRSYQY`.
- **Shuffle #1 (negative control, v1.0.0)**: `MYLGIFHLQPIAWVSLRDIACKIDVIYVALCLVIIFLILDST` — identical 42-residue composition to the peptide, Met1 fixed, 5/42 positions identical by chance; GRAVY identical (1.521); maximum 19-aa KD window 2.695 (vs 3.337), maximum 11-aa window 3.673 (vs 3.482), mean KD over residues 11–33 1.661 (vs 2.965) (`results/decoy_composition_check.json`). The shuffle is composition-matched, **not** hydrophobicity-profile-matched.
- **Shuffle #2 — hydropathy-matched (negative control, v1.1.0)**: `MPSLIQTSKVFLVALYLLVLIYAILIFCWIIAICVHGDIDRD` — identical amino-acid composition to the peptide **in each block 1–10, 11–33 and 34–42** (block mean KD 0.31 / 2.9652 / −0.822, all identical to the original; GRAVY 1.5214 = original); 7/42 positions identical (1, 3, 4, 5, 21, 24, 25); maximum 19-aa KD window 3.147 at 17 (vs 3.337 at 11), maximum 11-aa window 3.291 at 17 (vs 3.482 at 14); mean KD over residues 11–33 **2.9652** (= original 2.9652; shuffle #1 = 1.6609). The C-terminal tail is `CVHGDIDRD` (original `RDVDCDHGI`): it retains a D-x-D-x-D triad at 38/40/42 (original 35/37/39) plus Arg41 (original Arg34), so residue 37 is **Gly** (not Asp) and the alignment-equivalent acidic residue is **Asp40** (`results/af3_hydro_decoy_check.json`). It is therefore a block-hydropathy match that also preserves the C-terminal acidic spacing — a stricter but still imperfect control.

**Table 2. AlphaFold Server jobs (5 jobs × 5 models = 25 models; `dialect: alphafoldserver`, `version: 3`; the first four jobs are the v1.0.0 set, unchanged).**

| Run key | Job name | Chain A (length) | Chain B (length) | Seed | Folders / input JSON |
| --- | --- | --- | --- | --- | --- |
| **SLN** | `SLN_posctrl_SERCA2b` | SLN 31 aa (`O00631`) | SERCA2b 1,042 aa (`P16615-1`) | 25005 | `af3_sln_posctrl_serca2b` · `inputs/af3_sln_posctrl_serca2b.json` |
| **LINC2b** | `LINC03112_42aa_SERCA2b` | LINC03112 42 aa | SERCA2b 1,042 aa | 25003 | `af3_42aa_serca2b` · `inputs/af3_linc03112_42aa_serca2b_complex.json` |
| **LINC2a** | `LINC03112_42aa_SERCA2a` | LINC03112 42 aa | SERCA2a 997 aa (`P16615-2`) | 25004 | `af3_42aa_serca2a` · `inputs/af3_linc03112_42aa_serca2a_complex.json` |
| **DECOY** | `LINC03112_shuffled_decoy_SERCA2b` | shuffle #1 42 aa (composition-matched, M1 fixed) | SERCA2b 1,042 aa | 25006 | `af3_decoy_serca2b` · `inputs/af3_linc03112_decoy_serca2b.json` |
| **HYDRO** | `LINC03112_hydro_matched_decoy_SERCA2b` | shuffle #2 42 aa (hydropathy-matched, block-composition matched) | SERCA2b 1,042 aa | 25007 | `af3_hydro_decoy_serca2b` · `inputs/af3_linc03112_hydro_decoy_serca2b.json` |

Two additional monomer inputs prepared in Phase 1 (42-aa monomer seed 25001; uORF73 monomer seed 25002) were **not** submitted and are not part of this paper.

### 2.2 Independent recomputation of all 25 models

`scripts/01_analyze_af3_20models.py` parses every v1.0.0 AF3 output directly and writes `results/af3_20model_table.csv`, `af3_20model_table.json`, `af3_summary.json`, `af3_model_contacts.json` and `verified_numbers.json` (kept unchanged). `scripts/03_analyze_af3_hydro_decoy.py` (v1.1.0) recomputes the fifth job (HYDRO) with the same functions, loads the 20 v1.0.0 rows verbatim and appends the 5 new rows, writing `results/af3_25model_table.csv`, `af3_25model_table.json`, `af3_hydro_decoy_summary.json` and `af3_hydro_decoy_check.json`. Definitions:

- **ipTM, pTM, ranking_score, has_clash, fraction_disordered, chain_ptm, chain_iptm, chain_pair_iptm, chain_pair_pae_min**: read verbatim from `summary_confidences_*.json`; job name, seed and chain sequences cross-checked against `job_request.json` (all seeds match: 25005/25003/25004/25006/25007; the SERCA2b chain B of HYDRO is byte-identical to the other SERCA2b runs).
- **Cross-chain PAE**: the 42 × N_B (A→B) and N_B × 42 (B→A) blocks of the token-level PAE matrix (`full_data_*.json`). "PAE min" is the minimum over both blocks pooled unless the A→B block alone is stated; "PAE median" is the median over the A→B block (columns `pae_cross_min`, `pae_AB_median`); both directed values are stored.
- **pLDDT**: mean over Cα atoms (B-factor column of the mmCIF). "Helix window" = peptide residues 11–33 (the predicted single hydrophobic helix).
- **SERCA transmembrane helices** (UniProt `P16615-1` feature table): TM1 49–69, TM2 90–110, TM3 254–273, TM4 296–313, TM5 757–776, **TM6 787–807**, TM7 828–850, TM8 897–916, **TM9 930–948**, TM10 964–984. SERCA2a shares residues 1–993 identically, so the same ranges apply.
- **M2–M6–M9 groove**: TM2 ∪ TM6 ∪ TM9 = 90–110, 787–807, 930–948 — the micropeptide-binding groove resolved in the SERCA1a–SLN crystal structures (PDB 3W5A [10], 4H1W [11]) and shared with PLN and DWORF [8,9]. A model **enters the groove** when it contacts ≥5 groove residues at ≤4.5 Å.
- **Contacts**: any heavy-atom pair ≤4.5 Å. **Minimum heavy-atom distance**: minimum over all A–B atom pairs.
- **Alternative site**: TM3 (254–273) ∪ TM5 (757–776) ∪ TM7 (828–850), the surface where the SLN control was placed in 4/5 models (≥5 contacts).
- **42-aa consensus footprint**: the union of SERCA residues contacted in any of the five LINC2b models (30 residues); overlap = |contacts ∩ footprint| / |contacts|. This is defined from the LINC2b run, so its overlap with itself is 1.0 by construction and is used only to compare other runs against it.
- **Asp37–Lys328**: peptide residue 37 (Asp) versus SERCA residue 328 (Lys; helix 311–328 at the cytoplasmic end of M4). Reported: minimum heavy-atom distance; backbone O–NZ; carboxylate (OD1/OD2)–NZ minimum. A salt bridge is scored when OD1/OD2–NZ ≤4.0 Å.
- **Alignment-equivalent C-terminal acidic residue–Lys328 (v1.1.0, all 42-aa runs)**: among chain-A Asp/Glu residues at position ≥34, the middle residue of the C-terminal D-x-D-x-D triad is compared with Lys328 (original Asp37; shuffle #1 Asp40; hydropathy-matched shuffle #2 Asp40; residue 37 of HYDRO is Gly, so its legacy Asp37 columns are not applicable). Reported: minimum heavy-atom distance, carboxylate (OD1/OD2/OE1/OE2)–NZ minimum (≤4.0 Å = salt bridge), contact ≤4.5 Å, plus every C-terminal acidic residue in the `cterm_acid_detail` column.
- **Block hydropathy (v1.1.0)**: mean Kyte–Doolittle score over residues 1–10, 11–33 and 34–42; GRAVY over the 42-aa sequence (`scripts/03_analyze_af3_hydro_decoy.py`, `results/af3_hydro_decoy_check.json`).
- **Pose consistency**: Kabsch superposition [26] of SERCA Cα atoms of a model onto model 0 of the same run; peptide Cα RMSD afterwards.
- **Paired separation**: per-model-index difference LINC2b − DECOY (shuffle #1) and LINC2b − HYDRO (shuffle #2), indices 0–4 paired; the sign test is stated as descriptive only because the five models are five samples of one seed, not independent seeds.

### 2.3 Fish *dhrsx*-loss audit pipeline

Full details: `research/linc03112-25/phase2-fish-dhrsx/fish-dhrsx-audit-2026-12-27.md`; scripts `scripts/phase2_fish/01`–`09`; results `results/phase2_fish/`. In brief:

1. **Survey.** NCBI E-utilities Gene search `dhrsx[Gene Name] AND Actinopterygii[Organism:exp]` → **290 records, 284 species** (63 order-level labels), with chromosome accession and coordinates; taxonomy via NCBI EFetch; Ensembl REST r116 vertebrate list (fish 97 assemblies) as a cross-check.
2. **ORF scan.** For each record, EFetch of **60 kb upstream** of the *dhrsx* 5′ end plus 1.5 kb of the gene (expanded to **200 kb** for records with no hit); 6-frame translation; 5-mer seed + Smith–Waterman local alignment (BLOSUM62 [18,19]) against the human 42-aa peptide; the best hit is rebuilt into an ORF (upstream in-frame ATG, downstream in-frame stop). Class `intact42` = alignment starts at human M1 (ATG), no internal stop, exactly 42 codons.
3. **Downstream DHRSX coverage.** From the ORF stop, **400 kb downstream** was fetched, translated in 6 frames and locally aligned (seed + SW) against human DHRSX (`NP_660160.2`, 330 aa). Coverage = aligned query-residue union / 330 — the conjecture's "<40 % of the DHRSX protein aligned within 400 kb downstream" rule. The ORF's strand relative to the *dhrsx* gene is recorded (`sense` flag).
4. **Statistics.** Fisher exact (hypergeometric), 5,000-permutation test (global and within-order), and Nei–Gojobori 1986 [16] with Jukes–Cantor [17] correction for dN/dS of congeneric pairs.
5. **Claim extraction.** The conjecture's verbatim statements were extracted from the archived HTML (`results/phase2_fish/claim_extraction.json`).

### 2.4 Phase 1 re-verification (context for this paper)

Phase 1 results shipped in `results/phase1/` were produced by `scripts/phase1/01`–`05` (Ensembl REST, UCSC hg38 phyloP/phastCons and multiz100way, gnomAD v4 GraphQL, UniProt/GTEx/Open Targets/GWAS/ClinVar). They are summarised in §3.5 and are used here only as context; the new work is §3.1–§3.4.

### 2.5 Software

Python 3.12, NumPy 2.5.4, pandas, Matplotlib 3.x (300 dpi figures), ReportLab (Korean PDF). No deep-learning inference was run locally: AF3 outputs came from the AlphaFold Server web service [13] and were analysed only. Raw AF3 outputs (mmCIF, full-data JSON, MSA) are not redistributed (AlphaFold Server Output Terms of Use).

---

## 3. Results

### 3.1 Five-run, 25-model AF3 benchmark

**Table 3. Run-level AF3 summary (each run = 5 models, indices 0–4; v1.0.0 rows SLN/LINC2b/LINC2a/DECOY unchanged, v1.1.0 row HYDRO new).** Ranges are min–max over models. "Groove" = M2–M6–M9 (TM2 90–110 ∪ TM6 787–807 ∪ TM9 930–948) contacts at ≤4.5 Å.

| Run | ipTM | pTM | PAE min (Å, cross) | PAE median (Å, A→B) | Peptide pLDDT | Helix 11–33 pLDDT | SERCA pLDDT | SERCA TM pLDDT | Min dist (Å) | SERCA contacts | Groove residues (m0–m4) | Site (n/5) | D37–K328 min (Å)‡ | Salt bridge ≤4 Å |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| **SLN** (positive) | 0.16–0.56 | 0.60–0.71 | 9.8–20.2 | 24.4–30.4 | 44.3–60.4 | 43.5–61.6 | 81.5–85.5 | 80.2–85.2 | 2.00–2.77 | 16–22 | 0, 0, 0, 0, 10 | groove 1; TM3–5–7 4 | — | 0/5 |
| **LINC2b** (brain) | **0.33–0.34** | 0.71–0.72 | **15.4–16.8** | 28.7–28.9 | **50.2–51.5** | **57.6–58.4** | 84.6–84.9 | 85.2–85.3 | 2.24–2.55 | 21–26 | **12, 12, 9, 9, 12** | groove **5** | **2.24–2.70** | **3/5** |
| **LINC2a** (heart) | 0.16–0.34 | 0.61–0.72 | 14.5–22.2 | 28.8–31.0 | 38.5–47.4 | 42.7–53.5 | 81.3–85.6 | 78.9–84.2 | 2.19–3.00 | 13–26 | 14, 12, 16, 0, 0 | groove 3; TM3–5–7 2 | 2.62–55.69 | 2/5 |
| **DECOY** (shuffle #1) | 0.20–0.24 | 0.60–0.70 | 18.1–20.1 | 30.2–30.6 | 31.7–34.6 | 34.1–37.5 | 79.6–83.2 | 78.2–82.2 | 1.83–2.62 | 16–53 | **10, 11, 1, 7, 0** | groove **3**; TM3–5–7 2 | 34.45–57.20 | 0/5 |
| **HYDRO** (shuffle #2, hydropathy-matched) | **0.15–0.35** | 0.70–0.73 | **15.1–23.6** | 28.5–30.9 | **39.9–51.0** | 42.4–57.2 | 83.2–84.3 | 82.6–84.2 | 1.79–2.51 | 23–32 | **10, 10, 10, 16, 0** | groove **4**; other 1 | **Asp40 2.47–48.52** (contact 2/5) | **2/5** |

*`has_clash = 0.0` in all 25 models; `fraction_disordered` 0.05 (SLN), 0.05–0.06 (LINC2b), 0.03 (LINC2a), 0.05–0.06 (DECOY), 0.04–0.06 (HYDRO). Per-model values: Appendix A and `results/af3_25model_table.csv` (20 v1.0.0 rows unchanged + 5 new rows; old `results/af3_20model_table.csv` kept). ‡ Legacy column: for SLN there is no Asp37; for shuffle #1 residue 37 is Leu (its distance to Lys328 is 34.45–57.20 Å; its C-terminal Asp40 is 37.97–62.14 Å away, no salt bridge); for HYDRO residue 37 is Gly and the alignment-equivalent C-terminal acidic residue is **Asp40** (carboxylate–NZ 2.77, 2.47, 16.34, 48.52, 39.07 Å; salt bridge and contact in 2/5, m0 and m1).*

**Figure 1** (`figures/fig1_af3_4run_20model_benchmark.png`) shows the v1.0.0 4-panel comparison (4 runs, 20 models): (A) ipTM, (B) peptide pLDDT with helix-window diamonds, (C) cross-chain PAE minimum, (D) M2–M6–M9 groove contacts. **Figure 4** (`figures/fig4_hydro_matched_decoy_falsification.png`, v1.1.0) shows the three-way comparison shuffle #1 vs shuffle #2 (hydropathy-matched) vs the original peptide (15 models); the same four panels.

Key observations:

- **LINC03112 42-aa × SERCA2b is homogeneous across all five models**: ipTM 0.33–0.34, PAE min 15.4–16.8 Å, peptide pLDDT 50.2–51.5, helix pLDDT 57.6–58.4, min distance 2.24–2.55 Å; the peptide Cα RMSD relative to model 0 after SERCA superposition is 1.2–5.0 Å (same pose; Table A1). But **ipTM 0.33–0.34 is far below a high-confidence interface**: AF3 documentation treats ipTM >0.8 as confident and 0.6–0.8 as uncertain; pLDDT <50–60 is "very low". The SERCA chain itself folds with high confidence (pLDDT 84.6–84.9; TM helices 85.2–85.3).
- **The positive control was weaker than expected.** SLN's highest-confidence model (m0, ipTM 0.56) is placed at a **different** surface (TM3/TM5/TM7; contacts 252–274, 768–780, 826–837, 871) and only m4 (ipTM 0.16) enters the M2–M6–M9 groove (10 groove residues). Thus the static AF3 protocol did not reproduce the crystallographic SLN site [10,11] at high confidence — a limitation of the control, not evidence against the crystal structures.
- **Isoform comparison.** `LINC03112 × SERCA2a` is bimodal: 3/5 models dock in the M2–M6–M9 groove with ipTM 0.33–0.34 (identical to SERCA2b), and 2/5 (m3, m4) dock at the TM3–TM5–TM7 site with ipTM 0.16–0.17. LINC2b − LINC2a per-model ipTM difference is 0, 0, 0, +0.17, +0.16 (mean +0.066); peptide pLDDT +4.0/+4.3/+3.3/+7.6/+12.1 (mean +6.3). The data show no decisive brain-versus-heart selectivity, only greater consistency of the SERCA2b runs.
- **Negative control #1 (composition-matched shuffle, v1.0.0).** The composition-matched shuffle collapses in confidence: ipTM 0.20–0.24 (mean 0.220 vs 0.332, Δ = +0.112), peptide pLDDT 31.7–34.6 (Δ = +17.6), helix pLDDT 34.1–37.5 (Δ = +22.5), PAE minimum 18.1–20.1 Å (Δ = −3.1 Å), PAE median (A→B) 30.2–30.6 Å (Δ = −1.6 Å). The minimum heavy-atom distance does **not** separate (2.3–2.6 Å in both; 2/5). The per-model-index paired comparison is 5/5 for ipTM, peptide pLDDT, helix pLDDT, PAE min and PAE median (Table 4); a two-sided sign test gives p = 0.0625 under an independence assumption that is not met (one job = one seed; descriptive only).
- **Negative control #2 (hydropathy-matched shuffle, v1.1.0) — the v1.0.0 gap largely collapses.** When the shuffle matches the block hydropathy of the peptide (11–33 mean KD 2.9652 = original; 34–42 also identical, so the C-terminal acidic spacing is retained), the run reaches ipTM 0.35, 0.33, 0.33, 0.22, 0.15 (mean 0.276), peptide pLDDT 39.9–51.0 (m0 51.0, m1 49.5, m2 48.5, m3 41.9, m4 39.9), helix pLDDT 42.4–57.2, PAE minimum 15.1, 16.3, 16.5, 16.4, 23.6 Å and PAE median (A→B) 28.5–30.9 Å. **In m0–m2 the hydropathy-matched shuffle is numerically indistinguishable from the original peptide** (ipTM 0.35/0.33/0.33 vs 0.34/0.33/0.33; pLDDT 51.0/49.5/48.5 vs 51.5/50.5/50.2; PAE minimum 15.1/16.3/16.5 vs 15.8/15.4/16.8 Å; groove contacts 10/10/10 vs 12/12/9). The drop occurs only in m3–m4 (ipTM 0.22, 0.15; pLDDT 41.9, 39.9), and even m3 still enters the groove (16 groove residues; pose RMSD 33.5 Å from m0), while m4 (0 groove contacts) sits on the C-terminal surface 920–1041 (32 contacts; min distance 1.79 Å). The overall paired comparison (Table 4b) shrinks the v1.0.0 separation from **+0.112 to +0.056 ipTM** (2/5 higher, 2/5 tied, 1/5 lower), **+17.6 to +4.5 peptide pLDDT** (5/5), **+22.5 to +7.0 helix pLDDT** (5/5) and **−3.1 to −1.5 Å PAE minimum** (3/5 lower; PAE median −0.84 Å, 4/5). **Most of the v1.0.0 confidence gap is therefore a transmembrane-hydrophobicity (KD 2.9652) effect, not sequence specificity.** What survives in the paired comparison is a modest residual: peptide pLDDT +4.5 (5/5; per-model differences +0.5, +1.0, +1.6, +8.9, +10.7), helix +7.0 (5/5) and PAE median −0.84 Å (4/5).

**Table 4. Paired separation LINC2b vs DECOY — shuffle #1, composition-matched (same model index 0–4; v1.0.0, unchanged).**

| Metric | Per-model difference (LINC2b − DECOY) | Mean | Median | Models separated | Direction |
| --- | --- | --- | --- | --- | --- |
| ipTM | +0.12, +0.11, +0.09, +0.13, +0.11 | **+0.112** | +0.11 | **5/5** | LINC2b higher |
| Peptide pLDDT (chain A mean) | +18.0, +17.6, +15.5, +18.0, +18.9 | **+17.6** | +18.0 | **5/5** | LINC2b higher |
| Helix 11–33 pLDDT | +22.7, +22.6, +20.4, +22.9, +23.9 | **+22.5** | +22.7 | **5/5** | LINC2b higher |
| Cross-chain PAE min (Å) | −2.6, −2.7, −2.4, −3.8, −4.0 | **−3.1** | −2.7 | **5/5** | LINC2b lower (better) |
| PAE median A→B (Å) | −1.6, −1.6, −1.3, −1.7, −1.8 | −1.6 | −1.6 | 5/5 | LINC2b lower (better) |
| Min heavy-atom distance (Å) | +0.26, −0.24, −0.02, +0.50, +0.04 | +0.11 | +0.04 | 2/5 | no separation |

*Sign test note: 5/5 gives two-sided p = 2·(1/2)⁵ = 0.0625 (one-sided 0.031) only if the five models were independent; they share one seed/job. The numbers are descriptive.*

**Table 4b. Paired separation LINC2b vs HYDRO — shuffle #2, hydropathy-matched (same model index 0–4; v1.1.0).**

| Metric | Per-model difference (LINC2b − HYDRO) | Mean | Median | Models separated | Direction |
| --- | --- | --- | --- | --- | --- |
| ipTM | −0.01, 0.00, 0.00, +0.11, +0.18 | **+0.056** | 0.00 | **2/5 higher, 2/5 tied, 1/5 lower** | no robust separation |
| Peptide pLDDT (chain A mean) | +0.50, +0.96, +1.62, +8.86, +10.73 | **+4.5** | +1.62 | **5/5** | LINC2b higher (modest) |
| Helix 11–33 pLDDT | +1.20, +2.48, +4.35, +11.50, +15.52 | **+7.0** | +4.35 | **5/5** | LINC2b higher (modest) |
| Cross-chain PAE min (Å) | +0.7, −0.9, +0.3, −0.1, −7.5 | **−1.5** | −0.1 | **3/5** | LINC2b lower (better) |
| PAE median A→B (Å) | +0.2, −0.2, −0.2, −1.9, −2.1 | −0.84 | −0.2 | 4/5 | LINC2b lower (better) |
| Min heavy-atom distance (Å) | +0.11, −0.09, −0.26, +0.49, +0.64 | +0.18 | +0.11 | 2/5 | no separation |

*The v1.0.0 gap (LINC2b − shuffle #1) vs the v1.1.0 gap (LINC2b − shuffle #2): ipTM +0.112 → +0.056 (5/5 → 2/5 higher, 2 tied, 1 lower); peptide pLDDT +17.6 → +4.5 (both 5/5); helix +22.5 → +7.0; PAE min −3.1 → −1.5 Å (5/5 → 3/5). Shuffle #2 also differs from shuffle #1 by +0.056 ipTM (4/5), +13.1 pLDDT (5/5), +15.5 helix (5/5) and −1.6 Å PAE min (4/5) — i.e. the hydropathy match alone recovers most of the confidence. All "n/5" are model indices of one seed and are descriptive only.*

### 3.2 Interface geometry: groove contacts, C-terminal acidic–Lys328, pose consistency

**Table 5. Contacts of the LINC2b, control and HYDRO models (≤4.5 Å; SERCA numbering `P16615-1`).**

| Run (model) | Contacts on SERCA (n) | Groove contacts TM2 / TM6 / TM9 | Site | Notes |
| --- | --- | --- | --- | --- |
| LINC2b m0 | 25 | 5 / 5 / 2 = **12** | groove | 84–107 (TM2), 316–328 (M4/S4–S5 helix), 793–808 (TM6), 931–956 (TM9/loop) |
| LINC2b m1 | 26 | 5 / 5 / 2 = **12** | groove | +320–325; same pocket |
| LINC2b m2 | 21 | 3 / 4 / 2 = **9** | groove | 313, 316–328 |
| LINC2b m3 | 21 | 2 / 4 / 3 = **9** | groove | 793–808, 931–942, 955–956 |
| LINC2b m4 | 25 | 5 / 4 / 3 = **12** | groove | same pocket |
| LINC2a m0–m2 | 24 / 22 / 26 | 14 / 12 / 16 | groove | same pocket; 104–111 contacts |
| LINC2a m3, m4 | 15 / 13 | 0 / 0 | TM3–TM5–TM7 | 259–267, 772–780, 830–866 (same surface as SLN m0–m3) |
| SLN m0–m3 | 22 / 19 / 19 / 16 | 0 / 0 / 0 / 0 | TM3–TM5–TM7 | 252–274, 768–780, 826–837, 867–871 |
| SLN m4 | 21 | 2 / 6 / 2 = **10** | groove | only SLN model in the canonical groove (ipTM 0.16) |
| DECOY m0 | 23 | 6 / 3 / 1 = **10** | groove | 85–113, 313–332, 793–797, 942–955 |
| DECOY m1 | 27 | 6 / 4 / 1 = **11** | groove | 89–121, 316–336, 793–801, 942–955 |
| DECOY m2 | 53 | 1 / 0 / 0 = **1** | TM3–TM5–TM7 | broad 53-residue surface contact (39–337, 722–728), not a pocket |
| DECOY m3 | 19 | 4 / 3 / 0 = **7** | groove | 85–107, 316–327, 796–800, 951–956; min distance 1.83 Å |
| DECOY m4 | 16 | 0 / 0 / 0 = **0** | TM3–TM5–TM7 | 60–68, 246–300 |
| HYDRO m0 | 25 | 3 / 3 / 4 = **10** | groove | 81–100 (TM2), 317–328 (M4/S4–S5), 793–808 (TM6), 931–956 (TM9/loop); Asp40–Lys328 2.77 Å |
| HYDRO m1 | 23 | 2 / 4 / 4 = **10** | groove | 84–96, 321–328, 793–808, 931–956; Asp40–Lys328 2.47 Å (OD2–NZ) |
| HYDRO m2 | 26 | 4 / 5 / 1 = **10** | groove | 85–107, 313–336, 793–804, 942–956; Asp40–Lys328 10.69 Å |
| HYDRO m3 | 31 | 9 / 4 / 3 = **16** | groove | 82–107, 313–324, 793–801, 938–956; pose 33.5 Å from m0 |
| HYDRO m4 | 32 | 0 / 0 / 0 = **0** | other | C-terminal surface 920–1041 (not the groove); min distance 1.79 Å; pose 44.2 Å from m0 |

The LINC2b footprint spans **TM2 (84–107), the M4/S4–S5 helix (313–328), TM6 (793–808) and TM9 (931–956)** — i.e. the same surface that binds PLN/SLN/DWORF [8–11] — plus the luminal loop 952–956. The HYDRO m0–m3 models contact the same surface: **74–92 %** of their SERCA contacts fall inside the 42-aa consensus footprint (23/25, 21/23, 20/26, 23/31; m4 0/32). Contact counts and residues are in `results/af3_25model_table.json` (and `af3_model_contacts.json` for the four v1.0.0 runs).

**Asp37–Lys328 and the hydropathy-matched equivalent.** In all five LINC2b models Asp37 is in contact with Lys328 (≤4.5 Å); the minimum heavy-atom distance is the backbone O–NZ pair: 2.55, 2.59, 2.24, 2.70 and 2.43 Å (5/5). A canonical carboxylate–guanidinium salt bridge (OD1/OD2–NZ ≤4.0 Å) occurs in **3/5** (m0 3.01, m2 3.36, m3 3.09 Å; m1 4.94, m4 4.82 Å are longer). In LINC2a the pair is 2.62 Å (salt bridge) in m0 and 3.23 Å (backbone only; OD–NZ 3.89 Å) in m2, i.e. 2/5; in shuffle #1 residue 37 is Leu (34–57 Å from Lys328) and its C-terminal Asp40 is 37.97–62.14 Å away (no contact). **In the hydropathy-matched shuffle #2, residue 37 is Gly; the alignment-equivalent C-terminal acidic residue is Asp40** (the middle of the D-x-D-x-D triad at 38/40/42): Asp40–Lys328 minimum distances are 2.77, 2.47, 10.69, 48.52, 39.07 Å with carboxylate–NZ 2.77, 2.47, 16.34, 48.52, 39.07 Å — contact ≤4.5 Å and salt bridge ≤4.0 Å in **2/5** (m0, m1), matching the original's salt-bridge geometry in those two models. Asp38 (5.09–6.47 Å in m0–m2, then 43–46 Å) and Asp42 (7.82–9.11 Å in m0–m2, then 47–53 Å) do not contact Lys328. Thus **Asp37–Lys328 is a reproducible contact in the original models (5/5), but a C-terminal acidic residue–Lys328 salt bridge is also formed by a hydropathy-matched shuffle (2/5)**; the original's 5/5 contact versus 2/5 is a difference of degree (consistent with the fact that shuffle #2 retains the acidic triad spacing), not an absolute sequence-specific signature. It remains a geometric feature of low-confidence models, not evidence of binding.

**Pose consistency (Kabsch on SERCA Cα).** LINC2b models 1–4 place the peptide Cα 1.2, 4.2, 1.2 and 3.7 Å RMSD from m0 — one pose. LINC2a m1–m2 are 2.8/2.2 Å from m0 (same groove), while m3–m4 are 50.9/44.8 Å away (the other site). DECOY m1 5.7, m2 31.7, m3 6.4, m4 40.4 Å. SLN m1–m2 6.1/5.2, m3 26.4, m4 43.7 Å (site switch). HYDRO m1 2.1, m2 10.3, m3 33.5, m4 44.2 Å.

### 3.3 Controls and self-falsification

**Table 6. Does the M2–M6–M9 groove placement discriminate LINC03112 from controls? (v1.1.0 adds the HYDRO column.)**

| Criterion | SLN (positive) | LINC03112×2b | LINC03112×2a | Shuffle #1 (composition-matched) | Shuffle #2 (hydropathy-matched) |
| --- | --- | --- | --- | --- | --- |
| Models entering M2–M6–M9 groove (≥5 groove residues) | **1/5** (m4) | **5/5** | 3/5 (m0–m2) | **3/5** (m0, m1, m3) | **4/5** (m0–m3) |
| Groove residues, per model | 0, 0, 0, 0, 10 | 12, 12, 9, 9, 12 | 14, 12, 16, 0, 0 | 10, 11, 1, 7, 0 | 10, 10, 10, 16, 0 |
| Overlap with 42-aa consensus footprint (n / contacts) | 0, 0, 0, 0, 18/21 | 25/25, 26/26, 21/21, 21/21, 25/25 (by construction) | 21/24, 19/22, 23/26, 0/15, 0/13 | 18/23, 18/27, 1/53, 15/19, 0/16 | 23/25, 21/23, 20/26, 23/31, 0/32 |
| Overlap fraction | 0, 0, 0, 0, 0.857 | 1.000 (by construction) | 0.875, 0.864, 0.885, 0, 0 | 0.783, 0.667, 0.019, 0.789, 0 | **0.920, 0.913, 0.769, 0.742, 0** |
| ipTM range | 0.16–0.56 | 0.33–0.34 | 0.16–0.34 | 0.20–0.24 | **0.15–0.35** |
| C-terminal acidic–Lys328 contact | n.a. (no D37) | 5/5 (D37) | 2/5 (D37) | 0/5 (D40; 38–62 Å) | **2/5** (D40; 2.47, 2.77 Å) |

**The self-falsifying results are as important as the positive ones:**

1. **The composition-matched shuffle (#1) enters the same groove in 3/5 models**, contacting 7–11 groove residues and placing 67–79 % of its contacts inside the 42-aa consensus footprint. Therefore "the peptide sits in the M2–M6–M9 groove" is **not** by itself sequence-specific evidence: AF3 will put a composition-matched hydrophobic 42-mer there in a majority of models.
2. **The hydropathy-matched shuffle (#2, v1.1.0) closes most of the remaining confidence gap.** It enters the groove in **4/5** models (10, 10, 10, 16, 0; 74–92 % of m0–m3 contacts inside the footprint) and reproduces the original's ipTM in m0–m2 (0.35/0.33/0.33 vs 0.34/0.33/0.33) and peptide pLDDT to within 0.5–1.6 points (51.0/49.5/48.5 vs 51.5/50.5/50.2). Across all five models the v1.0.0 separation shrinks from +0.112 to **+0.056 ipTM** (2/5 higher, 2 tied, 1 lower), +17.6 to **+4.5 pLDDT** (5/5), +22.5 to **+7.0 helix pLDDT** (5/5) and −3.1 to **−1.5 Å PAE minimum** (3/5). **The v1.0.0 "confidence separation from a composition-matched shuffle" is therefore largely explained by the 11–33 transmembrane hydrophobicity (KD 2.9652), not by sequence specificity.** What remains is a modest pLDDT/PAE-median residual (Table 4b) and a difference in consistency (5/5 vs 4/5 groove; D37–K328 5/5 vs D40–K328 2/5) — all from one seed per job and not independent replicates.
3. **The positive control is the weakest link.** SLN was placed in the canonical groove only in m4 (ipTM 0.16), and its highest-ipTM model (0.56) sits at a non-canonical TM3–TM5–TM7 surface. A static AF3 run without membrane therefore does not rank the true SLN site first; conversely, high ipTM at the groove for LINC03112 cannot be taken at face value either.
4. **The clash flag is uninformative here.** `has_clash = 0.0` in all 25 models even though DECOY m3 has a 1.83 Å heavy-atom contact (H-bond-like geometry to a Leu backbone O) and HYDRO m4 has a 1.79 Å contact (Leu15–Tyr1030 O). We report `has_clash` as given but do not treat 0.0 as proof of absence of local strain.
5. **Shuffle #2 is still an imperfect control.** It matches the block composition (1–10, 11–33, 34–42) and therefore the hydropathy profile and GRAVY, but it also retains a C-terminal D-x-D-x-D triad (D38/D40/D42; original D35/D37/D39) and Arg41 (original Arg34) — the acidic spacing that may underlie the 2/5 D40–Lys328 salt bridge. It differs from the original at 35/42 positions. A hydropathy-matched shuffle that also disrupts the C-terminal acidic spacing would be the next control; with 5 models per job (one seed), none of these single-job contrasts is a formal replicate test.

### 3.4 Fish *dhrsx*-loss selection test: independent reconstruction

**Table 7. ORF classes across 290 NCBI Gene fish *dhrsx* records (284 species, 63 taxonomic labels).**

| Class | Definition | n | % |
| --- | --- | ---: | ---: |
| **intact42** | 5-mer seed + SW hit; alignment starts at human M1 (ATG); same-frame stop; no internal stop; exactly 42 codons | **111** | 38.3 % |
| ortholog_like_disrupted | identity ≥50 %, length ≥20 aa but intact42 not met | 14 | 4.8 % |
| weak_sense | same-strand hit, identity <50 % | 50 | 17.2 % |
| weak_antisense | opposite-strand weak hit | 55 | 19.0 % |
| no_hit | no hit within 60 kb (expanded 200 kb) | 58 | 20.0 % |
| error | no coordinates (2 records) | 2 | 0.7 % |
| **Total** | | **290** | 100 % |

- **Expanded scan (200 kb).** Of 127 records with no hit at 60 kb, 69 gave weak hits and only **1** gave an intact42 ORF: *Xyrauchen texanus* (Cypriniformes), 70.8 kb upstream of *dhrsx*, peptide identical to human (42/42).
- **Distance of the ORF to *dhrsx*.** Among 111 intact42 records, the ORF stop-to-*dhrsx* 5′ distance has median −51 nt (negative = inside the first exon of *dhrsx*); 58/111 lie inside exon 1, 10 within 0–5 kb and 42 within 5–60 kb. In fish the ORF is therefore mostly an upstream ORF in the 5′ UTR/exon 1 of *dhrsx* rather than an independent exon.
- **Peptide identity.** 59/111 intact42 records (53.2 %) encode exactly the human 42-aa peptide; 15 differ by 1 aa, 14 by 2, 7 by 3, 12 by 4 and 4 by 5 (differences concentrated in the N-terminal first 11 residues).

**Table 8. Downstream DHRSX protein coverage (±400 kb) and the 2×2 table (records with coverage computed, n = 230).**

| | *dhrsx* downstream coverage ≥40 % | <40 % |
| --- | ---: | ---: |
| **intact42** | **111** | **0** |
| other (sense + antisense) | 97 | 22 |

- **intact42 coverage**: minimum 0.585, median 0.888 — all >40 %.
- **Sense-strand hits (173 records)**: all coverage ≥0.585; **0** below 40 %.
- **Antisense hits (57)**: 22 below 40 % (21 weak_antisense + 1 disrupted-like, *Taurulus bubalis*). **No intact 42-codon ORF exists on the antisense strand.**
- Fisher exact: one-sided p = 1.80 × 10⁻⁷, two-sided 2.13 × 10⁻⁷; 5,000 permutations global p = 0.0002, within-order p = 0.0024. **Interpretation caveat:** this strong association reflects *co-presence* (intact ORF and intact *dhrsx* go together; the low-coverage group is entirely weak antisense matches). It is not the conjecture's claim that the ORF persists after *dhrsx* loss: that claim has **0 supporting records** in our data.

**Table 9. Named loci in the conjecture (direct comparison).**

| Species | Conjecture wording | Our data |
| --- | --- | --- |
| *Gadus morhua* (Atlantic cod) | "loci that no longer have an adjacent dhrsx gene" | *dhrsx* coverage **0.894**; intact42 ORF; peptide 5 aa diffs (Q2H, S3A, V8L, T9C, A11T) |
| *Gadus chalcogrammus* (walleye pollock) | — | coverage **0.997**; intact42; same peptide as *G. morhua*; *G. morhua* vs *G. chalcogrammus* ORF: 0 nt, 0 AA |
| *Anguilla anguilla* (European eel) | "eels and their relatives" with 3 AA changes | coverage **0.897**; intact42; 1 AA diff (L4I) |
| *Anguilla rostrata* (American eel) | — | coverage **0.852**; intact42; 1 AA diff (L4I); *A. rostrata* vs *A. anguilla*: 1 nt (3rd pos), 0 AA |
| Cichlidae (19 records) | "cichlids (162 species)" among 706 intact-ORF species | **0/19** intact42 (weak sense 10, weak antisense 3, no hit 6) |

**Table 10. Congeneric dN/dS (Nei–Gojobori 1986 + Jukes–Cantor; 31 pairs, 18 genera).**

| Quantity | Value |
| --- | --- |
| Pairs with dN = 0 | 30/31 |
| Pairs with identical nucleotide sequence (dS = 0) | 12 |
| Total amino-acid changes across the 31 pairs | 1 (*Centroberyx gerrardi* vs *C. affinis*: 1 AA, dN 0.0106, dS 0.0333, dN/dS 0.318) |
| Nucleotide differences by codon position (31 pairs) | 1st 4 · 2nd 1 · 3rd 25 (83 % at 3rd) |
| Human 42-aa ORF vs intact42 fish ORFs (111) | median dN 0.0318, dS 0.737 → **dN/dS ≈ 0.043** |
| Cod pair *G. morhua*–*G. chalcogrammus* | 0 nt, 0 AA |
| Eel pair *A. rostrata*–*A. anguilla* | 1 nt (3rd pos), 0 AA, dS 0.0366, dN = 0 |

**Figures 2 and 3** (`figures/fig2_fish_orf_dhrsx_overview.png`, `figures/fig3_dnds_and_peptide_divergence.png`) show ORF identity versus downstream DHRSX coverage, order-level composition, the congeneric dN–dS plane and the peptide-divergence histogram.

**Self-falsifying and structural limitations of the fish result**

- **Sample bias (fatal for a refutation).** The query anchors on species that *have* a NCBI Gene *dhrsx* record; species in which *dhrsx* is entirely deleted are structurally absent from the sample. Therefore no "73/464 genera with a *dhrsx*-less copy" test is possible with this design; the result is a reproduction failure and a challenge to the published counts, not a proof the conjecture is wrong.
- **Scan window.** 60 kb upstream (expanded to 200 kb) around *dhrsx*; paralog copies, other chromosomes or deep intronic ORFs would be missed (58 no-hit, 50 weak-sense records).
- **Classification thresholds are ours** (5-mer seed, BLOSUM62 SW, identity ≥50 %); the conjecture searched five long coding exons of *dhrsx* rather than protein coverage.
- **Phylogenetic non-independence.** intact42 is concentrated in cypriniform (31/34), siluriform (11/11), salmoniform (9/9), characiform (5/5), scombriform (5/5) and clupeiform (7/8) records and nearly absent in percomorph orders (Perciformes 2/34, Syngnathiformes 0/31, Cichliformes 0/19, Labriformes 0/7). Species-level Fisher tests overstate independent evidence.
- **Assembly effects.** scaffold records (`NW_`) harbour intact42 in 9/43 = 20.9 % vs 102/245 = 41.6 % for chromosome (`NC_`) records (Fisher one-sided p = 0.0067). Among five species with multiple records, three disagree in class (intact42 + weak_antisense or no_hit).
- **GC3.** Human ORF GC3 = 0.929 (PAR1 CpG island) versus fish intact42 median 0.500 (range 0.357–0.952); third-position nucleotide differences are consistent with this bias, but amino-acid conservation (2nd-position differences = 1) is not explained by it.

### 3.5 Phase 1 molecular re-verification (context)

**Table 11. Phase 1 re-verification summary (values from `results/phase1/`; recomputed, not copied from prior audits).**

| Item | Result |
| --- | --- |
| ORF coordinates · length | chrX:2,584,026–2,584,154 (−, GRCh38), 129 nt, ATG…TGA; chrX vs chrY 129/129 nt identical (PAR1) |
| Peptide | 42 aa `MQSLISPVTKAILVALFIFAILLILYVILWYICRDVDCDHGI`; MW 4,793.9 Da; GRAVY +1.521; KD19 max 3.337 (11–29) |
| Ensembl annotation | LINC03112 `ENSG00000289007`; 31 transcripts, all lncRNA; 0/31 include the ORF exon; nearest `ENST00000841000` (45-nt gap) |
| uORF73 | chrX:2,584,039–2,584,260 (−), 73 aa, +2 frame, start at −106 nt, overlap 116 nt; weak Kozak (−3 = C) vs 42-aa strong Kozak (−3 = G, +4 = C) |
| Splice / NMD geometry | exon 3′ boundary chrX:2,583,844 (GT), last exon start 2,567,292 (AG); stop→junction 182 nt |
| phyloP100way (mean) | ORF 2.047; codon 1/2/3 = 2.364 / 2.685 / 1.083; 5′ leader 100 nt 0.351; 3′ 100 nt −0.025 |
| phastCons100way | ORF 0.986; codon 1/2/3 = 0.997 / 0.998 / 0.962 |
| multiz100way (40 complete 129-nt species) | 30 exact 42/42; 7 one-aa; 3 ≥2-aa; 40/40 TGA stop, 0 internal stops (frame 0); 40/40 frame+1 has stops; 29/40 frame+2 stop-free |
| Nucleotide differences (40 species) | 1st 47 · 2nd 10 · 3rd 467 (89.0 % at 3rd) |
| Residues 19–35 identical to human | 38/40 (exceptions canFam3, taeGut2); 36–42 38/40 (hetGla2 I42L, taeGut2) |
| gnomAD v4 ORF variants | 25 SNVs, 0 indels, 0 homozygotes: syn 10, missense 11, nonsense 2, start-lost 1, stop-lost 1 |
| Synonymous excess (10/23 syn) | uniform P = 0.032; ti:tv 2:1 P = 0.055; +CpG ×5–15 P = 0.062–0.076 → borderline, underpowered |
| GTEx v10 (54 tissues) | highest hypothalamus 11.73 TPM; cerebellum 10.21; cortex 9.45; lowest skeletal muscle 0.44, left ventricle 0.49 |
| UniProt | LINC03112: 0 curated entries; `A0AAV1H1H8` (*Xyrichtys novacula*, 111 aa) contains the 42-aa peptide at its C-terminus |
| GWAS Catalog · Open Targets · ClinVar | 0 associations · 0 disease associations · 113 ClinVar records (all large CNVs; 0 SNVs) |
| Zebrafish · Xenopus ORF | zebrafish `ENSDART00000187194`: 32 nt differences = 3/0/29, peptide 42/42 identical; Xenopus `ENSXETT00000098201`: 27 nt = 1/0/26, identical |

---

## 4. Discussion

### 4.1 What survives

1. **The 42-aa ORF is a genuine sequence-level evolutionary signal.** Our independent Phase 1 re-verification reproduces the core: frame preserved in 40/40 multiz100way vertebrates, no internal stop, 89 % of nucleotide differences at third codon positions, phyloP codon means 2.36/2.69/1.08, and 42/42 peptide identity in zebrafish despite 29 synonymous codon changes. Prior audits [2–7] established this more deeply (HyPhy ω ≈ 0.05; conservation to cartilaginous fish ~450 Myr).
2. **What survives in the AF3 benchmark is a modest confidence residual, not the v1.0.0 separation.** After the hydropathy-matched shuffle (v1.1.0), the 5/5 separation from a composition-matched shuffle (+0.112 ipTM, +17.6 pLDDT, −3.1 Å PAE) shrinks to +0.056 ipTM (2/5 higher, 2/5 tied, 1/5 lower), +4.5 peptide pLDDT (5/5), +7.0 helix pLDDT (5/5) and −1.5 Å PAE minimum (3/5; PAE median −0.84 Å, 4/5). The LINC03112×SERCA2b run remains the most homogeneous (all five models one pose, 1.2–5.0 Å Cα RMSD; hydropathy-matched shuffle m2–m4 drift 10.3–44.2 Å) and groove entry is 5/5 vs 4/5. With five models = one seed, none of this is a formal replicate test.
3. **A C-terminal acidic–Lys328 contact is recovered in the SERCA2b models**: Asp37 sits against Lys328 (5/5) with a carboxylate–NZ salt bridge in 3/5, and the LINC03112×SERCA2b models contact both the M2–M6–M9 groove and the M4/S4–S5 helix (313–328), spanning the canonical PLN/SLN/DWORF surface. However, the hydropathy-matched shuffle — which retains the C-terminal D-x-D-x-D triad — also forms a D40–Lys328 salt bridge in 2/5 (m0 2.77, m1 2.47 Å); the difference is 5/5 vs 2/5 contact, a matter of degree, not an absolute sequence-specific signature.
4. **The fish ORF is under strong purifying selection where an intact *dhrsx* gene exists**: congeneric dN/dS ≈ 0 in 30/31 pairs; human-vs-fish median dN/dS ≈ 0.04.

### 4.2 What does not survive

1. **A binding claim.** ipTM 0.33–0.34 is "low confidence"; peptide pLDDT 50–51 is "very low" (<60); the highest-confidence model of the *positive* control (SLN, ipTM 0.56) does not even occupy the crystallographic site; and the shuffles occupy the same groove in 3/5 (composition-matched) and 4/5 (hydropathy-matched) models. AF3 reports no affinity and omits membrane, lipid, Ca²⁺ and ATP. Saying "LINC03112 binds SERCA2b" on these outputs would be an overstatement; our pre-specified verdict (§1.4) is **not established**.
2. **"Sequence-specific groove occupancy."** Shuffle #1 enters the M2–M6–M9 groove with 7–11 groove residues in m0/m1/m3 (67–79 % of its contacts inside the LINC03112 footprint); shuffle #2 enters it in 4/5 models (10, 10, 10, 16, 0; 74–92 % of contacts inside the footprint). Groove occupancy per se is therefore not discriminative.
3. **The v1.0.0 "sequence-specific confidence separation."** This was the main AF3 result of v1.0.0. It is **largely a transmembrane-hydrophobicity (KD 2.9652) effect**, as the pre-specified hydropathy-matched test in §1.4(iv) anticipated: ipTM separation +0.112 → +0.056 (2/5 higher, 2 tied, 1 lower), pLDDT +17.6 → +4.5, helix +22.5 → +7.0, PAE minimum −3.1 → −1.5 Å. In m0–m2 the hydropathy-matched shuffle is numerically indistinguishable from the original peptide. The claim is therefore withdrawn as a sequence-specific signal; only the modest residual in Table 4b remains.
4. **The fish *dhrsx*-loss selection test.** No public fish record shows an intact 42-codon ORF without downstream *dhrsx*; the named cod and eel loci retain *dhrsx*; cichlid records lack intact ORFs. The conjecture's most distinctive original evidence could not be reproduced from public data — and our data raise specific questions about the 73/464 genus count, the cod/eel *dhrsx*-loss designation and the 162-cichlid claim.
5. **Any claim of a brain (SERCA2b) versus heart (SERCA2a) preference.** LINC2b − LINC2a is +0.066 ipTM on average and driven by two SERCA2a models that chose a different site; the same groove is achieved in 3/5 SERCA2a models with identical ipTM.

### 4.3 What would change the verdict (falsifiable predictions)

- **Wet-lab:** HiBiT/HA knock-in at the endogenous chrX locus, 5′-RACE of the alternative exon, immunoprecipitation of SERCA2b, PRM-MS for the peptide (all proposed by prior auditors [3,4,6]). Any one positive result would reopen the binding question.
- **Membrane-aware modelling:** MD of the peptide in a lipid bilayer with SERCA2b in E1/E2 states, with Ca²⁺/ATP; or co-folding with lipids present. Our AF3 result predicts only that a hydrophobic helix prefers the M2–M6–M9/M4 surface — a property shared by the composition-matched and hydropathy-matched shuffles. A further negative control — a hydropathy-matched shuffle with a **disrupted C-terminal acidic spacing** (no D-x-D-x-D triad) — would test whether the 5/5 vs 2/5 C-terminal acidic–Lys328 difference is sequence-specific.
- **Fish:** a synteny-anchored search (`gyg2–cd99–dhrsx–mxra5a` neighbourhood; zebrafish chr1) across *dhrsx*-deleted genomes and whole-genome ORF searches (paralogs) would test the conjecture's 73/464 and cichlid 162 claims directly.
- **Population genetics:** a mutation-rate-aware (CpG/Ti-Tv/SRV) constraint test in gnomAD v4 is still underpowered (25 SNVs, 0 homozygotes); a larger sample or a formal mutation model is required to settle the conflicting reports (P2 vs P5).

### 4.4 Relation to prior work

Our phase 1 reproduces, independently, the numbers reported by P1–P5 (phyloP codon means 2.364/2.685/1.083, phastCons 0.986, 40/40 stops, 89 % third-position differences). The novelty of this work is strictly limited to: (i) the first AF3 complex benchmark reported for #25 (none of the six prior audits performed one), with an SLN positive control, a SERCA2a comparison, and two negative controls — a composition-matched shuffle (v1.0.0) and a hydropathy-matched shuffle falsification test (v1.1.0); (ii) the first public-data reconstruction of the fish *dhrsx*-loss selection test; and (iii) a consolidated novelty ledger. None of the six prior audits is superseded, and the six remain the primary references for conservation, Ribo-seq, MS and population genetics of this locus. No "world-first" or priority claim beyond this scoped statement about #25 is made.

---

## 5. Limitations and self-falsification

1. **Five models per job are one seed, not five replicates.** All "5/5" statements are within-job descriptives; the sign test p = 0.0625 assumes independence that is not met. v1.1.0 adds one more job (HYDRO, seed 25007), not more seeds; the comparisons in Table 4b remain descriptive.
2. **AF3 is static and lipid-free.** No membrane, no Ca²⁺/ATP, no lipid leaflet; ipTM/pLDDT cannot be converted to affinity; `has_clash = 0.0` in all 25 models despite a 1.79 Å (HYDRO m4) and a 1.83 Å (DECOY m3) contact shows the flag is insensitive to local H-bond-like distances.
3. **The positive control failed to localise SLN to the crystallographic groove in 4/5 models**, so the control cannot validate groove placement as a criterion; we report this rather than hide it.
4. **The v1.0.0 shuffle was composition-matched only** (11–33 mean KD 1.66 vs 2.97). The v1.1.0 hydropathy-matched shuffle closed most of the confidence gap (Table 4b, §3.3); we report this as a self-falsification. However, shuffle #2 is not a pure hydropathy control: it matches block composition (1–10, 11–33, 34–42) and retains a C-terminal D-x-D-x-D triad (D38/D40/D42) plus Arg41, and differs from the original at 35/42 positions. A hydropathy-matched shuffle with a disrupted C-terminal acidic spacing remains untested.
5. **The groove definition is a range annotation** (UniProt TM2/TM6/TM9 helices), not a 3D cavity calculation; contact counting at 4.5 Å ignores side-chain orientation and hydrogens.
6. **Asp37–Lys328 (and its hydropathy-matched equivalent Asp40–Lys328)** is a distance criterion only; no hydrogen-bond geometry or energy is computed; the backbone O–NZ distance (2.2–2.7 Å) is unusually short for a backbone carbonyl–Lys contact, suggesting strain in the low-confidence model.
7. **Fish sample bias is structural** (anchored on *dhrsx*-present species); 60/200 kb scan window; paralogs not searched; classification thresholds are ours; Nei–Gojobori 1986 is approximate; 31 congeneric pairs are few; phylogenetic non-independence is not corrected.
8. **Ensembl REST instability** interrupted the fish symbol survey at 44/97 assemblies; NCBI became the primary source (documented in the Phase 2 report).
9. **The phase 1 gnomAD test is a simple binomial** (not a mutation-rate model) and is underpowered; we do not use it as evidence of constraint.
10. **v1.0.0 → v1.1.0 change of interpretation.** The v1.0.0 text described the composition-matched shuffle as composition-matched "not hydrophobicity-profile-matched" and left the confidence gap open; v1.1.0 tests that gap directly and shrinks it. All v1.0.0 numbers are preserved unchanged; only the interpretation is revised.
11. **This is a computational preprint, not peer reviewed; no wet-lab data.**

---

## 6. Data and code availability

Package: `publish/linc03112-25-serca2-dhrsx-audit/` — public GitHub repository <https://github.com/jacobach5025-blip/linc03112-25-serca2-dhrsx-audit> (Release `v1.1.0`; previous Release `v1.0.0`); Zenodo: v1.1.0 archive <https://zenodo.org/records/25675323>, **v1.1.0 Version DOI 10.5281/zenodo.25675323**, v1.0.0 archive <https://zenodo.org/records/25674651>, **v1.0.0 Version DOI 10.5281/zenodo.25674651** (retained), **Concept DOI 10.5281/zenodo.25674650** (all versions). Author ORCID: 0009-0007-7658-6561.

**Table 12. Package contents (v1.1.0).**

| Path | Contents |
| --- | --- |
| `MANUSCRIPT.md` · `MANUSCRIPT_KO.pdf` | English manuscript (this file) · Korean PDF (identical numbers) |
| `README.md` · `CITATION.cff` · `NOTICE.md` · `LICENSE` · `LICENSE-DATA` · `terms_of_use.md` · `.gitignore` | Package guide · citation metadata (v1.1.0 DOI 10.5281/zenodo.25675323; v1.0.0 DOI 10.5281/zenodo.25674651; Concept DOI 10.5281/zenodo.25674650) · notices · MIT (code) · CC BY 4.0 (text/data) · AlphaFold Server Output Terms of Use · exclusions |
| `figures/fig1_af3_4run_20model_benchmark.png` · `.pdf` | Figure 1 — four-run, 20-model AF3 benchmark (v1.0.0; 4 panels: ipTM, pLDDT, PAE min, groove contacts), 300 dpi |
| `figures/fig2_fish_orf_dhrsx_overview.png` · `.pdf` | Figure 2 — ORF identity vs downstream DHRSX coverage; ORF class by order, 300 dpi |
| `figures/fig3_dnds_and_peptide_divergence.png` · `.pdf` | Figure 3 — congeneric dN–dS; peptide differences from human, 300 dpi |
| `figures/fig4_hydro_matched_decoy_falsification.png` · `.pdf` | **Figure 4 (v1.1.0)** — hydropathy-matched shuffle falsification test: shuffle #1 vs shuffle #2 vs original, 3 runs × 5 models = 15 models (4 panels: ipTM, pLDDT, PAE min, groove contacts), 300 dpi |
| `inputs/` | 5 submitted AF3 job JSONs (4 v1.0.0 + `af3_linc03112_hydro_decoy_serca2b.json`) · `LINC03112_sequences_verified.fasta` · `LINC03112_sequence_metadata.json` · `README_inputs.md` |
| `scripts/01_analyze_af3_20models.py` · `scripts/02_make_fig1_af3_benchmark.py` | v1.0.0 recomputation of the 20 AF3 models → `results/af3_20model_table.{csv,json}`, `af3_summary.json`, `verified_numbers.json`; Figure 1 |
| `scripts/03_analyze_af3_hydro_decoy.py` · `scripts/04_make_fig4_hydro_matched_decoy.py` | **v1.1.0** — recomputation of the HYDRO run (seed 25007) + combined 25-model table, paired comparisons, C-terminal acidic–Lys328 geometry, block hydropathy check; Figure 4 |
| `scripts/phase1/01`–`05` | Phase 1 re-verification scripts (Ensembl, UCSC, gnomAD, external DBs, inputs) |
| `scripts/phase2_fish/01`–`09` + `ens_client.py` · `orf_scan.py` | Fish *dhrsx* audit pipeline (NCBI Gene survey → ORF scan → coverage → dN/dS → figures) |
| `results/af3_20model_table.csv` · `.json` · `af3_summary.json` · `af3_model_contacts.json` · `decoy_composition_check.json` · `verified_numbers.json` | v1.0.0 per-model AF3 metrics (20 rows), run summaries, contact lists, shuffle check, verified claims (unchanged) |
| `results/af3_25model_table.csv` · `.json` · `af3_hydro_decoy_summary.json` · `af3_hydro_decoy_check.json` | **v1.1.0** — 25-model table (20 v1.0.0 rows + 5 HYDRO rows), HYDRO run summary, paired LINC2b−HYDRO / HYDRO−DECOY comparisons, C-terminal acidic–Lys328 geometry, block hydropathy and composition check |
| `results/phase1/` (6 JSON) | locus, conservation, gnomAD, external DBs, novelty ledger, zebrafish/Xenopus ortholog checks |
| `results/phase2_fish/` (11 files) | fish ORF table (290 records), summaries, dN/dS pairs, claim extraction, NCBI survey and wide scan |

**Not redistributed:** raw AF3 outputs (mmCIF, full-data JSON, PAE matrices, MSAs) — AlphaFold Server Output Terms of Use; NCBI EFetch FASTA cache (41 MB) and Ensembl/NCBI API caches — regenerable by `scripts/phase2_fish/01`–`09`.

---

## 7. References

1. Anthropic. Claude Conjectures — Conjecture #25: "The human noncoding RNA LINC03112 may encode a peptide conserved across jawed vertebrates." Version 1, 17 December 2026. <https://conjectures.claude.com/genome-gazing/25>
2. Kosakovsky Pond SL. A Hidden 42-Amino-Acid Membrane Protein Inside Noncoding RNA LINC03112: Evaluating Claude Conjecture #25. Blog, 18 December 2026. <https://spond.github.io/CV.js/blog/2026-12-18-linc03112-microprotein-conjecture-25.html>; EvoMeter leaderboard, <https://spond.github.io/CV.js/blog/2026-12-18-claude-conjectures-scorecard.html>
3. Hubbs J. Independent Primary-Data Audit of 46 Claude Conjectures (Conjecture #25). Zenodo, 20 December 2026. doi:10.5281/zenodo.25456726 (concept doi:10.5281/zenodo.25456725); GitHub jedhubbsBCH/claude-conjectures-audit v1.0.0.
4. Pinho R. Claude Conjecture #25: Independent Evolutionary and Raw Ribo-Seq Audit of the Human LINC03112 42-aa Microprotein (verdict PARTIALLY_CONFIRMED). Zenodo, 21 December 2026. doi:10.5281/zenodo.25466704 (concept doi:10.5281/zenodo.25466703); leaderboard doi:10.5281/zenodo.25508590; GitHub rpinho/claude-conjectures.
5. shubh24. genome-gazing-LINC03112: LINC03112 · What do 129 DNA letters do? GitHub (127 analyses), 20–21 December 2026. <https://github.com/shubh24/genome-gazing-LINC03112>
6. González-Paz L. LINC03112-42 Primate Dual-Gate Translational Brake & PAR1 Dosage Reproducibility Package. Zenodo, 23 December 2026. doi:10.5281/zenodo.25549631 (concept doi:10.5281/zenodo.25549630); GitHub lgonzalezpaz/LINC03112_PAR1 v1.0.0.
7. Motilal S. LINC03112 putative microprotein: computational analyses and human brain DIA proteomics reanalysis (reproducibility dataset). Zenodo, 26 December 2026. doi:10.5281/zenodo.25664378 (prior version doi:10.5281/zenodo.25570118).
8. Nelson BR, Makarewich CA, Anderson DM, et al. A peptide encoded by a transcript annotated as long noncoding RNA enhances SERCA activity in muscle. Science 2016;351:271–275. doi:10.1126/science.aad4076 (DWORF).
9. Makarewich CA, Munir AZ, Schiattarella GG, et al. The DWORF micropeptide enhances contractility and prevents heart failure in a mouse model of dilated cardiomyopathy. eLife 2018;7:e38319. doi:10.7554/eLife.38319.
10. Toyoshima C, Iwasawa S, Ogawa H, Hirata A, Tsueda J. Crystal structures of the calcium pump and sarcolipin in the Mg²⁺-bound E1 state. Nature 2013;495:260–264. doi:10.1038/nature11899 (PDB 3W5A).
11. Winther AM, Bublitz M, Karlsen JL, Møller JV, Hansen JB, Nissen P, Buch-Pedersen MJ. The sarcolipin-bound calcium pump stabilizes calcium sites exposed to the cytoplasm. Nature 2013;495:265–269. doi:10.1038/nature11900 (PDB 4H1W).
12. Senís E, et al. TUNAR lncRNA encodes a microprotein (pTUNAR) that regulates calcium dynamics (as cited in [1]).
13. Abramson J, Adler J, Dunger J, et al. Accurate structure prediction of biomolecular interactions with AlphaFold 3. Nature 2024;630:493–500. doi:10.1038/s41586-024-07487-w (AlphaFold Server, <https://alphafoldserver.com>).
14. Varadi M, Anyango S, Deshpande M, et al. AlphaFold Protein Structure Database. Nucleic Acids Res 2022;50:D439–D444. doi:10.1093/nar/gkab1061.
15. Chen S, Francioli LC, Goodrich JK, et al. A genomic mutational constraint map using variation in 76,156 human genomes. Nature 2024;625:92–100. doi:10.1038/s41586-023-06792-8 (gnomAD v4).
16. Nei M, Gojobori T. Simple methods for estimating the numbers of synonymous and nonsynonymous nucleotide substitutions. Mol Biol Evol 1986;3:418–426. doi:10.1093/oxfordjournals.molbev.a040410.
17. Jukes TH, Cantor CR. Evolution of protein molecules. In: Munro HN, ed. Mammalian Protein Metabolism. New York: Academic Press, 1969:21–132.
18. Smith TF, Waterman MS. Identification of common molecular subsequences. J Mol Biol 1981;147:195–197. doi:10.1016/0022-2836(81)90087-5.
19. Henikoff S, Henikoff JG. Amino acid substitution matrices from protein blocks. Proc Natl Acad Sci USA 1992;89:10915–10919. doi:10.1073/pnas.89.22.10915.
20. Kyte J, Doolittle RF. A simple method for displaying the hydropathic character of a protein. J Mol Biol 1982;157:105–132. doi:10.1016/0022-2836(82)90515-0.
21. UniProt Consortium. UniProt: the Universal Protein Knowledgebase in 2023. Nucleic Acids Res 2023;51:D523–D531. doi:10.1093/nar/gkac1052 (P16615, O00631).
22. GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects across human tissues. Science 2020;369:1318–1330. doi:10.1126/science.aaz1776.
23. Cunningham F, et al. Ensembl 2022. Nucleic Acids Res 2022;50:D988–D995. doi:10.1093/nar/gkab1049.
24. Nassar LR, et al. The UCSC Genome Browser database: 2023 update. Nucleic Acids Res 2023;51:D1188–D1195. doi:10.1093/nar/gkac1072.
25. Sayers EW, et al. Database resources of the National Center for Biotechnology Information in 2023. Nucleic Acids Res 2023;51:D29–D38. doi:10.1093/nar/gkac1032.
26. Kabsch W. A solution for the best rotation to relate two sets of vectors. Acta Crystallogr A 1976;32:922–923. doi:10.1107/S0567739476001873.
27. Takahashi et al. (2020) — conserved uORF HG0215, as identified by Hubbs [3]; not independently re-verified here.

---

## Appendix A. Per-model AF3 table (25 models)

**Table A1.** One row per AF3 model (20 v1.0.0 rows + 5 v1.1.0 HYDRO rows). PAE min = cross-chain minimum over A→B and B→A blocks; PAE med = median over the A→B block; pLDDT columns are Cα means; helix = peptide residues 11–33; SERCA TM = all ten UniProt P16615-1 TM helices; "Groove" = M2–M6–M9 contacts at ≤4.5 Å; "D37–K328" = minimum heavy-atom distance (Asp37 of the peptide vs Lys328 of SERCA; — for SLN which has no Asp37); for HYDRO the residue is the alignment-equivalent C-terminal acidic **Asp40** (residue 37 is Gly); for DECOY the legacy column is the position-37 (Leu) distance. "SB" = carboxylate(OD1/OD2)–NZ ≤4.0 Å; "RMSD" = peptide Cα RMSD to model 0 after Kabsch superposition of SERCA Cα.

| Run | m | ipTM | pTM | Rank | PAE min | PAE med | pLDDT A | helix | SERCA pLDDT | SERCA TM | min dist (Å) | contacts B | groove n | site | D37–K328 (Å) | SB | RMSD (Å) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: | --- | ---: |
| SLN | 0 | 0.56 | 0.60 | 0.59 | 9.8 | 24.4 | 60.4 | 61.6 | 81.5 | 80.2 | 2.60 | 22 | 0 | TM3-TM5-TM7 site | — | N | — |
| SLN | 1 | 0.44 | 0.71 | 0.52 | 13.4 | 25.3 | 60.1 | 61.5 | 85.5 | 85.2 | 2.77 | 19 | 0 | TM3-TM5-TM7 site | — | N | 6.1 |
| SLN | 2 | 0.44 | 0.71 | 0.52 | 13.4 | 25.5 | 60.0 | 61.5 | 85.5 | 85.2 | 2.65 | 19 | 0 | TM3-TM5-TM7 site | — | N | 5.2 |
| SLN | 3 | 0.28 | 0.71 | 0.39 | 14.9 | 30.4 | 49.1 | 49.4 | 85.1 | 84.3 | 2.66 | 16 | 0 | TM3-TM5-TM7 site | — | N | 26.4 |
| SLN | 4 | 0.16 | 0.71 | 0.29 | 20.2 | 30.1 | 44.3 | 43.5 | 85.0 | 84.0 | 2.00 | 21 | 10 | M2-M6-M9 groove | — | N | 43.7 |
| LINC2b | 0 | 0.34 | 0.72 | 0.44 | 15.8 | 28.7 | 51.5 | 58.4 | 84.9 | 85.2 | 2.55 | 25 | 12 | M2-M6-M9 groove | 2.55 | Y | — |
| LINC2b | 1 | 0.33 | 0.71 | 0.43 | 15.4 | 28.8 | 50.5 | 57.6 | 84.7 | 85.2 | 2.38 | 26 | 12 | M2-M6-M9 groove | 2.59 | N | 5.0 |
| LINC2b | 2 | 0.33 | 0.72 | 0.43 | 16.8 | 28.9 | 50.2 | 57.8 | 84.8 | 85.3 | 2.24 | 21 | 9 | M2-M6-M9 groove | 2.24 | Y | 4.2 |
| LINC2b | 3 | 0.33 | 0.71 | 0.43 | 16.3 | 28.8 | 50.7 | 57.7 | 84.6 | 85.2 | 2.33 | 21 | 9 | M2-M6-M9 groove | 2.70 | Y | 1.2 |
| LINC2b | 4 | 0.33 | 0.71 | 0.43 | 16.1 | 28.8 | 50.6 | 58.0 | 84.8 | 85.3 | 2.43 | 25 | 12 | M2-M6-M9 groove | 2.43 | N | 3.7 |
| LINC2a | 0 | 0.34 | 0.61 | 0.41 | 14.5 | 28.8 | 47.4 | 53.5 | 81.7 | 79.3 | 2.34 | 24 | 14 | M2-M6-M9 groove | 2.62 | Y | — |
| LINC2a | 1 | 0.33 | 0.61 | 0.40 | 14.6 | 29.5 | 46.2 | 52.3 | 81.6 | 79.3 | 3.00 | 22 | 12 | M2-M6-M9 groove | 4.96 | N | 2.8 |
| LINC2a | 2 | 0.33 | 0.61 | 0.40 | 14.6 | 29.1 | 46.9 | 52.6 | 81.8 | 79.6 | 2.19 | 26 | 16 | M2-M6-M9 groove | 3.23 | Y | 2.2 |
| LINC2a | 3 | 0.16 | 0.72 | 0.28 | 22.2 | 31.0 | 43.1 | 48.1 | 85.6 | 84.2 | 2.29 | 15 | 0 | TM3-TM5-TM7 site | 55.69 | N | 50.9 |
| LINC2a | 4 | 0.17 | 0.61 | 0.27 | 20.5 | 30.4 | 38.5 | 42.7 | 81.3 | 78.9 | 2.62 | 13 | 0 | TM3-TM5-TM7 site | 33.20 | N | 44.8 |
| DECOY | 0 | 0.22 | 0.69 | 0.34 | 18.4 | 30.3 | 33.5 | 35.7 | 83.1 | 82.2 | 2.29 | 23 | 10 | M2-M6-M9 groove | 36.34 | N | — |
| DECOY | 1 | 0.22 | 0.70 | 0.34 | 18.1 | 30.4 | 32.8 | 35.0 | 83.2 | 82.2 | 2.62 | 27 | 11 | M2-M6-M9 groove | 35.07 | N | 5.7 |
| DECOY | 2 | 0.24 | 0.60 | 0.34 | 19.2 | 30.2 | 34.6 | 37.5 | 79.7 | 78.4 | 2.26 | 53 | 1 | TM3-TM5-TM7 site | 54.63 | N | 31.7 |
| DECOY | 3 | 0.20 | 0.68 | 0.33 | 20.1 | 30.5 | 32.7 | 34.9 | 82.4 | 81.9 | 1.83 | 19 | 7 | M2-M6-M9 groove | 34.45 | N | 6.4 |
| DECOY | 4 | 0.22 | 0.60 | 0.32 | 20.1 | 30.6 | 31.7 | 34.1 | 79.6 | 78.2 | 2.39 | 16 | 0 | TM3-TM5-TM7 site | 57.20 | N | 40.4 |
| HYDRO | 0 | 0.35 | 0.73 | 0.46 | 15.1 | 28.5 | 51.0 | 57.2 | 84.3 | 84.2 | 2.45 | 25 | 10 | M2-M6-M9 groove | 2.77 (D40) | Y | — |
| HYDRO | 1 | 0.33 | 0.70 | 0.43 | 16.3 | 29.0 | 49.5 | 55.2 | 83.5 | 83.3 | 2.47 | 23 | 10 | M2-M6-M9 groove | 2.47 (D40) | Y | 2.1 |
| HYDRO | 2 | 0.33 | 0.71 | 0.43 | 16.5 | 29.1 | 48.5 | 53.5 | 83.2 | 83.2 | 2.51 | 26 | 10 | M2-M6-M9 groove | 10.69 (D40) | N | 10.3 |
| HYDRO | 3 | 0.22 | 0.72 | 0.34 | 16.4 | 30.7 | 41.9 | 46.2 | 83.9 | 83.7 | 1.85 | 31 | 16 | M2-M6-M9 groove | 48.52 (D40) | N | 33.5 |
| HYDRO | 4 | 0.15 | 0.71 | 0.29 | 23.6 | 30.9 | 39.9 | 42.4 | 83.4 | 82.6 | 1.79 | 32 | 0 | other (920-1041) | 39.07 (D40) | N | 44.2 |

*`has_clash` = 0.0 for all 25 rows; `fraction_disordered`: SLN 0.05; LINC2b 0.05–0.06; LINC2a 0.03; DECOY 0.05–0.06; HYDRO 0.04–0.06. Full columns (including C-terminal acidic residue details and overlap with the 42-aa footprint): `results/af3_25model_table.csv` (25 rows; the first 20 match `results/af3_20model_table.csv` exactly).*

## Appendix B. Conjecture claim-by-claim verdict (this paper's tests)

| ID | Conjecture claim | Our test | Result | Verdict |
| --- | --- | --- | --- | --- |
| C1 | 42-codon ORF in alternative first exon, chrX:2,584,026–2,584,154, also on Y | Ensembl/GRCh38 sequence | 129 nt ATG…TGA; chrX = chrY 129/129 | **Supported** |
| C2 | Not in any annotated transcript (intron 1) | 31 Ensembl transcripts | 0/31 include the exon | **Supported** |
| C3 | uORF73 at −106, weak Kozak | sequence/Kozak | 73 aa, +2 frame, −3 = C vs −3 = G | **Supported** |
| C4 | Splice to last exon; 182-nt stop→junction (NMD geometry) | sequence boundaries | GT/AG; 182 nt | **Supported (geometry only)** |
| C5 | 42-aa peptide conserved across jawed vertebrates | multiz100way 40 species | 30 exact, 7 one-aa, 3 ≥2-aa; 40/40 stop; 89 % 3rd-pos | **Supported** |
| C6 | Zebrafish one copy differs by 29 codons, all synonymous | Ensembl `ENSDART00000187194` | 32 nt = 3/0/29, 42/42 identical | **Supported** |
| C7 | Fish *dhrsx*-loss copies retain peptide (73/464 genera; cod 0 vs 43; eel 3 vs 46) | 290 NCBI Gene records; 400-kb DHRSX coverage; dN/dS | 0 records intact ORF + coverage <40 %; cod/eel *dhrsx* intact (0.852–0.997); cichlids 0/19 intact42; congeneric dN = 0 in 30/31 | **Not reproduced; sample bias acknowledged** |
| C8 | 706 species 595 exact; cichlids 162 | intact42 111 records | 59/111 (53.2 %) exact; cichlid 0/19 | **Not reproduced** |
| C9 | Possible SERCA2 regulator (DWORF/pTUNAR-like) | AF3 5 jobs / 25 models with SLN + shuffle #1 (composition-matched) + shuffle #2 (hydropathy-matched) controls | LINC2b ipTM 0.33–0.34; groove 5/5 but shuffle #1 3/5 and shuffle #2 4/5; SLN peak 0.56 elsewhere; D37–K328 5/5 (salt bridge 3/5) vs D40–K328 2/5 (salt bridge 2/5) in shuffle #2; ipTM gap vs shuffle #1 +0.112 collapses to +0.056 vs shuffle #2 | **Not established (low-confidence; groove not specific; v1.0.0 confidence gap largely a hydrophobicity effect)** |
| C10 | Human population constraint | gnomAD v4 25 SNVs | syn excess P = 0.032 (uniform) … 0.076 (weighted); underpowered | **Borderline — unresolved** |

---

*All numbers in this document were recomputed from raw files by the scripts in `scripts/`; the only `업데이트` timestamp for this version is 2026-12-27 13:05 KST. This is a computational preprint, not peer reviewed, and not medical advice.*
