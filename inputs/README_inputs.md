# #25 LINC03112 입력 파일 — 검증 서열 · 실행한 AF3 JSON 4종

> **업데이트: 2026-12-27 12:15 KST** · Version 1.0.0
> 이 폴더의 서열과 AF3 JSON은 공개 데이터(GRCh38 · Ensembl · UniProt)에서 직접 검증해 만든 것입니다. **AF3 4건은 2026-12-27 실행 완료(각 5모델 = 20모델)**이며, 결과 수치는 이 패키지 `results/af3_*.{csv,json}`과 `MANUSCRIPT.md`에 있습니다. 원시 AF3 출력(CIF·full_data·MSA)은 AlphaFold Server Output Terms of Use에 따라 재배포하지 않습니다.

## 1. 파일 목록

| 파일 | 내용 | 실행 |
| --- | --- | --- |
| `LINC03112_sequences_verified.fasta` | 검증 서열 8종 (42-aa peptide · uORF73 · SERCA2b · SERCA2a · DWORF · PLN · SLN · pTUNAR) | — |
| `LINC03112_sequence_metadata.json` | 길이 · SHA-256 · 설명 · 친수성 요약 · AF3 작업 요약 · 검증 체크 (`af3_jobs_submitted`, `decoy_shuffle` 포함) | — |
| `af3_sln_posctrl_serca2b.json` | AF3 양성 대조: **SLN** 31 aa (`O00631`) × **SERCA2b** (`P16615-1`, 1,042 aa), 1,073 잔기, **seed 25005** | ✅ 5모델 |
| `af3_linc03112_42aa_serca2b_complex.json` | AF3: **LINC03112 42 aa** (A) × **SERCA2b** (B), 1,084 잔기, **seed 25003** — 뇌/유비퀴터스형 | ✅ 5모델 |
| `af3_linc03112_42aa_serca2a_complex.json` | AF3: **LINC03112 42 aa** (A) × **SERCA2a** (`P16615-2`, 997 aa), 1,039 잔기, **seed 25004** — 심장형 비교 | ✅ 5모델 |
| `af3_linc03112_decoy_serca2b.json` | AF3 음성 대조: **M1 고정·조성 100 % 동일 셔플 42 aa** `MYLGIFHLQPIAWVSLRDIACKIDVIYVALCLVIIFLILDST` × **SERCA2b**, 1,084 잔기, **seed 25006** | ✅ 5모델 |

- 각 JSON은 AlphaFold Server 업로드 형식(`dialect: "alphafoldserver"`, `version: 3`, `proteinChain`)이며 작업 1건짜리 리스트입니다. 제출된 `job_request.json`과 이름·seed·체인 서열·길이가 전부 일치함을 `scripts/01_analyze_af3_20models.py`가 확인합니다.
- Phase 1에서 준비했던 **단량체 입력 2종**(`af3_linc03112_42aa_monomer.json`, seed 25001; `af3_linc03112_uorf73_monomer.json`, seed 25002)은 **제출하지 않았고 이 패키지에 넣지 않았습니다**.
- 셔플 대조는 **조성 일치**(42잔기 조성 동일, Met1 고정, 5/42 위치 일치, GRAVY 1.521 동일)이지만 **소수성 프로파일 일치는 아님** — 잔기 11–33 평균 KD 1.661 vs 원 서열 2.965, 최대 19-aa KD 2.695 vs 3.337 (`results/decoy_composition_check.json`).

## 2. 핵심 좌표와 서열

- ORF: **GRCh38 chrX:2,584,026–2,584,154 (1-based inclusive, minus strand)**, 129 nt (42 codon + TGA stop), PAR1 (같은 좌표의 chrY copy와 129/129 nt 동일).
- DNA: `ATGCAGTCTCTCATCTCGCCGGTGACCAAGGCGATCCTGGTGGCCCTCTTCATCTTCGCCATCCTCCTCATCCTCTACGTGATCCTCTGGTACATCTGCCGCGATGTGGACTGTGACCACGGCATCTGA`
- Peptide (42 aa): `MQSLISPVTKAILVALFIFAILLILYVILWYICRDVDCDHGI` (MW 4,793.9 Da; GRAVY +1.521; 최대 19-aa Kyte–Doolittle = 3.337, aa 11–29 `AILVALFIFAILLILYVIL`)
- Start codon: **ATG** (Kozak −6..+4 = `GGGGCCATGC`, −3 = G, +4 = C, 강한 문맥). Stop codon: **TGA**.
- uORF73 (primate overlapping ORF, +2 frame): chrX:2,584,039–2,584,260 (minus), 222 nt (73 aa + TGA), start가 42-aa ATG의 **−106 nt**, 42-aa ORF와 **116 nt 겹침**; Kozak −6..+4 = `TTGCGGATGC` (−3 = C, 약한 문맥).
  Peptide: `MRRGAGAGLRARSGVVSAAPRAPARPPPSRAPRWGHAVSHLAGDQGDPGGPLHLRHPPHPLRDPLVHLPRCGL`
- 엑손–인트론 경계: exon 3′ 끝 **chrX:2,583,844** (donor GT), 마지막 exon 시작 **chrX:2,567,292** (acceptor AG). stop codon 끝 → junction **182 nt** (NMD 규칙 50–55 nt 초과 → 번역되면 NMD 표적 기하).
- Ensembl LINC03112: ENSG00000289007 (chrX:2,566,022–2,609,292, −, lncRNA; 전사체 31종, 전부 lncRNA·번역 없음). **31개 중 ORF exon(2,584,026–2,584,154)을 포함한 전사체 0개**; 가장 가까운 ENST00000841000은 exon 2,583,844–2,583,981 (ORF와 45 nt 간격).
- SERCA TM helices (UniProt `P16615-1`): TM1 49–69, **TM2 90–110**, TM3 254–273, TM4 296–313, TM5 757–776, **TM6 787–807**, TM7 828–850, TM8 897–916, **TM9 930–948**, TM10 964–984. SERCA2a (`P16615-2`)는 1–993 잔기가 SERCA2b와 동일.

## 3. 재현

```bash
cd publish/linc03112-25-serca2-dhrsx-audit
python3 scripts/01_analyze_af3_20models.py --af3-root ../../research/linc03112-25   # 20모델 재계산 → results/
python3 scripts/02_make_fig1_af3_benchmark.py                                        # 그림 1
python3 scripts/phase2_fish/09_figures.py                                            # 그림 2·3
```

Phase 1 서열·입력 재생성은 `scripts/phase1/05_make_inputs.py`(research 디렉터리 레이아웃 필요) 참고.
