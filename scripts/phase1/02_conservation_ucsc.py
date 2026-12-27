#!/usr/bin/env python3
"""
02_conservation_ucsc.py — UCSC hg38 진화 보존도(phyloP/phastCons) + multiz100way 정렬 프레임/아미노산 보존 검증.

입력:
  ucsc_phyloP100way_chrX_2583600_2584700.json
  ucsc_phastCons100way_chrX_2583600_2584700.json
  ucsc_phyloP447way_chrX_2583600_2584700.json
  ucsc_phyloP447wayPrimates_chrX_2583600_2584700.json
  ucsc_phastCons470way_chrX_2583600_2584700.json
  ucsc_chrX_maf_2584025_2584155.maf  (chrX.maf bytes 232166064-232207000, 5 complete blocks)
  ensembl_region_2583700_2584400_minus.txt (ORF DNA 검증용)
출력: results/conservation_verification.json
"""
import json, os, math
from collections import defaultdict

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(BASE, 'data'); RES = os.path.join(BASE, 'results')

ORF_S, ORF_E = 2584026, 2584154         # 1-based inclusive
ORF_S0, ORF_E0 = ORF_S - 1, ORF_E        # 0-based half-open [2584025, 2584154)
HUMAN_OFFSET = 2584153                   # 0-based coordinate of the A of ATG (1-based 2584154)

CODON = {
    'TTT':'F','TTC':'F','TTA':'L','TTG':'L','TCT':'S','TCC':'S','TCA':'S','TCG':'S',
    'TAT':'Y','TAC':'Y','TAA':'*','TAG':'*','TGT':'C','TGC':'C','TGA':'*','TGG':'W',
    'CTT':'L','CTC':'L','CTA':'L','CTG':'L','CCT':'P','CCC':'P','CCA':'P','CCG':'P',
    'CAT':'H','CAC':'H','CAA':'Q','CAG':'Q','CGT':'R','CGC':'R','CGA':'R','CGG':'R',
    'ATT':'I','ATC':'I','ATA':'I','ATG':'M','ACT':'T','ACC':'T','ACA':'T','ACG':'T',
    'AAT':'N','AAC':'N','AAA':'K','AAG':'K','AGT':'S','AGC':'S','AGA':'R','AGG':'R',
    'GTT':'V','GTC':'V','GTA':'V','GTG':'V','GCT':'A','GCC':'A','GCA':'A','GCG':'A',
    'GAT':'D','GAC':'D','GAA':'E','GAG':'E','GGT':'G','GGC':'G','GGA':'G','GGG':'G'}
COMP = str.maketrans('ACGTacgtNn', 'TGCAtgcaNn')
def rc(s): return s.translate(COMP)[::-1]
def translate(s): return ''.join(CODON.get(s[i:i+3], 'X') for i in range(0, len(s)-len(s) % 3, 3))

# ---- truth from Ensembl sequence ----
reg = open(os.path.join(DATA, 'ensembl_region_2583700_2584400_minus.txt')).read().strip().upper()
i0 = 2584400 - ORF_E
orf_dna = reg[i0:i0+129]
pep = translate(orf_dna)
assert pep.endswith('*') and len(pep) == 43

# ---- conservation track summaries ----
tracks = {
    'phyloP100way': 'ucsc_phyloP100way_chrX_2583600_2584700.json',
    'phastCons100way': 'ucsc_phastCons100way_chrX_2583600_2584700.json',
    'phyloP447way': 'ucsc_phyloP447way_chrX_2583600_2584700.json',
    'phyloP447wayPrimates': 'ucsc_phyloP447wayPrimates_chrX_2583600_2584700.json',
    'phastCons470way': 'ucsc_phastCons470way_chrX_2583600_2584700.json',
}
vals = {}
for name, fn in tracks.items():
    d = json.load(open(os.path.join(DATA, fn)))
    arr = d[name]
    v = {}
    for item in arr:
        s = item['start']; e = item['end']
        for p in range(s, e):
            v[p] = item['value']
    vals[name] = v

def window_mean(name, a0, b0):
    v = vals[name]
    xs = [v[p] for p in range(a0, b0) if p in v]
    return round(sum(xs)/len(xs), 3) if xs else None

def codon_pos(g0):   # 0-based genomic -> 1/2/3
    return ((HUMAN_OFFSET - g0) % 3) + 1

windows = {
    'orf_129nt': (ORF_S0, ORF_E0),
    'leader_5prime_100nt': (ORF_E0, ORF_E0 + 100),        # 2584154..2584253 (0-based)
    'leader_5prime_200nt': (ORF_E0 + 100, ORF_E0 + 300),
    'utr3_after_stop_100nt': (ORF_S0 - 100, ORF_S0),      # 2583925..2584024
    'utr3_to_junction_remaining': (2583844, ORF_S0 - 100),# 2583844..2583924
    'exon2_last_exon_100nt_start': (2567192, 2567292),
    'intron_upstream_100nt': (2583843, 2583743),          # inside intron just downstream of exon 1
}
summary = {}
for name in tracks:
    s = {}
    for wname, (a, b) in windows.items():
        s[wname] = window_mean(name, a, b)
    # codon-position means (sense codons 1..42, exclude stop codon)
    cp = {1: [], 2: [], 3: []}
    cps = {1: [], 2: [], 3: []}
    for g0 in range(ORF_S0, ORF_E0):
        idx = HUMAN_OFFSET - g0
        if idx // 3 == 42:   # stop codon
            continue
        p = (idx % 3) + 1
        cp[p].append(vals[name][g0])
        # stop codon positions too
    stop_vals = {1: [], 2: [], 3: []}
    for g0 in range(ORF_S0, ORF_S0 + 3):
        p = codon_pos(g0)
        stop_vals[p].append(vals[name][g0])
    s['codon_pos_means_sense'] = {k: round(sum(v)/len(v), 3) for k, v in cp.items()}
    s['codon_pos_means_stop_codon'] = {k: round(sum(v)/len(v), 3) for k, v in stop_vals.items()}
    s['fraction_gt_0_in_orf'] = round(sum(1 for g0 in range(ORF_S0, ORF_E0) if vals[name][g0] > 0)/129, 3)
    s['fraction_gt_2_in_orf'] = round(sum(1 for g0 in range(ORF_S0, ORF_E0) if vals[name][g0] > 2)/129, 3)
    summary[name] = s

# ---- multiz100way MAF parse ----
maf_txt = open(os.path.join(DATA, 'ucsc_chrX_maf_2584025_2584155.maf')).read()
blocks = [b for b in maf_txt.split('\n\n') if b.strip()]
parsed_blocks = []
for b in blocks:
    lines = [l for l in b.split('\n') if l.strip()]
    if not lines or not lines[0].startswith('a'):
        continue
    rows = []
    bad = False
    for l in lines[1:]:
        if l.startswith('s '):
            parts = l.split()
            if len(parts) < 7:
                bad = True; break
            try:
                src, start, size, strand, srcsize = parts[1], int(parts[2]), int(parts[3]), parts[4], int(parts[5])
            except ValueError:
                bad = True; break
            seq = ''.join(parts[6:])
            rows.append({'src': src, 'start': start, 'size': size, 'strand': strand, 'srcsize': srcsize, 'seq': seq})
    if bad or not rows:
        continue   # partial block from byte-range cut
    parsed_blocks.append(rows)

# use only blocks whose human row lies inside the 129-nt ORF window
col_ref = []     # list of ref 0-based coordinates for every alignment column (None if human gap)
species_cols = defaultdict(list)  # species -> list of (ref_coord, base) aligned (base as given in MAF, on MAF strand)
species_info = {}
human_rows = 0
for rows in parsed_blocks:
    hr = next((r for r in rows if r['src'].startswith('hg38.')), None)
    if hr is None: continue
    hstart = hr['start']; hseq = hr['seq']
    # assign ref coordinates
    refs = []
    p = hstart
    for c in hseq:
        if c == '-':
            refs.append(None)
        else:
            refs.append(p); p += 1
    # only keep if any ref coordinate inside [ORF_S0, ORF_E0)
    if not any(r is not None and ORF_S0 <= r < ORF_E0 for r in refs):
        continue
    human_rows += 1
    for r in rows:
        if r is hr: continue
        if r['src'].startswith('hg38.'): continue
        sp = r['src'].split('.')[0]
        species_info.setdefault(sp, {'src': r['src'], 'strand': r['strand']})
        sseq = r['seq']
        # MAF rows must have equal column length
        if len(sseq) != len(refs):
            # some MAF blocks may split sequence across lines -> we already joined; mismatch -> skip block for this species
            continue
        for ref, base in zip(refs, sseq):
            if ref is None: continue
            if ORF_S0 <= ref < ORF_E0:
                species_cols[sp].append((ref, base))

species_summary = []
for sp, info in sorted(species_info.items()):
    cols = species_cols[sp]
    byref = {r: b for r, b in cols}
    if len(byref) < 129:
        species_summary.append({'species': sp, 'coverage_nt': len(byref), 'status': 'incomplete_coverage'})
        continue
    s_plus = ''.join(byref.get(r, 'N') for r in range(ORF_S0, ORF_E0))
    if '-' in s_plus or 'N' in s_plus.upper():
        species_summary.append({'species': sp, 'coverage_nt': len(byref), 'status': 'gap_or_N'})
        continue
    s_plus = s_plus.upper()
    # MAF rows align in the reference (+) orientation for every species (strand field only says whether
    # the MAF row is the reverse complement of that species' own plus strand). The ORF is on the minus
    # strand, so the coding sequence is the reverse complement of the aligned reference-oriented string.
    s_coding = rc(s_plus)
    aa = translate(s_coding)
    ident = sum(1 for a, b in zip(aa[:42], pep[:42]) if a == b)
    # frames
    f_stops = {}
    for f in (0, 1, 2):
        n_cod = (129 - f) // 3
        cods = [s_coding[f + 3*i: f + 3*i + 3] for i in range(n_cod)]
        f_stops[f] = sum(1 for c in cods if CODON.get(c) == '*')
    internal_f0 = f_stops[0] - (1 if aa.endswith('*') else 0)
    # nucleotide diff by codon position vs human ORF
    nd = [0, 0, 0]
    for k in range(42):
        for j in range(3):
            if s_coding[3*k+j] != orf_dna[3*k+j]:
                nd[j] += 1
    species_summary.append({
        'species': sp, 'coverage_nt': 129, 'status': 'complete', 'strand': info['strand'],
        'aa_identity_of_43': ident, 'aa_ident_42': ident, 'full_peptide_exact': ident == 42,
        'aa_19_35_identical': aa[18:35] == pep[18:35], 'aa_36_42_identical': aa[35:42] == pep[35:42],
        'aa_sequence': aa[:-1] if ident < 42 else None,
        'stop_terminal': aa.endswith('*'),
        'internal_stops_frame0': internal_f0, 'stops_frame0_total': f_stops[0],
        'stops_frame1': f_stops[1], 'stops_frame2': f_stops[2],
        'nt_diffs_by_codon_pos': nd, 'nt_diff_total': sum(nd),
    })

complete = [s for s in species_summary if s['status'] == 'complete']
agg = {
    'n_species_rows': len(species_summary),
    'n_complete_129nt': len(complete),
    'n_exact_peptide_match': sum(1 for s in complete if s['full_peptide_exact']),
    'n_1aa_diff': sum(1 for s in complete if s['aa_ident_42'] == 41),
    'n_2plus_aa_diff': sum(1 for s in complete if s['aa_ident_42'] <= 40),
    'n_stop_terminal': sum(1 for s in complete if s['stop_terminal']),
    'n_zero_internal_stops_frame0': sum(1 for s in complete if s['internal_stops_frame0'] == 0),
    'n_zero_internal_stops_frame1': sum(1 for s in complete if s['stops_frame1'] == 0),
    'n_zero_internal_stops_frame2': sum(1 for s in complete if s['stops_frame2'] == 0),
    'n_aa_19_35_identical': sum(1 for s in complete if s['aa_19_35_identical']),
    'n_aa_36_42_identical': sum(1 for s in complete if s['aa_36_42_identical']),
    'mean_stops_frame0_internal': round(sum(s['internal_stops_frame0'] for s in complete)/max(len(complete), 1), 2),
    'mean_stops_frame1': round(sum(s['stops_frame1'] for s in complete)/max(len(complete), 1), 2),
    'mean_stops_frame2': round(sum(s['stops_frame2'] for s in complete)/max(len(complete), 1), 2),
    'sum_nt_diffs_by_codon_pos': [sum(s['nt_diffs_by_codon_pos'][j] for s in complete) for j in range(3)],
    'species_nonidentical': [{'species': s['species'], 'aa_ident_42': s['aa_ident_42'], 'nt_diff': s['nt_diff_total'], 'nt_diffs_by_pos': s['nt_diffs_by_codon_pos'], 'aa_sequence': s['aa_sequence']} for s in complete if not s['full_peptide_exact']],
    'incomplete_examples': [s for s in species_summary if s['status'] != 'complete'][:40],
    'n_incomplete': sum(1 for s in species_summary if s['status'] != 'complete'),
}

out = {'tracks': summary, 'maf_aggregate': agg, 'maf_species': species_summary}
# 'maf_species' includes 129-nt arrays? no — only summary fields
json.dump(out, open(os.path.join(RES, 'conservation_verification.json'), 'w'), indent=1, ensure_ascii=False)
print(json.dumps({'tracks': summary, 'maf_aggregate': {k: v for k, v in agg.items() if k not in ('incomplete_examples',)}}, indent=1, ensure_ascii=False))
print('nonidentical:', json.dumps(agg['species_nonidentical'], ensure_ascii=False)[:2000])
