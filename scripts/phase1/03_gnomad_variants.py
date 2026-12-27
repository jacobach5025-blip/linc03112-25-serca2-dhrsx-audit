#!/usr/bin/env python3
"""
03_gnomad_variants.py — gnomAD v4 (gnomad_r4, GRCh38) 통계로 42-codon ORF 변이 재분류·중성 기대값 검정.

입력: gnomad_region_2583700_2584500_full.json
      (region chrX:2,583,700-2,584,500, 261 변이; genome-only, 모두 PAR flag)
      ensembl_orf_X_minus.txt
      gnomad_gene_constraint_LINC03112.json
출력: results/gnomad_variant_analysis.json
"""
import json, os, math
from collections import Counter, defaultdict

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(BASE, 'data'); RES = os.path.join(BASE, 'results')

ORF_S, ORF_E = 2584026, 2584154     # 1-based inclusive
orf = open(os.path.join(DATA, 'ensembl_orf_X_minus.txt')).read().strip().upper()
CODON = {
    'TTT':'F','TTC':'F','TTA':'L','TTG':'L','TCT':'S','TCC':'S','TCA':'S','TCG':'S',
    'TAT':'Y','TAC':'Y','TAA':'*','TAG':'*','TGT':'C','TGC':'C','TGA':'*','TGG':'W',
    'CTT':'L','CTC':'L','CTA':'L','CTG':'L','CCT':'P','CCC':'P','CCA':'P','CCG':'P',
    'CAT':'H','CAC':'H','CAA':'Q','CAG':'Q','CGT':'R','CGC':'R','CGA':'R','CGG':'R',
    'ATT':'I','ATC':'I','ATA':'I','ATG':'M','ACT':'T','ACC':'T','ACA':'T','ACG':'T',
    'AAT':'N','AAC':'N','AAA':'K','AAG':'K','AGT':'S','AGC':'S','AGA':'R','AGG':'R',
    'GTT':'V','GTC':'V','GTA':'V','GTG':'V','GCT':'A','GCC':'A','GCA':'A','GCG':'A',
    'GAT':'D','GAC':'D','GAA':'E','GAG':'E','GGT':'G','GGC':'G','GGA':'G','GGG':'G'}
COMP = str.maketrans('ACGTacgt', 'TGCAtgca')

def classify_snv(pos, ref, alt):
    """pos: 1-based GRCh38 plus-strand coordinate; coding strand is minus."""
    if not (ORF_S <= pos <= ORF_E):
        return None
    idx = ORF_E - pos            # 0-based index in coding sequence (pos 2584154 -> 0)
    ci, cj = divmod(idx, 3)
    cod = list(orf[ci*3:ci*3+3])
    rc = ref.translate(COMP).upper()
    if rc != orf[idx]:
        return {'error': 'ref_mismatch', 'expected': orf[idx], 'got': rc}
    ac = alt.translate(COMP).upper()
    new = ''.join(cod[:cj] + [ac] + cod[cj+1:])
    a0, a1 = CODON[''.join(cod)], CODON[new]
    if ci == 42:
        cls = 'stoploss' if a1 != '*' else 'syn'
    elif a1 == a0:
        cls = 'syn'
    elif ci == 0 and a1 != 'M':
        cls = 'startlost'          # any base change of the ATG start codon
    elif a1 == '*':
        cls = 'nonsense'
    else:
        cls = 'missense'
    return {'class': cls, 'codon_index': ci+1, 'codon_pos': cj+1, 'codon_ref': ''.join(cod),
            'codon_alt': new, 'aa_ref': a0, 'aa_alt': a1, 'hgvs_protein': f'{a0}{ci+1}{a1}'}

d = json.load(open(os.path.join(DATA, 'gnomad_region_2583700_2584500_full.json')))
variants = d['data']['region']['variants']

in_orf = []
for v in variants:
    if ORF_S <= v['pos'] <= ORF_E:
        if len(v['ref']) == 1 and len(v['alt']) == 1:
            c = classify_snv(v['pos'], v['ref'], v['alt'])
        else:
            c = {'class': 'indel'}
        if 'error' in c:
            raise SystemExit(f'ref mismatch: {v["variant_id"]} {c}')
        j = v['joint'] or {}
        pops = {p['id']: p for p in (j.get('populations') or []) if p['id']}
        # popmax AF (exclude overall '' entry)
        pm_id, pm_af = None, -1
        for pid, p in pops.items():
            if p.get('an'):
                af = p['ac']/p['an']
                if af > pm_af: pm_af, pm_id = af, pid
        in_orf.append({
            'variant_id': v['variant_id'], 'pos': v['pos'], 'ref': v['ref'], 'alt': v['alt'],
            'rsids': v.get('rsids', []), 'flags': v.get('flags', []),
            'gnomad_consequence': v.get('consequence'),
            **c,
            'joint_ac': j.get('ac'), 'joint_an': j.get('an'),
            'joint_af': round(j['ac']/j['an'], 8) if j.get('an') else None,
            'homozygote_count': j.get('homozygote_count'), 'hemizygote_count': j.get('hemizygote_count'),
            'popmax_af': round(pm_af, 8) if pm_af >= 0 else None, 'popmax_pop': pm_id,
            'pop_ac': {pid: p.get('ac') for pid, p in pops.items()},
            'pop_an': {pid: p.get('an') for pid, p in pops.items()},
        })

cls_count = Counter(x.get('class') for x in in_orf)
cls_ac = defaultdict(int)
for x in in_orf:
    cls_ac[x.get('class')] += (x['joint_ac'] or 0)

# ---------- expected neutral spectrum: all possible SNVs ----------
poss = Counter(); poss_cpg = Counter(); poss_ti = Counter()
syn_sites = 0
for k in range(43):
    cod = orf[3*k:3*k+3]; aa0 = CODON[cod]
    for j in range(3):
        for alt in 'ACGT':
            if alt == cod[j]: continue
            new = cod[:j] + alt + cod[j+1:]
            a1 = CODON[new]
            if k == 42: cls = 'stoploss' if a1 != '*' else 'syn'
            elif k == 0 and a1 != 'M': cls = 'startlost'
            elif a1 == aa0: cls = 'syn'
            elif a1 == '*': cls = 'nonsense'
            else: cls = 'missense'
            poss[cls] += 1
            # CpG transition (coding strand C->T or G->A where adjacent base completes CpG)
            is_cpg = False
            if j == 0 and cod[0] == 'C' and cod[1] == 'G' and alt == 'T': is_cpg = True
            if j == 1 and cod[0] == 'C' and cod[1] == 'G' and alt == 'T': is_cpg = True
            if j == 2 and cod[2] == 'G' and alt == 'A' and cod[1] == 'C': is_cpg = True
            if j == 0 and cod[0] == 'G' and alt == 'A' and k > 0 and orf[3*k-1] == 'C': is_cpg = True
            if is_cpg: poss_cpg[cls] += 1
            ti = (cod[j], alt) in (('A','G'),('G','A'),('C','T'),('T','C'))
            poss_ti['ti' if ti else 'tv'] += 1

def binom_upper(k, n, p):
    """P(X >= k) for X ~ Bin(n,p)"""
    s = 0.0
    for i in range(k, n+1):
        s += math.comb(n, i) * (p**i) * ((1-p)**(n-i))
    return s

obs_syn = cls_count['syn']; obs_ns = cls_count['missense'] + cls_count['nonsense']; n = obs_syn + obs_ns
expected = {}
for label, w_cpg, w_ti, w_tv in [('uniform', 1, 1, 1), ('ti2_tv1', 1, 2, 1), ('ti2_tv1_cpg5', 5, 2, 1), ('ti2_tv1_cpg10', 10, 2, 1), ('ti2_tv1_cpg15', 15, 2, 1)]:
    es = ens = 0.0
    for k in range(42):
        cod = orf[3*k:3*k+3]; aa0 = CODON[cod]
        for j in range(3):
            for alt in 'ACGT':
                if alt == cod[j]: continue
                new = cod[:j] + alt + cod[j+1:]; a1 = CODON[new]
                if k == 0 and j == 0 and a1 != 'M': continue
                c_ = 'syn' if a1 == aa0 else ('nonsense' if a1 == '*' else 'missense')
                if k == 0 and a1 != 'M': continue
                is_cpg = False
                if j == 0 and cod[0] == 'C' and cod[1] == 'G' and alt == 'T': is_cpg = True
                if j == 1 and cod[0] == 'C' and cod[1] == 'G' and alt == 'T': is_cpg = True
                if j == 2 and cod[2] == 'G' and alt == 'A' and cod[1] == 'C': is_cpg = True
                if j == 0 and cod[0] == 'G' and alt == 'A' and k > 0 and orf[3*k-1] == 'C': is_cpg = True
                ti = (cod[j], alt) in (('A','G'),('G','A'),('C','T'),('T','C'))
                w = w_cpg if is_cpg else (w_ti if ti else w_tv)
                if c_ == 'syn': es += w
                else: ens += w
    p_syn = es/(es+ens)
    expected[label] = {'expected_syn_fraction': round(p_syn, 4), 'binom_p_ge_observed': round(binom_upper(obs_syn, n, p_syn), 5)}

# by-population AF summary for the top variants
top = sorted(in_orf, key=lambda x: -(x['joint_ac'] or 0))[:12]

out = {
    'gnomad_dataset': 'gnomad_r4 (v4, GRCh38), region chrX:2,583,700-2,584,500 (0-based half-open from API)',
    'region_variant_count': len(variants),
    'region_snv': sum(1 for v in variants if len(v['ref']) == 1 and len(v['alt']) == 1),
    'region_indel': sum(1 for v in variants if not (len(v['ref']) == 1 and len(v['alt']) == 1)),
    'n_variants_in_orf': len(in_orf),
    'class_counts': dict(cls_count),
    'class_total_ac': dict(cls_ac),
    'homozygotes_total': sum(1 for x in in_orf if (x.get('homozygote_count') or 0) > 0),
    'max_homozygote_count': max((x.get('homozygote_count') or 0) for x in in_orf),
    'indels_in_orf': [x for x in in_orf if x.get('class') == 'indel'],
    'variants_in_orf': in_orf,
    'possible_snv_spectrum_all_sites': dict(poss),
    'possible_snv_spectrum_cpg_transitions': dict(poss_cpg),
    'possible_snv_transition_transversion': dict(poss_ti),
    'observed_syn_vs_nonsyn': {'syn': obs_syn, 'missense': cls_count['missense'], 'nonsense': cls_count['nonsense'],
                               'n': n, 'observed_syn_fraction': round(obs_syn/n, 4)},
    'neutral_expectation_tests': expected,
    'top_variants_by_ac': [{k: x[k] for k in ('variant_id', 'rsids', 'class', 'hgvs_protein', 'joint_ac', 'joint_an', 'joint_af', 'homozygote_count', 'popmax_af', 'popmax_pop')} for x in top],
    'gnomad_gene_constraint': json.load(open(os.path.join(DATA, 'gnomad_gene_constraint_LINC03112.json')))['data']['gene'].get('gnomad_constraint'),
    'gene_constraint_note': 'gnomAD gene constraint is null for lncRNA ENSG00000289007 (no LOEUF/pLI); exome data absent at this locus (genome-only, all variants flagged par).',
}
json.dump(out, open(os.path.join(RES, 'gnomad_variant_analysis.json'), 'w'), indent=1, ensure_ascii=False)
pp = {k: v for k, v in out.items() if k not in ('variants_in_orf',)}
print(json.dumps(pp, indent=1, ensure_ascii=False)[:7000])
