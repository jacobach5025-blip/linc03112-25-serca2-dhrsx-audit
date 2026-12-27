#!/usr/bin/env python3
"""
01_locus_ensembl.py — LINC03112 (#25) 로컈스 · 42-codon ORF · uORF73 · Kozak · NMD 기하 검증.

입력 (data/, Ensembl REST 응답 원본):
  ensembl_gene_X.json, ensembl_gene_Y.json, ensembl_overlap_X_2583-2585.json,
  ensembl_orf_X_minus.txt, ensembl_orf_Y_minus.txt,
  ensembl_region_2583700_2584400_minus.txt (chrX:2583700-2584400, minus strand),
  ensembl_region_2567000_2567500_minus.txt (chrX:2567000-2567500, minus strand),
  ncbi_protein_GAB5584382.1.fasta, ncbi_protein_CAK7313715.1.fasta, ncbi_protein_EAW98694.1.fasta
출력: results/locus_verification.json
"""
import json, hashlib, math, os, re

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(BASE, "data")
RES = os.path.join(BASE, "results")
os.makedirs(RES, exist_ok=True)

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

def translate(seq):
    return ''.join(CODON.get(seq[i:i+3], 'X') for i in range(0, len(seq) - len(seq) % 3, 3))

def read(p):
    return open(os.path.join(DATA, p)).read().strip()

# ---------- Ensembl gene / transcripts ----------
gX = json.load(open(os.path.join(DATA, 'ensembl_gene_X.json')))
gY = json.load(open(os.path.join(DATA, 'ensembl_gene_Y.json')))
overlap = json.load(open(os.path.join(DATA, 'ensembl_overlap_X_2583-2585.json')))

ORF_START, ORF_END = 2584026, 2584154   # 1-based inclusive, GRCh38 chrX, minus strand
orf_dna = read('ensembl_orf_X_minus.txt').upper()
orf_dna_Y = read('ensembl_orf_Y_minus.txt').upper()
assert len(orf_dna) == 129

# region-based reconstruction (independent of the ORF fetch)
reg = read('ensembl_region_2583700_2584400_minus.txt').upper()   # len 701, index 0 = genomic 2584400
def g2i(g):   # 1-based genomic pos -> index in minus-strand region (2583700..2584400)
    return 2584400 - g
i0 = g2i(ORF_END)   # index of the A of ATG (genomic 2584154)
reg_orf = reg[i0:i0+129]
assert reg_orf == orf_dna

pep = translate(orf_dna)
assert pep.endswith('*') and pep.count('*') == 1 and len(pep) == 43

# ---------- NCBI protein records ----------
def fasta_seq(path):
    lines = [l.strip() for l in open(os.path.join(DATA, path)) if l.strip() and not l.startswith('>')]
    return ''.join(lines)
ncbi = {}
for acc in ['GAB5584382.1', 'CAK7313715.1', 'EAW98694.1']:
    s = fasta_seq(f'ncbi_protein_{acc}.fasta')
    ncbi[acc] = {
        'length': len(s), 'sequence_head': s[:80],
        'identical_to_human_42aa': s == pep[:-1],
        'first_mismatch_index_1based': next((i+1 for i,(a,b) in enumerate(zip(s, pep[:-1])) if a != b), None),
        'shares_prefix_len': sum(1 for a,b in zip(s, pep[:-1]) if a==b and all(x==y for x,y in zip(s[:a and 0 or 0], pep[:0]))) if False else None
    }
# prefix identity
for acc in ncbi:
    s = fasta_seq(f'ncbi_protein_{acc}.fasta')
    k = 0
    while k < min(len(s), 42) and s[k] == pep[k]:
        k += 1
    ncbi[acc]['identical_prefix_len'] = k

# ---------- transcript annotation coverage ----------
tsX = gX.get('Transcript', [])
tsY = gY.get('Transcript', [])
def exon_overlaps(t, a, b):
    return any(e['start'] <= b and e['end'] >= a for e in t.get('Exon', []))
ts_with_orf = [t['id'] for t in tsX if exon_overlaps(t, ORF_START, ORF_END)]
biotypes = sorted({t.get('biotype') for t in tsX})
has_translation = [t['id'] for t in tsX if t.get('Translation')]
closest = None
for t in tsX:
    dist = min(abs(e['start'] - ORF_END) if e['end'] < ORF_START else (abs(e['end'] - ORF_START) if e['start'] > ORF_END else 0)
               for e in t.get('Exon', []))
    # distance from exon edge to ORF edge
    best = None
    for e in t.get('Exon', []):
        if e['end'] < ORF_START: d = ORF_START - e['end']
        elif e['start'] > ORF_END: d = e['start'] - ORF_END
        else: d = 0
        best = d if best is None or d < best else best
    if best is not None and (closest is None or best < closest[1]):
        closest = (t['id'], best, t['start'], t['end'], [(e['start'], e['end']) for e in t.get('Exon', [])], t.get('biotype'))

# ---------- splice boundaries / NMD geometry ----------
ij = g2i(2583844)            # index of boundary base 2,583,844 in minus-strand region
donor_dinuc = reg[ij+1:ij+3]  # first two intron bases (transcribed strand)
# last exon acceptor boundary 2,567,292 in region2 (minus strand 2567000..2567500, index 0 = 2567500)
reg2 = read('ensembl_region_2567000_2567500_minus.txt').upper()
idx2 = 2567500 - 2567292
acceptor_dinuc = reg2[idx2-2:idx2]   # last two intron bases (transcribed strand) = AG
stop_end_g = ORF_START                     # last base of stop codon (TGA: 2584026..2584028? see below)
# stop codon occupies genomic 2584026,2584027,2584028 on minus strand: codon read 5'->3' is revcomp(2584028..2584026)
stop_codon = reg[g2i(ORF_END)+126:g2i(ORF_END)+129]
stop_codon_genomic = (ORF_END - 129 + 1, ORF_END - 129 + 3)  # 2584026..2584028
dist_stop_to_junction = ij - (i0 + 128)   # nt from last base of stop codon to exon-exon junction (2,583,844)

# ---------- uORF73 (primate overlapping ORF, frame +2) ----------
u_offset = -106
iu = i0 + u_offset   # 106 nt upstream of 42-aa ATG (on 5' leader)
u_start_g = 2584400 - iu
u_stop_i = None
for j in range(iu, iu + 400, 3):
    if reg[j:j+3] in ('TAA', 'TAG', 'TGA'):
        u_stop_i = j
        break
u_dna = reg[iu:u_stop_i+3]
u_pep = translate(u_dna)
u_end_g = 2584400 - (u_stop_i + 2)
# overlap between uORF73 interval and 42-aa ORF interval (genomic, 1-based inclusive)
ov_lo = max(min(u_start_g, u_end_g), ORF_START)
ov_hi = min(max(u_start_g, u_end_g), ORF_END)
overlap_nt = ov_hi - ov_lo + 1

# ---------- Kozak contexts ----------
kozak_42 = reg[i0-6:i0+4]       # -6..+4 around A of ATG (A=+1)
kozak_u  = reg[iu-6:iu+4]
def kozak_fields(ctx):
    # ctx is positions -6..-1, +1(A), +2, +3, +4
    assert ctx[6:9] == 'ATG'
    return {'ctx_-6_to_+4': ctx, 'm3': ctx[3], 'p4': ctx[9],
            'strong_-3_purine': ctx[3] in 'AG', 'plus4_G': ctx[9] == 'G'}

# ---------- peptide biophysics ----------
KD = {'A':1.8,'R':-4.5,'N':-3.5,'D':-3.5,'C':2.5,'Q':-3.5,'E':-3.5,'G':-0.4,'H':-3.2,'I':4.5,
      'L':3.8,'K':-3.9,'M':1.9,'F':2.8,'P':-1.6,'S':-0.8,'T':-0.7,'W':-0.9,'Y':-1.3,'V':4.2}
aa = pep[:-1]
def kd_window(s, w=19):
    best = (-99, None, None)
    for i in range(0, len(s) - w + 1):
        v = sum(KD[c] for c in s[i:i+w]) / w
        if v > best[0]: best = (v, i+1, i+w)   # 1-based positions
    return best
best_kd = kd_window(aa)
gravy = sum(KD[c] for c in aa)/len(aa)
net_charge = sum(1 for c in aa if c in 'KR') - sum(1 for c in aa if c in 'DE')
# peptide molecular weight (average residue masses)
MW = {'A':71.0788,'R':156.1875,'N':114.1038,'D':115.0886,'C':103.1388,'E':129.1155,'Q':128.1307,'G':57.0519,
      'H':137.1411,'I':113.1594,'L':113.1594,'K':128.1741,'M':131.1926,'F':147.1766,'P':97.1167,'S':87.0782,
      'T':101.1051,'W':186.2132,'Y':163.1760,'V':99.1326}
mw = sum(MW[c] for c in aa) + 18.01528
gc = (orf_dna.count('G') + orf_dna.count('C')) / len(orf_dna)
leader = reg[i0-200:i0]
leader_gc = (leader.count('G') + leader.count('C')) / len(leader)

# codon-position table (codon index 1..42, genomic 1-based range, codon on minus strand)
codons = []
for k in range(42):
    lo = ORF_END - 3*k - 2
    hi = ORF_END - 3*k
    cod = orf_dna[3*k:3*k+3]
    codons.append({'codon_index': k+1, 'genomic_1based': [lo, hi], 'codon': cod, 'aa': CODON[cod]})

checks = {
    'orf_len_129': len(orf_dna) == 129,
    'region_reconstruction_equals_fetch': reg_orf == orf_dna,
    'start_ATG': orf_dna[:3] == 'ATG',
    'stop_TGA': orf_dna[-3:] == 'TGA',
    'single_internal_stop_none': pep.count('*') == 1,
    'peptide_42aa_expected': pep[:-1] == 'MQSLISPVTKAILVALFIFAILLILYVILWYICRDVDCDHGI',
    'X_equals_Y_129nt': orf_dna == orf_dna_Y,
    'no_annotated_transcript_contains_orf_exon': len(ts_with_orf) == 0,
    'no_translation_on_any_LINC03112_transcript': len(has_translation) == 0,
    'donor_GT': donor_dinuc == 'GT',
    'acceptor_AG': acceptor_dinuc == 'AG',
    'stop_to_junction_182nt': dist_stop_to_junction == 182,
    'uORF73_73aa_stops': u_pep.endswith('*') and len(u_pep) == 74,
    'uORF73_start_106nt_upstream': (u_start_g - ORF_END) == 106,
}
assert all(checks.values()), [k for k,v in checks.items() if not v]

out = {
    'gene': {
        'symbol': gX.get('display_name'), 'ensembl_X': gX.get('id'), 'ensembl_Y': gY.get('id'),
        'biotype': gX.get('biotype'), 'chrX': [gX.get('start'), gX.get('end'), gX.get('strand')],
        'chrY': [gY.get('start'), gY.get('end'), gY.get('strand')],
        'n_transcripts_X': len(tsX), 'n_transcripts_Y': len(tsY),
        'biotypes_X': biotypes, 'transcripts_with_translation_X': len(has_translation),
        'transcripts_with_exon_overlapping_orf': ts_with_orf,
        'closest_annotated_transcript': {
            'id': closest[0], 'gap_nt_to_orf_edge': closest[1], 'start': closest[2], 'end': closest[3],
            'exons': closest[4], 'biotype': closest[5]},
    },
    'orf': {
        'coords_1based_inclusive': [ORF_START, ORF_END], 'chrom': 'chrX', 'strand': '-',
        'length_nt': 129, 'dna': orf_dna, 'sha256_dna': hashlib.sha256(orf_dna.encode()).hexdigest(),
        'peptide': pep[:-1], 'peptide_len': 42, 'start_codon': orf_dna[:3], 'stop_codon': orf_dna[-3:],
        'stop_codon_genomic_1based': list(stop_codon_genomic),
        'gc_fraction': round(gc, 4),
        'protein_mw_da': round(mw, 1),
        'gravy': round(gravy, 3), 'net_charge_pH7': net_charge,
        'max_kd19_window': {'value': round(best_kd[0], 3), 'aa_start': best_kd[1], 'aa_end': best_kd[2],
                            'seq': aa[best_kd[1]-1:best_kd[2]]},
        'y_copy_identical': orf_dna == orf_dna_Y,
        'par1': 'chrX:2,584,026 is inside PAR1 (GRCh38 PAR1: chrX ~10,001-2,781,479)',
    },
    'uORF73_overlap': {
        'start_genomic_1based': u_start_g, 'stop_end_genomic_1based': u_end_g,
        'frame_vs_42aa_orf': '+2 (shifted 1 nt relative to 42-codon frame)',
        'nt_length_incl_stop': len(u_dna), 'aa_len': len(u_pep)-1,
        'dna': u_dna, 'peptide': u_pep[:-1], 'stop_codon': u_dna[-3:],
        'offset_of_42aa_ATG': u_offset, 'overlap_nt_with_42aa_orf': overlap_nt,
    },
    'kozak': {
        '42aa_ATG': kozak_fields(kozak_42),
        'uORF73_ATG': kozak_fields(kozak_u),
    },
    'splice_nmd': {
        'exon_boundary_5prime_of_intron': 2583844, 'exon_boundary_1based': 2583844,
        'donor_dinuc_transcribed': donor_dinuc, 'last_exon_start': 2567292,
        'acceptor_dinuc_transcribed': acceptor_dinuc,
        'distance_stop_codon_end_to_junction_nt': dist_stop_to_junction,
        'nmd_rule_50_55nt': True if dist_stop_to_junction > 55 else False,
        'note': 'stop codon is 182 nt upstream (5\') of the last exon-exon junction -> EJC ~158-162 nt downstream of the stop -> NMD-competent geometry IF the transcript is translated',
        '5prime_leader_gc_200nt': round(leader_gc, 4),
    },
    'ncbi_protein_records': ncbi,
    'checks': checks,
    'codons': codons,
    'sources': {
        'ensembl_gene_X': 'https://rest.ensembl.org/lookup/id/ENSG00000289007?expand=1',
        'ensembl_gene_Y': 'https://rest.ensembl.org/lookup/id/ENSG00000292360?expand=1',
        'ensembl_orf': 'https://rest.ensembl.org/sequence/region/human/X:2584026..2584154:-1',
        'ncbi_proteins': ['GAB5584382.1', 'CAK7313715.1', 'EAW98694.1'],
    },
}
json.dump(out, open(os.path.join(RES, 'locus_verification.json'), 'w'), indent=1, ensure_ascii=False)
print(json.dumps({k: v for k, v in out.items() if k not in ('codons', 'sources')}, indent=1, ensure_ascii=False)[:6000])
