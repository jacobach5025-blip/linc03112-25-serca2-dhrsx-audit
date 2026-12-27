#!/usr/bin/env python3
"""
05_make_inputs.py — 검증 서열 FASTA · 메타데이터 · AlphaFold Server(AF3) 입력 JSON 생성.

입력: data/ (Ensembl ORF, UniProt P16615, UniProt 비교군)
출력: inputs/LINC03112_sequences_verified.fasta
      inputs/LINC03112_sequence_metadata.json
      inputs/af3_linc03112_42aa_monomer.json
      inputs/af3_linc03112_uorf73_monomer.json
      inputs/af3_linc03112_42aa_serca2b_complex.json
      inputs/af3_linc03112_42aa_serca2a_complex.json
      inputs/README_inputs.md
"""
import json, os, hashlib

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(BASE, 'data'); INP = os.path.join(BASE, 'inputs')
os.makedirs(INP, exist_ok=True)

CODON = {
    'TTT':'F','TTC':'F','TTA':'L','TTG':'L','TCT':'S','TCC':'S','TCA':'S','TCG':'S',
    'TAT':'Y','TAC':'Y','TAA':'*','TAG':'*','TGT':'C','TGC':'C','TGA':'*','TGG':'W',
    'CTT':'L','CTC':'L','CTA':'L','CTG':'L','CCT':'P','CCC':'P','CCA':'P','CCG':'P',
    'CAT':'H','CAC':'H','CAA':'Q','CAG':'Q','CGT':'R','CGC':'R','CGA':'R','CGG':'R',
    'ATT':'I','ATC':'I','ATA':'I','ATG':'M','ACT':'T','ACC':'T','ACA':'T','ACG':'T',
    'AAT':'N','AAC':'N','AAA':'K','AAG':'K','AGT':'S','AGC':'S','AGA':'R','AGG':'R',
    'GTT':'V','GTC':'V','GTA':'V','GTG':'V','GCT':'A','GCC':'A','GCA':'A','GCG':'A',
    'GAT':'D','GAC':'D','GAA':'E','GAG':'E','GGT':'G','GGC':'G','GGA':'G','GGG':'G'}
def translate(s): return ''.join(CODON[s[i:i+3]] for i in range(0, len(s)-len(s)%3, 3))
def read(p): return open(os.path.join(DATA, p)).read().strip()

orf_dna = read('ensembl_orf_X_minus.txt').upper()
pep42 = translate(orf_dna)[:-1]
assert len(pep42) == 42 and translate(orf_dna)[-1] == '*'

locus = json.load(open(os.path.join(BASE, 'results', 'locus_verification.json')))
u_pep = locus['uORF73_overlap']['peptide']

# SERCA2b = P16615-1 (canonical), SERCA2a = P16615-2
p16615 = json.load(open(os.path.join(DATA, 'uniprot_P16615_ATP2A2.json')))
serca2b = p16615['sequence']['value']
serca2a = ''.join(l.strip() for l in open(os.path.join(DATA, 'uniprot_P16615-2.fasta')) if not l.startswith('>'))
assert len(serca2b) == 1042 and len(serca2a) == 997

def fasta_p(acc):
    L = [l.strip() for l in open(os.path.join(DATA, f'uniprot_{acc}.fasta')) if l.strip()]
    return L[0], ''.join(l for l in L if not l.startswith('>'))
comp = {}
for acc in ['P0DN84', 'P26678', 'O00631', 'A0A1B0GTB2']:
    h, s = fasta_p(acc); comp[acc] = (h, s)

def sha(s): return hashlib.sha256(s.encode()).hexdigest()

KD = {'A':1.8,'R':-4.5,'N':-3.5,'D':-3.5,'C':2.5,'Q':-3.5,'E':-3.5,'G':-0.4,'H':-3.2,'I':4.5,
      'L':3.8,'K':-3.9,'M':1.9,'F':2.8,'P':-1.6,'S':-0.8,'T':-0.7,'W':-0.9,'Y':-1.3,'V':4.2}
def kd(s, w=19):
    if len(s) < w: w = len(s)
    return max(sum(KD[c] for c in s[i:i+w])/w for i in range(0, len(s)-w+1)), round(sum(KD[c] for c in s)/len(s), 3)

seqs = [
    ('LINC03112_42aa', pep42, '42-aa peptide encoded by the alternative exon ORF (GRCh38 chrX:2,584,026-2,584,154, minus strand)', 42),
    ('LINC03112_uORF73', u_pep, 'primate overlapping ORF (+2 frame), start at -106 nt; 73 aa', 73),
    ('SERCA2b_ATP2A2_P16615-1', serca2b, 'SERCA2b (ATP2A2 isoform 1, 1042 aa) - neuronal/ubiquitous isoform', 1042),
    ('SERCA2a_ATP2A2_P16615-2', serca2a, 'SERCA2a (ATP2A2 isoform 2, 997 aa) - cardiac/slow-twitch isoform', 997),
    ('DWORF_STRIT1_P0DN84', comp['P0DN84'][1], 'comparator: SERCA-activating 34-aa micropeptide (mouse 35 aa ortholog)', None),
    ('PLN_P26678', comp['P26678'][1], 'comparator: phospholamban 52 aa', None),
    ('SLN_O00631', comp['O00631'][1], 'comparator: sarcolipin 31 aa', None),
    ('pTUNAR_A0A1B0GTB2', comp['A0A1B0GTB2'][1], 'comparator: TUNAR microprotein (SERCA2b-interacting)', None),
]
fa = []
meta = {'sequences': {}, 'checks': {}}
for name, s, desc, exp_len in seqs:
    fa.append(f'>{name} | {desc}\n' + '\n'.join(s[i:i+60] for i in range(0, len(s), 60)))
    meta['sequences'][name] = {'length': len(s), 'sha256': sha(s), 'description': desc, 'sequence': s}
    if exp_len is not None:
        meta['checks'][f'{name}_length_{exp_len}'] = len(s) == exp_len
meta['checks']['pep42_starts_M_ends_I'] = pep42.startswith('M') and pep42.endswith('I')
meta['checks']['uorf73_len_73'] = len(u_pep) == 73
meta['checks']['serca2b_1042'] = len(serca2b) == 1042
meta['checks']['serca2a_997'] = len(serca2a) == 997
open(os.path.join(INP, 'LINC03112_sequences_verified.fasta'), 'w').write('\n'.join(fa) + '\n')

for name in ['LINC03112_42aa', 'LINC03112_uORF73', 'DWORF_STRIT1_P0DN84', 'PLN_P26678', 'SLN_O00631', 'pTUNAR_A0A1B0GTB2']:
    s = meta['sequences'][name]['sequence']
    v, gravy = kd(s)
    meta['sequences'][name]['max_KD_window'] = round(v, 3)
    meta['sequences'][name]['gravy'] = gravy
meta['peptide_biophysics_compare'] = {
    k: {'len': meta['sequences'][k]['length'], 'max_KD_window': meta['sequences'][k]['max_KD_window'], 'gravy': meta['sequences'][k]['gravy']}
    for k in ['LINC03112_42aa', 'LINC03112_uORF73', 'DWORF_STRIT1_P0DN84', 'PLN_P26678', 'SLN_O00631', 'pTUNAR_A0A1B0GTB2']}

def job(name, chains, seed):
    return [{
        'name': name,
        'modelSeeds': [str(seed)],
        'sequences': [{'proteinChain': {'sequence': s, 'count': 1, 'useStructureTemplate': True}} for s in chains],
        'dialect': 'alphafoldserver',
        'version': 3,
    }]

jobs = {
    'af3_linc03112_42aa_monomer.json': job('LINC03112_42aa_peptide', [pep42], 25001),
    'af3_linc03112_uorf73_monomer.json': job('LINC03112_uORF73_peptide', [u_pep], 25002),
    'af3_linc03112_42aa_serca2b_complex.json': job('LINC03112_42aa_SERCA2b', [pep42, serca2b], 25003),
    'af3_linc03112_42aa_serca2a_complex.json': job('LINC03112_42aa_SERCA2a', [pep42, serca2a], 25004),
}
for fn, obj in jobs.items():
    json.dump(obj, open(os.path.join(INP, fn), 'w'), indent=1)

meta['af3_jobs'] = {
    fn: {'name': obj[0]['name'], 'seed': obj[0]['modelSeeds'][0], 'n_chains': len(obj[0]['sequences']),
         'residues': [len(c['proteinChain']['sequence']) for c in obj[0]['sequences']],
         'total_residues': sum(len(c['proteinChain']['sequence']) for c in obj[0]['sequences'])}
    for fn, obj in jobs.items()}
meta['checks']['all_true'] = all(meta['checks'].values())
json.dump(meta, open(os.path.join(INP, 'LINC03112_sequence_metadata.json'), 'w'), indent=1, ensure_ascii=False)
print(json.dumps(meta['af3_jobs'], indent=1))
print(json.dumps(meta['peptide_biophysics_compare'], indent=1))
print('checks all true:', meta['checks']['all_true'])
