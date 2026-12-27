"""Six-frame scan of a genomic window for the 42-aa LINC03112/DHRSX-upstream ORF peptide.
Pure python (no Biopython). Used by all downstream scripts."""
import re

HUMAN_PEPTIDE = "MQSLISPVTKAILVALFIFAILLILYVILWYICRDVDCDHGI"
HUMAN_ORF_NT = ("ATGCAGTCTCTCATCTCGCCGGTGACCAAGGCGATCCTGGTGGCCCTCTTCATCTTCGCCATCCTCCTCATCCTCTACGTGATCCTCTGGTACATCTGCCGCGATGTGGACTGTGACCACGGCATCTGA")

CODON = {
 'TTT':'F','TTC':'F','TTA':'L','TTG':'L','CTT':'L','CTC':'L','CTA':'L','CTG':'L',
 'ATT':'I','ATC':'I','ATA':'I','ATG':'M','GTT':'V','GTC':'V','GTA':'V','GTG':'V',
 'TCT':'S','TCC':'S','TCA':'S','TCG':'S','CCT':'P','CCC':'P','CCA':'P','CCG':'P',
 'ACT':'T','ACC':'T','ACA':'T','ACG':'T','GCT':'A','GCC':'A','GCA':'A','GCG':'A',
 'TAT':'Y','TAC':'Y','TAA':'*','TAG':'*','CAT':'H','CAC':'H','CAA':'Q','CAG':'Q',
 'AAT':'N','AAC':'N','AAA':'K','AAG':'K','GAT':'D','GAC':'D','GAA':'E','GAG':'E',
 'TGT':'C','TGC':'C','TGA':'*','TGG':'W','CGT':'R','CGC':'R','CGA':'R','CGG':'R',
 'AGT':'S','AGC':'S','AGA':'R','AGG':'R','GGT':'G','GGC':'G','GGA':'G','GGG':'G'}

def rc(s):
    return s.translate(str.maketrans('ACGTNacgtn', 'TGCANtgcan'))[::-1]

def translate(seq, frame=0, stop_at_stop=False):
    aa = []
    for i in range(frame, len(seq) - 2, 3):
        c = CODON.get(seq[i:i+3].upper(), 'X')
        if stop_at_stop and c == '*':
            break
        aa.append(c)
    return ''.join(aa)

# ---- substitution matrix (BLOSUM62, standard) ----
_AA = 'ARNDCQEGHILKMFPSTWYV'
_B62 = [
 [ 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0],
 [-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3],
 [-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3],
 [-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3],
 [ 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1],
 [-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2],
 [-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2],
 [ 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3],
 [-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3],
 [-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3],
 [-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1],
 [-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2],
 [-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1],
 [-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1],
 [-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2],
 [ 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2],
 [ 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0],
 [-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3],
 [-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1],
 [ 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4]]
IDX = {a: i for i, a in enumerate(_AA)}
def blosum(a, b):
    if a == '-' or b == '-': return -2
    ia, ib = IDX.get(a), IDX.get(b)
    if ia is None or ib is None: return -1
    return _B62[ia][ib]

def sw(query, target, gap_open=-4, gap_ext=-1, min_score=20):
    """Local alignment (BLOSUM62, affine-ish linear gap for simplicity).
    Returns dict(best score, aln_q, aln_t, q_start, t_start, t_end, ident)."""
    n, m = len(query), len(target)
    NEG = -10**6
    H = [[0]*(m+1) for _ in range(n+1)]
    P = [[0]*(m+1) for _ in range(n+1)]  # pointer 0 stop, 1 diag, 2 up, 3 left
    best = (0, 0, 0)
    for i in range(1, n+1):
        qi = query[i-1]
        Hi = H[i]; Hp = H[i-1]; Pi = P[i]
        for j in range(1, m+1):
            d = Hp[j-1] + blosum(qi, target[j-1])
            u = Hp[j] + gap_open
            l = Hi[j-1] + gap_open
            v = d; p = 1
            if u > v: v = u; p = 2
            if l > v: v = l; p = 3
            if v <= 0: v = 0; p = 0
            Hi[j] = v; Pi[j] = p
            if v > best[0]: best = (v, i, j)
    score, i, j = best
    if score < min_score: return None
    q, t = [], []
    while i > 0 and j > 0 and P[i][j] != 0:
        p = P[i][j]
        if p == 1: q.append(query[i-1]); t.append(target[j-1]); i -= 1; j -= 1
        elif p == 2: q.append(query[i-1]); t.append('-'); i -= 1
        else: q.append('-'); t.append(target[j-1]); j -= 1
    q = ''.join(reversed(q)); t = ''.join(reversed(t))
    ident = sum(1 for a, b in zip(q, t) if a == b and a != '-')
    return dict(score=score, aln_q=q, aln_t=t, q_start=i, q_end=best[1], t_start=j, t_end=best[2], ident=ident)

def _kmer_positions(aa, k=5, peptide=HUMAN_PEPTIDE):
    kmers = {peptide[i:i+k] for i in range(len(peptide)-k+1)}
    return [i for i in range(len(aa)-k+1) if aa[i:i+k] in kmers]

def scan_window(seq, peptide=HUMAN_PEPTIDE, k=5, flank_aa=15, min_ident=12, top_n=5):
    """Scan a genomic window (both strands, 3 frames) for the peptide.
    Returns list of hits (sorted by SW score) with genomic offsets (0-based, on the input strand)."""
    seq = seq.upper()
    L = len(seq)
    hits = []
    for strand, s in (('+', seq), ('-', rc(seq))):
        for f in range(3):
            aa = translate(s, f)
            if len(aa) < 25: continue
            seed = _kmer_positions(aa, k, peptide)
            if not seed: continue
            # group seeds into clusters (allow gaps < 40 aa)
            clusters = []
            cur = [seed[0]]
            for p in seed[1:]:
                if p - cur[-1] <= 40: cur.append(p)
                else: clusters.append(cur); cur = [p]
            clusters.append(cur)
            for c in clusters:
                w0 = max(0, c[0] - flank_aa - 2)
                w1 = min(len(aa), c[-1] + len(peptide) + flank_aa + 2)
                sub = aa[w0:w1]
                r = sw(peptide, sub, min_score=15)
                if not r: continue
                if r['ident'] < min_ident: continue
                # aa index (0-based in this frame's translation) of alignment start/end
                aa_start = w0 + r['t_start']; aa_end = w0 + r['t_end'] - 1  # inclusive
                # nucleotide offsets on the strand s
                nt_start = f + aa_start*3
                nt_end = f + (aa_end+1)*3 - 1  # inclusive, last nt of codon
                if strand == '+':
                    g_start, g_end = nt_start, nt_end  # 0-based half-open [g_start, g_end+1)
                else:
                    # coordinates on rc: rc index i corresponds to original L-1-i
                    g_start = L - 1 - nt_end; g_end = L - 1 - nt_start
                hits.append(dict(strand=strand, frame=f, aa_start=aa_start, aa_end=aa_end,
                                 nt_start_on_strand=nt_start, nt_end_on_strand=nt_end,
                                 g_start=g_start, g_end=g_end, score=r['score'], ident=r['ident'],
                                 aln_len=len(r['aln_q']), aln_q=r['aln_q'], aln_t=r['aln_t'],
                                 aa_seq=aa[max(0,aa_start-3):aa_end+5]))
    hits.sort(key=lambda h: (-h['score'], -h['ident']))
    # dedupe overlapping hits (same locus, same strand)
    out = []
    for h in hits:
        if any(h['strand'] == o['strand'] and h['g_start'] <= o['g_end'] and o['g_start'] <= h['g_end'] for o in out):
            continue
        out.append(h)
        if len(out) >= top_n: break
    return out

def analyse_orf(seq, hit, peptide=HUMAN_PEPTIDE):
    """Given a window seq (5'->3' on input strand) and a scan hit, extract the ORF around the hit.
    Returns ORF nucleotide sequence (on the hit strand, 5'->3'), peptide, start/stop status."""
    s = seq.upper() if hit['strand'] == '+' else rc(seq.upper())
    L = len(s)
    f = hit['frame']
    # translation starting at frame f
    aa_idx = hit['aa_start']
    nt_pos = f + aa_idx * 3  # 0-based: start of codon of first aligned aa
    # walk upstream in-frame to nearest ATG (inclusive), max 60 codons
    p = nt_pos
    start_nt = None
    for steps in range(0, 80):
        if p < 0: break
        c = s[p:p+3]
        if c == 'ATG':
            start_nt = p
            break
        p -= 3
    # stop codon downstream from alignment end
    stop_nt = None
    q = f + (hit['aa_end'] + 1) * 3
    codons_to_stop = 0
    while q + 3 <= L and codons_to_stop < 120:
        c = s[q:q+3]
        if CODON.get(c) == '*':
            stop_nt = q
            break
        q += 3; codons_to_stop += 1
    res = dict(hit_strand=hit['strand'], frame=hit['frame'], aa_start=hit['aa_start'], aa_end=hit['aa_end'])
    res['upstream_atg_nt'] = start_nt
    res['stop_nt'] = stop_nt
    if start_nt is not None and stop_nt is not None and stop_nt > start_nt:
        orf = s[start_nt:stop_nt+3]
        res['orf_nt'] = orf
        res['orf_len_nt'] = len(orf)
        res['orf_aa_with_stop'] = translate(orf, 0)
        res['orf_aa'] = res['orf_aa_with_stop'].rstrip('*')
        res['n_codons'] = len(orf)//3 - 1
        res['internal_stops'] = res['orf_aa_with_stop'][:-1].count('*')
        res['start_codon'] = orf[:3]; res['stop_codon'] = orf[-3:]
        # compare peptide (aligned region) to human
        res['aln_ident'] = hit['ident']; res['aln_len'] = hit['aln_len']
        res['aln_q'] = hit['aln_q']; res['aln_t'] = hit['aln_t']
    return res
