"""Step 4: NCBI-centric scan of fish dhrsx loci.
For every fish dhrsx gene record (NCBI Gene, Actinopterygii):
  (a) fetch 60 kb upstream (transcript orientation) of the dhrsx 5' end, scan 6 frames for the 42-aa ORF;
  (b) for the best ORF hit, fetch 400 kb downstream of the ORF stop and measure DHRSX protein coverage
      (human DHRSX 330 aa, NP_660160.2) by local alignment in 6 frames.
Progressive checkpoint: results/ncbi_gene_scan.json. Raw regions cached under data/ncbi_regions/.
"""
import json, os, sys, time, gzip, urllib.request, urllib.error, hashlib

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from orf_scan import scan_window, analyse_orf, translate, rc, sw, HUMAN_PEPTIDE

REG_DIR = os.path.join(BASE, 'data', 'ncbi_regions')
os.makedirs(REG_DIR, exist_ok=True)
OUT = os.path.join(BASE, 'results', 'ncbi_gene_scan.json')
SURVEY = os.path.join(BASE, 'results', 'ncbi_dhrsx_gene_survey.json')

def read_fasta(txt):
    return ''.join(l.strip() for l in txt.split('\n') if l and not l.startswith('>'))

HUMAN_DHRSX = read_fasta(open(os.path.join(BASE, 'data/human_DHRSX_protein.fasta')).read())
assert len(HUMAN_DHRSX) == 330
DHX_KMERS6 = {HUMAN_DHRSX[i:i+6] for i in range(len(HUMAN_DHRSX)-5)}
DHX_KMERS5 = {HUMAN_DHRSX[i:i+5] for i in range(len(HUMAN_DHRSX)-4)}

def efetch_region(acc, start, stop, tries=4):
    """Return sequence string for 1-based inclusive [start, stop] on acc (cached). None on failure."""
    if start < 1: start = 1
    if stop < start: return None
    key = hashlib.sha1(f'{acc}:{start}-{stop}'.encode()).hexdigest()[:16]
    fn = os.path.join(REG_DIR, f'{key}.fa.gz')
    meta = fn + '.meta'
    if os.path.exists(fn) and os.path.exists(meta):
        info = json.load(open(meta))
        return read_fasta(gzip.open(fn, 'rt').read()), info
    url = ('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&rettype=fasta&retmode=text'
           f'&id={acc}&seq_start={start}&seq_stop={stop}')
    for attempt in range(tries):
        try:
            txt = urllib.request.urlopen(url, timeout=120).read().decode('utf-8', 'replace')
            if txt.startswith('>'):
                seq = read_fasta(txt)
                gzip.open(fn, 'wt').write(txt)
                info = {'acc': acc, 'start': start, 'stop': stop, 'len': len(seq), 'header': txt.split('\n')[0]}
                json.dump(info, open(meta, 'w'))
                return seq, info
            # error text
            if 'Cannot' in txt or 'Error' in txt or 'failed' in txt:
                time.sleep(1 + attempt); continue
            time.sleep(1 + attempt)
        except Exception:
            time.sleep(1 + attempt)
    return None, None

def scan_dhrsx_homology(downseq, query=HUMAN_DHRSX, min_ident_frac=0.25, min_alen=18):
    """Local-alignment coverage of query within downstream sequence (6 frames)."""
    L = len(query)
    covered = [False]*L
    details = []
    for strand, s in (('+', downseq), ('-', rc(downseq))):
        for f in range(3):
            aa = translate(s, f)
            if len(aa) < 20: continue
            for k, km in ((6, DHX_KMERS6), (5, DHX_KMERS5)):
                seeds = [i for i in range(len(aa)-k+1) if aa[i:i+k] in km]
                if not seeds: continue
                # cluster
                clusters = []; cur = [seeds[0]]
                for p in seeds[1:]:
                    if p - cur[-1] <= 80: cur.append(p)
                    else: clusters.append(cur); cur = [p]
                clusters.append(cur)
                for c in clusters:
                    if k == 5 and len(c) < 2: continue
                    w0 = max(0, c[0] - 50); w1 = min(len(aa), c[-1] + L + 50)
                    if w1 - w0 > 1200:  # too big: split around seeds
                        w1 = min(len(aa), c[0] + L + 60)
                    sub = aa[w0:w1]
                    r = sw(query, sub, min_score=30)
                    if not r: continue
                    alen = len(r['aln_q'])
                    ident = r['ident']
                    if alen >= min_alen and ident / max(1, alen) >= min_ident_frac:
                        for q in range(r['q_start'], r['q_end']):
                            covered[q] = True
                        details.append(dict(strand=strand, frame=f, q_start=r['q_start'], q_end=r['q_end'],
                                            ident=ident, alen=alen, score=r['score'],
                                            aa_start_global=w0 + r['t_start'], aa_end_global=w0 + r['t_end']))
    # merge query intervals
    intervals = []; s0 = None
    for i, c in enumerate(covered + [False]):
        if c and s0 is None: s0 = i
        if not c and s0 is not None:
            intervals.append([s0, i]); s0 = None
    cov = sum(covered)/L
    return dict(coverage=round(cov, 4), n_covered=int(sum(covered)), intervals=intervals, n_alignments=len(details),
                alignments=sorted(details, key=lambda d: -d['score'])[:12])

def process(gid, rec):
    acc = rec.get('chraccver'); cs = rec.get('chrstart'); ce = rec.get('chrstop')
    out = {'gene_id': gid, 'organism': rec.get('organism'), 'acc': acc, 'chrstart': cs, 'chrstop': ce,
           'chrloc': rec.get('chrloc'), 'description': rec.get('description')}
    if not acc or cs in (None, '') or ce in (None, ''):
        out['error'] = 'no_coords'; return out
    cs = int(cs); ce = int(ce)
    strand = '+' if cs < ce else '-'
    low, high = min(cs, ce), max(cs, ce)
    out['strand'] = strand; out['low'] = low; out['high'] = high
    WIN_UP = 60000; GENE_OVERHANG = 1500
    if strand == '+':
        w_start = low - WIN_UP; w_stop = low + GENE_OVERHANG
    else:
        w_start = high - GENE_OVERHANG; w_stop = high + WIN_UP
    seq, info = efetch_region(acc, w_start, w_stop)
    if seq is None:
        out['error'] = 'efetch_upstream_failed'; return out
    # re-anchor actual fetched range (clamped start)
    w_start = info['start']; w_stop = info['stop']
    seqT = seq if strand == '+' else rc(seq)   # transcript orientation
    Lw = len(seqT)
    def g2t(g):   # genomic 1-based -> seqT 0-based index
        return (g - w_start) if strand == '+' else (w_stop - g)
    def t2g(i):
        return (w_start + i) if strand == '+' else (w_stop - i)
    out['window'] = {'start': w_start, 'stop': w_stop, 'len': Lw}
    hits = scan_window(seqT)
    out['n_hits'] = len(hits)
    if not hits:
        out['orf_found'] = False; return out
    h = hits[0]
    r = analyse_orf(seqT, h)
    out['orf_found'] = True
    out['hit'] = {k: h[k] for k in ('strand', 'frame', 'score', 'ident', 'aln_len', 'aln_q', 'aln_t', 'aa_start', 'aa_end', 'g_start', 'g_end')}
    out['hit']['nt_offset_in_transcript'] = h['g_start']
    out['orf'] = {k: r.get(k) for k in ('n_codons', 'start_codon', 'stop_codon', 'internal_stops', 'orf_aa', 'orf_aa_with_stop', 'orf_len_nt', 'orf_nt')}
    # ORF coordinates in transcript orientation (seqT indices)
    if h['strand'] == '+':
        orf_t_start = r['upstream_atg_nt'] if r['upstream_atg_nt'] is not None else h['g_start']
        orf_t_end = (r['stop_nt'] + 2) if r['stop_nt'] is not None else h['g_end']   # inclusive
    else:
        orf_t_start = Lw - 1 - ((r['stop_nt'] + 2) if r['stop_nt'] is not None else h['g_end'])
        orf_t_end = Lw - 1 - (r['upstream_atg_nt'] if r['upstream_atg_nt'] is not None else h['g_start'])
    out['orf_partial'] = (r['upstream_atg_nt'] is None or r['stop_nt'] is None)
    out['orf_t'] = [orf_t_start, orf_t_end]
    # genomic coordinates of ORF 5' start and 3' stop end
    g5 = t2g(orf_t_start); g3 = t2g(orf_t_end)
    out['orf_genomic'] = {'five_prime': g5, 'three_prime': g3, 'orf_strand_genomic': ('+' if (h['strand'] == '+' and strand == '+') or (h['strand'] == '-' and strand == '-') else '-')}
    out['dist_orf_stop_to_dhrsx_5end'] = (low - g3) if strand == '+' else (g3 - high)
    # downstream 400 kb in ORF transcript orientation
    orf_dir_genomic = out['orf_genomic']['orf_strand_genomic']
    DOWN = 400000
    if orf_dir_genomic == '+':
        d_start = g3 + 1; d_stop = g3 + DOWN
    else:
        d_start = g3 - DOWN; d_stop = g3 - 1
    dseq, dinfo = efetch_region(acc, d_start, d_stop)
    if dseq is None:
        out['error'] = 'efetch_downstream_failed'; return out
    if orf_dir_genomic == '-':
        dseq = rc(dseq)
    out['downstream'] = {'start': dinfo['start'], 'stop': dinfo['stop'], 'len': len(dseq)}
    dh = scan_dhrsx_homology(dseq)
    out['dhrsx_downstream'] = dh
    return out

def main():
    budget = float(sys.argv[1]) if len(sys.argv) > 1 else 240
    survey = json.load(open(SURVEY))
    res = json.load(open(OUT)) if os.path.exists(OUT) else {}
    todo = [g for g in survey if g not in res or bool(res[g].get('error'))]
    t0 = time.time()
    print('todo', len(todo), 'of', len(survey), flush=True)
    for gid in todo:
        if time.time() - t0 > budget: break
        rec = survey[gid]
        try:
            out = process(gid, rec)
        except Exception as e:
            out = {'gene_id': gid, 'organism': rec.get('organism'), 'error': 'exception: ' + str(e)[:200]}
        res[gid] = out
        json.dump(res, open(OUT, 'w'), ensure_ascii=False)
        org = rec.get('organism'); org = org.get('scientificname') if isinstance(org, dict) else org
        print(gid, org, out.get('error') or ('ORF=%s' % out.get('orf_found')), round(time.time()-t0, 1), flush=True)
    print('saved', len(res), flush=True)

if __name__ == '__main__':
    main()
