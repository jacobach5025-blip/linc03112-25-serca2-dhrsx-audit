"""Step 6: for NCBI records with no ORF hit in the 60 kb upstream window, rescan a wider 200 kb upstream
window (transcript orientation). If a hit is found, also fetch 400 kb downstream and score DHRSX coverage.
Output: results/ncbi_gene_scan_wide.json"""
import json, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); BASE = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from orf_scan import scan_window, analyse_orf, rc
import importlib.util
spec = importlib.util.spec_from_file_location('m', os.path.join(HERE, '04_fetch_scan_ncbi.py'))
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)

OUT = os.path.join(BASE, 'results/ncbi_gene_scan_wide.json')
scan = json.load(open(os.path.join(BASE, 'results/ncbi_gene_scan.json')))
survey = json.load(open(os.path.join(BASE, 'results/ncbi_dhrsx_gene_survey.json')))
res = json.load(open(OUT)) if os.path.exists(OUT) else {}
budget = float(sys.argv[1]) if len(sys.argv) > 1 else 250
t0 = time.time()

def process_wide(gid, rec, W=200000):
    acc = rec.get('chraccver'); cs = rec.get('chrstart'); ce = rec.get('chrstop')
    if not acc or cs in (None, '') or ce in (None, ''): return {'gene_id': gid, 'error': 'no_coords'}
    cs = int(cs); ce = int(ce)
    strand = '+' if cs < ce else '-'
    low, high = min(cs, ce), max(cs, ce)
    if strand == '+': w_start = low - W; w_stop = low + 1500
    else: w_start = high - 1500; w_stop = high + W
    seq, info = m.efetch_region(acc, w_start, w_stop)
    if seq is None: return {'gene_id': gid, 'error': 'efetch_failed'}
    w_start, w_stop = info['start'], info['stop']
    seqT = seq if strand == '+' else rc(seq)
    Lw = len(seqT)
    hits = scan_window(seqT, min_ident=12)
    out = {'gene_id': gid, 'strand': strand, 'window': {'start': w_start, 'stop': w_stop, 'len': Lw}, 'n_hits': len(hits), 'orf_found': bool(hits)}
    if not hits: return out
    h = hits[0]; r = analyse_orf(seqT, h)
    out['hit'] = {k: h[k] for k in ('strand', 'frame', 'score', 'ident', 'aln_len', 'aln_q', 'aln_t', 'aa_start', 'aa_end', 'g_start', 'g_end')}
    out['orf'] = {k: r.get(k) for k in ('n_codons', 'start_codon', 'stop_codon', 'internal_stops', 'orf_aa', 'orf_aa_with_stop', 'orf_len_nt', 'orf_nt')}
    if h['strand'] == '+':
        orf_t_start = r['upstream_atg_nt'] if r['upstream_atg_nt'] is not None else h['g_start']
        orf_t_end = (r['stop_nt'] + 2) if r['stop_nt'] is not None else h['g_end']
    else:
        orf_t_start = Lw - 1 - ((r['stop_nt'] + 2) if r['stop_nt'] is not None else h['g_end'])
        orf_t_end = Lw - 1 - (r['upstream_atg_nt'] if r['upstream_atg_nt'] is not None else h['g_start'])
    out['orf_partial'] = (r['upstream_atg_nt'] is None or r['stop_nt'] is None)
    def t2g(i): return (w_start + i) if strand == '+' else (w_stop - i)
    g5 = t2g(orf_t_start); g3 = t2g(orf_t_end)
    orf_dir = '+' if ((h['strand'] == '+') == (strand == '+')) else '-'
    out['orf_genomic'] = {'five_prime': g5, 'three_prime': g3, 'orf_strand_genomic': orf_dir}
    out['dist_orf_stop_to_dhrsx_5end'] = (low - g3) if strand == '+' else (g3 - high)
    DOWN = 400000
    if orf_dir == '+': d_start = g3 + 1; d_stop = g3 + DOWN
    else: d_start = g3 - DOWN; d_stop = g3 - 1
    dseq, dinfo = m.efetch_region(acc, d_start, d_stop)
    if dseq is None: out['error'] = 'efetch_downstream_failed'; return out
    if orf_dir == '-': dseq = rc(dseq)
    out['downstream'] = {'start': dinfo['start'], 'stop': dinfo['stop'], 'len': len(dseq)}
    out['dhrsx_downstream'] = m.scan_dhrsx_homology(dseq)
    return out

todo = [g for g, v in scan.items() if not v.get('orf_found') and not v.get('error') and g not in res]
print('todo', len(todo), flush=True)
for gid in todo:
    if time.time() - t0 > budget: break
    rec = survey[gid]
    try: out = process_wide(gid, rec)
    except Exception as e: out = {'gene_id': gid, 'error': 'exception: ' + str(e)[:200]}
    res[gid] = out
    json.dump(res, open(OUT, 'w'), ensure_ascii=False)
    o = rec.get('organism'); nm = o.get('scientificname') if isinstance(o, dict) else o
    print(gid, nm, out.get('error') or out.get('n_hits'), round(time.time() - t0, 1), flush=True)
print('saved', len(res), flush=True)
