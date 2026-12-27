"""Step 5: re-analyse each ORF hit from cached upstream sequences into a clean per-species table.
Defines:
  intact42 : alignment starts at human M1 (ATG), no internal stop, exactly 42 codons before the in-frame stop.
  aa_identity, aa_diffs (aligned columns where both residues present), orf peptide, etc.
Output: results/fish_orf_table.json (list) and CSV."""
import json, os, sys, csv
HERE = os.path.dirname(os.path.abspath(__file__)); BASE = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from orf_scan import translate, rc, HUMAN_PEPTIDE, HUMAN_ORF_NT, CODON
import importlib.util
spec = importlib.util.spec_from_file_location('m', os.path.join(HERE, '04_fetch_scan_ncbi.py'))
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)

scan = json.load(open(os.path.join(BASE, 'results/ncbi_gene_scan.json')))
survey = json.load(open(os.path.join(BASE, 'results/ncbi_dhrsx_gene_survey.json')))
wide_path = os.path.join(BASE, 'results/ncbi_gene_scan_wide.json')
if os.path.exists(wide_path):
    wide = json.load(open(wide_path))
    for gid, w in wide.items():
        if gid in scan and not scan[gid].get('orf_found') and w.get('orf_found'):
            v2 = dict(scan[gid])
            v2.update({k: w[k] for k in ('window', 'hit', 'orf', 'orf_partial', 'orf_genomic', 'dist_orf_stop_to_dhrsx_5end', 'downstream', 'dhrsx_downstream', 'n_hits') if k in w})
            v2['orf_found'] = True; v2['wide_scan'] = True
            scan[gid] = v2
tax = json.load(open(os.path.join(BASE, 'results/ncbi_gene_taxonomy.json')))

def parse_align(q, t):
    """Return list of (q_pos0, q_char, t_char) for aligned columns."""
    cols = []; qp = 0
    for qc, tc in zip(q, t):
        if qc != '-':
            cols.append((qp, qc, tc)); qp += 1
    return cols

rows = []
for gid, v in scan.items():
    org = v.get('organism')
    if not isinstance(org, dict): continue
    s = survey.get(gid, {})
    row = {'gene_id': gid, 'species': org.get('scientificname'), 'taxid': org.get('taxid'),
           'common': org.get('commonname'), 'acc': v.get('acc'), 'strand': v.get('strand'),
           'chrloc': v.get('chrloc'), 'gene_start': v.get('low'), 'gene_end': v.get('high'),
           'exoncount': s.get('exoncount'), 'description': v.get('description'),
           'error': v.get('error'), 'orf_found': bool(v.get('orf_found')), 'wide_scan': bool(v.get('wide_scan'))}
    lin = tax.get(str(org.get('taxid')), '')
    parts = [p for p in lin.split('; ') if p]
    row['lineage_last'] = parts[-1] if parts else ''
    # find a coarse clade label: last of a set of known order-level names from lineage
    order_hint = None
    for p in reversed(parts):
        if p in ('Perciformes','Cichliformes','Syngnathiformes','Labriformes','Gobiiformes','Blenniiformes','Pleuronectiformes',
                 'Tetraodontiformes','Cypriniformes','Characiformes','Siluriformes','Gymnotiformes','Salmoniformes','Esociformes',
                 'Gadiformes','Anguilliformes','Osteoglossiformes','Clupeiformes','Atheriniformes','Cyprinodontiformes','Beloniformes',
                 'Scorpaeniformes','Moroniformes','Acarangiformes','Carangiformes','Scombriformes','Spariformes','Acanthuriformes',
                 'Centrarchiformes','Notacanthiformes','Myctophiformes','Stomiiformes','Aulopiformes','Beryciformes','Holocentriformes',
                 'Kurtiformes','Gerreiformes','Mugiliformes','Synbranchiformes','Anabantiformes','Channiformes','Mastacembeliformes',
                 'Polypteriformes','Lepisosteiformes','Acipenseriformes','Petromyzontiformes','Myxiniformes','Coelacanthiformes',
                 'Chimaeriformes','Squaliformes','Carcharhiniformes','Rajiformes','Gonorynchiformes','Alepocephaliformes','Argentiniformes',
                 'Galaxiiformes','Osmeriformes','Percopsiformes','Batrachoidiformes','Lophiiformes','Ophidiiformes','Siganiformes'):
            order_hint = p; break
    # some lineage leaves are suborders like 'Pseudocrenilabrinae' (cichlids) - mark as cichlid
    if order_hint is None:
        if 'Pseudocrenilabrinae' in lin or 'Haplochromini' in lin: order_hint = 'Cichliformes'
        elif 'Syngnathidae' in lin: order_hint = 'Syngnathiformes'
        elif 'Poeciliidae' in lin or 'Fundulidae' in lin or 'Adrianichthyidae' in lin or 'Aplocheilidae' in lin: order_hint = 'Cyprinodontiformes'
        elif 'Notothenioidei' in lin: order_hint = 'Perciformes'
        elif 'Leuciscidae' in lin or 'Cyprinidae' in lin or 'Danionidae' in lin or 'Xenocyprididae' in lin or 'Cobitidae' in lin: order_hint = 'Cypriniformes'
        elif 'Salmonidae' in lin: order_hint = 'Salmoniformes'
        elif 'Gadoidei' in lin: order_hint = 'Gadiformes'
        elif 'Clupeidae' in lin: order_hint = 'Clupeiformes'
        elif 'Scombrinae' in lin: order_hint = 'Scombriformes'
        elif 'Epinephelinae' in lin: order_hint = 'Perciformes'
        elif 'Gasterosteales' in lin: order_hint = 'Scorpaeniformes'
        elif 'Siluroidei' in lin or 'Siluriformes' in lin: order_hint = 'Siluriformes'
        elif 'Characoidei' in lin: order_hint = 'Characiformes'
        elif 'Probably' in lin: pass
    row['order'] = order_hint or row['lineage_last']
    if not v.get('orf_found'):
        row['orf_class'] = 'absent' if not v.get('error') else 'error'
        if v.get('dhrsx_downstream'): row['dhrsx_coverage'] = v['dhrsx_downstream']['coverage']
        rows.append(row); continue
    # reload the upstream window from cache
    w = v['window']; seq, info = m.efetch_region(v['acc'], w['start'], w['stop'])
    if seq is None:
        row['orf_class'] = 'reload_failed'; rows.append(row); continue
    seqT = seq if v['strand'] == '+' else rc(seq)
    hit = v['hit']; hstr = hit['strand']
    ss = seqT if hstr == '+' else rc(seqT)
    aa = translate(ss, hit['frame'])
    q, t = hit['aln_q'], hit['aln_t']
    cols = parse_align(q, t)
    qpos = [c[0] for c in cols]
    # leading gaps in alignment = query residues before alignment start
    lead_gap = 0
    for qc in q:
        if qc == '-': lead_gap += 1
        else: break
    trail_gap = 0
    for qc in reversed(q):
        if qc == '-': trail_gap += 1
        else: break
    aln_q_span = (lead_gap, 42 - trail_gap)  # human positions (0-based) covered
    # target index in `aa` of query position 0 (human M1) IF aligned
    aa_start = hit['aa_start']
    # columns: the first aligned target residue is at index aa_start
    # map query pos -> target index
    q2t = {}
    ti = aa_start
    for qc, tc in zip(q, t):
        if tc != '-':
            if qc != '-': q2t[len(q2t) if False else None] = None
    # simpler: walk alignment
    qp = 0; tp = aa_start; qpos_to_tidx = {}
    for qc, tc in zip(q, t):
        if qc != '-':
            if tc != '-': qpos_to_tidx[qp] = tp
            qp += 1
        if tc != '-': tp += 1
    # aligned differences
    diffs = []
    for qc, tc in zip(q, t):
        pass
    qp = 0
    for qc, tc in zip(q, t):
        if qc == '-':
            continue
        if tc == '-':
            diffs.append((qp + 1, qc, '-'))
        elif qc != tc:
            diffs.append((qp + 1, qc, tc))
        qp += 1
    row['aln_query_span'] = aln_q_span
    row['aln_ident'] = hit['ident']; row['aln_len'] = hit['aln_len']
    row['aln_q'] = q; row['aln_t'] = t
    row['aa_diffs'] = diffs
    row['aa_diff_count'] = sum(1 for d in diffs if d[2] != '-')
    row['aa_identity_aligned'] = round(hit['ident'] / max(1, hit['aln_len']), 4)
    # ORF from human M1 codon if alignment covers M1 and alignment has ATG there
    if 0 in qpos_to_tidx:
        tidx = qpos_to_tidx[0]
        # walk to stop in frame
        pep = []; stops_after = 0; k = tidx
        while k < len(aa) and aa[k] != '*' and len(pep) < 200:
            pep.append(aa[k]); k += 1
        pep = ''.join(pep)
        has_stop = (k < len(aa) and aa[k] == '*')
        row['orf_from_M1_len'] = len(pep)
        row['orf_from_M1_peptide'] = pep
        row['orf_from_M1_has_stop'] = has_stop
        row['orf_from_M1_starts_M'] = (aa[tidx] == 'M')
        row['orf_from_M1_internal_stops'] = pep.count('*')
        row['orf_class'] = ('intact42' if (row['orf_from_M1_starts_M'] and has_stop and len(pep) == 42 and pep.count('*') == 0)
                            else ('variant42' if (row['orf_from_M1_starts_M'] and has_stop and len(pep) == 42) else 'disrupted'))
        # nucleotide ORF (from codon at tidx to stop inclusive)
        # genomic transcript orientation position of aa index tidx:
        nt0 = hit['frame'] + tidx * 3
        nt1 = nt0 + 3 * len(pep) + (3 if has_stop else 0)
        orf_nt_seq = ss[nt0:nt1]
        row['orf_nt_from_M1'] = orf_nt_seq
        row['orf_nt_len'] = len(orf_nt_seq)
        # nt diffs by codon position vs human ORF (if same length 129)
        if len(orf_nt_seq) == 129:
            cpos = [0, 0, 0]
            for i in range(129):
                if orf_nt_seq[i] != HUMAN_ORF_NT[i]:
                    cpos[i % 3] += 1
            row['nt_diff_by_codon_pos'] = cpos
            row['nt_diff_total'] = sum(cpos)
    else:
        row['orf_class'] = 'partial_no_M1'
        row['orf_from_M1_len'] = None
    d = v.get('dhrsx_downstream')
    if d: 
        row['dhrsx_coverage'] = d['coverage']; row['dhrsx_intervals'] = d['intervals']; row['dhrsx_n_alignments'] = d['n_alignments']
    row['dist_orf_stop_to_dhrsx_5end'] = v.get('dist_orf_stop_to_dhrsx_5end')
    row['downstream_len'] = v.get('downstream', {}).get('len')
    rows.append(row)

json.dump(rows, open(os.path.join(BASE, 'results/fish_orf_table.json'), 'w'), ensure_ascii=False, indent=0)
cols = ['gene_id','species','common','order','acc','strand','orf_found','orf_class','aln_query_span','aln_ident','aln_len',
        'aa_identity_aligned','aa_diff_count','orf_from_M1_len','orf_from_M1_peptide','orf_from_M1_internal_stops',
        'nt_diff_total','nt_diff_by_codon_pos','dhrsx_coverage','dist_orf_stop_to_dhrsx_5end','downstream_len','error']
with open(os.path.join(BASE, 'results/fish_orf_table.csv'), 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=cols, extrasaction='ignore'); w.writeheader()
    for r in rows: w.writerow(r)
from collections import Counter
print('rows', len(rows))
print(Counter(r.get('orf_class') for r in rows))
print(Counter((r.get('orf_class'), (r.get('dhrsx_coverage', 0) or 0) >= 0.4) for r in rows).most_common(20))
