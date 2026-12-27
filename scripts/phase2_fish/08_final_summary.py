"""Step 8: build the final per-record classification (with strand-of-hit), recompute summary tables,
and extract the verbatim claims from the conjecture HTML."""
import json, os, sys, re, math, statistics
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__)); BASE = os.path.dirname(HERE)
sys.path.insert(0, HERE)

rows = json.load(open(os.path.join(BASE, 'results/fish_orf_table.json')))
scan = json.load(open(os.path.join(BASE, 'results/ncbi_gene_scan.json')))
wide = json.load(open(os.path.join(BASE, 'results/ncbi_gene_scan_wide.json')))

# attach hit strand and sense/antisense flag
for r in rows:
    g = r['gene_id']
    hs = None
    if scan.get(g, {}).get('orf_found') and scan[g].get('hit'):
        hs = scan[g]['hit']['strand']
    elif wide.get(g, {}).get('orf_found') and wide[g].get('hit'):
        hs = wide[g]['hit']['strand']
    r['hit_strand_rel'] = hs
    r['sense'] = (hs == '+') if hs else None
    # final class
    if r.get('orf_class') == 'intact42': r['final_class'] = 'intact42'
    elif r.get('orf_class') == 'disrupted':
        if r['aln_len'] >= 20 and r['aln_ident'] / r['aln_len'] >= 0.5: r['final_class'] = 'ortholog_like_disrupted'
        elif hs == '+': r['final_class'] = 'weak_sense'
        else: r['final_class'] = 'weak_antisense'
    elif r.get('orf_class') == 'absent': r['final_class'] = 'no_hit'
    else: r['final_class'] = 'error'

json.dump(rows, open(os.path.join(BASE, 'results/fish_orf_table_final.json'), 'w'), ensure_ascii=False, indent=0)
import csv
cols = list(rows[0].keys())
with open(os.path.join(BASE, 'results/fish_orf_table_final.csv'), 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=cols, extrasaction='ignore'); w.writeheader()
    for r in rows:
        q = {k: (v if not isinstance(v, (list, dict)) else json.dumps(v, ensure_ascii=False)) for k, v in r.items()}
        w.writerow(q)

cls = Counter(r['final_class'] for r in rows)
print('final classes', cls)

# ---- composition by order ----
byord = defaultdict(Counter)
for r in rows: byord[r['order']][r['final_class']] += 1

# ---- intact42 distance stats ----
d = [r['dist_orf_stop_to_dhrsx_5end'] for r in rows if r['final_class'] == 'intact42' and r.get('dist_orf_stop_to_dhrsx_5end') is not None]
dist_stats = dict(n=len(d), median=statistics.median(d), q25=statistics.quantiles(d, n=4)[0], q75=statistics.quantiles(d, n=4)[2],
                  min=min(d), max=max(d), n_inside_exon1=sum(1 for x in d if x < 0), n_0_5kb=sum(1 for x in d if 0 <= x < 5000), n_5_60kb=sum(1 for x in d if 5000 <= x < 60000))

# ---- coverage stats ----
cov_intact = [r['dhrsx_coverage'] for r in rows if r['final_class'] == 'intact42' and r.get('dhrsx_coverage') is not None]
cov_other_sense = [r['dhrsx_coverage'] for r in rows if r['final_class'] in ('weak_sense', 'ortholog_like_disrupted') and r.get('dhrsx_coverage') is not None]
cov_anti = [r['dhrsx_coverage'] for r in rows if r['final_class'] == 'weak_antisense' and r.get('dhrsx_coverage') is not None]

# ---- Fisher: intact42 x (coverage>=0.4) among all records with coverage (same as 07) ----
def fisher(a, b, c, d, alt='greater'):
    n = a + b + c + d; r1 = a + b; c1 = a + c
    lo = max(0, c1 - (n - r1)); hi = min(r1, c1)
    den = math.comb(n, c1)
    if alt == 'greater':
        num = sum(math.comb(r1, x) * math.comb(n - r1, c1 - x) for x in range(a, hi + 1))
    else:
        po = math.comb(r1, a) * math.comb(n - r1, c1 - a) / den
        num = sum(math.comb(r1, x) * math.comb(n - r1, c1 - x) for x in range(lo, hi + 1)
                  if math.comb(r1, x) * math.comb(n - r1, c1 - x) / den <= po + 1e-12)
    return num / den

covrows = [r for r in rows if r.get('dhrsx_coverage') is not None]
a = sum(1 for r in covrows if r['final_class'] == 'intact42' and r['dhrsx_coverage'] >= 0.4)
b = sum(1 for r in covrows if r['final_class'] != 'intact42' and r['dhrsx_coverage'] >= 0.4)
c = sum(1 for r in covrows if r['final_class'] == 'intact42' and r['dhrsx_coverage'] < 0.4)
d2 = sum(1 for r in covrows if r['final_class'] != 'intact42' and r['dhrsx_coverage'] < 0.4)

# Fisher among sense-strand hits only: intact42 vs disrupted(ortholog_like + weak_sense) x cov>=0.4
sense_rows = [r for r in covrows if r['sense']]
a2 = sum(1 for r in sense_rows if r['final_class'] == 'intact42' and r['dhrsx_coverage'] >= 0.4)
b2 = sum(1 for r in sense_rows if r['final_class'] != 'intact42' and r['dhrsx_coverage'] >= 0.4)
c2 = sum(1 for r in sense_rows if r['final_class'] == 'intact42' and r['dhrsx_coverage'] < 0.4)
d3 = sum(1 for r in sense_rows if r['final_class'] != 'intact42' and r['dhrsx_coverage'] < 0.4)

# ---- GC3 of intact42 ORFs vs human ----
def gc3(nt):
    codons = [nt[i:i+3] for i in range(0, len(nt) - 3, 3)]
    g = sum(1 for c in codons if c[2] in 'GC')
    return g / len(codons)
human = ''.join(l.strip() for l in open(os.path.join(BASE, '../data/ortholog_zebrafish_xenopus_orf.json')))  # not used
HUMAN_ORF = 'ATGCAGTCTCTCATCTCGCCGGTGACCAAGGCGATCCTGGTGGCCCTCTTCATCTTCGCCATCCTCCTCATCCTCTACGTGATCCTCTGGTACATCTGCCGCGATGTGGACTGTGACCACGGCATCTGA'
g3_h = gc3(HUMAN_ORF)
g3_fish = [gc3(r['orf_nt_from_M1']) for r in rows if r['final_class'] == 'intact42' and r.get('orf_nt_from_M1')]

summary = dict(
    n_records=len(rows),
    final_class_counts=dict(cls),
    n_species=len(set(r['species'] for r in rows)),
    n_orders=len(set(r['order'] for r in rows)),
    coverage=dict(n_intact42=len(cov_intact), intact42_min=min(cov_intact), intact42_median=statistics.median(cov_intact),
                  n_other_sense=len(cov_other_sense), other_sense_median=statistics.median(cov_other_sense) if cov_other_sense else None,
                  n_antisense=len(cov_anti), antisense_lt04=sum(1 for x in cov_anti if x < 0.4)),
    table_2x2_all=dict(a_intact_cov_ge04=a, b_other_cov_ge04=b, c_intact_cov_lt04=c, d_other_cov_lt04=d2),
    fisher_all_one_sided=fisher(a, b, c, d2, 'greater'), fisher_all_two_sided=fisher(a, b, c, d2, 'two'),
    table_2x2_sense_only=dict(a_intact_cov_ge04=a2, b_other_cov_ge04=b2, c_intact_cov_lt04=c2, d_other_cov_lt04=d3),
    dist_orf_stop_to_dhrsx_5end=dist_stats,
    gc3_human=round(g3_h, 3), gc3_fish_median=round(statistics.median(g3_fish), 3), gc3_fish_range=[round(min(g3_fish), 3), round(max(g3_fish), 3)],
    order_table={o: dict(c) for o, c in sorted(byord.items(), key=lambda x: -sum(x[1].values()))},
)
json.dump(summary, open(os.path.join(BASE, 'results/final_summary.json'), 'w'), indent=1, ensure_ascii=False)
print(json.dumps({k: v for k, v in summary.items() if k != 'order_table'}, indent=1, ensure_ascii=False))
