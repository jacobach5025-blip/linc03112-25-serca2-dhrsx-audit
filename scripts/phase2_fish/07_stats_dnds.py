"""Step 7: summary statistics, Fisher exact tests, within-order permutation, and Nei-Gojobori dN/dS
for congeneric pairs of intact 42-codon ORFs. Outputs: results/summary_stats.json, results/dnds_congeneric_pairs.csv."""
import json, os, sys, math, random, itertools, csv
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__)); BASE = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from orf_scan import translate, HUMAN_PEPTIDE, HUMAN_ORF_NT

rows = json.load(open(os.path.join(BASE, 'results/fish_orf_table.json')))

def classify(r):
    if r.get('orf_class') == 'intact42': return 'intact42'
    if r.get('orf_class') == 'disrupted' and r['aln_len'] >= 20 and r['aln_ident'] / r['aln_len'] >= 0.5: return 'ortholog_like_disrupted'
    if r.get('orf_class') == 'disrupted': return 'weak_hit'
    if r.get('orf_class') == 'absent': return 'no_hit'
    return 'error'
for r in rows: r['final_class'] = classify(r)

n_tot = len(rows)
cnt = Counter(r['final_class'] for r in rows)

# ---------- 1. species-level 2x2: intact42 x dhrsx coverage (>=0.4) ----------
cov_rows = [r for r in rows if r.get('dhrsx_coverage') is not None]
a = sum(1 for r in cov_rows if r['final_class'] == 'intact42' and r['dhrsx_coverage'] >= 0.4)
b = sum(1 for r in cov_rows if r['final_class'] != 'intact42' and r['dhrsx_coverage'] >= 0.4)
c = sum(1 for r in cov_rows if r['final_class'] == 'intact42' and r['dhrsx_coverage'] < 0.4)
d = sum(1 for r in cov_rows if r['final_class'] != 'intact42' and r['dhrsx_coverage'] < 0.4)

def fisher_exact(a, b, c, d, alternative='greater'):
    # one-sided: P(X >= a) hypergeometric with margins
    n = a + b + c + d; r1 = a + b; c1 = a + c
    lo = max(0, c1 - (n - r1)); hi = min(r1, c1)
    denom = math.comb(n, c1)
    if alternative == 'greater':
        num = sum(math.comb(r1, x) * math.comb(n - r1, c1 - x) for x in range(a, hi + 1))
    elif alternative == 'less':
        num = sum(math.comb(r1, x) * math.comb(n - r1, c1 - x) for x in range(lo, a + 1))
    else:
        # two-sided: sum of outcomes with prob <= observed
        p_obs = math.comb(r1, a) * math.comb(n - r1, c1 - a) / denom
        num = 0
        for x in range(lo, hi + 1):
            p = math.comb(r1, x) * math.comb(n - r1, c1 - x) / denom
            if p <= p_obs + 1e-12: num += p * denom
    return num / denom

p_one = fisher_exact(a, b, c, d, 'greater')
p_two = fisher_exact(a, b, c, d, 'two-sided')

# ---------- 2. within-order permutation test ----------
def T_stat(rows_sub):
    g = [r for r in rows_sub if r['dhrsx_coverage'] >= 0.4]; l = [r for r in rows_sub if r['dhrsx_coverage'] < 0.4]
    if not g or not l: return None
    return sum(1 for r in g if r['final_class'] == 'intact42') / len(g) - sum(1 for r in l if r['final_class'] == 'intact42') / len(l)

T_obs = T_stat(cov_rows)
random.seed(20261227)
orders = defaultdict(list)
for r in cov_rows: orders[r['order']].append(r)
perm_within = []; perm_global = []
for _ in range(5000):
    # within-order label shuffle: shuffle dhrsx status among records of the same order
    sim = []
    for o, rs in orders.items():
        labels = [r['dhrsx_coverage'] >= 0.4 for r in rs]
        random.shuffle(labels)
        for r, lab in zip(rs, labels):
            rr = dict(r); rr['dhrsx_coverage'] = 0.4 if lab else 0.0
            sim.append(rr)
    t = T_stat(sim)
    if t is not None: perm_within.append(t)
    # global shuffle
    labels = [r['dhrsx_coverage'] >= 0.4 for r in cov_rows]; random.shuffle(labels)
    sim2 = [dict(r, dhrsx_coverage=(0.4 if lab else 0.0)) for r, lab in zip(cov_rows, labels)]
    t2 = T_stat(sim2)
    if t2 is not None: perm_global.append(t2)

p_perm_global = (sum(1 for x in perm_global if x >= T_obs) + 1) / (len(perm_global) + 1)
p_perm_within = (sum(1 for x in perm_within if x >= T_obs) + 1) / (len(perm_within) + 1)

# ---------- 3. clade-level (order-level) summary ----------
order_tab = defaultdict(Counter)
for r in rows: order_tab[r['order']][r['final_class']] += 1
# independent-clade view: count orders in which intact42 is majority vs not
orders_intact = [o for o, c in order_tab.items() if c['intact42'] >= 1 and sum(c.values()) >= 3]
orders_nointact = [o for o, c in order_tab.items() if c['intact42'] == 0 and sum(c.values()) >= 3]
multi_rec_orders = [o for o, c in order_tab.items() if sum(c.values()) >= 3]

# ---------- 4. dN/dS (Nei-Gojobori 1986, Jukes-Cantor correction) ----------
CODON = {}
bases = 'TCAG'
AAS = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
k = 0
for b1 in bases:
    for b2 in bases:
        for b3 in bases:
            CODON[b1 + b2 + b3] = AAS[k]; k += 1

def syn_sites(codon):
    aa = CODON[codon]; s = 0.0
    for pos in range(3):
        for nt in 'TCAG':
            if nt == codon[pos]: continue
            c2 = codon[:pos] + nt + codon[pos+1:]
            if CODON[c2] == aa: s += 1/3
    return s  # synonymous sites in this codon (0..3)

def ng86(seq1, seq2):
    """Nei-Gojobori with pathway averaging; returns (Sd, Nd, S, N, dN, dS)."""
    assert len(seq1) == len(seq2) and len(seq1) % 3 == 0
    Sd = Nd = 0.0; S = N = 0.0
    for i in range(0, len(seq1), 3):
        c1 = seq1[i:i+3]; c2 = seq2[i:i+3]
        s1 = syn_sites(c1); s2 = syn_sites(c2)
        S += (s1 + s2) / 2; N += 3 - (s1 + s2) / 2
        diffs = [p for p in range(3) if c1[p] != c2[p]]
        if not diffs: continue
        # enumerate pathways
        paths = list(itertools.permutations(diffs))
        sd_path = []; nd_path = []
        for path in paths:
            cur = list(c1); sd = 0; nd = 0; ok = True
            for p in path:
                nxt = list(cur); nxt[p] = c2[p]; nxt = ''.join(nxt)
                a1 = CODON[''.join(cur)]; a2 = CODON[nxt]
                if a2 == '*': ok = False  # through stop: count as nonsyn
                if a1 == a2: sd += 1
                else: nd += 1
                cur = nxt
            sd_path.append(sd); nd_path.append(nd)
        Sd += sum(sd_path) / len(paths); Nd += sum(nd_path) / len(paths)
    pS = Sd / S if S else float('nan'); pN = Nd / N if N else float('nan')
    def jc(p):
        if p >= 0.75: return float('nan')
        return -0.75 * math.log(1 - 4/3 * p) if p > 0 else 0.0
    return dict(Sd=round(Sd, 3), Nd=round(Nd, 3), S=round(S, 2), N=round(N, 2), pS=round(pS, 4), pN=round(pN, 4),
                dS=round(jc(pS), 4), dN=round(jc(pN), 4))

rows_intact = [r for r in rows if r['final_class'] == 'intact42' and r.get('orf_nt_from_M1') and len(r['orf_nt_from_M1']) == 129]
byg = defaultdict(list)
for r in rows_intact: byg[r['species'].split()[0]].append(r)
pairs = []
for g, rs in byg.items():
    if len(rs) < 2: continue
    for r1, r2 in itertools.combinations(rs, 2):
        s1 = r1['orf_nt_from_M1'][:126]; s2 = r2['orf_nt_from_M1'][:126]  # 42 sense codons
        if len(s1) != 126 or len(s2) != 126: continue
        ng = ng86(s1, s2)
        aa1 = r1['orf_from_M1_peptide']; aa2 = r2['orf_from_M1_peptide']
        aad = sum(1 for x, y in zip(aa1, aa2) if x != y) if len(aa1) == len(aa2) else None
        ntd = sum(1 for x, y in zip(s1, s2) if x != y)
        ntd_cpos = [sum(1 for i in range(0, 126, 3) if s1[i+p] != s2[i+p]) for p in range(3)]
        pairs.append(dict(genus=g, sp1=r1['species'], sp2=r2['species'], n_aa_diff=aad, n_nt_diff=ntd,
                          nt_diff_codon_pos=ntd_cpos, **ng,
                          dnds=(round(ng['dN']/ng['dS'], 3) if ng['dS'] and ng['dS'] > 0 else None)))

with open(os.path.join(BASE, 'results/dnds_congeneric_pairs.csv'), 'w', newline='') as f:
    keys = ['genus', 'sp1', 'sp2', 'n_aa_diff', 'n_nt_diff', 'nt_diff_codon_pos', 'Sd', 'Nd', 'S', 'N', 'pS', 'pN', 'dS', 'dN', 'dnds']
    w = csv.DictWriter(f, fieldnames=keys); w.writeheader()
    for p in pairs:
        q = dict(p); q['nt_diff_codon_pos'] = '/'.join(map(str, p['nt_diff_codon_pos'])); w.writerow(q)
json.dump(pairs, open(os.path.join(BASE, 'results/dnds_congeneric_pairs.json'), 'w'), indent=1)

# human vs each intact42 ORF (nt): count differences and dS/dN vs human
human_codons = HUMAN_ORF_NT[:126]
hum_stats = []
for r in rows_intact:
    s = r['orf_nt_from_M1'][:126]
    ng = ng86(human_codons, s)
    aad = sum(1 for x, y in zip(HUMAN_PEPTIDE, r['orf_from_M1_peptide']) if x != y)
    hum_stats.append(dict(species=r['species'], aa_diff=aad, nt_diff=sum(1 for x, y in zip(human_codons, s) if x != y), dN=ng['dN'], dS=ng['dS']))

summary = dict(
    n_records=n_tot,
    final_class_counts=dict(cnt),
    orders=len(order_tab),
    species_with_coverage=len(cov_rows),
    table_2x2={'cov>=0.4_intact42': a, 'cov>=0.4_other': b, 'cov<0.4_intact42': c, 'cov<0.4_other': d},
    fisher_one_sided_p=p_one, fisher_two_sided_p=p_two,
    T_observed=round(T_obs, 4), perm_global_p=p_perm_global, perm_within_order_p=p_perm_within,
    n_orders_with_data=len(order_tab),
    n_orders_intact_majority=len(orders_intact), n_orders_no_intact=len(orders_nointact),
    intact42_aa_diff_vs_human=dict(Counter(r['aa_diff_count'] for r in rows if r['final_class'] == 'intact42')),
    intact42_exact_fraction=round(sum(1 for r in rows if r['final_class'] == 'intact42' and r['aa_diff_count'] == 0) / max(1, cnt['intact42']), 4),
    congeneric_pairs_n=len(pairs),
    congeneric_pairs_aa_diff_sum=sum((p['n_aa_diff'] or 0) for p in pairs),
    congeneric_pairs_dnds_values=[p['dnds'] for p in pairs],
    human_vs_intact_median_dN=None, human_vs_intact_median_dS=None,
)
import statistics
dv = [h['dN'] for h in hum_stats if h['dN'] == h['dN']]
ds = [h['dS'] for h in hum_stats if h['dS'] == h['dS']]
summary['human_vs_intact_median_dN'] = round(statistics.median(dv), 4) if dv else None
summary['human_vs_intact_median_dS'] = round(statistics.median(ds), 4) if ds else None
json.dump(summary, open(os.path.join(BASE, 'results/summary_stats.json'), 'w'), indent=1, ensure_ascii=False)
json.dump(hum_stats, open(os.path.join(BASE, 'results/human_vs_intact_orf.json'), 'w'), indent=1)

print(json.dumps(summary, indent=1, ensure_ascii=False)[:2000])
print('\nTop congeneric pairs by dN/dS:')
for p in sorted([p for p in pairs if p['dnds'] is not None], key=lambda x: -x['dnds'])[:15]:
    print(p['sp1'], 'vs', p['sp2'], 'aa_diff', p['n_aa_diff'], 'nt', p['n_nt_diff'], 'dN', p['dN'], 'dS', p['dS'], 'dN/dS', p['dnds'])
