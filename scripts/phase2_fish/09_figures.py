"""Step 9: 300-dpi figures for the fish dhrsx-loss audit."""
import json, os, sys
from collections import Counter, defaultdict
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.dirname(os.path.dirname(HERE))
RES = os.environ.get('FISH_RESULTS_DIR', os.path.join(PKG, 'results', 'phase2_fish'))
FIG = os.environ.get('FISH_FIG_DIR', os.path.join(PKG, 'figures'))
os.makedirs(FIG, exist_ok=True)
rows = json.load(open(os.path.join(RES, 'fish_orf_table_final.json')))
pairs = json.load(open(os.path.join(RES, 'dnds_congeneric_pairs.json')))
summ = json.load(open(os.path.join(RES, 'final_summary.json')))

COL = {'intact42': '#1b7837', 'ortholog_like_disrupted': '#e08214', 'weak_sense': '#8073ac',
       'weak_antisense': '#bdbdbd', 'no_hit': '#4d4d4d', 'error': '#d73027'}
LAB = {'intact42': 'intact 42-codon ORF (n=111)', 'ortholog_like_disrupted': 'ortholog-like, disrupted (n=14)',
       'weak_sense': 'weak sense hit (n=50)', 'weak_antisense': 'weak antisense hit (n=55)',
       'no_hit': 'no hit / no ORF (n=58)', 'error': 'no coordinates (n=2)'}

plt.rcParams.update({'font.size': 9, 'axes.titlesize': 10, 'axes.labelsize': 9,
                     'xtick.labelsize': 8, 'ytick.labelsize': 8, 'legend.fontsize': 7.5,
                     'axes.spines.top': False, 'axes.spines.right': False})

# ---------------- Figure 1 ----------------
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.5, 5.4), gridspec_kw={'width_ratios': [1, 1.35]})

c = [r for r in rows if r.get('dhrsx_coverage') is not None]
for cls in ['weak_antisense', 'weak_sense', 'ortholog_like_disrupted', 'intact42']:
    sub = [r for r in c if r['final_class'] == cls]
    x = [r['dhrsx_coverage'] for r in sub]
    y = [r['aln_ident'] / max(1, r['aln_len']) for r in sub]
    marker = 'v' if cls == 'weak_antisense' else 'o'
    ax1.scatter(x, y, s=22 if cls != 'intact42' else 26, c=COL[cls], marker=marker, alpha=0.85,
                edgecolors='white', linewidths=0.4, label=LAB[cls], zorder=3 if cls == 'intact42' else 2)
ax1.axvline(0.4, color='#999999', ls='--', lw=1.0)
ax1.text(0.41, 0.40, 'conjecture rule:\n<40% DHRSX aligned\n= "lacking dhrsx"', fontsize=7.2, color='#555555')
ax1.set_xlabel('DHRSX protein coverage within 400 kb downstream of ORF hit\n(human DHRSX 330 aa, local alignment, 6 frames)')
ax1.set_ylabel('peptide identity to human 42-aa peptide (aligned fraction)')
ax1.set_xlim(-0.03, 1.03); ax1.set_ylim(0, 1.03)
ax1.set_title('A  ORF identity vs downstream DHRSX coverage (n=230)', loc='left', fontweight='bold')
ax1.legend(loc='center left', bbox_to_anchor=(0.0, 0.33), frameon=False, handletextpad=0.3)
ax1.annotate('0 intact 42-codon ORFs\nwith dhrsx coverage <40%\n(0/111 intact ORF; 22/22 low-coverage\nhits are antisense-strand: 21 weak + 1 disrupted-like)',
             xy=(0.38, 0.50), xytext=(0.015, 0.86), fontsize=7.3,
             arrowprops=dict(arrowstyle='->', color='#444444', lw=0.8))
ax1.grid(alpha=0.15)

# panel B: order composition
byord = defaultdict(Counter)
for r in rows: byord[r['order']][r['final_class']] += 1
top = sorted(byord.items(), key=lambda kv: -sum(kv[1].values()))[:15]
orders = [o for o, _ in top][::-1]
classes = ['intact42', 'ortholog_like_disrupted', 'weak_sense', 'weak_antisense', 'no_hit', 'error']
left = np.zeros(len(orders))
for cls in classes:
    vals = np.array([byord[o].get(cls, 0) for o in orders], dtype=float)
    ax2.barh(orders, vals, left=left, color=COL[cls], height=0.75, label=LAB[cls].split(' (')[0])
    left += vals
ax2.set_xlabel('NCBI Gene dhrsx records (fish species)')
ax2.set_title('B  ORF class by taxonomic order (top 15 orders)', loc='left', fontweight='bold')
ax2.legend(loc='lower right', frameon=False, ncol=1)
ax2.grid(axis='x', alpha=0.15)
for i, o in enumerate(orders):
    ax2.text(left[i] + 0.4, i, str(int(left[i])), va='center', fontsize=7)
ax2.set_xlim(0, max(left) + 6)

fig.tight_layout()
fig.savefig(os.path.join(FIG, 'fig2_fish_orf_dhrsx_overview.png'), dpi=300)
fig.savefig(os.path.join(FIG, 'fig2_fish_orf_dhrsx_overview.pdf'))
plt.close(fig)

# ---------------- Figure 2 ----------------
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.6))
valid = [p for p in pairs if p['dN'] == p['dN'] and p['dS'] == p['dS']]
xs = [p['dS'] for p in valid]; ys = [p['dN'] for p in valid]
ax1.plot([0, max(xs + [0.05]) * 1.05], [0, max(xs + [0.05]) * 1.05], color='#bbbbbb', ls='--', lw=1)
ax1.text(0.155, 0.138, 'dN = dS (neutral)', color='#888888', fontsize=7, rotation=33)
ax1.scatter(xs, ys, s=30, color='#1b7837', edgecolors='white', linewidths=0.5, zorder=3)
for p in valid:
    if p['dN'] > 0.002:
        ax1.annotate(f"{p['sp1'].split()[0]} {p['sp1'].split()[1][:4]}–{p['sp2'].split()[1][:4]}", (p['dS'], p['dN']),
                     xytext=(4, 2), textcoords='offset points', fontsize=6.5)
ax1.set_xlabel('dS (Nei–Gojobori 1986, Jukes–Cantor)')
ax1.set_ylabel('dN')
ax1.set_title('A  Congeneric pairs, intact 42-codon ORF (n=31 pairs)', loc='left', fontweight='bold')
ntpos = [sum(p['nt_diff_codon_pos'][i] for p in pairs) for i in range(3)]
ax1.text(0.02, 0.93, f"dN = 0 in {sum(1 for p in valid if p['dN'] == 0)}/{len(valid)} pairs; identical (dS=0) in {sum(1 for p in pairs if p['dS'] == 0)} pairs\n"
                      f"total amino-acid changes across 31 pairs: {sum((p['n_aa_diff'] or 0) for p in pairs)} (Centroberyx gerrardi/affinis, dN/dS = 0.318)\n"
                      f"nucleotide differences by codon position: {ntpos[0]}/{ntpos[1]}/{ntpos[2]} ({ntpos[2]/sum(ntpos)*100:.0f}% at 3rd)",
         transform=ax1.transAxes, va='top', fontsize=7.2)
ax1.grid(alpha=0.15)

intact = [r for r in rows if r['final_class'] == 'intact42']
diffs = Counter(r['aa_diff_count'] for r in intact)
ks = sorted(diffs)
ax2.bar(ks, [diffs[k] for k in ks], color='#1b7837', width=0.62)
for k in ks:
    ax2.text(k, diffs[k] + 1.5, str(diffs[k]), ha='center', fontsize=8)
ax2.set_xlabel('amino-acid differences from the human 42-aa peptide')
ax2.set_ylabel('number of species (NCBI dhrsx records)')
ax2.set_title('B  Peptide differences from human (n=111)', loc='left', fontweight='bold')
ax2.text(0.97, 0.93, f"exact human peptide: {diffs[0]}/111 ({diffs[0]/111*100:.1f}%)", transform=ax2.transAxes,
         ha='right', va='top', fontsize=8)
ax2.grid(axis='y', alpha=0.15)

fig.tight_layout()
fig.savefig(os.path.join(FIG, 'fig3_dnds_and_peptide_divergence.png'), dpi=300)
fig.savefig(os.path.join(FIG, 'fig3_dnds_and_peptide_divergence.pdf'))
plt.close(fig)
print('figures written')
