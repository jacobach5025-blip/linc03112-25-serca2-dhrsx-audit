"""Step 2: for every fish assembly in Ensembl r116, look up the dhrsx gene by symbol.
Progressive checkpoint (results/dhrsx_symbol_survey.json). Re-run until todo=0."""
import json, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ens_client as ec

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(BASE, 'results', 'dhrsx_symbol_survey.json')
fish = [x for x in json.load(open(os.path.join(BASE, 'results/species_taxonomy.json'))) if x['is_fish']]
res = json.load(open(OUT)) if os.path.exists(OUT) else {}
budget_total = float(sys.argv[1]) if len(sys.argv) > 1 else 240
t0 = time.time()
todo = [r for r in fish if r['name'] not in res or res[r['name']].get('status') == 0]
print('todo', len(todo), 'of', len(fish), flush=True)
for row in todo:
    if time.time() - t0 > budget_total: break
    name = row['name']
    st, body = ec.get(f'/lookup/symbol/{name}/dhrsx', budget_s=12)
    rec = {'species': name, 'assembly': row['assembly'], 'taxon_id': row['taxon_id'], 'status': st}
    if st == 200:
        try:
            j = json.loads(body)
            rec.update(gene_id=j.get('id'), display=j.get('display_name'), seq_region=j.get('seq_region_name'),
                       start=j.get('start'), end=j.get('end'), strand=j.get('strand'), biotype=j.get('biotype'),
                       description=(j.get('description') or '')[:120])
        except Exception as e:
            rec['parse_error'] = str(e)
    res[name] = rec
    json.dump(res, open(OUT, 'w'), indent=1, ensure_ascii=False)
    print(name, st, round(time.time()-t0, 1), flush=True)
from collections import Counter
print('saved', len(res), Counter(v['status'] for v in res.values()), ec.STATS, flush=True)
