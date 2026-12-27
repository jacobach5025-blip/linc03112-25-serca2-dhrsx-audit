"""Step 3: NCBI Gene survey of fish dhrsx records (Actinopterygii), with genomic coordinates."""
import json, os, time, urllib.request, urllib.parse

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(BASE, 'results', 'ncbi_dhrsx_gene_survey.json')

def get(url, tries=4):
    for i in range(tries):
        try:
            return urllib.request.urlopen(url, timeout=60).read().decode('utf-8', 'replace')
        except Exception as e:
            time.sleep(1.5 + i)
    raise RuntimeError('failed ' + url)

es = json.loads(get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gene&retmode=json&retmax=500&term='
                    + urllib.parse.quote('dhrsx[Gene Name] AND Actinopterygii[Organism:exp]')))
ids = es['esearchresult']['idlist']
print('esearch ids', len(ids), flush=True)
time.sleep(0.5)

records = {}
for i in range(0, len(ids), 100):
    chunk = ids[i:i+100]
    url = ('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gene&retmode=json&id=' + ','.join(chunk))
    d = json.loads(get(url))['result']
    for gid in chunk:
        r = d.get(gid) or {}
        gi = (r.get('genomicinfo') or [{}])[0]
        records[gid] = {
            'gene_id': gid, 'name': r.get('name'), 'taxid': r.get('taxid'), 'organism': r.get('organism'),
            'description': r.get('description'), 'otheraliases': r.get('otheraliases'),
            'otherdesignations': r.get('otherdesignations'), 'summary': (r.get('summary') or '')[:400],
            'chrloc': gi.get('chrloc'), 'chraccver': gi.get('chraccver'),
            'chrstart': gi.get('chrstart'), 'chrstop': gi.get('chrstop'), 'exoncount': gi.get('exoncount'),
            'map_location': r.get('maplocation'),
        }
    time.sleep(0.5)
json.dump(records, open(OUT, 'w'), indent=1, ensure_ascii=False)
print('saved', len(records))
from collections import Counter
print(Counter(v['organism'] for v in records.values()).most_common(15))
print('n species', len(set(v['organism'] for v in records.values())))
