"""Classify Ensembl vertebrate species by NCBI taxonomy (fish clades) using E-utilities taxonomy EFetch."""
import json, urllib.request, urllib.parse, time, re, xml.etree.ElementTree as ET, os

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sp = json.load(open(os.path.join(BASE,'data/ensembl_species_vertebrates.json')))['species']
ids = sorted(set(s['taxon_id'] for s in sp))

lineage = {}
for i in range(0, len(ids), 40):
    chunk = ids[i:i+40]
    url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=taxonomy&id="
           + ",".join(chunk) + "&retmode=xml")
    for attempt in range(4):
        try:
            raw = urllib.request.urlopen(url, timeout=90).read()
            root = ET.fromstring(raw)
            break
        except Exception as e:
            print("retry", e); time.sleep(2)
    for tx in root.findall('Taxon'):
        tid = tx.findtext('TaxId')
        lin = tx.findtext('Lineage') or ''
        lineage[tid] = lin
    time.sleep(0.4)

out = []
for s in sp:
    lin = lineage.get(s['taxon_id'], '')
    parts = [p.strip() for p in lin.split(';')]
    is_actino = 'Actinopterygii' in parts
    is_chondro = 'Chondrichthyes' in parts
    is_lamprey = 'Petromyzontiformes' in parts
    is_hagfish = 'Myxiniformes' in parts
    is_coelacanth = 'Coelacanthiformes' in parts
    is_fish = is_actino or is_chondro or is_lamprey or is_hagfish or is_coelacanth
    out.append(dict(name=s['name'], assembly=s['assembly'], accession=s['accession'],
                    taxon_id=s['taxon_id'], common=s.get('common_name'),
                    lineage=lin, is_fish=is_fish, actinopterygii=is_actino, chondrichthyes=is_chondro,
                    lamprey=is_lamprey, hagfish=is_hagfish, coelacanth=is_coelacanth,
                    order=next((p for p in parts if p in (
                        'Cypriniformes','Gadiformes','Anguilliformes','Elopiformes','Osteoglossiformes',
                        'Perciformes','Cichliformes','Salmoniformes','Esociformes','Beloniformes','Atheriniformes',
                        'Cyprinodontiformes','Tetraodontiformes','Gasterosteiformes','Scorpaeniformes','Labriformes',
                        'Moroniformes','Acanthuriformes','Spariformes','Carangiformes','Pleuronectiformes','Clupeiformes',
                        'Characiformes','Gymnotiformes','Siluriformes','Syngnathiformes','Tetraodontiformes','Gobiiformes',
                        'Blenniiformes','Anabantiformes','Synbranchiformes','Gonorynchiformes','Hiodontiformes','Lepisosteiformes',
                        'Amiiformes','Polypteriformes','Squaliformes','Carcharhiniformes','Rajiformes','Chimaeriformes',
                        'Petromyzontiformes','Myxiniformes','Coelacanthiformes','Mugiliformes','Atheriniformes','Centrarchiformes',
                        'Percopsiformes','Batrachoidiformes','Lophiiformes','Ophidiiformes','Beryciformes','Holocentriformes',
                        'Scombriformes','Istiophoriformes','Kurtiformes','Gerreiformes','Eupercaria','Ovalentaria')), None)
                    ))
json.dump(out, open(os.path.join(BASE,'results/species_taxonomy.json'),'w'), indent=1, ensure_ascii=False)
fish = [x for x in out if x['is_fish']]
print("total species", len(out), "fish", len(fish))
from collections import Counter
print(Counter(x['order'] for x in fish).most_common())
for x in fish: print(x['name'], '|', x['assembly'], '|', x['order'], '|', x['common'])
