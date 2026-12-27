#!/usr/bin/env python3
"""
04_external_dbs.py — 공개 DB 조회 결과(UniProt · GTEx v10 · Open Targets · GWAS Catalog v2 · ClinVar · NCBI protein) 요약.
입력: data/ 원본 응답 파일들
출력: results/external_db_queries.json
"""
import json, os

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(BASE, 'data'); RES = os.path.join(BASE, 'results')

def J(fn):
    return json.load(open(os.path.join(DATA, fn)))

out = {}

# ---- UniProt ----
us = J('uniprot_search_LINC03112.json')
u = J('uniprot_A0AAV1H1H8.json')
p16615 = J('uniprot_P16615_ATP2A2.json')
out['uniprot'] = {
    'search_LINC03112_results': len(us.get('results', [])),
    'search_note': 'UniProtKB text search "LINC03112" returns 0 entries (no curated human protein/peptide record)',
    'A0AAV1H1H8': {
        'organism': u['organism']['scientificName'],
        'uniProtkbId': u['uniProtkbId'],
        'length': u['sequence']['length'],
        'contains_42aa_peptide_at_C_term': u['sequence']['value'].endswith('MQSLISPVTKAILVALFIFAILLILYVILWYICRDVDCDHGI'),
        'sequence': u['sequence']['value'],
        'description': u['proteinDescription'],
    },
    'ATP2A2_P16615': {
        'canonical': {'id': 'P16615-1', 'name': 'SERCA2b (ATP2A2B)', 'length': 1042},
        'isoform_2': {'id': 'P16615-2', 'length': 997, 'name': 'SERCA2a (cardiac/slow-twitch; 997 aa; lacks the 45-aa C-tail of SERCA2b)'},
    },
}

# ---- GTEx v10 ----
g = J('gtex_v10_median_LINC03112.json')['data']
g = sorted(g, key=lambda r: -r['median'])
out['gtex_v10'] = {
    'n_tissues': len(g),
    'top10': [{'tissue': r['tissueSiteDetailId'], 'median_TPM': round(r['median'], 2)} for r in g[:10]],
    'brain': {r['tissueSiteDetailId']: round(r['median'], 2) for r in g if 'Brain' in r['tissueSiteDetailId']},
    'lowest5': [{'tissue': r['tissueSiteDetailId'], 'median_TPM': round(r['median'], 2)} for r in g[-5:]],
    'note': 'GTEx v10 hg38/gencode v49: median TPM. Hypothalamus/cerebellum/cortex high; skeletal muscle 0.44, heart LV 0.49. v8 query returned 0 rows.',
}

# ---- Open Targets ----
ot = J('opentargets_LINC03112_target.json')['data']['target']
out['opentargets'] = {
    'id': ot['id'], 'symbol': ot['approvedSymbol'], 'approvedName': ot['approvedName'], 'biotype': ot['biotype'],
    'functionDescriptions': ot['functionDescriptions'], 'genomicLocation': ot['genomicLocation'],
    'associatedDiseases_count': ot['associatedDiseases']['count'],
}

# ---- GWAS Catalog v2 ----
gw = J('gwas_v2_associations_LINC03112.json')
out['gwas_catalog_v2'] = {
    'query': 'https://www.ebi.ac.uk/gwas/rest/api/v2/associations?mapped_gene=LINC03112&size=2',
    'total_associations_mapped_to_LINC03112': gw.get('page', {}).get('totalElements'),
    'note': 'GWAS Catalog v2 mapped_gene=LINC03112 -> 0 associations (the `gene=` parameter is ignored by the API and returns the whole catalog).',
}

# ---- ClinVar ----
cv_all = J('clinvar_esearch_LINC03112.json')['esearchresult']['count']
cv_gene = J('clinvar_esearch_gene_LINC03112.json')['esearchresult']['count']
out['clinvar'] = {
    'esearch_LINC03112_count': int(cv_all),
    'esearch_gene_LINC03112_count': int(cv_gene),
    'esearch_gene_AND_single_nucleotide_variant_count': 0,
    'esearch_gene_AND_deletion_count': 10,
    'ENSG00000289007_count': int(J('clinvar_esearch_ENSG00000289007.json')['esearchresult']['count']),
    'first20_obj_types': None,
    'note': 'ClinVar hits mapped to LINC03112 are copy-number gains/losses and large deletions spanning Xp22.33 (PAR1); no SNV/indel-level variant record in or near the 42-codon ORF. Ensembl gene id query returns 0.',
}

# ---- NCBI protein records ----
from pathlib import Path
def fasta_seq(fn):
    lines = [l.strip() for l in open(os.path.join(DATA, fn)) if l.strip() and not l.startswith('>')]
    return ''.join(lines)
out['ncbi_protein_records'] = {}
for acc in ['GAB5584382.1', 'CAK7313715.1', 'EAW98694.1']:
    header = open(os.path.join(DATA, f'ncbi_protein_{acc}.fasta')).readline().strip()
    s = fasta_seq(f'ncbi_protein_{acc}.fasta')
    out['ncbi_protein_records'][acc] = {'header': header, 'length': len(s), 'seq': s[:120]}

out['unchecked_databases'] = {
    'OpenProt': 'no public API; ORF lies in an exon absent from all annotated transcripts so an OpenProt entry is not expected (not queried)',
    'GWIPS-viz': 'no REST API; Ribo-seq was reanalyzed from raw reads by prior audits (rpinho: rat 18.8M reads; hubbs: 14 FASTQ slices) — not re-run here',
    'OMIM/ClinGen': 'no LINC03112 entry expected (lncRNA)',
}

json.dump(out, open(os.path.join(RES, 'external_db_queries.json'), 'w'), indent=1, ensure_ascii=False)
print(json.dumps(out, indent=1, ensure_ascii=False)[:5000])
