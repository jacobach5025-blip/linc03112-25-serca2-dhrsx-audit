"""Extract the fish dhrsx-loss claim verbatim from conjecture-25.html."""
import re, json, os, html
BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
H = os.path.join(BASE, '..', 'data', 'conjecture-25.html')
raw = open(H, encoding='utf-8').read()
# strip tags -> text
txt = re.sub(r'<script.*?</script>', ' ', raw, flags=re.S)
txt = re.sub(r'<style.*?</style>', ' ', txt, flags=re.S)
txt = re.sub(r'<[^>]+>', ' ', txt)
txt = html.unescape(txt)
txt = re.sub(r'\s+', ' ', txt).strip()

def find(pattern):
    m = re.search(pattern, txt)
    return m.group(0) if m else None

claims = {
    'title': find(r'The human noncoding RNA LINC03112[^<]*?jawed vertebrates'),
    'quote_summary_cod_eel': find(r'This peptide has barely changed even at cod and eel loci[^.]*\.'),
    'quote_fig1b': find(r'ORF copies without adjacent dhrsx show 0 amino acid changes in cods and 3 in eels[^.]*\.'),
    'quote_supporting_evidence_header': find(r'Genome comparisons show that the predicted peptide is conserved across jawed vertebrates, even at cod and eel loci that have lost the adjacent dhrsx gene\.'),
    'quote_464_genera': find(r'To test whether the peptide is conserved only to regulate the adjacent gene, dhrsx, the ORF was examined in 464 ray-finned fish genera\.[^.]*\.'),
    'quote_73_of_464': find(r'In 73 of these genera, a copy without intact dhrsx downstream still encoded nearly the same peptide\.'),
    'quote_cod_pairs': find(r'Across six pairs of cod species, such copies did not show any amino acid changes, whereas the divergence of neighboring DNA predicted 43 \([^)]*\)\.'),
    'quote_eel_pairs': find(r'Likewise, six species pairs of eels and their relatives showed only 3 changes, compared with 46 predicted \([^)]*\)\.'),
    'quote_synonymous_predict': find(r'The ORF’s own synonymous changes predict fewer amino acid changes \(27 in cods, 21 in eels\) than neighboring DNA does\.'),
    'quote_128_assemblies': find(r'The cod and eel pairs came from a separate set of 128 fish assemblies, in which a copy counted as lacking dhrsx if under 40% of the DHRSX protein aligned within 400 kb downstream\.'),
    'quote_conclusion_sentence': find(r'The few amino acid changes indicate purifying selection and argue that the ORF is conserved for its peptide, beyond any role upstream of dhrsx\.'),
    'quote_limitation': find(r'Limitations\. Conservation need not imply a stable peptide, because the nascent chain could instead regulate DHRSX translation\.'),
    'method_section': find(r'In fishes, the five longer coding exons of dhrsx were sought up to 400 kb downstream of each copy\.[^<]*?weighted equally\.'),
    'inputs_section': find(r'The vertebrate alignment had an intact ORF in 1,176 nonprimate species[^;]*?; Other analyses used genomes of 464 ray-finned fish genera, 83 selected mammal assemblies and human variants from gnomAD\.'),
    'outputs_section': find(r'Identity to the human peptide was recorded for each species, and nucleotide differences in monkeys were totaled by codon position\. Ka/Ks and amino acid changes were recorded by fish group\.'),
    'birds_cichlids_706': find(r'Birds \(226 species\) and cichlids \(162 species\) made up over half of the 706\.'),
    'zebrafish_29_codon': find(r'By contrast, the DNA has diverged: the human ORF and one of two zebrafish copies have 29 codon differences, all synonymous\.'),
}
json.dump(claims, open(os.path.join(BASE, 'results/claim_extraction.json'), 'w'), ensure_ascii=False, indent=1)
for k, v in claims.items():
    print('==', k, '\n  ', (v or 'NOT FOUND')[:400])
