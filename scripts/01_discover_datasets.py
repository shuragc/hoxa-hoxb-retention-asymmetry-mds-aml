import json
import time
import urllib.parse
import urllib.request

def fetch_json(url, timeout=25):
    req = urllib.request.Request(url, headers={'User-Agent': 'AML-HOX-Research/1.0'})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read().decode('utf-8'))

def esearch_gds(term, retmax=30):
    url = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?' + urllib.parse.urlencode({
        'db': 'gds', 'term': term, 'retmax': retmax, 'retmode': 'json'
    })
    res = fetch_json(url)
    ids = res.get('esearchresult', {}).get('idlist', [])
    count = res.get('esearchresult', {}).get('count', '0')
    if not ids:
        return count, []
    time.sleep(0.35)
    surl = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?' + urllib.parse.urlencode({
        'db': 'gds', 'id': ','.join(ids), 'retmode': 'json'
    })
    data = fetch_json(surl).get('result', {})
    out = []
    for i in ids:
        item = data.get(i, {})
        if item.get('entrytype') == 'GSE':
            out.append({
                'gse': item.get('accession'),
                'n': item.get('n_samples'),
                'type': item.get('gdstype'),
                'gpl': item.get('gpl'),
                'pdat': item.get('pdat'),
                'title': item.get('title'),
                'ftplink': item.get('ftplink'),
                'summary': item.get('summary', '')[:240].replace('\n', ' ')
            })
    return count, out

queries = {
    'HMA_response_bulk_or_sc': '(azacitidine OR decitabine OR hypomethylating) AND (MDS OR myelodysplastic OR AML OR "acute myeloid leukemia") AND (responder OR "non-responder" OR resistant OR resistance OR refractory OR response) AND ("Expression profiling by high throughput sequencing"[DataSet Type] OR "Expression profiling by array"[DataSet Type]) AND gse[Filter] AND "Homo sapiens"[Organism]',
    'HMA_clinical_patients': '(azacitidine OR decitabine) AND (MDS OR myelodysplastic OR AML) AND ("bone marrow" OR CD34 OR mononuclear) AND ("Expression profiling by high throughput sequencing"[DataSet Type] OR "Expression profiling by array"[DataSet Type]) AND gse[Filter] AND "Homo sapiens"[Organism]',
    'scRNA_MDS_BM': '("single cell" OR "single-cell" OR scRNA) AND (myelodysplastic OR MDS) AND ("bone marrow" OR CD34) AND "Expression profiling by high throughput sequencing"[DataSet Type] AND gse[Filter] AND "Homo sapiens"[Organism]',
    'scRNA_AML_healthy_BM': '("single cell" OR "single-cell") AND "acute myeloid leukemia" AND (healthy OR normal) AND "bone marrow" AND "Expression profiling by high throughput sequencing"[DataSet Type] AND gse[Filter] AND "Homo sapiens"[Organism]',
    'Bulk_Normal_MDS_AML': '(myelodysplastic AND "acute myeloid leukemia" AND (healthy OR normal OR "non-leukemia")) AND ("Expression profiling by high throughput sequencing"[DataSet Type] OR "Expression profiling by array"[DataSet Type]) AND gse[Filter] AND "Homo sapiens"[Organism]'
}

results = {}
for name, q in queries.items():
    print(f'\n================ {name} ================')
    try:
        cnt, rows = esearch_gds(q, retmax=30)
        print(f'Total hits: {cnt}, fetched GSEs: {len(rows)}')
        rows_sorted = sorted(rows, key=lambda x: int(x['n'] or 0), reverse=True)
        results[name] = rows_sorted
        for r in rows_sorted[:15]:
            print(f"  {r['gse']} (n={r['n']}, {r['pdat']}, {r['type']}) | {r['title']}")
    except Exception as e:
        print(f'ERROR: {e}')
    time.sleep(0.4)

# Also inspect specific classic / candidate GSEs
known_gses = [
    'GSE15061', 'GSE13159', 'GSE19429', 'GSE58831', 'GSE114922',
    'GSE116256', 'GSE180298', 'GSE205490', 'GSE185381', 'GSE154109',
    'GSE77750', 'GSE116567', 'GSE211338', 'GSE158596', 'GSE128910', 'GSE153349'
]
print('\n================ KNOWN CANDIDATE GSEs ================')
q_known = ' OR '.join([f'{g}[Accession]' for g in known_gses]) + ' AND gse[Filter]'
try:
    _, rows = esearch_gds(q_known, retmax=40)
    results['known_candidates'] = rows
    for r in rows:
        print(f"  {r['gse']} (n={r['n']}, {r['pdat']}, GPL={r['gpl']}, {r['type']}) | {r['title']}")
        print(f"     Summary: {r['summary']}")
except Exception as e:
    print(f'ERROR known: {e}')

# Query cBioPortal studies related to AML / MDS
print('\n================ cBioPortal AML/MDS Studies ================')
try:
    studies = fetch_json('https://www.cbioportal.org/api/studies?projection=SUMMARY')
    aml_mds = [s for s in studies if any(k in (s.get('studyId','') + ' ' + s.get('name','')).lower() for k in ['aml', 'mds', 'myeloid', 'myelodysplastic', 'leukemia'])]
    results['cbioportal'] = aml_mds
    for s in aml_mds:
        print(f"  {s['studyId']} (samples={s.get('allSampleCount')}) | {s.get('name')}")
except Exception as e:
    print(f'ERROR cBioPortal: {e}')

with open(r'C:\Users\Shura\.gemini\antigravity\scratch\aml_hox_exploration\dataset_discovery.json', 'w', encoding='utf-8') as f:
    json.dump(results, f, indent=2, ensure_ascii=False)
print('\nSaved to dataset_discovery.json')
