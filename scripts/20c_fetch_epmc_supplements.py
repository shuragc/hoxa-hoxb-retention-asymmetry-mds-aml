import os, re, json, urllib.request, urllib.parse, zipfile, io

BASE = r'd:\onedrive\01-研究\2026-32 AML HOX'
SUP_DIR = os.path.join(BASE, 'data', 'supplements')
os.makedirs(SUP_DIR, exist_ok=True)

def check_epmc(query, label):
    u = 'https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=' + urllib.parse.quote(query) + '&format=json&resultType=core&pageSize=3'
    with urllib.request.urlopen(urllib.request.Request(u, headers={'User-Agent': 'Mozilla/5.0'}), timeout=20) as r:
        d = json.loads(r.read().decode())
    for rec in d.get('resultList', {}).get('result', []):
        pmcid = rec.get('pmcid')
        print(f"[{label}] PMID={rec.get('pmid')} PMCID={pmcid} Year={rec.get('pubYear')} Title={rec.get('title','')[:85]}")
        if pmcid:
            oa_u = f'https://www.ncbi.nlm.nih.gov/pmc/utils/oa/oa.fcgi?id={pmcid}'
            try:
                with urllib.request.urlopen(urllib.request.Request(oa_u, headers={'User-Agent': 'Mozilla/5.0'}), timeout=15) as r2:
                    xml = r2.read().decode('utf-8', errors='replace')
                links = re.findall(r'href="([^"]+)"', xml)
                print('   PMC OA links:', links)
            except Exception as e:
                print('   PMC OA err:', e)
            sup_u = f'https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/supplementaryFiles'
            try:
                req = urllib.request.Request(sup_u, method='HEAD', headers={'User-Agent': 'Mozilla/5.0'})
                with urllib.request.urlopen(req, timeout=15) as r3:
                    print('   EPMC Suppl ZIP: status=', r3.status, 'CL=', r3.headers.get('Content-Length'))
            except Exception as e:
                print('   EPMC Suppl err:', e)

check_epmc('GSE58831 Gerstung', 'GSE58831_Gerstung')
check_epmc('PMC11663248', 'GSE289786_RJAML')
check_epmc('GSE289786', 'GSE289786_exact')
check_epmc('GSE114922 Pellagatti', 'GSE114922_Pellagatti')
check_epmc('TITLE:"Single-Cell RNA-Seq Reveals AML Hierarchies"', 'GSE116256_vanGalen')
check_epmc('Ainciburu GSE180298', 'GSE180298_Ainciburu')
