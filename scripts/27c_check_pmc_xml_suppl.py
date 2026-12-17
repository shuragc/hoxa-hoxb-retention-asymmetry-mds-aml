import urllib.request, re, json

# 1. Fetch exact supplementary material filenames from NCBI PMC XML (efetch db=pmc)
for pmcid, lbl in [('4338540', 'Gerstung2015_GSE58831'), ('12765840', 'Jin2025_GSE289786')]:
    u = f'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id={pmcid}&retmode=xml'
    try:
        with urllib.request.urlopen(urllib.request.Request(u, headers={'User-Agent':'Mozilla/5.0'}), timeout=25) as r:
            xml = r.read().decode('utf-8', errors='replace')
        hrefs = re.findall(r'xlink:href="([^"]+)"', xml)
        sup_hrefs = [h for h in hrefs if any(ext in h.lower() for ext in ['.xls','.csv','.tsv','.txt','.zip','.pdf','moesm','mmc','suppl','s1','s2'])]
        print(f'=== {lbl} (PMC{pmcid}) XML len={len(xml)} ===')
        for h in list(dict.fromkeys(sup_hrefs))[:15]:
            print('  ', h)
        # Also print <supplementary-material> captions
        caps = re.findall(r'<supplementary-material[^>]*>.*?</supplementary-material>', xml, re.S)
        for c in caps[:6]:
            t = re.sub(r'<[^>]+>', ' ', c)
            t = re.sub(r'\s+', ' ', t).strip()
            print('   CAP:', t[:160])
    except Exception as e:
        print(f'ERR {lbl}:', e)

# 2. Also check NCBI PMC OA S3 / FTP URL via official oa.fcgi HTTPS endpoint (remember pmc moved oa.fcgi!)
for pmcid in ['PMC4338540', 'PMC12765840']:
    for oa_u in [
        f'https://www.ncbi.nlm.nih.gov/pmc/utils/oa/oa.fcgi?id={pmcid}',
        f'https://pmc.ncbi.nlm.nih.gov/utils/oa/oa.fcgi?id={pmcid}',
    ]:
        try:
            with urllib.request.urlopen(urllib.request.Request(oa_u, headers={'User-Agent':'Mozilla/5.0'}), timeout=15) as r:
                print('OA OK:', oa_u, r.read().decode()[:300])
                break
        except Exception as e:
            print('OA err:', oa_u, e)

# 3. Also search PubMed for Pellagatti Blood 2018 GSE114922 exact PMID/PMCID
u_pm = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&term=Pellagatti+spliceosome+myelodysplasia+2018&retmode=json'
with urllib.request.urlopen(urllib.request.Request(u_pm, headers={'User-Agent':'Mozilla/5.0'}), timeout=15) as r:
    print('Pellagatti 2018 PMIDs:', json.loads(r.read().decode()).get('esearchresult', {}).get('idlist'))
