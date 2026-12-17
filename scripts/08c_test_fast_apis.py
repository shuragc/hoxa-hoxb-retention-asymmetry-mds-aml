import json
import time
import urllib.request

def post_xena(hub, query, timeout=20):
    t0 = time.time()
    req = urllib.request.Request(hub + '/data/', data=query.encode('utf-8'),
                                 headers={'Content-Type': 'text/plain', 'User-Agent': 'Mozilla/5.0'})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        txt = r.read().decode('utf-8')
    return json.loads(txt), time.time() - t0

print('=== 1. Testing UCSC Xena Toil Hub (GTEx + TCGA + TARGET uniformly processed!) ===', flush=True)
try:
    res, dt = post_xena('https://toil.xenahubs.net', '(map :name (query {:select [:name] :from [:dataset]}))')
    print(f'Toil Hub datasets ({len(res)}) in {dt:.2f}s:', [x for x in res if any(k in x.lower() for k in ['tpm','pheno','rsem','probemap'])][:12], flush=True)
except Exception as e:
    print('Toil Xena ERR:', e, flush=True)

print('\n=== 2. Testing EBI BioStudies / ArrayExpress ===', flush=True)
try:
    t0 = time.time()
    req = urllib.request.Request('https://www.ebi.ac.uk/biostudies/api/v1/search?query=E-GEOD-15061+OR+E-GEOD-13159+OR+E-GEOD-19429+OR+E-GEOD-58831&pageSize=10',
                                 headers={'Accept': 'application/json', 'User-Agent': 'Mozilla/5.0'})
    with urllib.request.urlopen(req, timeout=20) as r:
        d = json.loads(r.read().decode('utf-8'))
    print(f'EBI hits ({d.get("totalHits")}) in {time.time()-t0:.2f}s:', flush=True)
    for h in d.get('hits', [])[:8]:
        print(' ', h.get('accession'), '|', h.get('title','')[:80], flush=True)
except Exception as e:
    print('EBI ERR:', e, flush=True)

print('\n=== 3. Testing EBI FTP speed vs NCBI FTP ===', flush=True)
try:
    t0 = time.time()
    req = urllib.request.Request('https://www.ebi.ac.uk/biostudies/api/v1/studies/E-GEOD-15061', headers={'Accept':'application/json'})
    with urllib.request.urlopen(req, timeout=20) as r:
        d = json.loads(r.read().decode('utf-8'))
    print('E-GEOD-15061 info in %.2fs, keys:' % (time.time()-t0), list(d.keys())[:8], flush=True)
except Exception as e:
    print('E-GEOD-15061 ERR:', e, flush=True)
