import json, time, urllib.request

# 1. Check EBI BioStudies files & download speed for E-GEOD-15061, E-GEOD-19429, E-GEOD-42519
for acc in ['E-GEOD-15061', 'E-GEOD-19429', 'E-GEOD-13159', 'E-GEOD-42519']:
    try:
        u = f'https://www.ebi.ac.uk/biostudies/api/v1/studies/{acc}/info'
        with urllib.request.urlopen(urllib.request.Request(u, headers={'Accept':'application/json'}), timeout=15) as r:
            info = json.loads(r.read().decode())
        ftp_link = info.get('ftpLink', '')
        files = info.get('files', 0)
        print(f'{acc}: files={files}, ftpLink={ftp_link}', flush=True)
        # List files via files endpoint
        u2 = f'https://www.ebi.ac.uk/biostudies/api/v1/studies/{acc}'
        with urllib.request.urlopen(urllib.request.Request(u2, headers={'Accept':'application/json'}), timeout=15) as r:
            st = json.loads(r.read().decode())
        # find file names in json
        txt = json.dumps(st)
        import re
        fnames = sorted(set(re.findall(r'"path":\s*"([^"]+(?:processed|matrix|sdrf|idf|txt|zip)[^"]*)"', txt, re.I)))
        print('   sample files:', fnames[:8], flush=True)
        if fnames and acc == 'E-GEOD-15061':
            # Benchmark download speed of first file from EBI
            test_url = ftp_link.replace('ftp://', 'https://') + '/' + fnames[0]
            t0 = time.time()
            with urllib.request.urlopen(urllib.request.Request(test_url, headers={'User-Agent':'Mozilla/5.0'}), timeout=15) as r:
                b = r.read(262144)
            dt = time.time() - t0
            print(f'   EBI SPEED TEST ({fnames[0]}): {len(b):,} B in {dt:.2f}s ({len(b)/1024/max(dt,0.01):.0f} KB/s)', flush=True)
    except Exception as e:
        print(f'{acc} ERR: {e}', flush=True)

# 2. Check UCSC Xena Toil TcgaTargetGtex dataset names
def post_xena(hub, q):
    req = urllib.request.Request(hub + '/data/', data=q.encode('utf-8'), headers={'Content-Type':'text/plain'})
    with urllib.request.urlopen(req, timeout=20) as r:
        return json.loads(r.read().decode('utf-8'))

ds = post_xena('https://toil.xenahubs.net', '(map :name (query {:select [:name] :from [:dataset]}))')
print('\nXena Toil TcgaTargetGtex datasets:', [x for x in ds if 'tcgatarget' in x.lower() or 'laml' in x.lower() or 'phenotype' in x.lower()], flush=True)
