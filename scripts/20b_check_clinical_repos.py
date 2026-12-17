import urllib.request, re, os

urls = [
    'https://raw.githubusercontent.com/aubioinfo/aza_ven_aml/main/README.md',
    'https://raw.githubusercontent.com/aubioinfo/aza_ven_aml/main/01-results1.Rmd',
    'https://raw.githubusercontent.com/aubioinfo/aza_ven_aml/main/03-results3.Rmd',
    'https://raw.githubusercontent.com/gerstung-lab/MDS-expression/master/Supplementary-Data-2-MDS.R',
]
for u in urls:
    try:
        with urllib.request.urlopen(urllib.request.Request(u, headers={'User-Agent':'Mozilla/5.0'}), timeout=25) as r:
            txt = r.read().decode('utf-8', errors='replace')
        print('===', u.split('/')[-1], 'len=', len(txt), '===')
        found_urls = re.findall(r'https?://[^\s\)\"<>]+', txt)
        if found_urls:
            print('  URLs:', list(dict.fromkeys(found_urls))[:10])
        # print lines mentioning file loads or clinical columns
        hits = [l.strip() for l in txt.splitlines() if any(k in l.lower() for k in ['read.table','read.csv','read_excel','read_tsv','load(','gse58831','clinical','suppl','figshare','zenodo','dropbox','nature.com','sanger','hb','plt','anc','os','efs','cr','rjaml','cohort1'])]
        for h in hits[:25]:
            print('  ', h[:140])
    except Exception as e:
        print('ERR', u, e)
