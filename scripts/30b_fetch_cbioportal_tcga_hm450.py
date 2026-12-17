import os, json, urllib.request
import numpy as np
import pandas as pd

BASE = r'd:\onedrive\01-研究\2026-32 AML HOX'
DATA = os.path.join(BASE, 'data')

# 1. Check cBioPortal molecular profiles for laml_tcga (HM450 methylation!)
u_prof = 'https://www.cbioportal.org/api/studies/laml_tcga/molecular-profiles'
with urllib.request.urlopen(urllib.request.Request(u_prof, headers={'User-Agent':'Mozilla/5.0'}), timeout=25) as r:
    profs = json.loads(r.read().decode())
print('cBioPortal laml_tcga profiles:')
hm450_id = None
for p in profs:
    print(' ', p['molecularProfileId'], '|', p['molecularAlterationType'], '|', p.get('datatype'))
    if 'methylation_hm450' in p['molecularProfileId']:
        hm450_id = p['molecularProfileId']

if hm450_id:
    # Get Entrez IDs for HOXA/HOXB + key regulators from cBioPortal genes API
    genes = ['HOXA1','HOXA2','HOXA3','HOXA4','HOXA5','HOXA6','HOXA7','HOXA9','HOXA10','HOXA11','HOXA13',
             'HOXB1','HOXB2','HOXB3','HOXB4','HOXB5','HOXB6','HOXB7','HOXB8','HOXB9','HOXB13',
             'HOTAIRM1','HOTTIP','HOXA-AS2','HOXA-AS3','HOXB-AS3',
             'MEIS1','PBX3','HLF','MECOM','GATA1','KLF1','BCL2','MCL1','CDA','SAMHD1','DNMT3B','EZH2','CTCF']
    req_g = urllib.request.Request(
        'https://www.cbioportal.org/api/genes/fetch?geneIdType=HUGO_GENE_SYMBOL',
        data=json.dumps(genes).encode(),
        headers={'Content-Type': 'application/json', 'User-Agent': 'Mozilla/5.0'}
    )
    with urllib.request.urlopen(req_g, timeout=25) as r:
        g_info = json.loads(r.read().decode())
    e2sym = {x['entrezGeneId']: x['hugoGeneSymbol'] for x in g_info}
    print(f'Resolved {len(e2sym)} genes in cBioPortal')

    # Get sample list for hm450
    u_sl = 'https://www.cbioportal.org/api/studies/laml_tcga/sample-lists'
    with urllib.request.urlopen(urllib.request.Request(u_sl, headers={'User-Agent':'Mozilla/5.0'}), timeout=25) as r:
        sls = json.loads(r.read().decode())
    sl_id = next((x['sampleListId'] for x in sls if 'methylation' in x['sampleListId'] or 'all' in x['sampleListId']), 'laml_tcga_all')
    for x in sls:
        if 'meth' in x['sampleListId']:
            sl_id = x['sampleListId']
            break
    print('Using sampleListId:', sl_id)

    req_m = urllib.request.Request(
        f'https://www.cbioportal.org/api/molecular-profiles/{hm450_id}/molecular-data/fetch',
        data=json.dumps({'sampleListId': sl_id, 'entrezGeneIds': list(e2sym.keys())}).encode(),
        headers={'Content-Type': 'application/json', 'User-Agent': 'Mozilla/5.0'}
    )
    with urllib.request.urlopen(req_m, timeout=30) as r:
        mdat = json.loads(r.read().decode())
    rows = [{'sampleId': x['sampleId'], 'gene': e2sym.get(x['entrezGeneId'], str(x['entrezGeneId'])), 'beta': x['value']} for x in mdat]
    mdf = pd.DataFrame(rows).pivot_table(index='sampleId', columns='gene', values='beta', aggfunc='mean')
    os.makedirs(os.path.join(DATA, 'methylation'), exist_ok=True)
    out_p = os.path.join(DATA, 'methylation', 'tcga_laml_cbioportal_hm450_gene_betas.csv')
    mdf.to_csv(out_p)
    print(f'SAVED cBioPortal TCGA-LAML HM450 gene betas: {mdf.shape} -> {out_p}')
    print('Genes retrieved:', list(mdf.columns))
