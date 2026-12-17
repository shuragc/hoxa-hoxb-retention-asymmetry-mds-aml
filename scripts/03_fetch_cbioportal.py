import json
import os
import urllib.request
import pandas as pd

OUT_DIR = r'C:\Users\Shura\.gemini\antigravity\scratch\aml_hox_exploration\data\cbioportal'
os.makedirs(OUT_DIR, exist_ok=True)
BASE = 'https://www.cbioportal.org/api'

def api_get(path):
    req = urllib.request.Request(BASE + path, headers={'Accept': 'application/json', 'User-Agent': 'AML-HOX/1.0'})
    with urllib.request.urlopen(req, timeout=60) as r:
        return json.loads(r.read().decode('utf-8'))

def api_post(path, payload):
    body = json.dumps(payload).encode('utf-8')
    req = urllib.request.Request(BASE + path, data=body, method='POST',
                                 headers={'Accept': 'application/json', 'Content-Type': 'application/json', 'User-Agent': 'AML-HOX/1.0'})
    with urllib.request.urlopen(req, timeout=90) as r:
        return json.loads(r.read().decode('utf-8'))

HOX_GENES = [
    'HOXA1','HOXA2','HOXA3','HOXA4','HOXA5','HOXA6','HOXA7','HOXA9','HOXA10','HOXA11','HOXA13',
    'HOXB1','HOXB2','HOXB3','HOXB4','HOXB5','HOXB6','HOXB7','HOXB8','HOXB9','HOXB13',
    'HOXC4','HOXC5','HOXC6','HOXC8','HOXC9','HOXC10','HOXC11','HOXC12','HOXC13',
    'HOXD1','HOXD3','HOXD4','HOXD8','HOXD9','HOXD10','HOXD11','HOXD12','HOXD13',
]
CONTEXT_GENES = [
    'MEIS1','MEIS2','PBX1','PBX2','PBX3','KMT2A','MEN1','DOT1L','NPM1','DNMT3A','DNMT1','DNMT3B',
    'TET2','EZH2','ASXL1','UCK1','UCK2','DCK','CDA','SAMHD1',
    'CD34','PROM1','ADGRG1','HLF','MECOM','GATA2','MPO','ELANE','AZU1',
    'CD14','LYZ','S100A8','S100A9','VCAN','CD36','GATA1','KLF1','HBB',
    'BCL2','MCL1','BCL2L1','BAX','PMAIP1','BBC3'
]
DRIVER_GENES = [
    'NPM1','FLT3','DNMT3A','TP53','RUNX1','ASXL1','SRSF2','SF3B1','U2AF1','ZRSR2',
    'IDH1','IDH2','TET2','CEBPA','NRAS','KRAS','PTPN11','WT1','BCOR','STAG2',
    'EZH2','KMT2A','KIT','JAK2','CBL','PHF6','DDX41','NF1','ETV6','GATA2'
]

all_syms = sorted(set(HOX_GENES + CONTEXT_GENES + DRIVER_GENES))
gene_objs = api_post('/genes/fetch?geneIdType=HUGO_GENE_SYMBOL', all_syms)
sym_to_entrez = {g['hugoGeneSymbol']: g['entrezGeneId'] for g in gene_objs}
entrez_to_sym = {g['entrezGeneId']: g['hugoGeneSymbol'] for g in gene_objs}
print(f'Resolved {len(sym_to_entrez)}/{len(all_syms)} genes', flush=True)
missing = set(all_syms) - set(sym_to_entrez)
if missing:
    print('Missing genes:', missing, flush=True)

expr_entrez = [sym_to_entrez[s] for s in (HOX_GENES + CONTEXT_GENES) if s in sym_to_entrez]
driver_entrez = [sym_to_entrez[s] for s in DRIVER_GENES if s in sym_to_entrez]

def fetch_clinical(study_id):
    s_clin = api_get(f'/studies/{study_id}/clinical-data?clinicalDataType=SAMPLE&projection=SUMMARY')
    p_clin = api_get(f'/studies/{study_id}/clinical-data?clinicalDataType=PATIENT&projection=SUMMARY')
    samples = api_get(f'/studies/{study_id}/samples?projection=SUMMARY')
    df_map = pd.DataFrame([{'sampleId': x['sampleId'], 'patientId': x['patientId'], 'sampleType': x.get('sampleType','')} for x in samples])
    df_s = pd.DataFrame(s_clin)
    if not df_s.empty:
        df_s = df_s.pivot_table(index='sampleId', columns='clinicalAttributeId', values='value', aggfunc='first').reset_index()
    else:
        df_s = pd.DataFrame(columns=['sampleId'])
    df_p = pd.DataFrame(p_clin)
    if not df_p.empty:
        df_p = df_p.pivot_table(index='patientId', columns='clinicalAttributeId', values='value', aggfunc='first').reset_index()
    else:
        df_p = pd.DataFrame(columns=['patientId'])
    df = df_map.merge(df_s, on='sampleId', how='left').merge(df_p, on='patientId', how='left', suffixes=('', '_PAT'))
    return df

def fetch_molecular(profile_id, study_id, entrez_ids):
    samples = api_get(f'/studies/{study_id}/samples?projection=SUMMARY')
    sids = [x['sampleId'] for x in samples]
    rows = api_post(f'/molecular-profiles/{profile_id}/molecular-data/fetch?projection=SUMMARY',
                    {'entrezGeneIds': entrez_ids, 'sampleIds': sids})
    if not rows:
        return pd.DataFrame()
    df = pd.DataFrame(rows)
    df['gene'] = df['entrezGeneId'].map(entrez_to_sym)
    piv = df.pivot_table(index='sampleId', columns='gene', values='value', aggfunc='first')
    return piv

def fetch_mutations(profile_id, study_id, entrez_ids):
    samples = api_get(f'/studies/{study_id}/samples?projection=SUMMARY')
    sids = [x['sampleId'] for x in samples]
    rows = api_post(f'/molecular-profiles/{profile_id}/mutations/fetch?projection=SUMMARY',
                    {'entrezGeneIds': entrez_ids, 'sampleIds': sids})
    if not rows:
        return pd.DataFrame()
    df = pd.DataFrame(rows)
    df['gene'] = df['entrezGeneId'].map(entrez_to_sym)
    mut_mat = df.assign(mut=1).pivot_table(index='sampleId', columns='gene', values='mut', aggfunc='max', fill_value=0)
    return mut_mat

studies = [
    ('aml_ohsu_2022', 'aml_ohsu_2022_rna_seq_v2_mrna', 'aml_ohsu_2022_mutations', None),
    ('aml_ohsu_2018', 'aml_ohsu_2018_rna_seq_mrna', 'aml_ohsu_2018_mutations', None),
    ('laml_tcga_pan_can_atlas_2018', 'laml_tcga_pan_can_atlas_2018_rna_seq_v2_mrna', 'laml_tcga_pan_can_atlas_2018_mutations', 'laml_tcga_pan_can_atlas_2018_methylation_hm450'),
    ('laml_tcga', None, None, None),
]

for sid, expr_prof, mut_prof, meth_prof in studies:
    print(f'\n=== Fetching {sid} ===', flush=True)
    clin = fetch_clinical(sid)
    clin.to_csv(os.path.join(OUT_DIR, f'{sid}_clinical.csv'), index=False)
    print(f'  Clinical: {clin.shape}', flush=True)
    if expr_prof:
        expr = fetch_molecular(expr_prof, sid, expr_entrez)
        expr.to_csv(os.path.join(OUT_DIR, f'{sid}_expr.csv'))
        print(f'  Expr ({expr_prof}): {expr.shape}', flush=True)
    if mut_prof:
        mut = fetch_mutations(mut_prof, sid, driver_entrez)
        mut.to_csv(os.path.join(OUT_DIR, f'{sid}_mutations.csv'))
        print(f'  Mutations: {mut.shape}', flush=True)
    if meth_prof:
        meth = fetch_molecular(meth_prof, sid, expr_entrez)
        meth.to_csv(os.path.join(OUT_DIR, f'{sid}_methylation.csv'))
        print(f'  Methylation: {meth.shape}', flush=True)

# Also inspect generic assay BLOOD_MEASUREMENTS in aml_ohsu_2022
print('\n=== Fetching aml_ohsu_2022 BLOOD_MEASUREMENTS ===', flush=True)
try:
    bm_meta = api_get('/generic_assay_data/aml_ohsu_2022_BLOOD_MEASUREMENTS/fetch?projection=SUMMARY')
    print('  GET ok:', len(bm_meta))
except Exception:
    try:
        # fetch entities for generic assay profile
        samples = api_get('/studies/aml_ohsu_2022/samples?projection=SUMMARY')
        sids = [x['sampleId'] for x in samples]
        bm = api_post('/generic-assay-data/aml_ohsu_2022_BLOOD_MEASUREMENTS/fetch?projection=SUMMARY', {'sampleIds': sids})
        df_bm = pd.DataFrame(bm)
        print('  BLOOD_MEASUREMENTS rows:', df_bm.shape)
        if not df_bm.empty:
            print('  Columns:', list(df_bm.columns))
            if 'stableId' in df_bm.columns:
                print('  Unique stableIds:', df_bm['stableId'].unique()[:30])
            piv_bm = df_bm.pivot_table(index='sampleId', columns='stableId', values='value', aggfunc='first')
            piv_bm.to_csv(os.path.join(OUT_DIR, 'aml_ohsu_2022_blood_measurements.csv'))
            print('  Saved blood measurements:', piv_bm.shape)
    except Exception as e:
        print('  BLOOD_MEASUREMENTS ERR:', e)

print('\nALL cBioPortal fetches completed!', flush=True)
