import json
import os
import urllib.request
import pandas as pd

OUT_DIR = r'C:\Users\Shura\.gemini\antigravity\scratch\aml_hox_exploration\data\xena'
os.makedirs(OUT_DIR, exist_ok=True)
HUB = 'https://toil.xenahubs.net/data/'

def xena_query(q, timeout=45):
    req = urllib.request.Request(HUB, data=q.encode('utf-8'),
                                 headers={'Content-Type': 'text/plain', 'User-Agent': 'Mozilla/5.0'})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read().decode('utf-8'))

def dataset_samples(ds):
    q = f'(map :value (query {{:select [:value] :from [:dataset :field :code] :where [:and [:= :dataset.id :field.dataset_id] [:= :field.id :code.field_id] [:= :dataset.name "{ds}"] [:= :field.name "sampleID"]] :order-by [[:ordering :asc]]}}))'
    return xena_query(q)

def dataset_fields(ds):
    q = f'(map :name (query {{:select [:field.name] :from [:dataset :field] :where [:and [:= :dataset.id :field.dataset_id] [:= :dataset.name "{ds}"]]}}))'
    return xena_query(q)

def fetch_column_with_codes(ds, field, samples):
    q_codes = f'(map :value (query {{:select [:value] :from [:dataset :field :code] :where [:and [:= :dataset.id :field.dataset_id] [:= :field.id :code.field_id] [:= :dataset.name "{ds}"] [:= :field.name "{field}"]] :order-by [[:ordering :asc]]}}))'
    codes = xena_query(q_codes)
    q_val = f'(fetch [{{:table "{ds}" :columns ["{field}"] :samples {json.dumps(samples)}}}])'
    res = xena_query(q_val)
    vals = res[0] if (isinstance(res, list) and len(res) > 0 and isinstance(res[0], list) and not isinstance(res[0][0], list)) else res[0][0]
    if codes:
        return [codes[int(v)] if (v is not None and str(v) != 'NaN' and int(v) < len(codes)) else None for v in vals]
    return vals

pheno_ds = 'TcgaTargetGTEX_phenotype.txt'
samples = dataset_samples(pheno_ds)
fields = dataset_fields(pheno_ds)
print('Pheno samples:', len(samples), 'fields:', fields, flush=True)

want_fields = [f for f in fields if f != 'sampleID']
pheno_data = {'sample': samples}
for fld in want_fields:
    pheno_data[fld] = fetch_column_with_codes(pheno_ds, fld, samples)
df_p = pd.DataFrame(pheno_data)

mask = pd.Series(False, index=df_p.index)
for c in want_fields:
    mask |= df_p[c].astype(str).str.contains('Acute Myeloid Leukemia|Whole Blood|Bone Marrow|Normal.*Blood', case=False, na=False)
df_sub = df_p[mask].copy()
print('Filtered blood/AML samples:', len(df_sub), flush=True)
for c in want_fields:
    print(f'  {c}:', df_sub[c].value_counts().head(8).to_dict(), flush=True)

ds_expr = 'TcgaTargetGtex_RSEM_Hugo_norm_count'
expr_samples = set(dataset_samples(ds_expr))
sel_samples = [s for s in df_sub['sample'] if s in expr_samples]
print(f'Matched in {ds_expr}: {len(sel_samples)} samples', flush=True)

GENES = [
    'HOXA1','HOXA2','HOXA3','HOXA4','HOXA5','HOXA6','HOXA7','HOXA9','HOXA10','HOXA11','HOXA13',
    'HOXB1','HOXB2','HOXB3','HOXB4','HOXB5','HOXB6','HOXB7','HOXB8','HOXB9','HOXB13',
    'HOXC4','HOXC5','HOXC6','HOXC8','HOXC9','HOXC10','HOXC11','HOXC12','HOXC13',
    'HOXD1','HOXD3','HOXD4','HOXD8','HOXD9','HOXD10','HOXD11','HOXD12','HOXD13',
    'MEIS1','PBX3','HLF','MECOM','CD34','MPO','CD14','S100A9','BCL2','MCL1','UCK1','UCK2','CDA','SAMHD1'
]
q_expr = f'(fetch [{{:table "{ds_expr}" :columns {json.dumps(GENES)} :samples {json.dumps(sel_samples)}}}])'
raw_mat = xena_query(q_expr)
mat = raw_mat if (isinstance(raw_mat, list) and len(raw_mat) == len(GENES)) else raw_mat[0]
df_e = pd.DataFrame({g: vals for g, vals in zip(GENES, mat)}, index=sel_samples)
df_e.index.name = 'sample'
df_merged = df_sub[df_sub['sample'].isin(sel_samples)].merge(df_e.reset_index(), on='sample', how='inner')
out_csv = os.path.join(OUT_DIR, 'xena_toil_blood_aml_hox.csv')
df_merged.to_csv(out_csv, index=False)
print(f'SAVED Xena Toil Blood+AML HOX table: {df_merged.shape} -> {out_csv}', flush=True)
