import os, json, urllib.request
import numpy as np
import pandas as pd

BASE = r'd:\onedrive\01-研究\2026-32 AML HOX'
DATA = os.path.join(BASE, 'data')
HUB = 'https://tcga.xenahubs.net/data/'
METH_DS = 'TCGA.LAML.sampleMap/HumanMethylation450'

# Fetch the exact Xena query from xenaPython/queries/
u_xq = 'https://raw.githubusercontent.com/ucscXena/xenaPython/master/xenaPython/queries/dataset_gene_probes_values.xq'
with urllib.request.urlopen(urllib.request.Request(u_xq, headers={'User-Agent':'Mozilla/5.0'}), timeout=20) as r:
    xq_template = r.read().decode('utf-8')
print('=== Exact Xena dataset_gene_probes_values.xq ===')
print(xq_template)

def xena_query(q, timeout=45):
    req = urllib.request.Request(HUB, data=q.encode('utf-8'),
                                 headers={'Content-Type': 'text/plain', 'User-Agent': 'Mozilla/5.0'})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read().decode('utf-8'))

def dataset_samples(ds):
    q = f'(map :value (query {{:select [:value] :from [:dataset :field :code] :where [:and [:= :dataset.id :field.dataset_id] [:= :field.id :code.field_id] [:= :dataset.name "{ds}"] [:= :field.name "sampleID"]] :order-by [[:ordering :asc]]}}))'
    return xena_query(q)

# Xena templates start with "; dataset_gene_probes_values\n(fn [dataset samples genes] ...)"
# Wrap as ((fn [dataset samples genes] ...) "ds" [samples] [genes])
samples = dataset_samples(METH_DS)
print(f'Samples: {len(samples)}')

HOXA_GENES = ['HOXA1','HOXA2','HOXA3','HOXA4','HOXA5','HOXA6','HOXA7','HOXA9','HOXA10','HOXA11','HOXA13','HOTAIRM1','HOTTIP','HOXA-AS2','HOXA-AS3','HOXA11-AS']
HOXB_GENES = ['HOXB1','HOXB2','HOXB3','HOXB4','HOXB5','HOXB6','HOXB7','HOXB8','HOXB9','HOXB13','HOXB-AS1','HOXB-AS3']
ALL_GENES = HOXA_GENES + HOXB_GENES

# Execute the Xena function per gene (or small batches of 4 genes) so we know EXACT gene -> probes + positions + betas!
probe_meta = []
beta_dict = {}
for g in ALL_GENES:
    q = f'({xq_template} {json.dumps(METH_DS)} {json.dumps(samples)} {json.dumps([g])})'
    try:
        res = xena_query(q)
        # res is [positions_dict, values_list]
        pos_info, vals = res[0], res[1]
        names = pos_info.get('name', []) if isinstance(pos_info, dict) else []
        chroms = pos_info.get('chrom', []) if isinstance(pos_info, dict) else []
        starts = pos_info.get('chromstart', []) if isinstance(pos_info, dict) else []
        for idx, pname in enumerate(names):
            probe_meta.append({
                'Probe': pname, 'Gene': g,
                'Cluster': 'HOXA' if g in HOXA_GENES else 'HOXB',
                'Chrom': chroms[idx] if idx < len(chroms) else '',
                'Pos': int(starts[idx]) if idx < len(starts) and starts[idx] is not None else -1
            })
            if pname not in beta_dict and idx < len(vals):
                beta_dict[pname] = vals[idx]
        if names:
            print(f'  {g:10s}: {len(names):3d} CpG probes', flush=True)
    except Exception as e:
        print(f'  {g:10s}: err {e}', flush=True)

pm_df = pd.DataFrame(probe_meta).drop_duplicates(subset=['Probe', 'Gene']).sort_values(['Cluster', 'Pos'])
b_df = pd.DataFrame(beta_dict, index=samples).apply(pd.to_numeric, errors='coerce')
valid_p = b_df.columns[b_df.notna().sum() > 50]
b_df = b_df[valid_p]
pm_df = pm_df[pm_df['Probe'].isin(valid_p)].copy()

os.makedirs(os.path.join(DATA, 'methylation'), exist_ok=True)
b_df.to_csv(os.path.join(DATA, 'methylation', 'tcga_laml_450k_hoxab_betas.csv.gz'), compression='gzip')
pm_df.to_csv(os.path.join(DATA, 'methylation', 'tcga_laml_450k_hoxab_probes.csv'), index=False)
print(f'\nSAVED TCGA-LAML 450K Probe-Level HOXA/HOXB Methylation: {b_df.shape} (unique probes={b_df.shape[1]}, HOXA={pm_df[pm_df.Cluster=="HOXA"]["Probe"].nunique()}, HOXB={pm_df[pm_df.Cluster=="HOXB"]["Probe"].nunique()})')
