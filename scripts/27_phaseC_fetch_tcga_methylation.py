import os, json, gzip, urllib.request
import numpy as np
import pandas as pd

BASE = r'd:\onedrive\01-研究\2026-32 AML HOX'
DATA = os.path.join(BASE, 'data')
HUB = 'https://tcga.xenahubs.net/data/'
METH_DS = 'TCGA.LAML.sampleMap/HumanMethylation450'
PM_DS = 'probeMap/illuminaMethyl450_hg19_GPL16304_TCGAlegacy'

def xena_query(q, timeout=45):
    req = urllib.request.Request(HUB, data=q.encode('utf-8'),
                                 headers={'Content-Type': 'text/plain', 'User-Agent': 'Mozilla/5.0'})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read().decode('utf-8'))

def dataset_samples(ds):
    q = f'(map :value (query {{:select [:value] :from [:dataset :field :code] :where [:and [:= :dataset.id :field.dataset_id] [:= :field.id :code.field_id] [:= :dataset.name "{ds}"] [:= :field.name "sampleID"]] :order-by [[:ordering :asc]]}}))'
    return xena_query(q)

# Xena's actual official dataset_gene_probes query uses :field_gene -> wait, Xena's exact query is (xena-query) on :position?
# Let's grab the exact probemap .gz directly from tcga.xenahubs.net/download/ (usually ~6MB gz, streams in 3s!)
probes_a, probes_b = [], []
pm_urls = [
    f'https://tcga.xenahubs.net/download/{PM_DS}.gz',
    f'https://tcga.xenahubs.net/download/{PM_DS}',
    'https://tcga-xena-hub.s3.us-east-1.amazonaws.com/download/probeMap%2FilluminaMethyl450_hg19_GPL16304_TCGAlegacy.gz',
]
loaded = False
for u in pm_urls:
    try:
        print('Trying probemap URL:', u, flush=True)
        req = urllib.request.Request(u, headers={'User-Agent': 'Mozilla/5.0'})
        with urllib.request.urlopen(req, timeout=45) as r:
            stream = gzip.GzipFile(fileobj=r) if u.endswith('.gz') else r
            header = stream.readline().decode('utf-8', errors='replace').strip().split('\t')
            print('  Header:', header, flush=True)
            for raw_l in stream:
                parts = raw_l.decode('utf-8', errors='replace').strip().split('\t')
                if len(parts) < 5: continue
                pid, gene, chrom, st, en = parts[0], parts[1], parts[2], parts[3], parts[4]
                if not st.isdigit(): continue
                st_i = int(st)
                if chrom == 'chr7' and 27130000 <= st_i <= 27250000:
                    probes_a.append({'Probe': pid, 'Cluster': 'HOXA', 'Chrom': chrom, 'Pos': st_i, 'Gene': gene})
                elif chrom == 'chr17' and 46600000 <= st_i <= 46725000:
                    probes_b.append({'Probe': pid, 'Cluster': 'HOXB', 'Chrom': chrom, 'Pos': st_i, 'Gene': gene})
        loaded = True
        print(f'  SUCCESS! HOXA={len(probes_a)}, HOXB={len(probes_b)}', flush=True)
        break
    except Exception as e:
        print('  Err:', e, flush=True)

if not loaded:
    raise RuntimeError('Could not load 450K probemap')

p_df = pd.DataFrame(probes_a + probes_b).drop_duplicates(subset=['Probe']).sort_values(['Cluster', 'Pos'])
print('Unique probes:', p_df.groupby('Cluster').size().to_dict(), flush=True)

samples = dataset_samples(METH_DS)
print(f'TCGA-LAML 450K samples: {len(samples)}, head: {samples[:5]}', flush=True)

probe_list = p_df['Probe'].tolist()
beta_chunks = []
for i in range(0, len(probe_list), 100):
    sub_p = probe_list[i:i+100]
    q_val = f'(fetch [{{:table "{METH_DS}" :columns {json.dumps(sub_p)} :samples {json.dumps(samples)}}}])'
    res = xena_query(q_val)
    mat = res if (isinstance(res, list) and len(res) == len(sub_p)) else res[0]
    df_c = pd.DataFrame({p: v for p, v in zip(sub_p, mat)}, index=samples)
    beta_chunks.append(df_c)

beta_df = pd.concat(beta_chunks, axis=1).apply(pd.to_numeric, errors='coerce')
valid_p = beta_df.columns[beta_df.notna().sum() > 50]
beta_df = beta_df[valid_p]
p_df = p_df[p_df['Probe'].isin(valid_p)].copy()

os.makedirs(os.path.join(DATA, 'methylation'), exist_ok=True)
beta_df.to_csv(os.path.join(DATA, 'methylation', 'tcga_laml_450k_hoxab_betas.csv.gz'), compression='gzip')
p_df.to_csv(os.path.join(DATA, 'methylation', 'tcga_laml_450k_hoxab_probes.csv'), index=False)
print(f'SAVED valid TCGA-LAML 450K HOXA/HOXB matrix: {beta_df.shape} (HOXA={sum(p_df.Cluster=="HOXA")}, HOXB={sum(p_df.Cluster=="HOXB")})', flush=True)
