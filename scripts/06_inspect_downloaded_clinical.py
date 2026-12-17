import os
import re
import pandas as pd

CBIO = r'C:\Users\Shura\.gemini\antigravity\scratch\aml_hox_exploration\data\cbioportal'
BEAT = r'C:\Users\Shura\.gemini\antigravity\scratch\aml_hox_exploration\data\beataml'
GEO  = r'C:\Users\Shura\.gemini\antigravity\scratch\aml_hox_exploration\data\geo'

print('=== 1. BeatAML 2.0 Clinical (Excel) ===')
bclin = pd.read_excel(os.path.join(BEAT, 'beataml_wv1to4_clinical.xlsx'))
print('Shape:', bclin.shape)
print('Columns:', list(bclin.columns))
for col in ['diseaseStageAtSpecimenCollection', 'dxAtSpecimenAcquisition', 'specificDxAtAcquisition', 'isDenovo', 'isTransformed', 'priorMDS', 'vitalStatus', 'ELN2017', 'responseToInductionTx']:
    if col in bclin.columns:
        print(f'  {col}:', bclin[col].value_counts(dropna=False).head(8).to_dict())
for col in ['wbcCount', '%.Blasts.in.BM', '%.Blasts.in.PB', 'plateletCount', 'hemoglobin', '%.Neutrophils.in.PB', 'overallSurvival']:
    matches = [c for c in bclin.columns if col.lower().replace('.','') in c.lower().replace('.','')]
    if matches:
        for m in matches[:2]:
            s = pd.to_numeric(bclin[m], errors='coerce')
            print(f'  Numeric {m}: n={s.notna().sum()}, med={s.median():.2f}, IQR=({s.quantile(0.25):.2f}-{s.quantile(0.75):.2f})')

# Check HMA treatments in BeatAML 2.0
for col in ['cumulativeTreatmentRegimens', 'currentRegimen', 'mostRecentTreatmentType']:
    if col in bclin.columns:
        hma = bclin[col].astype(str).str.contains('azacitidine|decitabine|vidaza|dacogen|hma|hypomethyl', case=False, na=False)
        ven = bclin[col].astype(str).str.contains('venetoclax', case=False, na=False)
        print(f'  {col}: HMA-mention={hma.sum()}, Ven-mention={ven.sum()}, HMA+Ven={(hma & ven).sum()}')

print('\n=== 2. cBioPortal BeatAML 2.0 / 1.0 / TCGA Expr Overlap ===')
for name in ['aml_ohsu_2022', 'aml_ohsu_2018', 'laml_tcga_pan_can_atlas_2018']:
    e = pd.read_csv(os.path.join(CBIO, f'{name}_expr.csv'), index_col=0)
    c = pd.read_csv(os.path.join(CBIO, f'{name}_clinical.csv'))
    hoxa = [g for g in e.columns if g.startswith('HOXA')]
    hoxb = [g for g in e.columns if g.startswith('HOXB')]
    print(f'  {name}: expr={e.shape}, clin={c.shape}, HOXA({len(hoxa)})={sorted(hoxa)}, HOXB({len(hoxb)})={sorted(hoxb)}')
    if name == 'aml_ohsu_2022':
        print('    aml_ohsu_2022 sampleId example:', list(e.index[:5]))
        print('    beataml excel dbgap_rnaseq_sample example:', bclin['dbgap_rnaseq_sample'].dropna().head(5).tolist() if 'dbgap_rnaseq_sample' in bclin.columns else 'N/A')
        if 'labId' in bclin.columns:
            print('    beataml excel labId example:', bclin['labId'].dropna().head(5).tolist())
            overlap_lab = len(set(e.index) & set(bclin['labId'].astype(str)))
            print('    overlap with labId:', overlap_lab)
        if 'dbgap_rnaseq_sample' in bclin.columns:
            overlap_db = len(set(e.index) & set(bclin['dbgap_rnaseq_sample'].astype(str)))
            print('    overlap with dbgap_rnaseq_sample:', overlap_db)

print('\n=== 3. GEO RNA-seq SOFT Metadata Summary ===')
for gse in ['GSE114922', 'GSE274999', 'GSE272173', 'GSE289786', 'GSE270621']:
    p = os.path.join(GEO, gse, f'{gse}_gsm_meta.soft.txt')
    if not os.path.exists(p): continue
    txt = open(p, encoding='utf-8', errors='replace').read()
    blocks = txt.split('^SAMPLE = ')[1:]
    print(f'\n  --- {gse} (n={len(blocks)} GSMs) ---')
    # collect unique characteristic keys and sample values
    kv = {}
    titles = []
    for b in blocks:
        t = re.findall(r'!Sample_title = (.*)', b)
        if t: titles.append(t[0].strip())
        for m in re.findall(r'!Sample_characteristics_ch1 = (.*)', b):
            if ':' in m:
                k, v = m.split(':', 1)
                kv.setdefault(k.strip(), []).append(v.strip())
            else:
                kv.setdefault('misc', []).append(m.strip())
    print('    Titles[:5]:', titles[:5])
    for k, vals in kv.items():
        vc = pd.Series(vals).value_counts().head(8).to_dict()
        print(f'    {k}: {vc}')
