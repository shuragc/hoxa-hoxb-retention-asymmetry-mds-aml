import os
import re
import zipfile
import xml.etree.ElementTree as ET
import openpyxl
from docx import Document

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SUB = os.path.join(BASE, 'submission_haematologica')
SUB_FIG = os.path.join(SUB, 'figures')

errors = []
warnings_list = []

print('=' * 76)
print('AUTOMATED SUBMISSION PACKAGE QC AUDIT (Haematologica)')
print('=' * 76)

# -----------------------------------------------------------------------------
# QC 1: REFERENCES CITATION COMPLETENESS (03_Main_Manuscript_Haematologica.docx)
# -----------------------------------------------------------------------------
ms_path = os.path.join(SUB, '03_Main_Manuscript_Haematologica.docx')
doc_ms = Document(ms_path)

body_paras = []
ref_paras = []
table_captions = []
fig_legend_paras = []

mode = 'front'
for p in doc_ms.paragraphs:
    txt = p.text.strip()
    if not txt:
        continue
    if txt == 'References':
        mode = 'refs'
        continue
    elif txt == 'Tables':
        mode = 'tables'
        continue
    elif txt == 'Figure Legends':
        mode = 'legends'
        continue
    if mode == 'front':
        body_paras.append(p)
    elif mode == 'refs':
        ref_paras.append(txt)
    elif mode == 'tables':
        table_captions.append(txt)
    elif mode == 'legends':
        fig_legend_paras.append(txt)

# Parse reference numbers from References section
ref_nums = []
for rtxt in ref_paras:
    m = re.match(r'^(\d+)\.\s+', rtxt)
    if m:
        ref_nums.append(int(m.group(1)))

# Parse superscript citation runs in Main Text body paragraphs
cited_nums = set()
first_seen_order = []
for p in body_paras:
    for r in p.runs:
        if r.font.superscript and r.text.strip():
            s = r.text.strip()
            # Ignore non-citation superscripts if any (like footnote symbols *)
            if not re.match(r'^[\d,\-–]+$', s):
                continue
            for part in s.split(','):
                part = part.strip()
                if '-' in part or '–' in part:
                    a, b = re.split(r'[-–]', part)
                    for n in range(int(a), int(b) + 1):
                        if n not in cited_nums:
                            first_seen_order.append(n)
                        cited_nums.add(n)
                elif part.isdigit():
                    n = int(part)
                    if n not in cited_nums:
                        first_seen_order.append(n)
                    cited_nums.add(n)

ref_set = set(ref_nums)
uncited_refs = sorted(ref_set - cited_nums)
missing_in_list = sorted(cited_nums - ref_set)
expected_seq = list(range(1, len(ref_nums) + 1))

print(f'[QC-1 References] Listed: {len(ref_nums)} | Cited in body: {len(cited_nums)} | Uncited: {uncited_refs} | Missing in list: {missing_in_list}')
if ref_nums != expected_seq:
    errors.append(f'QC-1: Reference list numbering not consecutive 1..{len(ref_nums)}: {ref_nums}')
if uncited_refs:
    errors.append(f'QC-1: Uncited references in list: {uncited_refs}')
if missing_in_list:
    errors.append(f'QC-1: In-text citations missing from reference list: {missing_in_list}')
if first_seen_order != expected_seq:
    errors.append(f'QC-1: In-text citation first appearance order is not strictly consecutive: {first_seen_order}')

# -----------------------------------------------------------------------------
# QC 2: EVERY MAIN & SUPPLEMENTARY FIGURE/TABLE CITED IN MANUSCRIPT + HAS TITLE
# -----------------------------------------------------------------------------
body_text = '\n'.join(p.text for p in body_paras)

# Main Tables (1, 2)
for t_idx in [1, 2]:
    if not re.search(rf'\bTable {t_idx}\b', body_text):
        errors.append(f'QC-2: Main Table {t_idx} not cited in main text!')
    if not any(c.startswith(f'Table {t_idx}.') for c in table_captions):
        errors.append(f'QC-2: Main Table {t_idx} missing title/caption in manuscript!')

# Main Figures (1-6) + Graphical Abstract
for f_idx in range(1, 7):
    if not re.search(rf'\bFigure {f_idx}[A-D0-9–\-]*\b', body_text):
        errors.append(f'QC-2: Main Figure {f_idx} not cited in main text!')
    if not any(l.startswith(f'Figure {f_idx}.') for l in fig_legend_paras):
        errors.append(f'QC-2: Main Figure {f_idx} missing legend/title!')
    matches = [fn for fn in os.listdir(SUB_FIG) if fn.startswith(f'Figure_{f_idx}_')]
    if not matches:
        errors.append(f'QC-2: Main Figure {f_idx} PNG file missing in figures/!')

if 'Graphical Abstract' not in body_text:
    errors.append('QC-2: Graphical Abstract not cited in main text!')
if not os.path.exists(os.path.join(SUB_FIG, 'Graphical_Abstract.png')):
    errors.append('QC-2: Graphical_Abstract.png missing!')

# Online Supplementary Figures S1-S3 (both file + appendix caption + manuscript citation)
sup_path = os.path.join(SUB, '04_Online_Supplementary_Appendix_Haematologica.docx')
doc_sup = Document(sup_path)
sup_text = '\n'.join(p.text for p in doc_sup.paragraphs)

for s_idx in [1, 2, 3]:
    if not re.search(rf'Online Supplementary Figure S{s_idx}', body_text):
        errors.append(f'QC-2: Online Supplementary Figure S{s_idx} not cited in main text!')
    if not re.search(rf'Online Supplementary Figure S{s_idx}\.', sup_text):
        errors.append(f'QC-2: Online Supplementary Figure S{s_idx} missing title/legend in Supplementary Appendix!')
    if not os.path.exists(os.path.join(SUB_FIG, f'Online_Supplementary_Figure_S{s_idx}.png')):
        errors.append(f'QC-2: Online_Supplementary_Figure_S{s_idx}.png missing!')

# Online Supplementary Tables (every single sheet in 05_Online_Supplementary_Tables_S1_to_S7.xlsx!)
xlsx_path = os.path.join(SUB, '05_Online_Supplementary_Tables_S1_to_S7.xlsx')
wb = openpyxl.load_workbook(xlsx_path, data_only=True)
sheet_expected_citations = {
    'S1_scRNA_LMM_Epigenetics': [r'Online Supplementary Table S1\b'],
    'S2_DU_Prim_HOX_Signatures': [r'Online Supplementary Table S2\b'],
    'S3a_BeatAML_149Drugs': [r'Online Supplementary Table S3A\b'],
    'S3b_BeatAML_13Mut_MV': [r'Online Supplementary Table S3B\b'],
    'S3c_BeatAML_VG_Mono_Adj': [r'Online Supplementary Table S3C\b'],
    'S4a_FIMM_78Shared_Drugs': [r'Online Supplementary Table S4A\b'],
    'S4b_FIMM_Top80_Drugs': [r'Online Supplementary Table S4B\b'],
    'S5a_Finland_VENHMA_OS': [r'Online Supplementary Tables? S5A\b', r'Online Supplementary Tables S5A–B'],
    'S5b_Finland_Cindex_LRT': [r'Online Supplementary Tables? S5B\b', r'Online Supplementary Tables S5A–B'],
    'S6a_MDS_Cytopenias_Adj': [r'Online Supplementary Table S6A\b'],
    'S6b_MDS_AML_Transf_LFS': [r'Online Supplementary Table S6B\b'],
    'S7a_TCGA_450K_CisMeth': [r'Online Supplementary Table S7A\b'],
    'S7b_GSE180298_11Donors': [r'Online Supplementary Table S7B\b'],
    'S7c_GSE205490_Paired': [r'Online Supplementary Table S7C\b'],
}

for sh_name in wb.sheetnames:
    ws = wb[sh_name]
    title_cell = ws['A1'].value
    if not title_cell or not str(title_cell).strip().startswith('Online Supplementary Table'):
        errors.append(f'QC-2: Excel sheet {sh_name} missing clear title in A1 (got: {title_cell})!')
    pats = sheet_expected_citations.get(sh_name, [])
    if not pats or not any(re.search(pat, body_text) for pat in pats):
        errors.append(f'QC-2: Excel sheet {sh_name} not explicitly cited in main manuscript!')

print(f'[QC-2 Figures & Tables] Main Tables (2), Main Figures (6), Graphical Abstract (1), Supp Figs (3), Supp Excel Sheets ({len(wb.sheetnames)}) audited.')

# -----------------------------------------------------------------------------
# QC 3: NO HIDDEN TEXT, NO WHITE/INVISIBLE TEXT, NO TINY FONTS, NO PLACEHOLDERS
# -----------------------------------------------------------------------------
docx_files = sorted(f for f in os.listdir(SUB) if f.endswith('.docx'))
WNS = '{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'

for fn in docx_files:
    fpath = os.path.join(SUB, fn)
    with zipfile.ZipFile(fpath, 'r') as z:
        # Check comments or tracked changes
        for name in z.namelist():
            if 'comments' in name.lower():
                errors.append(f'QC-3: {fn} contains Word comments part ({name})!')
        # Inspect all actual content XML parts (body, headers, footers, footnotes, endnotes) — excluding unused built-in styles.xml library
        xml_parts = [
            n for n in z.namelist()
            if n.startswith('word/') and n.endswith('.xml')
            and os.path.basename(n) not in ('styles.xml', 'stylesWithEffects.xml', 'settings.xml', 'webSettings.xml', 'fontTable.xml', 'numbering.xml')
            and not n.startswith('word/theme/')
        ]
        for xp in xml_parts:
            root = ET.fromstring(z.read(xp))
            # Check w:vanish, w:webHidden
            if root.findall(f'.//{WNS}vanish'):
                errors.append(f'QC-3: {fn} ({xp}) contains hidden text (w:vanish)!')
            if root.findall(f'.//{WNS}webHidden'):
                errors.append(f'QC-3: {fn} ({xp}) contains webHidden text (w:webHidden)!')
            # Check w:ins / w:del tracked changes
            if root.findall(f'.//{WNS}ins') or root.findall(f'.//{WNS}del'):
                errors.append(f'QC-3: {fn} ({xp}) contains unaccepted tracked changes!')
            # Check white font (#FFFFFF / FFFFFF) or tiny font (< 2 half-points = < 1 pt)
            for rPr in root.findall(f'.//{WNS}rPr'):
                col = rPr.find(f'{WNS}color')
                if col is not None:
                    val = (col.attrib.get(f'{WNS}val') or '').upper()
                    if val in ('FFFFFF', 'WHITE'):
                        errors.append(f'QC-3: {fn} ({xp}) contains white-colored text ({val})!')
                sz = rPr.find(f'{WNS}sz')
                if sz is not None:
                    val_sz = int(sz.attrib.get(f'{WNS}val', '20'))
                    if val_sz < 2:
                        errors.append(f'QC-3: {fn} ({xp}) contains sub-1pt text (sz={val_sz})!')
    # Check for leftover placeholder brackets like [First Author], [Insert ...], [City, Country]
    d = Document(fpath)
    full_t = '\n'.join(p.text for p in d.paragraphs)
    for ph in re.findall(r'\[(?:First Author|Second Author|Co-Author|Senior|Corresponding Author|Department|Collaborating|Full Postal|Insert|Update|Author initials|City, Country)[^\]]*\]', full_t, re.I):
        errors.append(f'QC-3: {fn} still contains unfilled placeholder: {ph}')

# Check Excel workbook for hidden sheets, hidden rows/cols, white text, or sub-1pt font
wb_style = openpyxl.load_workbook(xlsx_path, data_only=False)
for sh_name in wb_style.sheetnames:
    ws = wb_style[sh_name]
    if ws.sheet_state != 'visible':
        errors.append(f'QC-3: Excel sheet {sh_name} is hidden ({ws.sheet_state})!')
    for r_idx, dim in ws.row_dimensions.items():
        if dim.hidden:
            errors.append(f'QC-3: Excel sheet {sh_name} has hidden row {r_idx}!')
    for c_key, dim in ws.column_dimensions.items():
        if dim.hidden:
            errors.append(f'QC-3: Excel sheet {sh_name} has hidden column {c_key}!')
    for row in ws.iter_rows():
        for cell in row:
            if cell.value is None:
                continue
            fnt = cell.font
            if fnt and fnt.size is not None and fnt.size < 1:
                errors.append(f'QC-3: Excel {sh_name}!{cell.coordinate} has sub-1pt font ({fnt.size})!')
            if fnt and fnt.color and fnt.color.type == 'rgb' and fnt.color.rgb:
                rgb = fnt.color.rgb.upper()
                if rgb.endswith('FFFFFF'):
                    errors.append(f'QC-3: Excel {sh_name}!{cell.coordinate} contains white font ({rgb})!')

print(f'[QC-3 Hidden/White/Placeholder] Audited {len(docx_files)} .docx files + {len(wb_style.sheetnames)} Excel sheets.')

# Also print author metadata verification from Title Page & Cover Letter
print('\n--- VERIFIED AUTHOR METADATA (Title Page) ---')
tp_doc = Document(os.path.join(SUB, '02_Title_Page_Haematologica.docx'))
for p in tp_doc.paragraphs[:10]:
    if p.text.strip():
        print(' ', p.text.strip().replace('\n', ' | '))

print('\n' + '=' * 76)
if errors:
    print(f'QC FAILED WITH {len(errors)} ERROR(S):')
    for e in errors:
        print('  [FAIL]', e)
    raise SystemExit(1)
else:
    print('QC PASSED WITH ZERO VIOLATIONS ACROSS ALL 3 MANDATORY CHECKS!')
print('=' * 76)
