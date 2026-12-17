import os
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils.dataframe import dataframe_to_rows

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(BASE, 'results')
TAB = os.path.join(BASE, 'tables')
SUB = os.path.join(BASE, 'submission_haematologica')
os.makedirs(SUB, exist_ok=True)

wb = Workbook()
wb.remove(wb.active)

hdr_fill = PatternFill('solid', fgColor='EDF2F7')
hdr_font = Font(name='Arial', size=10, bold=True, color='102A43')
body_font = Font(name='Arial', size=9.5, color='111111')
alt_fill = PatternFill('solid', fgColor='F7FAFC')
thin = Side(border_style='thin', color='CBD5E1')
border = Border(left=thin, right=thin, top=thin, bottom=thin)

def add_sheet(name, title_row, df):
    ws = wb.create_sheet(title=name[:31])
    ws.append([title_row])
    ws['A1'].font = Font(name='Arial', size=11, bold=True, color='102A43')
    ws.append([])
    for r_idx, row in enumerate(dataframe_to_rows(df, index=False, header=True), start=3):
        ws.append(row)
        for c_idx in range(1, len(row) + 1):
            cell = ws.cell(row=r_idx, column=c_idx)
            cell.border = border
            if r_idx == 3:
                cell.fill = hdr_fill
                cell.font = hdr_font
                cell.alignment = Alignment(horizontal='center', vertical='center', wrap_text=True)
            else:
                cell.font = body_font
                if r_idx % 2 == 0:
                    cell.fill = alt_fill
                cell.alignment = Alignment(vertical='center')
    ws.row_dimensions[3].height = 24
    ws.freeze_panes = 'A4'
    for col in ws.columns:
        col_letter = col[0].column_letter
        max_len = 10
        for cell in col[2:]:
            v = '' if cell.value is None else str(cell.value)
            max_len = max(max_len, min(len(v), 48))
        ws.column_dimensions[col_letter].width = max_len + 3

# S1: Single-Cell LMM & Epigenetics Summary (Former Table 3)
s1 = pd.read_csv(os.path.join(TAB, 'Table3_SingleCell_LMM_and_Epigenetic_Summary.csv'))
add_sheet('S1_scRNA_LMM_Epigenetics', 'Online Supplementary Table S1. Donor-Level Single-Cell LMM, Longitudinal MDS-to-sAML Evolution, and DNA Methylation Summary', s1)

# S2: De Novo DU-HOX & Prim-HOX Signatures
du = pd.read_csv(os.path.join(RES, 'phaseA_du_hox_core_signature.csv')).head(30).copy()
du.insert(0, 'Signature', 'DU_HOX_sc30')
pr = pd.read_csv(os.path.join(RES, 'phaseA_prim_hox_specific.csv')).head(30).copy()
pr.insert(0, 'Signature', 'Prim_HOX_sc30')
s2 = pd.concat([du, pr], ignore_index=True)
add_sheet('S2_DU_Prim_HOX_Signatures', 'Online Supplementary Table S2. De Novo Single-Cell Derived DU-HOX (30 genes) and Prim-HOX (30 genes) Signatures (GSE116256)', s2)

# S3: BeatAML 2.0 149-Drug Scan + Multivariable & Monocytic-Hierarchy Sensitivity Audits
s3a = pd.read_csv(os.path.join(RES, 'phaseA_beataml2_drug_scan_all.csv'))
add_sheet('S3a_BeatAML_149Drugs', 'Online Supplementary Table S3A. Complete BeatAML 2.0 149-Drug Ex Vivo Scan Comparing DU-HOX vs Prim-HOX (N=471)', s3a)

s3b = pd.read_csv(os.path.join(RES, 'phaseA_drug_multivariable_independence.csv'))
add_sheet('S3b_BeatAML_13Mut_MV', 'Online Supplementary Table S3B. BeatAML 2.0 Multivariable OLS Adjusted for 13 Driver Mutations + ELN2017', s3b)

s3c = pd.read_csv(os.path.join(RES, 'haematologica_vg_mono_adjusted_drugs.csv'))
add_sheet('S3c_BeatAML_VG_Mono_Adj', 'Online Supplementary Table S3C. Sensitivity Audit Adjusting Simultaneously for van Galen Monocytic/HSC Hierarchy + 13 Mutations + ELN2017', s3c)

# S4: FIMM Transatlantic Concordance (78 Shared Drugs) + Key 515-Drug Validation
s4a = pd.read_csv(os.path.join(RES, 'phaseD_beataml_vs_fimm_drug_concordance.csv'))
add_sheet('S4a_FIMM_78Shared_Drugs', 'Online Supplementary Table S4A. Transatlantic Replication Concordance Across 78 Shared Drugs (US BeatAML 2.0 vs European FIMM)', s4a)

s4b = pd.read_csv(os.path.join(RES, 'phaseD_fimm_515drugs_du_hox_named.csv')).sort_values('p_DU_vs_Prim').head(80)
add_sheet('S4b_FIMM_Top80_Drugs', 'Online Supplementary Table S4B. Top 80 Differentiating Compounds in European FIMM 515-Drug AML Screen (N=132)', s4b)

# S5: Finland Real-World VEN+HMA Clinical Validation & Joint Cox C-index
s5a = pd.read_csv(os.path.join(RES, 'phaseD_finland_venhma_clinical_stats.csv'))
add_sheet('S5a_Finland_VENHMA_OS', 'Online Supplementary Table S5A. Real-World Clinical VEN+HMA Refractoriness and Multivariable OS (Finland, N=74 Sorted Blasts)', s5a)

s5b = pd.read_csv(os.path.join(RES, 'haematologica_finland_joint_cox_cindex.csv'))
add_sheet('S5b_Finland_Cindex_LRT', 'Online Supplementary Table S5B. Incremental Prognostic Discrimination (C-index & LRT) Adding SAMHD1/BCL2L1/BCL2 to Clinical Baseline', s5b)

# S6: MDS Clinical Cytopenias, Mutations, AML Transformation & LFS (GSE58831)
s6a = pd.read_csv(os.path.join(RES, 'phaseC_gse58831_cytopenias_adjusted.csv'))
add_sheet('S6a_MDS_Cytopenias_Adj', 'Online Supplementary Table S6A. Blast-, Age-, and del(5q)-Adjusted MDS Clinical Cytopenia Models (GSE58831, N=125-151)', s6a)

s6b = pd.read_csv(os.path.join(RES, 'phaseC_gse58831_aml_transformation_lfs.csv'))
add_sheet('S6b_MDS_AML_Transf_LFS', 'Online Supplementary Table S6B. Time to AML Transformation and Leukemia-Free Survival Cox Models (GSE58831, N=109)', s6b)

# S7: TCGA-LAML 450K DNA Methylation & 11-Donor GSE180298 + Paired GSE205490
s7a = pd.read_csv(os.path.join(RES, 'phaseC_tcga_hm450_cis_coupling.csv'))
add_sheet('S7a_TCGA_450K_CisMeth', 'Online Supplementary Table S7A. TCGA-LAML 450K Cis DNA Methylation-Expression Coupling Across HOXA, HOXB, and SAMHD1 (N=170)', s7a)

s7b = pd.read_csv(os.path.join(RES, 'phaseB_gse180298_per_donor_summary.csv'))
add_sheet('S7b_GSE180298_11Donors', 'Online Supplementary Table S7B. Per-Donor Single-Cell Audit Across 11 Donors (104,240 CD34+ HSPCs, GSE180298)', s7b)

s7c = pd.read_csv(os.path.join(RES, 'phaseD_gse205490_paired_mds_saml_evolution.csv'))
add_sheet('S7c_GSE205490_Paired', 'Online Supplementary Table S7C. Same-Patient Longitudinal MDS-to-sAML Single-Cell Evolution (GSE205490 Pt17, 9,188 cells)', s7c)

out_xlsx = os.path.join(SUB, '05_Online_Supplementary_Tables_S1_to_S7.xlsx')
wb.save(out_xlsx)
print(f'SAVED {out_xlsx} with {len(wb.sheetnames)} formatted sheets: {wb.sheetnames}')
