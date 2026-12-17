import os
import numpy as np
from PIL import Image
import matplotlib.pyplot as plt

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIG_SRC = os.path.join(BASE, 'figures')
FIG_DST = os.path.join(BASE, 'submission_haematologica', 'figures')
os.makedirs(FIG_DST, exist_ok=True)

# Map existing 300 DPI verified figures to exact Haematologica numbering (6 Main + 2 Online Supplementary)
# For Haematologica journal upload, each figure has its exact synchronized title cleanly rendered at 300 DPI.
mapping = [
    ('fig1_normal_mds_aml_landscape.png',
     'Figure_1_Normal_MDS_AML_Landscape.png',
     'Figure 1. Asymmetric Physiological Silencing, Two-Wave MDS Activation & Inter-Cluster HOX Decoupling'),
    ('fig7_phaseC_epigenetics_and_mds_clinical.png',
     'Figure_2_Epigenetic_TAD_Switch_and_MDS_Clinical.png',
     'Figure 2. HOXA6|HOXA7 TAD Methylation Switch, SAMHD1 Cis-Methylation & Clinical MDS Cytopenias/Transformation'),
    ('fig6_phaseB_scrna_rigor_pseudotime.png',
     'Figure_3_SingleCell_Rigor_Pseudotime_and_MDS_11Donors.png',
     'Figure 3. Donor-Level Single-Cell Rigor (127,623 Cells), Genotype Stratification & Myeloid Differentiation Pseudotime'),
    ('fig2_aml_hox_subtypes_clinical.png',
     'Figure_4_AML_Quadrants_Hierarchy_and_Survival.png',
     'Figure 4. Four-Quadrant AML HOXA/HOXB Architecture, Driver Genetics, Deconvolved Hierarchies & Survival Audit'),
    ('fig5_phaseA_drug_vulnerabilities_du_hox.png',
     'Figure_5_BeatAML2_Drug_Vulnerabilities_and_DU_HOX.png',
     'Figure 5. BeatAML 2.0 149-Drug Scan, 13-Mutation Independence of DU-HOX Venetoclax Resistance & Rescue Classes'),
    ('fig8_external_validation_fimm_gse205490_finland.png',
     'Figure_6_Transatlantic_FIMM_Paired_scRNA_and_Finland_VENHMA.png',
     'Figure 6. Transatlantic FIMM Drug Replication, Paired MDS→sAML Single-Cell Evolution & Real-World VEN+HMA OS'),
    ('fig3_scrna_hierarchy_perturbation.png',
     'Online_Supplementary_Figure_S1.png',
     'Online Supplementary Figure S1. Single-Cell Residual-Normal Controls, Dual-Resistance Hub & AML Patient Archetypes'),
    ('fig4_cytopenias_and_hma_resistance.png',
     'Online_Supplementary_Figure_S2.png',
     'Online Supplementary Figure S2. MDS Erythroid Suppression, AML 3\'→5\' Blood Collinearity & Paired Pre/Post-AZA Remodeling'),
]

def replace_top_banner(src_path, dst_path, new_title):
    im = Image.open(src_path).convert('RGB')
    arr = np.array(im)
    H, W, _ = arr.shape
    # Detect non-white rows in the top 15% of the image to find the exact suptitle band
    non_white = (arr < 245).any(axis=2).any(axis=1)
    top_limit = int(H * 0.14)
    # Find first dark row (start of suptitle), then first continuous white gap >= 35 px after it
    first_ink = None
    cut_y = None
    white_run = 0
    for y in range(top_limit):
        if non_white[y]:
            if first_ink is None:
                first_ink = y
            white_run = 0
        else:
            if first_ink is not None:
                white_run += 1
                if white_run >= 35:
                    cut_y = y - white_run + 10
                    break
    if cut_y is None:
        cut_y = int(H * 0.055)

    body = im.crop((0, cut_y, W, H))
    # Render a crisp 300 DPI header strip of exact width W using matplotlib Arial bold
    dpi = 300
    header_h_px = 145
    fig = plt.figure(figsize=(W / dpi, header_h_px / dpi), dpi=dpi, facecolor='white')
    ax = fig.add_axes([0, 0, 1, 1])
    ax.axis('off')
    ax.set_facecolor('white')
    fs = 12.2 if len(new_title) < 95 else 11.2
    ax.text(0.5, 0.48, new_title, ha='center', va='center', fontsize=fs,
            fontweight='bold', fontfamily='Arial', color='#111111', transform=ax.transAxes)
    fig.canvas.draw()
    buf = np.asarray(fig.canvas.buffer_rgba())[:, :, :3]
    plt.close(fig)
    hdr_im = Image.fromarray(buf).resize((W, header_h_px), Image.Resampling.LANCZOS)

    out_im = Image.new('RGB', (W, header_h_px + body.height), (255, 255, 255))
    out_im.paste(hdr_im, (0, 0))
    out_im.paste(body, (0, header_h_px))
    out_im.save(dst_path, dpi=(300, 300))
    print(f'STAGED {os.path.basename(dst_path):60s} | cut_y={cut_y:3d}px | size={out_im.size}')

for src_n, dst_n, ttl in mapping:
    replace_top_banner(os.path.join(FIG_SRC, src_n), os.path.join(FIG_DST, dst_n), ttl)
