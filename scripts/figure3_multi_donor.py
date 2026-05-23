"""
Figure 3: Multi-donor replication of spatial gradients.
Panel A: GFAP gradient bar chart across 4 donors
Panel B: Br3854 tau vs Abeta specificity
Panel C: Summary heatmap of gradient strength
"""
import warnings; warnings.filterwarnings('ignore')
import numpy as np, pandas as pd, anndata as ad, os
from scipy.spatial.distance import cdist
from scipy.stats import spearmanr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import matplotlib.colors as mcolors

data_dir = r'C:\Users\MM\Desktop\gene-tau coppling\data'
out_dir = os.path.join(data_dir, 'figures')
os.makedirs(out_dir, exist_ok=True)

# Load existing results
unified = pd.read_csv(f'{data_dir}/unified_multi_donor_results.csv')
br3854_spec = pd.read_csv(f'{data_dir}/br3854_abeta_specificity.csv')

# Key genes for heatmap
key_genes = ['GFAP', 'S100B', 'VIM', 'SLC1A2', 'MBP', 'PLP1', 'GAP43', 'SNAP25', 'c2l_ast']
donors = ['Br3880', 'Br3854', 'Br3873', 'Br3874']
donor_labels = ['Br3880\n(AD, Braak VI)', 'Br3854\n(AD, Braak VI)', 'Br3873\n(AD, Braak V)', 'Br3874\n(Control, Braak IV)']

# Build heatmap matrix
rho_matrix = np.zeros((len(key_genes), len(donors)))
pval_matrix = np.zeros((len(key_genes), len(donors)))
for i, g in enumerate(key_genes):
    for j, d in enumerate(donors):
        row = unified[(unified['gene'] == g) & (unified['donor'] == d)]
        if len(row) > 0:
            # For Br3880, use original analysis values
            if d == 'Br3880':
                orig = pd.read_csv(f'{data_dir}/astrocyte_tau_distance_corr.csv')
                if g == 'c2l_ast':
                    rho_matrix[i, j] = 0.1420
                    pval_matrix[i, j] = 7.1e-62
                elif g in orig['gene'].values:
                    rho_matrix[i, j] = orig[orig['gene'] == g]['spearman_r_vs_dist'].values[0]
                    pval_matrix[i, j] = orig[orig['gene'] == g]['pval'].values[0]
                else:
                    rho_matrix[i, j] = row['rho'].values[0]
                    pval_matrix[i, j] = row['pval'].values[0]
            else:
                rho_matrix[i, j] = row['rho'].values[0]
                pval_matrix[i, j] = row['pval'].values[0]

# Load data for Br3854 tau vs Abeta scatter
ada = ad.read_h5ad(f'{data_dir}/Visium_SPG_AD_wholegenome.h5ad')
gm = pd.read_csv(f'{data_dir}/Visium_SPG_AD_gene_metadata.csv', index_col=0)
ada.var = gm[['gene_name', 'gene_type']]

all_targets = {
    'GFAP': 'ENSG00000131095', 'S100B': 'ENSG00000160307', 'AQP4': 'ENSG00000171885',
    'GLUL': 'ENSG00000135821', 'SLC1A2': 'ENSG00000110436', 'VIM': 'ENSG00000026025',
    'GJA1': 'ENSG00000152661', 'CLU': 'ENSG00000120885', 'ALDH1L1': 'ENSG00000144908',
    'MBP': 'ENSG00000197971', 'PLP1': 'ENSG00000123560', 'MAG': 'ENSG00000105695',
    'CNP': 'ENSG00000173786', 'GAP43': 'ENSG00000172020', 'SNAP25': 'ENSG00000132639',
    'STMN2': 'ENSG00000104435', 'SYT1': 'ENSG00000067715'
}

sub = ada[ada.obs['subject'] == 'Br3854'].copy()
sid = sub.obs['sample_id'].values
spatial = sub.obsm['spatial']
gene_idx = [list(ada.var_names).index(e) for e in all_targets.values()]
gene_names = list(all_targets.keys())

def compute_dist(spatial, pos_mask, sample_ids):
    dist = np.full(len(spatial), np.nan)
    for s in np.unique(sample_ids):
        m = sample_ids == s
        coords = spatial[m]
        pos = pos_mask[m]
        if pos.sum() == 0:
            continue
        dist[m] = cdist(coords, coords[pos]).min(axis=1)
    return dist

pTau_pos = sub.obs['PpTau'].values > 0
Ab_pos = sub.obs['PAbeta'].values > 0
tau_d = compute_dist(spatial, pTau_pos, sid)
ab_d = compute_dist(spatial, Ab_pos, sid)
expr = sub.X[:, gene_idx].toarray()

br3854_tau_rhos = []
br3854_ab_rhos = []
valid_genes = []
for i, g in enumerate(gene_names):
    valid_tau = np.isfinite(tau_d) & (expr[:, i] > 0)
    valid_ab = np.isfinite(ab_d) & (expr[:, i] > 0)
    if valid_tau.sum() > 50 and valid_ab.sum() > 50:
        r_t, _ = spearmanr(expr[:, i][valid_tau], tau_d[valid_tau])
        r_a, _ = spearmanr(expr[:, i][valid_ab], ab_d[valid_ab])
        br3854_tau_rhos.append(r_t)
        br3854_ab_rhos.append(r_a)
        valid_genes.append(g)

# Column colors for heatmap
col_colors = ['#d62728', '#d62728', '#ff7f0e', '#1f77b4']

# === FIGURE 3 ===
print("Figure 3: Multi-donor replication...")
fig, axes = plt.subplots(1, 3, figsize=(18, 6))

# Panel A: GFAP gradient across donors
ax = axes[0]
gfap_rhos = [rho_matrix[key_genes.index('GFAP'), j] for j in range(4)]
gfap_pvals = [pval_matrix[key_genes.index('GFAP'), j] for j in range(4)]
bars = ax.bar(range(4), gfap_rhos, color=['#d62728', '#d62728', '#ff7f0e', '#1f77b4'],
              edgecolor='black', linewidth=0.8, width=0.6)
ax.set_xticks(range(4))
ax.set_xticklabels(donor_labels, fontsize=8)
ax.set_ylabel('Spearman rho (GFAP vs tau distance)', fontsize=11)
ax.set_title('A: GFAP gradient across donors', fontsize=13, fontweight='bold')
ax.axhline(0, color='black', lw=0.8)
for j, (r, p) in enumerate(zip(gfap_rhos, gfap_pvals)):
    sig = '***' if p < 0.001 else '**' if p < 0.01 else '*' if p < 0.05 else 'ns'
    ax.text(j, r + 0.015, f'rho={r:.2f}\n{sig}', ha='center', fontsize=8, fontweight='bold')

# Panel B: Br3854 tau vs Abeta scatter
ax = axes[1]
sc = ax.scatter(br3854_ab_rhos, br3854_tau_rhos, c='black', s=30)
ax.plot([-0.25, 0.2], [-0.25, 0.2], 'k--', alpha=0.3, label='y=x')
# Highlight GFAP, VIM, MBP, GAP43
highlight = {'GFAP': '#d62728', 'VIM': '#d62728', 'MBP': '#1f77b4', 'GAP43': '#9467bd'}
for g, c in highlight.items():
    if g in valid_genes:
        i = valid_genes.index(g)
        ax.scatter(br3854_ab_rhos[i], br3854_tau_rhos[i], c=c, s=80, edgecolor='black', linewidth=1.5, zorder=5)
        ax.annotate(g, (br3854_ab_rhos[i], br3854_tau_rhos[i]), fontsize=9, fontweight='bold',
                    xytext=(5, 5), textcoords='offset points')
# Label some other points
for i, g in enumerate(valid_genes):
    if g not in highlight:
        ax.annotate(g, (br3854_ab_rhos[i], br3854_tau_rhos[i]), fontsize=6, alpha=0.6,
                    xytext=(2, 2), textcoords='offset points')
ax.set_xlabel('Spearman rho vs Abeta distance', fontsize=11)
ax.set_ylabel('Spearman rho vs tau distance', fontsize=11)
ax.set_title('B: Br3854 tau vs Abeta specificity', fontsize=13, fontweight='bold')
ax.legend(fontsize=9)

# Panel C: Heatmap
ax = axes[2]
norm = mcolors.TwoSlopeNorm(vmin=-0.4, vcenter=0, vmax=0.4)
cmap = plt.cm.RdYlBu_r
im = ax.imshow(rho_matrix, aspect='auto', cmap=cmap, norm=norm)
ax.set_xticks(range(4))
ax.set_xticklabels(donor_labels, fontsize=7, rotation=45, ha='right')
ax.set_yticks(range(len(key_genes)))
ax.set_yticklabels(key_genes, fontsize=9)
ax.set_title('C: Gradient strength heatmap', fontsize=13, fontweight='bold')

# Annotate cells with rho values and significance
for i in range(len(key_genes)):
    for j in range(4):
        r = rho_matrix[i, j]
        p = pval_matrix[i, j]
        sig = '***' if p < 0.001 else '**' if p < 0.01 else '*' if p < 0.05 else 'ns'
        text_color = 'white' if abs(r) > 0.25 else 'black'
        ax.text(j, i, f'{r:.2f}\n{sig}', ha='center', va='center', fontsize=6.5, color=text_color, fontweight='bold')

plt.colorbar(im, ax=ax, fraction=0.046, label='Spearman rho')

plt.tight_layout()
plt.savefig(os.path.join(out_dir, 'Figure3_multi_donor.png'), dpi=300, bbox_inches='tight')
plt.close()
print("  Saved: Figure3_multi_donor.png")

# Also generate Br3854-specific Supplementary Figure
print("Supplementary Figure 3: Br3854 spatial maps...")
fig, axes = plt.subplots(1, 3, figsize=(16, 5))
sections = np.unique(sid)
sid_display = sections[0]
m = sid == sid_display

# pTau map
ax = axes[0]
sc = ax.scatter(spatial[m, 0], spatial[m, 1], c=sub.obs['PpTau'].values[m], s=5, cmap='viridis')
ax.set_title(f'Br3854 pTau ({sid_display})', fontsize=10)
ax.set_aspect('equal')
ax.axis('off')
plt.colorbar(sc, ax=ax, fraction=0.046, label='PpTau')

# GFAP expression
ax = axes[1]
gfap_idx = list(all_targets.keys()).index('GFAP')
gfap_expr = expr[:, gfap_idx]
sc = ax.scatter(spatial[m, 0], spatial[m, 1], c=gfap_expr[m], s=5, cmap='Reds')
ax.set_title('Br3854 GFAP expression', fontsize=10)
ax.set_aspect('equal')
ax.axis('off')
plt.colorbar(sc, ax=ax, fraction=0.046, label='GFAP')

# GAP43 expression
ax = axes[2]
gap43_idx = list(all_targets.keys()).index('GAP43')
gap43_expr = expr[:, gap43_idx]
sc = ax.scatter(spatial[m, 0], spatial[m, 1], c=gap43_expr[m], s=5, cmap='Purples')
ax.set_title('Br3854 GAP43 expression', fontsize=10)
ax.set_aspect('equal')
ax.axis('off')
plt.colorbar(sc, ax=ax, fraction=0.046, label='GAP43')

plt.tight_layout()
plt.savefig(os.path.join(out_dir, 'Supplementary_Figure3_Br3854_maps.png'), dpi=300, bbox_inches='tight')
plt.close()
print("  Saved: Supplementary_Figure3_Br3854_maps.png")

print("\nDone.")
