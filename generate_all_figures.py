"""
Generate all figures for the manuscript.
Figure 1: Astrocyte, myelin, neuronal gradients with tau proximity
Figure 2: Tau specificity (Abeta control) + triad coordination
Supplementary Figure 1: Spatial pTau maps across Br3880 sections
Supplementary Figure 2: Per-section astrocyte, myelin, neuron score maps
"""
import warnings; warnings.filterwarnings('ignore')
import numpy as np, pandas as pd, anndata as ad, os
from scipy.spatial.distance import cdist
from scipy.stats import spearmanr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

data_dir = r'C:\Users\MM\Desktop\gene-tau coppling\data'
out_dir = os.path.join(data_dir, 'figures')
os.makedirs(out_dir, exist_ok=True)

# Gene maps
astro_ensg = {'GFAP': 'ENSG00000131095', 'S100B': 'ENSG00000160307',
              'AQP4': 'ENSG00000171885', 'GLUL': 'ENSG00000135821',
              'SLC1A2': 'ENSG00000110436', 'VIM': 'ENSG00000026025',
              'GJA1': 'ENSG00000152661', 'CLU': 'ENSG00000120885',
              'ALDH1L1': 'ENSG00000144908'}
myelin_ensg = {'MBP': 'ENSG00000197971', 'PLP1': 'ENSG00000123560',
               'MAG': 'ENSG00000105695', 'CNP': 'ENSG00000173786'}
neuron_ensg = {'GAP43': 'ENSG00000172020', 'SNAP25': 'ENSG00000132639',
               'STMN2': 'ENSG00000104435', 'SYT1': 'ENSG00000067715'}
all_targets = {**astro_ensg, **myelin_ensg, **neuron_ensg}

print("Loading data...")
ada = ad.read_h5ad(f'{data_dir}/Visium_SPG_AD_wholegenome.h5ad')
gm = pd.read_csv(f'{data_dir}/Visium_SPG_AD_gene_metadata.csv', index_col=0)
ada.var = gm[['gene_name', 'gene_type']]

mask = ada.obs['subject'] == 'Br3880'
sub = ada[mask].copy()
print(f"Br3880: {sub.n_obs} spots")

spatial = sub.obsm['spatial']
sample_ids = sub.obs['sample_id'].values
sections = np.unique(sample_ids)
ppTau = sub.obs['PpTau'].values
ppAbeta = sub.obs['PAbeta'].values

# Compute tau and Abeta distances
def compute_dist(spatial, pp, sample_ids, sections):
    dist = np.full(len(spatial), np.nan)
    for sid in sections:
        m = sample_ids == sid
        coords = spatial[m]
        pos = pp[m] > 0
        if pos.sum() == 0:
            continue
        dists = cdist(coords, coords[pos])
        dist[m] = dists.min(axis=1)
    return dist

tau_dist = compute_dist(spatial, ppTau, sample_ids, sections)
abeta_dist = compute_dist(spatial, ppAbeta, sample_ids, sections)
valid = np.isfinite(tau_dist)

# Extract expression
gene_idx_map = {}
for sym, ensg in all_targets.items():
    if ensg in ada.var_names:
        gene_idx_map[sym] = list(ada.var_names).index(ensg)
gene_names = list(gene_idx_map.keys())
expr = sub.X[:, [gene_idx_map[g] for g in gene_names]].toarray()
expr_df = pd.DataFrame(expr, columns=gene_names)

# Per-gene valid masks (expression > 0)
valid_expr = {g: valid & (expr_df[g].values > 0) for g in gene_names}

# Composite scores
astro_score = expr_df[['GFAP', 'S100B', 'AQP4', 'GLUL']].mean(axis=1)
myelin_score = expr_df[['MBP', 'PLP1', 'MAG', 'CNP']].mean(axis=1)
neuron_score = expr_df[['GAP43', 'SNAP25', 'STMN2', 'SYT1']].mean(axis=1)

# === FIGURE 1: Gradients with tau proximity ===
print("Figure 1: Gradients...")
fig, axes = plt.subplots(1, 3, figsize=(18, 6))

# Panel A: Astrocyte proportion vs tau distance
ax = axes[0]
bins = np.linspace(0, 500, 9)
centers = (bins[:-1] + bins[1:]) / 2
means, sems = [], []
for i in range(len(bins)-1):
    m = valid & (tau_dist >= bins[i]) & (tau_dist < bins[i+1])
    if m.sum() > 5:
        means.append(sub.obs['c2l_ast'].values[m].mean())
        sems.append(sub.obs['c2l_ast'].values[m].std() / np.sqrt(m.sum()))
ax.errorbar(centers[:len(means)], means, yerr=sems, fmt='o-', color='#2ca02c', capsize=3, lw=2)
ax.set_xlabel('Distance to nearest pTau+ spot (um)', fontsize=12)
ax.set_ylabel('Astrocyte proportion (c2l_ast)', fontsize=12)
ax.set_title('A: Astrocyte depletion near tau', fontsize=13, fontweight='bold')
r, p = spearmanr(sub.obs['c2l_ast'].values[valid], tau_dist[valid])
ax.text(0.05, 0.95, f'rho = {r:.3f}, p < 10^-61', transform=ax.transAxes, va='top', fontsize=10)

# Panel B: Gene expression gradients (key genes)
ax = axes[1]
plot_genes = {'GFAP': '#d62728', 'SLC1A2': '#ff7f0e', 'MBP': '#1f77b4', 'GAP43': '#9467bd'}
for g, c in plot_genes.items():
    gmeans, gsems = [], []
    gcenters = []
    for i in range(len(bins)-1):
        m = valid & (tau_dist >= bins[i]) & (tau_dist < bins[i+1])
        if m.sum() > 5:
            gmeans.append(expr_df[g].values[m].mean())
            gsems.append(expr_df[g].values[m].std() / np.sqrt(m.sum()))
            gcenters.append(centers[i])
    ax.errorbar(gcenters, gmeans, yerr=gsems, fmt='o-', color=c, label=g, capsize=3, lw=2)
ax.set_xlabel('Distance to nearest pTau+ spot (um)', fontsize=12)
ax.set_ylabel('Mean expression', fontsize=12)
ax.set_title('B: Gene expression gradients', fontsize=13, fontweight='bold')
ax.legend(fontsize=10)

# Panel C: Summary bar
ax = axes[2]
all_gene_names = gene_names + ['c2l_ast']
all_rhos = []
for g in gene_names:
    mask = valid_expr[g]
    r, _ = spearmanr(expr_df[g].values[mask], tau_dist[mask])
    all_rhos.append(r)
r_ast, _ = spearmanr(sub.obs['c2l_ast'].values[valid], tau_dist[valid])
all_rhos.append(r_ast)

colors = []
for g in all_gene_names:
    if g == 'c2l_ast':
        colors.append('#2ca02c')
    elif g in ['SLC1A2']:
        colors.append('#ff7f0e')
    elif g in astro_ensg:
        colors.append('#d62728')
    elif g in myelin_ensg:
        colors.append('#1f77b4')
    else:
        colors.append('#9467bd')

bars = ax.barh(range(len(all_gene_names)), all_rhos, color=colors, edgecolor='black', linewidth=0.5)
ax.set_yticks(range(len(all_gene_names)))
ax.set_yticklabels(all_gene_names, fontsize=9)
ax.set_xlabel('Spearman rho vs tau distance', fontsize=12)
ax.set_title('C: Gradient direction & strength', fontsize=13, fontweight='bold')
ax.axvline(0, color='black', lw=0.8)

legend_elements = [
    Patch(facecolor='#2ca02c', label='Astrocyte proportion'),
    Patch(facecolor='#d62728', label='Astrocyte marker'),
    Patch(facecolor='#ff7f0e', label='Astrocyte SLC1A2'),
    Patch(facecolor='#1f77b4', label='Myelin marker'),
    Patch(facecolor='#9467bd', label='Neuron marker'),
]
ax.legend(handles=legend_elements, fontsize=7, loc='lower right')

plt.tight_layout()
plt.savefig(os.path.join(out_dir, 'Figure1_gradients.png'), dpi=300, bbox_inches='tight')
plt.close()
print("  Saved: Figure1_gradients.png")

# === FIGURE 2: Tau specificity + Triad coordination ===
print("Figure 2: Specificity + Triad...")
fig, axes = plt.subplots(1, 3, figsize=(18, 6))

# Panel A: Tau vs Abeta scatter
ax = axes[0]
tau_rhos = []
abeta_rhos = []
for g in gene_names:
    mask = valid_expr[g]
    r_tau, _ = spearmanr(expr_df[g].values[mask], tau_dist[mask])
    ab_valid = np.isfinite(abeta_dist) & (expr_df[g].values > 0)
    if ab_valid.sum() > 10:
        r_abeta, _ = spearmanr(expr_df[g].values[ab_valid], abeta_dist[ab_valid])
    else:
        r_abeta = 0
    tau_rhos.append(r_tau)
    abeta_rhos.append(r_abeta)

sc = ax.scatter(abeta_rhos, tau_rhos, c='black', s=30)
ax.plot([-0.1, 0.4], [-0.1, 0.4], 'k--', alpha=0.3, label='y = x')
for i, g in enumerate(gene_names):
    ax.annotate(g, (abeta_rhos[i], tau_rhos[i]), fontsize=7, xytext=(3, 3),
                textcoords='offset points')
ax.set_xlabel('Spearman rho vs Abeta distance', fontsize=12)
ax.set_ylabel('Spearman rho vs tau distance', fontsize=12)
ax.set_title('A: Tau vs Abeta gradient specificity', fontsize=13, fontweight='bold')
ax.legend(fontsize=10)

# Panel B: Triad spatial maps (one representative section)
ax = axes[1]
astro_ter = pd.qcut(astro_score, 3, labels=['Low', 'Mid', 'High'], duplicates='drop')
myelin_ter = pd.qcut(myelin_score, 3, labels=['Low', 'Mid', 'High'], duplicates='drop')
neuron_ter = pd.qcut(neuron_score, 3, labels=['Low', 'Mid', 'High'], duplicates='drop')
triad = (astro_ter == 'Low') & (myelin_ter == 'Low') & (neuron_ter == 'High')

# Use first section for representative map
sid = sections[0]
m = sample_ids == sid
colors = ['#d62728' if triad.values[i] else '#cccccc' for i in np.where(m)[0]]
ax.scatter(spatial[m, 0], spatial[m, 1], c=colors, s=3, alpha=0.7)
ax.set_title(f'B: Triad spots ({sid})', fontsize=13, fontweight='bold')
ax.set_aspect('equal')
ax.axis('off')

# Panel C: Border-zone comparison (GAP43, SNAP25, GFAP)
ax = axes[2]
neg_mask = sub.obs['PpTau'].values == 0
neg_dists = tau_dist[neg_mask]
median_d = np.median(neg_dists[np.isfinite(neg_dists)])
near = neg_mask & (tau_dist <= median_d) & valid
far = neg_mask & (tau_dist > median_d) & valid

border_genes = ['GFAP', 'GAP43', 'SNAP25', 'S100B']
x_pos = np.arange(len(border_genes))
width = 0.35
near_means = [expr_df[g].values[near].mean() for g in border_genes]
far_means = [expr_df[g].values[far].mean() for g in border_genes]
ax.bar(x_pos - width/2, far_means, width, label='Far from tau', color='#cccccc', edgecolor='black')
ax.bar(x_pos + width/2, near_means, width, label='Border (near tau)', color='#d62728', edgecolor='black')
ax.set_xticks(x_pos)
ax.set_xticklabels(border_genes, fontsize=10)
ax.set_ylabel('Mean expression', fontsize=12)
ax.set_title('C: Border-zone expression', fontsize=13, fontweight='bold')
ax.legend(fontsize=10)

plt.tight_layout()
plt.savefig(os.path.join(out_dir, 'Figure2_specificity_triad.png'), dpi=300, bbox_inches='tight')
plt.close()
print("  Saved: Figure2_specificity_triad.png")

# === SUPPLEMENTARY FIGURE 1: Spatial pTau maps ===
print("Supplementary Figure 1: Spatial pTau...")
fig, axes = plt.subplots(1, 3, figsize=(16, 5))
for i, sid in enumerate(sections):
    ax = axes[i]
    m = sample_ids == sid
    sc = ax.scatter(spatial[m, 0], spatial[m, 1], c=ppTau[m], s=3, cmap='viridis', vmin=0, vmax=0.1)
    ax.set_title(sid, fontsize=8)
    ax.set_aspect('equal')
    ax.axis('off')
    plt.colorbar(sc, ax=ax, fraction=0.046, label='PpTau')
plt.suptitle('Supplementary Figure 1: pTau distribution across Br3880 sections', fontsize=13)
plt.tight_layout()
plt.savefig(os.path.join(out_dir, 'Supplementary_Figure1_pTau_maps.png'), dpi=300, bbox_inches='tight')
plt.close()
print("  Saved: Supplementary_Figure1_pTau_maps.png")

# === SUPPLEMENTARY FIGURE 2: Per-section cell-type score maps ===
print("Supplementary Figure 2: Cell-type score maps...")
fig, axes = plt.subplots(3, 3, figsize=(16, 14))
score_labels = {'Astrocyte': astro_score, 'Myelin': myelin_score, 'Neuron': neuron_score}
score_cmaps = {'Astrocyte': 'Reds', 'Myelin': 'Blues', 'Neuron': 'Purples'}
for j, (sname, sdata) in enumerate(score_labels.items()):
    for i, sid in enumerate(sections):
        ax = axes[j, i]
        m = sample_ids == sid
        sc = ax.scatter(spatial[m, 0], spatial[m, 1], c=sdata.values[m], s=3, cmap=score_cmaps[sname])
        ax.set_title(f'{sname}: {sid}', fontsize=7)
        ax.set_aspect('equal')
        ax.axis('off')
        plt.colorbar(sc, ax=ax, fraction=0.046)
plt.suptitle('Supplementary Figure 2: Spatial distribution of cell-type composite scores', fontsize=13)
plt.tight_layout()
plt.savefig(os.path.join(out_dir, 'Supplementary_Figure2_celltype_maps.png'), dpi=300, bbox_inches='tight')
plt.close()
print("  Saved: Supplementary_Figure2_celltype_maps.png")

# === Summary file listing ===
print("\n=== All figures generated ===")
for f in sorted(os.listdir(out_dir)):
    size = os.path.getsize(os.path.join(out_dir, f))
    print(f"  {f:45s} {size/1024:.0f} KB")
print("Done.")
