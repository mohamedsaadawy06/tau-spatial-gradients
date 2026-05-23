"""
Gradient analysis on Br3854 (second AD donor, replication).
Same pipeline as Br3880: tau-distance vs astrocyte/myelin/neuron gene expression.
Also run Br3873 and Br3874 as negative controls (low tau expect no gradient).
"""
import warnings; warnings.filterwarnings('ignore')
import numpy as np, pandas as pd, anndata as ad, os
from scipy.spatial.distance import cdist
from scipy.stats import spearmanr

data_dir = r'C:\Users\MM\Desktop\gene-tau coppling\data'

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
gene_names = list(all_targets.keys())

print("Loading Visium...")
ada = ad.read_h5ad(f'{data_dir}/Visium_SPG_AD_wholegenome.h5ad')
gm = pd.read_csv(f'{data_dir}/Visium_SPG_AD_gene_metadata.csv', index_col=0)
ada.var = gm[['gene_name', 'gene_type']]

# Map ENSG to matrix indices
gene_idx_map = {}
for sym, ensg in all_targets.items():
    if ensg in ada.var_names:
        gene_idx_map[sym] = list(ada.var_names).index(ensg)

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

def analyze_donor(sub):
    donor = sub.obs['subject'].iloc[0]
    sample_ids = sub.obs['sample_id'].values
    sections = np.unique(sample_ids)
    spatial = sub.obsm['spatial']
    ppTau = sub.obs['PpTau'].values
    tau_dist = compute_dist(spatial, ppTau, sample_ids, sections)
    valid = np.isfinite(tau_dist)
    
    n_pos = (ppTau > 0).sum()
    max_dist = np.nanmax(tau_dist)
    
    expr = sub.X[:, [gene_idx_map[g] for g in gene_names]].toarray()
    expr_df = pd.DataFrame(expr, columns=gene_names)
    
    results = []
    for g in gene_names:
        r, p = spearmanr(expr_df[g].values[valid], tau_dist[valid])
        results.append({'donor': donor, 'gene': g, 'spearman_r': r, 'pval': p,
                       'spots': valid.sum(), 'pTau_pos': n_pos, 'max_dist_um': max_dist})
    
    # Cell-type proportion
    r_ast, p_ast = spearmanr(sub.obs['c2l_ast'].values[valid], tau_dist[valid])
    results.append({'donor': donor, 'gene': 'c2l_ast', 'spearman_r': r_ast,
                    'pval': p_ast, 'spots': valid.sum(), 'pTau_pos': n_pos, 'max_dist_um': max_dist})
    
    return pd.DataFrame(results), tau_dist, expr_df

all_results = []
for subj in ['Br3880', 'Br3854', 'Br3873', 'Br3874']:
    print(f"\n--- {subj} ---")
    mask = ada.obs['subject'] == subj
    sub = ada[mask].copy()
    n_spots = sub.n_obs
    n_pTau = (sub.obs['PpTau'].values > 0).sum()
    print(f"  Spots: {n_spots}, pTau+: {n_pTau} ({n_pTau/n_spots*100:.0f}%)")
    
    res, tau_dist, expr_df = analyze_donor(sub)
    all_results.append(res)
    
    # Print key genes
    for g in ['GFAP', 'SLC1A2', 'MBP', 'GAP43', 'c2l_ast']:
        row = res[res['gene'] == g].iloc[0]
        print(f"  {g:10s}  rho={row['spearman_r']:+.4f}  p={row['pval']:.2e}")

# Combine and save
all_res = pd.concat(all_results, ignore_index=True)
all_res.to_csv(f'{data_dir}/multi_donor_gradient_results.csv', index=False)
print(f"\nSaved: multi_donor_gradient_results.csv")

# Summary table
print("\n=== Summary ===")
print(f"{'Donor':10s} {'Gene':10s} {'rho':8s} {'pval':10s} {'Gradient?':10s}")
print("-" * 48)
for d in ['Br3880', 'Br3854', 'Br3873', 'Br3874']:
    dr = all_res[all_res['donor'] == d]
    for g in ['GFAP', 'MBP', 'GAP43', 'c2l_ast']:
        row = dr[dr['gene'] == g].iloc[0]
        has_grad = "YES" if abs(row['spearman_r']) > 0.05 and row['pval'] < 0.05 else "no"
        print(f"{d:10s} {g:10s} {row['spearman_r']:+.4f}  {row['pval']:.2e}  {has_grad:10s}")

print("\nDone.")
