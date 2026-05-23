"""
Regenerate Br3880 analysis with zero-expression filtering, matching the multi-donor pipeline.
Saves: astrocyte_tau_distance_corr.csv, abeta_specificity_results.csv, permutation_test_results.csv
"""
import warnings; warnings.filterwarnings('ignore')
import numpy as np, pandas as pd, anndata as ad, os
from scipy.spatial.distance import cdist
from scipy.stats import spearmanr
np.random.seed(42)

data_dir = r'C:\Users\MM\Desktop\gene-tau coppling\data'
ada = ad.read_h5ad(f'{data_dir}/Visium_SPG_AD_wholegenome.h5ad')
gm = pd.read_csv(f'{data_dir}/Visium_SPG_AD_gene_metadata.csv', index_col=0)
ada.var = gm[['gene_name', 'gene_type']]

targets = {
    'GFAP': 'ENSG00000131095', 'S100B': 'ENSG00000160307', 'AQP4': 'ENSG00000171885',
    'GLUL': 'ENSG00000135821', 'SLC1A2': 'ENSG00000110436', 'VIM': 'ENSG00000026025',
    'GJA1': 'ENSG00000152661', 'CLU': 'ENSG00000120885', 'ALDH1L1': 'ENSG00000144908',
    'MBP': 'ENSG00000197971', 'PLP1': 'ENSG00000123560', 'MAG': 'ENSG00000105695',
    'CNP': 'ENSG00000173786', 'GAP43': 'ENSG00000172020', 'SNAP25': 'ENSG00000132639',
    'STMN2': 'ENSG00000104435', 'SYT1': 'ENSG00000067715'
}
gene_names = list(targets.keys())
gene_idx = [list(ada.var_names).index(e) for e in targets.values()]

def compute_dist(spatial, pos_mask, sample_ids):
    dist = np.full(len(spatial), np.nan)
    for sid in np.unique(sample_ids):
        m = sample_ids == sid
        coords = spatial[m]
        pos = pos_mask[m]
        if pos.sum() == 0:
            continue
        dist[m] = cdist(coords, coords[pos]).min(axis=1)
    return dist

# Focus on Br3880
sub = ada[ada.obs['subject'] == 'Br3880'].copy()
sid = sub.obs['sample_id'].values
spatial = sub.obsm['spatial']
pTau_pos = sub.obs['PpTau'].values > 0
Ab_pos = sub.obs['PAbeta'].values > 0
tau_d = compute_dist(spatial, pTau_pos, sid)
ab_d = compute_dist(spatial, Ab_pos, sid)
expr = sub.X[:, gene_idx].toarray()

# Save Br3880 gradient results with expression filtering
gene_to_type = {}
for g in ['GFAP','S100B','AQP4','ALDH1L1','SLC1A2','SLC1A3','GJA1','GLUL','VIM','CLU']:
    gene_to_type[g] = 'astro'
for g in ['MBP','PLP1','MAG','CNP']:
    gene_to_type[g] = 'myelin'
for g in ['GAP43','SNAP25','STMN2','SYT1']:
    gene_to_type[g] = 'neuron'

print("=== Br3880 gradient results (zero-expression filtering) ===")
gradient_rows = []
for i, g in enumerate(gene_names):
    valid = np.isfinite(tau_d) & (expr[:, i] > 0)
    r, p = spearmanr(expr[:, i][valid], tau_d[valid])
    direction = 'down near tau' if r > 0 else 'up near tau'
    gradient_rows.append({
        'gene': g, 'type': gene_to_type.get(g, 'other'),
        'spearman_r_vs_dist': r, 'pval': p, 'direction': direction
    })
    print(f'{g:12s} rho={r:+.4f} p={p:.2e} {direction}')

# Also compute c2l_ast
valid_c2l = np.isfinite(tau_d)
r_c2l, p_c2l = spearmanr(sub.obs['c2l_ast'].values[valid_c2l], tau_d[valid_c2l])
gradient_rows.append({
    'gene': 'c2l_ast', 'type': 'astro',
    'spearman_r_vs_dist': r_c2l, 'pval': p_c2l, 'direction': 'down near tau' if r_c2l > 0 else 'up near tau'
})
print(f'c2l_ast     rho={r_c2l:+.4f} p={p_c2l:.2e}')

grad_df = pd.DataFrame(gradient_rows)
# Add pval_adj column for backward compatibility
grad_df['pval_adj'] = np.minimum(grad_df['pval'] * 18, 1.0)
grad_df.to_csv(f'{data_dir}/astrocyte_tau_distance_corr.csv', index=False)
print(f"\nSaved: astrocyte_tau_distance_corr.csv")

# === Permutation test ===
print("\n=== Permutation test (n=1000) ===")
perm_rows = []
for i, g in enumerate(gene_names):
    valid = np.isfinite(tau_d) & (expr[:, i] > 0)
    obs_r, _ = spearmanr(expr[:, i][valid], tau_d[valid])
    perm_rs = np.zeros(1000)
    for p in range(1000):
        shuffled = np.random.permutation(tau_d[valid])
        perm_rs[p], _ = spearmanr(expr[:, i][valid], shuffled)
    perm_p = (np.abs(perm_rs) >= np.abs(obs_r)).mean()
    perm_rows.append({'gene': g, 'observed_rho': obs_r, 'perm_pval': perm_p, 'significant_005': perm_p < 0.05})
    print(f'{g:12s} rho={obs_r:+.4f} perm_p={perm_p:.3f}')

pd.DataFrame(perm_rows).to_csv(f'{data_dir}/permutation_test_results.csv', index=False)
print("Saved: permutation_test_results.csv")

# === Abeta specificity ===
print("\n=== Tau vs Abeta specificity ===")
abeta_rows = []
for i, g in enumerate(gene_names):
    valid_tau = np.isfinite(tau_d) & (expr[:, i] > 0)
    valid_ab = np.isfinite(ab_d) & (expr[:, i] > 0)
    r_t, p_t = spearmanr(expr[:, i][valid_tau], tau_d[valid_tau])
    r_a, p_a = spearmanr(expr[:, i][valid_ab], ab_d[valid_ab])
    tau_specific = 'YES' if abs(r_t) > abs(r_a) + 0.05 or (abs(r_t) > 0.05 and abs(r_a) < 0.02) else 'similar'
    abeta_rows.append({'gene': g, 'tau_r': r_t, 'tau_p': p_t, 'abeta_r': r_a, 'abeta_p': p_a, 'tau_specific': tau_specific})
    print(f'{g:12s} tau_r={r_t:+.4f} abeta_r={r_a:+.4f} | {tau_specific}')

pd.DataFrame(abeta_rows).to_csv(f'{data_dir}/abeta_specificity_results.csv', index=False)
print("Saved: abeta_specificity_results.csv")

# === Summary of key values ===
print("\n=== KEY VALUES FOR MANUSCRIPT ===")
for g in ['GFAP','S100B','AQP4','GLUL','VIM','GJA1','CLU','ALDH1L1','SLC1A2','MBP','PLP1','MAG','CNP','GAP43','SNAP25','STMN2','SYT1','c2l_ast']:
    row = grad_df[grad_df['gene'] == g].iloc[0]
    print(f'{g:12s} rho={row["spearman_r_vs_dist"]:+.4f} p={row["pval"]:.2e}')
print("\nDone.")
