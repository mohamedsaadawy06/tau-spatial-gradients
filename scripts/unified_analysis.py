
import warnings; warnings.filterwarnings('ignore')
import numpy as np, pandas as pd, anndata as ad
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

donor_info = {
    'Br3880': 'AD (Braak VI)',
    'Br3854': 'AD (Braak VI)',
    'Br3873': 'AD (Braak V)',
    'Br3874': 'Control (Braak IV)'
}

all_results = []
for subj in ['Br3880', 'Br3854', 'Br3873', 'Br3874']:
    sub = ada[ada.obs['subject'] == subj].copy()
    sid = sub.obs['sample_id'].values
    spatial = sub.obsm['spatial']
    pTau_pos = sub.obs['PpTau'].values > 0
    Ab_pos = sub.obs['PAbeta'].values > 0
    tau_d = compute_dist(spatial, pTau_pos, sid)
    expr = sub.X[:, gene_idx].toarray()

    print(f'=== {subj} ({donor_info[subj]}): spots={sub.n_obs}, pTau+={(pTau_pos).sum()}/{sub.n_obs} ({(pTau_pos).sum()/sub.n_obs*100:.0f}%) ===')

    for i, g in enumerate(gene_names):
        valid = np.isfinite(tau_d) & (expr[:, i] > 0)
        r, p = spearmanr(expr[:, i][valid], tau_d[valid])
        all_results.append({'donor': subj, 'group': donor_info[subj], 'gene': g,
                           'rho': r, 'pval': p, 'spots': valid.sum(),
                           'ptau_pct': (pTau_pos).sum()/sub.n_obs*100})

    valid_c2l = np.isfinite(tau_d)
    r_c2l, p_c2l = spearmanr(sub.obs['c2l_ast'].values[valid_c2l], tau_d[valid_c2l])
    all_results.append({'donor': subj, 'group': donor_info[subj], 'gene': 'c2l_ast',
                       'rho': r_c2l, 'pval': p_c2l, 'spots': valid_c2l.sum(),
                       'ptau_pct': (pTau_pos).sum()/sub.n_obs*100})

res = pd.DataFrame(all_results)
res.to_csv(f'{data_dir}/unified_multi_donor_results.csv', index=False)

# Summary table
print()
print('SUMMARY TABLE')
print(f"{'Donor':12s} {'Group':20s} {'Gene':10s} {'rho':8s} {'pval':12s} {'Sig':6s}")
print('-'*68)
for subj in ['Br3880', 'Br3854', 'Br3873', 'Br3874']:
    dr = res[res['donor'] == subj]
    grp = dr['group'].iloc[0]
    for g in ['GFAP','S100B','VIM','SLC1A2','MBP','GAP43','c2l_ast']:
        row = dr[dr['gene'] == g].iloc[0]
        sig = 'YES' if row['pval'] < 0.05 else 'no'
        print(f"{subj:12s} {grp:20s} {g:10s} {row['rho']:+7.4f}  {row['pval']:10.3e}  {sig:6s}")

# Br3854 permutation test
print()
print('Br3854 PERMUTATION TEST (n=1000)')
sub = ada[ada.obs['subject'] == 'Br3854'].copy()
sid = sub.obs['sample_id'].values
spatial = sub.obsm['spatial']
pTau_pos = sub.obs['PpTau'].values > 0
tau_d = compute_dist(spatial, pTau_pos, sid)
expr = sub.X[:, gene_idx].toarray()

perm_results = []
for i, g in enumerate(gene_names):
    valid = np.isfinite(tau_d) & (expr[:, i] > 0)
    obs_r, _ = spearmanr(expr[:, i][valid], tau_d[valid])
    perm_rs = np.zeros(1000)
    for p in range(1000):
        shuffled = np.random.permutation(tau_d[valid])
        perm_rs[p], _ = spearmanr(expr[:, i][valid], shuffled)
    perm_p = (np.abs(perm_rs) >= np.abs(obs_r)).mean()
    perm_results.append({'gene': g, 'obs_rho': obs_r, 'perm_p': perm_p})
    print(f"{g:10s} rho={obs_r:+7.4f} perm_p={perm_p:.3f} sig={perm_p<0.05}")

pd.DataFrame(perm_results).to_csv(f'{data_dir}/br3854_permutation_test.csv', index=False)
print('Done.')
