import pandas as pd, os

# 1. Check CSV values
br3880 = pd.read_csv('data/astrocyte_tau_distance_corr.csv')
print('=== New CSV values ===')
for g in ['GFAP','S100B','AQP4','GLUL','SLC1A2','VIM','GJA1','CLU','ALDH1L1',
          'MBP','PLP1','MAG','CNP','GAP43','SNAP25','STMN2','SYT1']:
    r = br3880[br3880['gene']==g]
    if len(r) > 0:
        rho = r['spearman_r_vs_dist'].values[0]
        p = r['pval'].values[0]
        print(f'  {g:10s} rho={rho:+.4f} p={p:.2e}')

# 2. Check manuscript for old values
old_vals = ['+0.3715', '+0.3742', '+0.3693', '+0.3475', '+0.3453',
            '+0.3145', '+0.2632', '+0.1930', '+0.1465', '+0.1348',
            '-0.1198', '+0.1036', '-0.2407', '-0.2315', '-0.1866',
            '-0.1716', '+0.0399']
new_vals = ['+0.3829', '+0.3908', '+0.3888', '+0.3725', '+0.3178',
            '+0.3393', '+0.2721', '+0.1991', '+0.1560', '+0.1252',
            '-0.0865', '+0.1128', '-0.1795', '-0.1694', '-0.1246',
            '-0.0885', '+0.0395']

for fname in ['manuscript.md', 'submission_manuscript.md']:
    with open(fname) as f:
        text = f.read()
    errors = []
    for v in old_vals:
        if v in text:
            errors.append(f'OLD VALUE FOUND: {v}')
    for v in new_vals:
        if v not in text:
            errors.append(f'NEW VALUE MISSING: {v}')
    if errors:
        print(f'\n  WARNINGS in {fname}:')
        for e in errors:
            print(f'    {e}')
    else:
        print(f'\n  {fname}: ALL CLEAN')

# 3. Check ALDH1L1 is no longer called significant in manuscript.md
with open('manuscript.md') as f:
    text = f.read()
if 'ALDH1L1' in text:
    # Check it's mentioned as non-significant
    if 'p = 0.10' in text or 'Not significant' in text or 'not significant' in text:
        print('  ALDH1L1 correctly noted as non-significant')
    else:
        print('  WARNING: ALDH1L1 may still be called significant')

# 4. List all figures
print('\n=== All figures ===')
fig_dir = 'data/figures'
for f in sorted(os.listdir(fig_dir)):
    sz = os.path.getsize(os.path.join(fig_dir, f))
    print(f'  {f:45s} {sz//1024:4d} KB')

print('\n=== DONE ===')
