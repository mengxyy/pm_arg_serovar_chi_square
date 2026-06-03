import pandas as pd
import numpy as np
from scipy.stats import chi2_contingency

df = pd.read_excel('imput.xlsx')
df = df.astype({'PM': int, 'ARG': int})
df = df[df['Serovar'].notna()]

result_list = []

for sero, group in df.groupby('Serovar'):
    ct = pd.crosstab(group['PM'], group['ARG'])

    if ct.shape != (2, 2):
        continue

    chi2, p, dof, expected = chi2_contingency(ct, correction=False)

    n = ct.sum().sum()
    if n < 1:
        continue
    
    cramers_v = np.sqrt(chi2 / n / min(ct.shape[0] - 1, ct.shape[1] - 1))

    a = ct.iloc[0, 0]
    b = ct.iloc[0, 1]
    c = ct.iloc[1, 0]
    d = ct.iloc[1, 1]

    if b == 0 or c == 0:
        OR = np.nan
    else:
        OR = (a * d) / (b * c)

    total = n
    count_pm1 = group['PM'].sum()
    count_arg1 = group['ARG'].sum()

    result_list.append({
        'serovar': sero,
        'total_genomes': total,
        'PM_positive': count_pm1,
        'ARG_positive': count_arg1,
        'a': a,
        'b': b,
        'c': c,
        'd': d,
        'chi2': round(chi2, 4),
        'df': int(dof),
        'p_value': round(p, 6),
        'Cramer_V': round(cramers_v, 4),
        'OR': round(OR, 4)
    })

result_df = pd.DataFrame(result_list)

def sig_mark(p):
    if p < 0.001:
        return '***'
    elif p < 0.01:
        return '**'
    elif p < 0.05:
        return '*'
    else:
        return 'ns'

result_df['significance'] = result_df['p_value'].apply(sig_mark)

result_df.to_excel('result.xlsx', index=False)

