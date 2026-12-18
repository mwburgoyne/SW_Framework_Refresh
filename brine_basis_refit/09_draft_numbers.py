"""Numbers quoted in the V1.1 refit draft (salt-free brine basis). Inputs: results/brine_rescored_points.csv (05),
staging/results/fig_brine_sechenov_p1.csv (08), procedure1_refit/results/brine_points_p1.csv (PUB_P1 column).
Output: logs/09_draft_numbers.txt. Run from brine_basis_refit/."""
import os
import numpy as np
import pandas as pd
from bb_common import HERE, P1DIR

r = pd.read_csv(os.path.join(HERE, 'results', 'brine_rescored_points.csv'))
v1 = pd.read_csv(os.path.join(P1DIR, 'results', 'brine_points_p1.csv'))
SE = os.path.join(HERE, 'staging', 'results', 'fig_brine_sechenov_p1.csv')  # from 08 (private repository only)
se = pd.read_csv(SE) if os.path.exists(SE) else None
r = pd.concat([r[r.Gas == g] for g in v1.Gas.unique()], ignore_index=True)  # V1 row order
assert np.allclose(r[['T_K', 'P_bar', 'm']], v1[['T_K', 'P_bar', 'm']])
assert se is None or np.allclose(se.x_exp, r.x_saltfree)
r['PUB_P1'] = v1.PUB_P1.values
r['SECH'] = se.SECH_P1.values if se is not None else np.nan
L = ['Brine MARE (bias) %, salt-free basis: Pub-P0 | Pub-P1 | SW-P1 | New-P1 (V1.1) | explicit Sechenov (V1.1 ks)']


def mb(p, x):
    ok = np.isfinite(p) & (p > 0)
    e = p[ok] / x[ok] - 1
    return f'{100*np.mean(np.abs(e)):5.1f} ({100*np.mean(e):+5.1f})' if ok.sum() else '   ---      '


for g in ['CO2', 'H2S', 'CH4', 'N2', 'H2', 'He']:
    s = r[r.Gas == g]
    L.append(f'{g:4s} n={len(s):3d} ' + ' | '.join(mb(s[c].values, s.x_saltfree.values)
                                                 for c in ['V0_T2', 'PUB_P1', 'SW92_P1', 'V1_1', 'SECH']))
s = r[(r.Gas == 'H2S') & (r.Source == 'Suleimenov 1994') & (abs(r.T_K - 428.4) < 2)]
L += ['', f'Suleimenov 1994 H2S near 155 C (n={len(s)}): mean error % Pub-P1 '
          f'{100*np.mean(s.PUB_P1/s.x_saltfree-1):+.1f}, New-P1 {100*np.mean(s.V1_1/s.x_saltfree-1):+.1f} '
          f'(stored basis: {100*np.mean(s.PUB_P1/s.x_stored-1):+.1f}, {100*np.mean(s.V1_1/s.x_stored-1):+.1f})']
txt = '\n'.join(L)
open(os.path.join(HERE, 'logs', '09_draft_numbers.txt'), 'w').write(txt + '\n')
print(txt)

# CO2 explicit-Sechenov comparison (Section 5.2): Duan & Sun 2003 vs offset Dubessy, procedure-1 baseline
from _lib_salting_library import ks_duan2003_co2  # noqa: E402
t = pd.read_csv(os.path.join(HERE, 'results', 'brine_track1_points.csv'))
c = t[t.Gas == 'CO2']
kd = np.array([ks_duan2003_co2(T, m, P) for T, m, P in zip(c.T_K, c.m, c.P_bar)])
for basis in ('stored', 'saltfree'):
    xd = c.x_fw_p1 * 10 ** (-kd * c.m)
    xb = c.x_fw_p1 * 10 ** (-c.ks_pub * c.m)
    L2 = (f'CO2 explicit Sechenov, {basis}: Duan & Sun {100*np.mean(np.abs(xd/c["x_"+basis]-1)):.1f}%, '
          f'Dubessy-0.011 {100*np.mean(np.abs(xb/c["x_"+basis]-1)):.1f}%')
    print(L2)
    open(os.path.join(HERE, 'logs', '09_draft_numbers.txt'), 'a').write(L2 + '\n')
