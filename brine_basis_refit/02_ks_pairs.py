"""Item 3, second test: experimental Sechenov coefficients from matched fresh/brine pairs
(published 03-Extract_Ks_From_Data.extract_ks, same tolerances, run on the legacy and on the
salt-free file) against the model ks with candidate offsets. T <= 200 C; published source
exclusions (CO2 Prutton, H2S Barrett, CH4 Blount and McGee).
Also: H2S MARE sensitivity to the Koschel 2013 / Suleimenov 1994 basis (salt-free instead of
molecular), using results/brine_track1_points.csv from 01.
Outputs: results/ks_pairs_saltfree.csv, logs/02_ks_pairs.txt. Run from brine_basis_refit/.
"""
import importlib.util
import os
import sys
import warnings

import numpy as np
import pandas as pd

warnings.filterwarnings('ignore')
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
CODE = os.path.join(REPO, 'framework_refresh', 'code')
sys.path.insert(0, os.path.join(REPO, 'shared', 'vle_engine'))
from _lib_vle_engine import get_sechenov_ks  # noqa: E402

cwd = os.getcwd()
os.chdir(CODE)  # 03 imports with relative paths
spec = importlib.util.spec_from_file_location('s03', os.path.join(CODE, '03-Extract_Ks_From_Data.py'))
s03 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(s03)
os.chdir(cwd)

PUB = {'CO2': -0.011, 'H2S': 0.019, 'N2': 0.02, 'CH4': 0.0, 'H2': 0.0}
CAND = {'H2S': [0.019, 0.012, 0.010, 0.0], 'N2': [0.02, 0.007, 0.0], 'CO2': [-0.011, -0.016], 'CH4': [0.0],
        'H2': [0.0]}
EXCL = {'CO2': {'Prutton & Savage 1945'}, 'H2S': {'Barrett 1988'}, 'CH4': {'Blount 1982', 'McGee 1981'}}
W = 55.508


def pairs(path):
    s03.XLSX_PATH = path
    k = s03.extract_ks()
    k = k[k.apply(lambda r: r.Source not in EXCL.get(r.Gas, set()), axis=1) & (k.T_K <= 473.15)]
    return k.reset_index(drop=True)


def main():
    L = []
    kst = pairs(os.path.join(REPO, 'shared', 'data', 'solubility_points.xlsx'))
    ksf = pairs(os.path.join(REPO, 'shared', 'data', 'solubility_points_saltfree.xlsx'))
    ksf.to_csv(os.path.join(HERE, 'results', 'ks_pairs_saltfree.csv'), index=False, float_format='%.6f')
    L.append('Experimental ks (log10, kg/mol) from matched pairs vs model ks; T <= 200 C, published exclusions.')
    L.append('MAE = mean |ks_data - ks_model|; bias = mean(ks_data - ks_model); robust optimum = median residual + offset.')
    L.append('')
    for g in PUB:
        for lab, k in (('stored', kst), ('salt-free', ksf)):
            d = k[k.Gas == g]
            if not len(d):
                continue
            base = np.array([get_sechenov_ks(g, r.T_K, r.Sal_m, r.P_bar) for r in d.itertuples()]) - PUB[g]
            ok = np.isfinite(base)
            res = {o: d.ks_data.values[ok] - (base[ok] + o) for o in CAND[g]}
            txt = '  '.join(f'off {o:+.3f}: MAE {np.mean(np.abs(e)):.4f} bias {np.mean(e):+.4f}' for o, e in res.items())
            med = np.median(d.ks_data.values[ok] - base[ok])
            L.append(f'{g:4s} {lab:9s} n={ok.sum():3d}  {txt}  | median-optimal offset {med:+.4f}  '
                     f'sources {dict(d.Source.value_counts())}')
        L.append('')

    # H2S sensitivity: Koschel and Suleimenov taken as already salt-free (no conversion)
    b = pd.read_csv(os.path.join(HERE, 'results', 'brine_track1_points.csv'))
    h = b[b.Gas == 'H2S'].copy()
    alt = h.x_saltfree.copy()
    sel = h.Source.isin(['Koschel 2013', 'Suleimenov 1994'])
    alt[sel] = h.x_stored[sel]
    L.append('H2S V1 Track-1 MARE % by offset, Koschel/Suleimenov basis: molecular (as stored file) | salt-free (no conversion)')
    for o in [0.019, 0.015, 0.012, 0.010, 0.008, 0.005, 0.0]:
        x = h.x_fw_p1 * 10 ** (-(h.ks_pub - 0.019 + o) * h.m)
        m1 = 100 * np.mean(np.abs(x / h.x_saltfree - 1))
        m2 = 100 * np.mean(np.abs(x / alt - 1))
        xia = h.Source == 'Xia 2000'
        L.append(f'  {o:+.3f}: {m1:6.2f} | {m2:6.2f}    (Xia only {100*np.mean(np.abs(x[xia]/h.x_saltfree[xia]-1)):.2f}, '
                 f'non-Xia {100*np.mean(np.abs(x[~xia]/h.x_saltfree[~xia]-1)):.2f} | {100*np.mean(np.abs(x[~xia]/alt[~xia]-1)):.2f})')
    txt = '\n'.join(L)
    open(os.path.join(HERE, 'logs', '02_ks_pairs.txt'), 'w').write(txt + '\n')
    print(txt)


if __name__ == '__main__':
    main()
