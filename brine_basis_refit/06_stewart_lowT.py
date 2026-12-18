"""Stewart & Munjal 1970 treatment and the low-temperature CO2 over-prediction (request from the rea
lead session, NOTE_stewart_from_rea_2026-12-19.md).

1. CO2 brine MARE split: NaCl-type measurements (Yan 2011, Ahmadi 2018), Truche 2015 (authors' model
   output), Stewart 1970 (synthetic sea water and concentrates; IUPAC SDS-62: about 6% low).
2. Freshwater CO2 bias at T <= 303.15 K by pressure band (V0, V1, S&W 1992 on procedure 1;
   procedure1_refit/results/fresh_points_p1.csv; Sander 1911 left out, 223% off for every model).
3. Stewart: implied ks = log10(x_fw,V1 / x_data) / m by salinity block and temperature, against the
   published CO2 ks model; V1 error by pressure.
4. Salinity-definition sensitivity for the multi-salt sources (Sal_m = total salt formula units):
   factor on a Sechenov-type prediction, 10^(-ks (m_alt - m)), ks 0.11.
Inputs: results/brine_rescored_points.csv (05), results/brine_track1_points.csv (01).
Output: logs/06_stewart_lowT.txt. Run from brine_basis_refit/.
"""
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)


def mare(x, xe):
    ok = np.isfinite(x) & (xe > 0)
    return 100 * np.mean(np.abs(x[ok] / xe[ok] - 1)), int(ok.sum())


def main():
    L = []
    r = pd.read_csv(os.path.join(HERE, 'results', 'brine_rescored_points.csv'))
    co2 = r[r.Gas == 'CO2']
    groups = {'All': co2, 'NaCl-type (Yan, Ahmadi)': co2[co2.Source.isin(['Yan 2011', 'Ahmadi 2018'])],
              'Truche 2016 (model output)': co2[co2.Source == 'Truche 2015'],
              'Stewart 1970 (sea water)': co2[co2.Source == 'Stewart 1970']}
    cols = [c for c in ['V0_T2', 'SW92_P0', 'SW92_P1', 'V1_1', 'V2_1', 'SP_ship', 'SP_corr'] if c in r]
    L.append('1. CO2 brine MARE %, salt-free basis (V1.1 = V1 and V2.1 = V2 for CO2)')
    L.append(f"{'subset':28s} {'n':>4s} " + ' '.join(f'{c:>8s}' for c in cols))
    for k, s in groups.items():
        L.append(f'{k:28s} {len(s):4d} ' + ' '.join(f'{mare(s[c].values, s.x_saltfree.values)[0]:8.2f}' for c in cols))
    L.append('')

    f = pd.read_csv(os.path.join(REPO, 'procedure1_refit', 'results', 'fresh_points_p1.csv'))
    c = f[(f.Gas == 'CO2') & (f.T_K <= 303.15) & (f.Source != 'Sander 1911')].copy()
    c['band'] = pd.cut(c.P_bar, [0, 5, 15, 30, 50, 80, 1000])
    for k in ('PUB_P0', 'NEW_P1', 'SW_P1'):
        c[k] = 100 * (c[k] / c.x_exp - 1)
    g = c.groupby('band', observed=True).agg(n=('x_exp', 'size'), V0=('PUB_P0', 'median'), V1=('NEW_P1', 'median'),
                                             SW92=('SW_P1', 'median'))
    L.append('2. Freshwater CO2, T <= 303.15 K: median bias % by pressure band (bar)')
    L.append(g.round(1).to_string())
    L.append('   sources: ' + ', '.join(f'{s} {n}' for s, n in c.Source.value_counts().items()))
    L.append('')

    t = pd.read_csv(os.path.join(HERE, 'results', 'brine_track1_points.csv'))
    st = r[(r.Gas == 'CO2') & (r.Source == 'Stewart 1970')].reset_index(drop=True)
    tt = t[(t.Gas == 'CO2') & (t.Source == 'Stewart 1970')].reset_index(drop=True)
    assert np.allclose(st[['T_K', 'P_bar', 'm']], tt[['T_K', 'P_bar', 'm']])
    st['ks_data'] = np.log10(tt.x_fw_p1 / st.x_saltfree) / st.m
    st['ks_model'] = tt.ks_pub
    st['eV1'] = 100 * (st.V1 / st.x_saltfree - 1)
    st['eSP'] = 100 * (st.SP_corr / st.x_saltfree - 1)
    g = st.groupby(['m', 'T_K']).agg(n=('eV1', 'size'), P=('P_bar', lambda v: f'{v.min():.0f}-{v.max():.0f}'),
                                     V1_lowP=('eV1', 'first'), V1_highP=('eV1', 'last'), ks_data=('ks_data', 'median'),
                                     ks_model=('ks_model', 'median'), SPc_lowP=('eSP', 'first'), SPc_highP=('eSP', 'last'))
    L.append('3. Stewart 1970 by salinity block (Sal_m, total formula units) and T: V1 and corrected SP error % at the')
    L.append('   lowest and highest pressure; ks implied by the data against V1 freshwater, and the published ks model')
    L.append(g.round(3).to_string())
    L.append('')
    L.append('4. Salinity definition (multi-salt brines), effect on a Sechenov prediction with ks = 0.11 kg/mol')
    for lab, m, alt in (('Stewart sea water, formula units 0.549 -> ionic strength ~0.71', 0.549, 0.71),
                        ('Stewart sea water, formula units 0.549 -> NaCl alone 0.470', 0.549, 0.470),
                        ('Ahmadi, formula units 1.412 -> ionic strength 1.578', 1.412, 1.578),
                        ('Ahmadi, formula units 1.412 -> NaCl alone 1.304', 1.412, 1.304)):
        L.append(f'   {lab:62s} x factor {10 ** (-0.11 * (alt - m)):.3f}')
    txt = '\n'.join(L)
    open(os.path.join(HERE, 'logs', '06_stewart_lowT.txt'), 'w').write(txt + '\n')
    print(txt)


if __name__ == '__main__':
    main()
