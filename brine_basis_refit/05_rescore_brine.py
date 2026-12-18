"""Item 5: every brine solubility score, stored basis and salt-free basis, every vintage.

Brine set: V1's (procedure1_refit 10_validate_brine_p1.brine_rows; T 0-200 C, published exclusions,
x > 0), the same rows as the published 10-Validate brine set. Predictions:
  V0_T1      published Track 1 ('proposed': MC-3 alpha + Sechenov, N2 +0.02)    [paper Table 1 brine]
  V0_T1_N2c  same with the N2 offset corrected to +0.007 (errata value; other gases identical)
  V0_T2      published Track 2 ('dropin', embedded Delta-kij, procedure 0)       [paper lead track]
  SW92_P0    S&W 1992 in the published dry-vapour solve                          [paper S&W column]
  SW92_P1    S&W 1992 on procedure 1 (V1 output)
  V1, V2     from procedure1_refit / srk_refit result files (their own outputs)
  V1_1, V2_1 V1 and V2 with the V1.1 / V2.1 embedded N2; identical to V1 / V2 for every other gas
  SP_ship, SP_corr  Spycher-Pruess 2010 via pyrestoolbox CO2_Brine_Mixture (Python path), as shipped and
             with the Eq. 18 salt term counting Na+ and Cl- (1 + 2m/55.508), applied in memory.
             CO2_Brine_Mixture.x[0] is ionic-basis x; converted to salt-free here before the salt-free score
             (the stored-basis column scores it unconverted, as published).
Outputs: results/brine_rescored_points.csv, logs/05_rescore_brine.txt. Run from brine_basis_refit/ with
PYRESTOOLBOX_NO_RUST=1. Without srk_refit/ (public repository) the V2 and V2_1 columns are omitted.
"""
import importlib.util
import os
import warnings
from multiprocessing import Pool

import numpy as np
import pandas as pd

os.environ.setdefault('PYRESTOOLBOX_NO_RUST', '1')
from bb_common import E, HAVE_SRK, HERE, LEGACY, P1DIR, REPO, SALTFREE, SRKDIR, V11, V21, load  # noqa: E402

warnings.filterwarnings('ignore')
W = 55.508


def _mod(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


v1b = _mod('v1b', os.path.join(P1DIR, '10_validate_brine_p1.py'))
if HAVE_SRK:
    import srk_common as C  # noqa: E402
import pyrestoolbox.brine.brine as B  # noqa: E402

assert not B._RUST_AVAILABLE or os.environ.get('PYRESTOOLBOX_NO_RUST') == '1'
_gamma_shipped = B.CO2_Brine_Mixture.gammaCO2


def _gamma_corrected(self):
    """SP2010 Eq. 18 with sum over Na+ and Cl- (2m): identical to the shipped code except the 2."""
    cL = [0.0002217, 1.074, 2648.0]
    cZ = [0.000013, -20.12, 5259.0]
    T = self.tKel
    lam = cL[0] * T + cL[1] / T + cL[2] / T**2
    zet = cZ[0] * T + cZ[1] / T + cZ[2] / T**2
    self.gamma_prime = (1.0 + 2.0 * self.molaL / B.CONMOLA) * np.exp(self.molaL * (2.0 * lam + self.molaL * zet))


def sp(T_K, P_bar, m, corrected):
    B.CO2_Brine_Mixture.gammaCO2 = _gamma_corrected if corrected else _gamma_shipped
    ppm = m * 58.44 / (1000 + m * 58.44) * 1e6 if m > 0 else 0  # as 10-Validate
    try:
        x = B.CO2_Brine_Mixture(pres=P_bar, temp=T_K - 273.15, ppm=ppm, metric=True).x[0]
        return x if x is not None and np.isfinite(x) and x > 0 else np.nan
    except Exception:
        return np.nan


def rows(gas, path):
    v1b.XLSX = path
    return v1b.brine_rows(gas).reset_index(drop=True)


def run(gas):
    st, sf = rows(gas, LEGACY), rows(gas, SALTFREE)
    assert len(st) == len(sf) and np.allclose(st[['T_K', 'P_bar', 'm']], sf[['T_K', 'P_bar', 'm']]), gas
    v1 = pd.read_csv(os.path.join(P1DIR, 'results', 'brine_points_p1.csv'))
    v1 = v1[v1.Gas == gas].reset_index(drop=True)
    assert np.allclose(v1[['T_K', 'P_bar', 'm', 'x_exp']], st[['T_K', 'P_bar', 'm', 'x_exp']]), gas
    if HAVE_SRK:
        v2 = pd.read_csv(os.path.join(SRKDIR, 'results', 'brine_points_srk.csv'))
        v2 = v2[v2.Gas == gas].reset_index(drop=True)
        assert np.allclose(v2[['T_K', 'P_bar', 'm']], st[['T_K', 'P_bar', 'm']]), gas
        p21 = load(V21)
    p11 = load(V11)
    out = []
    for i, r in st.iterrows():
        T, Pb, m = r.T_K, r.P_bar, r.m
        P = Pb * 1e5
        d = dict(Gas=gas, Source=r.Source, T_K=T, P_bar=Pb, m=m, x_stored=r.x_exp, x_saltfree=sf.x_exp[i],
                 SW92_P1=v1.SW_P1[i], V1=v1.NEW_P1[i], V0_T2=v1.PUB_P0[i])
        if HAVE_SRK:
            d['V2'] = v2.V2[i]
        if gas != 'He':
            t1 = E.SWBinaryVLE(gas, m, framework='proposed').calc_gas_solubility(T, P)
            d['V0_T1'] = t1
            d['V0_T1_N2c'] = t1 * 10 ** (-(0.007 - 0.02) * m) if gas == 'N2' else t1
            try:
                d['SW92_P0'] = E.SWBinaryVLE(gas, m, framework='sw_original').calc_gas_solubility(T, P)
            except Exception:
                d['SW92_P0'] = np.nan
        if gas == 'N2':
            kfw, kna = v1b.kij_aq_p1(gas, p11), v1b.kij_na_p1(gas, p11)
            d['V1_1'] = v1b.P1BinaryVLE(gas, m, kij_na_func=kna).solve(T, P, kfw(T) + v1b.delta_new(p11, gas, T, m))[0]
            if HAVE_SRK:
                d['V2_1'] = C.vle(gas, m, p21).solve(T, P, C.kij_aq(gas, p21)(T) + v1b.delta_new(p21, gas, T, m))[0]
        else:
            d['V1_1'] = d['V1']
            if HAVE_SRK:
                d['V2_1'] = d['V2']
        if gas == 'CO2':
            for lab, corr in (('SP_ship', False), ('SP_corr', True)):
                xi = sp(T, Pb, m, corr)
                mg = xi * (W + 2 * m) / (1 - xi)
                d[lab + '_ionic'] = xi
                d[lab] = mg / (mg + W)  # salt-free
        out.append(d)
    return pd.DataFrame(out)


def mare(x, xe):
    ok = np.isfinite(x) & (x > 0) & (xe > 0)
    e = x[ok] / xe[ok] - 1
    return len(e), 100 * np.mean(np.abs(e)), 100 * np.mean(e)


def main():
    gases = ['CO2', 'H2S', 'N2', 'CH4', 'H2', 'He']
    with Pool(len(gases)) as p:
        d = pd.concat(p.map(run, gases), ignore_index=True)
    d.to_csv(os.path.join(HERE, 'results', 'brine_rescored_points.csv'), index=False, float_format='%.8g')
    cols = [c for c in ['V0_T1', 'V0_T1_N2c', 'V0_T2', 'SW92_P0', 'SW92_P1', 'V1', 'V1_1', 'V2', 'V2_1', 'SP_ship', 'SP_corr']
            if HAVE_SRK or not c.startswith('V2')]
    L = ['Brine solubility MARE % (n), stored basis -> salt-free basis. SP stored = ionic x unconverted (as published).', '']
    L.append(f"{'gas':4s} {'n':>4s} " + ' '.join(f'{c:>15s}' for c in cols))
    for g in gases:
        s = d[d.Gas == g]
        cells = []
        for c in cols:
            if c not in s or s[c].isna().all():
                cells.append(f"{'-':>15s}")
                continue
            xs = s[c + '_ionic'].values if c.startswith('SP') else s[c].values
            _, a, _ = mare(xs, s.x_stored.values)
            n, b, _ = mare(s[c].values, s.x_saltfree.values)
            cells.append(f'{a:6.2f} -> {b:5.2f}')
        L.append(f'{g:4s} {len(s):4d} ' + ' '.join(cells))
    L.append('')
    L.append('Salt-free basis, by source: MARE % / bias %')
    for (g, src), s in d.groupby(['Gas', 'Source']):
        cells = []
        for c in ['V0_T2', 'V1', 'V1_1', 'V2_1', 'SP_ship', 'SP_corr']:
            if c in s and not s[c].isna().all():
                n, a, b = mare(s[c].values, s.x_saltfree.values)
                cells.append(f'{c} {a:5.2f}/{b:+6.2f}')
        L.append(f'  {g:4s} {src:24s} n={len(s):3d}  ' + '  '.join(cells))
    txt = '\n'.join(L)
    open(os.path.join(HERE, 'logs', '05_rescore_brine.txt'), 'w').write(txt + '\n')
    print(txt)


if __name__ == '__main__':
    main()
