"""Implementer files for V1.1 and V2.1.

V1.1: results/sw_v11_coefficients.json (V1 export format, procedure1_refit/report/for_bilal/
sw_procedure1_coefficients.json, with the embedded N2 replaced and vintage/Sechenov/salinity-basis fields
added) and results/check_values_v11.csv (procedure1_refit/11_check_values.py recipe).
V2.1: results/sw_v21_coefficients.json (srk_refit/09 export recipe) and results/check_values_v21.csv.
Every check value is recomputed with the new coefficients and compared with the V1 / V2 file: only the N2
brine row may differ. Run from brine_basis_refit/. In the public repository (no srk_refit/, no V1 export template) only the
V1.1 check values are recomputed; the committed V1.1 coefficient file is checked against v11_params.json.
"""
import json
import os
import warnings

import numpy as np
import pandas as pd

from bb_common import HAVE_SRK, HERE, P1DIR, SRKDIR, V11, V21, load

warnings.filterwarnings('ignore')
from p1_common import GASES, P1BinaryVLE, kij_aq_p1, kij_na_p1  # noqa: E402
if HAVE_SRK:
    import srk_common as C  # noqa: E402

STATES = [(80, 100, 0.0), (150, 300, 0.0), (80, 100, 2.0)]
SALINITY = ('x_gas is the salt-free aqueous mole fraction, n_gas/(n_gas + n_H2O). m is NaCl molality, mol per kg '
            'water. Delta-kij replaces any separate Sechenov factor: do not apply both. To compare with data or '
            'models on a molecular basis (salt counted once) or ionic basis (Na+ and Cl- counted), convert first: '
            'm_gas = x(55.508 + nu m)/(1 - x) with nu = 1 or 2, then x_saltfree = m_gas/(m_gas + 55.508).')
_CHANGE = ('{v} (19 December 2026): embedded N2 Delta-kij refitted to the corrected N2 Sechenov target, '
           'S&W Eq. 8 + 0.007 kg/mol (was + 0.02, tuned on brine data stored on a molecular mole-fraction basis). '
           'All other coefficients unchanged from {o}. brine_basis_refit/README.md in '
           'github.com/mwburgoyne/SW_Framework_Refresh.')
CHANGE_V11 = _CHANGE.format(v='V1.1', o='V1 (November 2026)')
CHANGE_V21 = _CHANGE.format(v='V2.1', o='V2')


def delta(prm, gas, T, m):
    e = prm['embedded'][gas]
    c, Tr = e['coef'], T / e['Tc']
    d = (c[0] + c[1] * Tr + c[2] * Tr**2) * m
    return d + ((c[3] + c[4] * Tr) * m**2 if e['form'] == 'quadratic' else 0.0)


def check_rows(solver, kA_of, kN_of, prm, gases):
    rows = []
    for g in gases:
        kA, kN = kA_of(g), kN_of(g)
        for (tc, pb, m) in STATES:
            T = tc + 273.15
            k = kA(T) + delta(prm, g, T, m)
            x, y, _ = solver(g, m, kN).solve(T, pb * 1e5, k)
            rows.append(dict(Gas=g, T_C=tc, P_bar=pb, m_NaCl=m, kij_AQ=k, kij_NA=kN(T), x_gas=x, y_H2O=y))
    return pd.DataFrame(rows)


def compare(new, old, label):
    num = ['kij_AQ', 'kij_NA', 'x_gas', 'y_H2O']
    same = np.isclose(new[num].values, old[num].values, rtol=2e-6, atol=0).all(axis=1)
    diff = new[~same]
    assert set(zip(diff.Gas, diff.m_NaCl)) <= {('N2', 2.0)}, f'{label}: unexpected changes\n{diff}'
    return diff


def main():
    L = []
    p11 = load(V11)
    v1chk = pd.read_csv(os.path.join(P1DIR, 'results', 'check_values.csv'))
    c11 = check_rows(lambda g, m, kN: P1BinaryVLE(g, m, kij_na_func=kN), lambda g: kij_aq_p1(g, p11),
                     lambda g: kij_na_p1(g, p11), p11, GASES)
    d = compare(c11, v1chk, 'V1.1')
    c11.to_csv(os.path.join(HERE, 'results', 'check_values_v11.csv'), index=False, float_format='%.6e')
    o = v1chk[(v1chk.Gas == 'N2') & (v1chk.m_NaCl == 2.0)].iloc[0]
    L.append(f'V1.1 check values: only N2 80 C 100 bar 2 m changes: kij_AQ {o.kij_AQ:+.5f} -> {d.kij_AQ.iloc[0]:+.5f}, '
             f'x_gas {o.x_gas:.5e} -> {d.x_gas.iloc[0]:.5e} ({100*(d.x_gas.iloc[0]/o.x_gas-1):+.2f}%)')

    tmpl = os.path.join(P1DIR, 'report', 'for_bilal', 'sw_procedure1_coefficients.json')
    if not os.path.exists(tmpl):  # public repository: verify the committed export instead of rebuilding it
        ex = json.load(open(os.path.join(HERE, 'results', 'sw_v11_coefficients.json')))
        for g, e in ex['embedded_delta_kij']['params'].items():
            assert np.allclose(e['coef'], p11['embedded'][g]['coef']), g
        L.append('sw_v11_coefficients.json embedded coefficients match v11_params.json')
        return finish(L)
    ex = json.load(open(tmpl))
    for g, e in ex['embedded_delta_kij']['params'].items():
        assert np.allclose(e['coef'], load(os.path.join(P1DIR, 'results', 'p1_params.json'))['embedded'][g]['coef'])
    ex = {'vintage': 'V1.1', 'change': CHANGE_V11, **ex}
    ex['embedded_delta_kij']['params']['N2']['coef'] = p11['embedded']['N2']['coef']
    ex['sechenov_targets'] = p11['sechenov']
    ex['salinity_basis'] = SALINITY
    json.dump(ex, open(os.path.join(HERE, 'results', 'sw_v11_coefficients.json'), 'w'), indent=1)
    if not HAVE_SRK:
        return finish(L)

    p21 = load(V21)
    v2chk = pd.read_csv(os.path.join(SRKDIR, 'results', 'check_values_srk.csv'))
    c21 = check_rows(lambda g, m, kN: C.vle(g, m, p21, kna=kN), lambda g: C.kij_aq(g, p21),
                     lambda g: C.kij_na(g, p21), p21, list(v2chk.Gas.unique()))
    d = compare(c21, v2chk, 'V2.1')
    c21.to_csv(os.path.join(HERE, 'results', 'check_values_v21.csv'), index=False, float_format='%.6e')
    o = v2chk[(v2chk.Gas == 'N2') & (v2chk.m_NaCl == 2.0)].iloc[0]
    L.append(f'V2.1 check values: only N2 80 C 100 bar 2 m changes: kij_AQ {o.kij_AQ:+.5f} -> {d.kij_AQ.iloc[0]:+.5f}, '
             f'x_gas {o.x_gas:.5e} -> {d.x_gas.iloc[0]:.5e} ({100*(d.x_gas.iloc[0]/o.x_gas-1):+.2f}%)')
    old = json.load(open(os.path.join(SRKDIR, 'results', 'sw_srk_coefficients.json')))
    ex2 = {k: p21[k] for k in ('vintage', 'eos', 'water_alpha', 'kij_aq', 'kij_na', 'hc_general')}
    ex2['change'] = CHANGE_V21
    ex2['embedded'] = {g: {k: e[k] for k in ('Tc', 'form', 'coef')} for g, e in p21['embedded'].items()}
    ex2['procedure'] = old['procedure']
    ex2['component_properties'] = old['component_properties']
    ex2['sechenov_targets'] = p21['sechenov']
    ex2['salinity_basis'] = SALINITY
    for k in ('kij_aq', 'kij_na', 'hc_general', 'water_alpha'):
        assert ex2[k] == old[k], k
    json.dump(ex2, open(os.path.join(HERE, 'results', 'sw_v21_coefficients.json'), 'w'), indent=2)
    finish(L)


def finish(L):
    txt = '\n'.join(L)
    open(os.path.join(HERE, 'logs', '07_export.txt'), 'w').write(txt + '\n')
    print(txt)


if __name__ == '__main__':
    main()
