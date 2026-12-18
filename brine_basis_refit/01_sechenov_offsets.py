"""Item 3: re-decide the Sechenov offsets (CO2 -0.011, H2S +0.019, N2 +0.02) and check the
unshifted S&W Eq. 8 gases (CH4, H2) on salt-free brine data.

Brine point selection: V1's (procedure1_refit/10_validate_brine_p1.brine_rows: T 0-200 C, published
source exclusions), applied once to the legacy file (stored basis) and once to
solubility_points_saltfree.xlsx. Model, per point (explicit Sechenov, 'Track 1' form):
  V1  x = x_fw(procedure 1, V1 kij_AQ and kij_NA, m = 0) * 10^(-ks m)
  V0  x = x_V0Track1(published 'proposed' path, which already carries the published offset)
          * 10^(-(offset - offset_pub) m)
ks = engine get_sechenov_ks (published models) with the offset replaced. Offsets scanned on a
0.001 grid. Outputs: results/sechenov_offsets.csv (scan), results/brine_track1_points.csv,
logs/01_sechenov_offsets.txt.
Run from brine_basis_refit/.
"""
import importlib.util
import os
import sys
import warnings
from multiprocessing import Pool

import numpy as np
import pandas as pd

warnings.filterwarnings('ignore')
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
P1 = os.path.join(REPO, 'procedure1_refit')
sys.path.insert(0, P1)
from p1_common import E, P1BinaryVLE, kij_aq_p1, kij_na_p1, load_params  # noqa: E402

spec = importlib.util.spec_from_file_location('v1brine', os.path.join(P1, '10_validate_brine_p1.py'))
v1b = importlib.util.module_from_spec(spec)
spec.loader.exec_module(v1b)

LEGACY = os.path.join(REPO, 'shared', 'data', 'solubility_points.xlsx')
SALTFREE = os.path.join(REPO, 'shared', 'data', 'solubility_points_saltfree.xlsx')
PUB_OFFSET = {'CO2': -0.011, 'H2S': 0.019, 'N2': 0.02, 'CH4': 0.0, 'H2': 0.0}
GASES = list(PUB_OFFSET)
GRID = np.round(np.arange(-0.050, 0.0501, 0.001), 3)


def rows(gas, path):
    v1b.XLSX = path
    return v1b.brine_rows(gas).reset_index(drop=True)


def run(gas):
    st = rows(gas, LEGACY)
    sf = rows(gas, SALTFREE)
    assert len(st) == len(sf) and np.allclose(st[['T_K', 'P_bar', 'm']], sf[['T_K', 'P_bar', 'm']]), gas
    prm = load_params()
    kfw, kna = kij_aq_p1(gas, prm), kij_na_p1(gas, prm)
    out = []
    for r, s in zip(st.itertuples(), sf.itertuples()):
        T, P, m = r.T_K, r.P_bar * 1e5, r.m
        ks_pub = E.get_sechenov_ks(gas, T, m, r.P_bar)
        x_fw_p1 = P1BinaryVLE(gas, 0.0, kij_na_func=kna).solve(T, P, kfw(T))[0]
        x_v0t1 = E.SWBinaryVLE(gas, m, framework='proposed').calc_gas_solubility(T, P)
        out.append(dict(Gas=gas, Source=r.Source, T_K=T, P_bar=r.P_bar, m=m, x_stored=r.x_exp,
                        x_saltfree=s.x_exp, ks_pub=ks_pub, x_fw_p1=x_fw_p1, x_v0_track1=x_v0t1))
    return pd.DataFrame(out)


def mare(x, xe):
    e = np.abs(x / xe - 1)
    return 100 * np.nanmean(e[np.isfinite(e)])


def main():
    with Pool(len(GASES)) as p:
        d = pd.concat(p.map(run, GASES), ignore_index=True)
    d.to_csv(os.path.join(HERE, 'results', 'brine_track1_points.csv'), index=False, float_format='%.8g')
    scan, L = [], []
    L.append('Sechenov offset re-decision (explicit Sechenov, Track-1 form). MARE % on brine points.')
    L.append('opt = offset minimising MARE on that basis; published offsets: ' + str(PUB_OFFSET))
    L.append('')
    L.append(f"{'gas':4s} {'n':>4s} {'model':5s} {'basis':9s} {'MARE@pub':>8s} {'opt':>7s} {'MARE@opt':>8s} {'MARE@0':>7s}")
    for g in GASES:
        s = d[d.Gas == g]
        o_pub = PUB_OFFSET[g]
        for model in ('V1', 'V0'):
            for basis in ('stored', 'saltfree'):
                xe = s[f'x_{basis}'].values
                vals = []
                for o in GRID:
                    if model == 'V1':
                        x = s.x_fw_p1.values * 10 ** (-(s.ks_pub.values - o_pub + o) * s.m.values)
                    else:
                        x = s.x_v0_track1.values * 10 ** (-(o - o_pub) * s.m.values)
                    vals.append(mare(x, xe))
                    scan.append(dict(Gas=g, model=model, basis=basis, offset=o, MARE=vals[-1]))
                vals = np.array(vals)
                i = int(np.nanargmin(vals))
                at = lambda o: vals[int(np.argmin(abs(GRID - o)))]  # noqa: E731
                L.append(f'{g:4s} {len(s):4d} {model:5s} {basis:9s} {at(o_pub):8.2f} {GRID[i]:+7.3f} {vals[i]:8.2f} {at(0.0):7.2f}')
        # per source, V1, salt-free, at published and at zero offset
        for src, ss in s.groupby('Source'):
            xp = ss.x_fw_p1.values * 10 ** (-ss.ks_pub.values * ss.m.values)
            x0 = ss.x_fw_p1.values * 10 ** (-(ss.ks_pub.values - o_pub) * ss.m.values)
            L.append(f'      {src:22s} n={len(ss):3d}  V1 salt-free: MARE@pub {mare(xp, ss.x_saltfree.values):5.2f}  '
                     f'bias@pub {100*np.mean(xp/ss.x_saltfree.values-1):+6.2f}  MARE@0 {mare(x0, ss.x_saltfree.values):5.2f}')
        L.append('')
    pd.DataFrame(scan).to_csv(os.path.join(HERE, 'results', 'sechenov_offsets.csv'), index=False, float_format='%.6g')
    txt = '\n'.join(L)
    open(os.path.join(HERE, 'logs', '01_sechenov_offsets.txt'), 'w').write(txt + '\n')
    print(txt)


if __name__ == '__main__':
    main()
