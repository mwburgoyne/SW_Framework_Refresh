"""V1.1: refit the procedure-1 embedded N2 Delta-kij on the corrected Sechenov target
(S&W Eq. 8 + 0.007), with V1's script 07_embedded_p1 routines unchanged (basis A primary,
basis B sensitivity). Every other coefficient is carried from V1 (procedure1_refit/results/
p1_params.json, read only). Writes results/v11_params.json and logs/03_refit_v11.txt.
Run from brine_basis_refit/.
"""
import copy
import importlib.util
import os

from bb_common import N2_OFFSET_NEW, P1DIR, V11, patch_sechenov, save

spec = importlib.util.spec_from_file_location('e07', os.path.join(P1DIR, '07_embedded_p1.py'))
e07 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(e07)
patch_sechenov(e07.s07)
assert e07.s07.get_sechenov_ks is e07.E.get_sechenov_ks

v1 = e07.load_params()
v11 = copy.deepcopy(v1)
L = ['V1.1 embedded N2 Delta-kij (procedure 1), Sechenov target S&W Eq. 8 + 0.007', '']
for basis, key in (('A', 'embedded'), ('B', 'embedded_B')):
    e07.BASIS = basis
    r = e07.run('N2')
    r['basis'] = basis
    old = v1[key]['N2']
    v11[key]['N2'] = r
    L.append(f"basis {basis}: V1 coef {['%.6g' % v for v in old['coef']]} (MAE vs target {old['acc']['mae_x_pct']:.2f}%)")
    L.append(f"         V1.1 coef {['%.6g' % v for v in r['coef']]} (MAE vs target {r['acc']['mae_x_pct']:.2f}%, "
             f"max {r['acc']['max_x_pct']:.2f}%, n_brine {r['n_brine']})")
v11['vintage'] = 'V1.1'
v11['provenance'] = ('V1 (procedure1_refit/results/p1_params.json) with the embedded N2 Delta-kij refitted to '
                     f'S&W Eq. 8 + {N2_OFFSET_NEW} (was + 0.02); brine scored on salt-free x '
                     '(shared/data/solubility_points_saltfree.xlsx). brine_basis_refit/README.md.')
v11['sechenov'] = {'CO2': 'Dubessy 2005 - 0.011', 'H2S': 'Akinfiev 2016 + 0.019', 'N2': f'S&W Eq. 8 + {N2_OFFSET_NEW}',
                   'others': 'S&W Eq. 8'}
save(V11, v11)
txt = '\n'.join(L)
open(os.path.join(os.path.dirname(V11), '..', 'logs', '03_refit_v11.txt'), 'w').write(txt + '\n')
print(txt)
