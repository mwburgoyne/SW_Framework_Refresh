"""V2.1: refit the SRK (procedure 1) embedded N2 Delta-kij on the corrected Sechenov target
(S&W Eq. 8 + 0.007) with V2's script 05_embedded_srk routines unchanged. Every other coefficient is
carried from V2 (srk_refit/results/srk_params.json, read only). Writes results/v21_params.json and
logs/04_refit_v21.txt. Run from brine_basis_refit/.
"""
import copy
import importlib.util
import os

from bb_common import N2_OFFSET_NEW, SRKDIR, V21, patch_sechenov, save

spec = importlib.util.spec_from_file_location('e05', os.path.join(SRKDIR, '05_embedded_srk.py'))
e05 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(e05)
patch_sechenov(e05.s07)

v2 = e05.C.load_params()
v21 = copy.deepcopy(v2)
r = e05.run('N2')
r['basis'] = 'A'
old = v2['embedded']['N2']
v21['embedded']['N2'] = r
v21['vintage'] = 'V2.1'
v21['provenance'] = ('V2 (srk_refit/results/srk_params.json) with the embedded N2 Delta-kij refitted to '
                     f'S&W Eq. 8 + {N2_OFFSET_NEW} (was + 0.02); brine scored on salt-free x. brine_basis_refit/README.md.')
v21['sechenov'] = {'CO2': 'Dubessy 2005 - 0.011', 'H2S': 'Akinfiev 2016 + 0.019', 'N2': f'S&W Eq. 8 + {N2_OFFSET_NEW}',
                   'others': 'S&W Eq. 8'}
save(V21, v21)
L = ['V2.1 embedded N2 Delta-kij (SRK, procedure 1), Sechenov target S&W Eq. 8 + 0.007', '',
     f"V2   coef {['%.6g' % v for v in old['coef']]} (MAE vs target {old['acc']['mae_x_pct']:.2f}%)",
     f"V2.1 coef {['%.6g' % v for v in r['coef']]} (MAE vs target {r['acc']['mae_x_pct']:.2f}%, max {r['acc']['max_x_pct']:.2f}%, "
     f"n_brine {r['n_brine']})"]
txt = '\n'.join(L)
open(os.path.join(os.path.dirname(V21), '..', 'logs', '04_refit_v21.txt'), 'w').write(txt + '\n')
print(txt)
