"""Shared pieces for the brine-basis vintages V1.1 (PR) and V2.1 (SRK).

Sechenov models are the published ones (engine get_sechenov_ks) except N2: S&W Eq. 8 + 0.007
instead of + 0.02 (Mark, check-in A, 19 December 2026; evidence logs/01, logs/02).
The patch is applied in memory, per process; the engine file is not edited.
Coefficients: results/v11_params.json (V1.1) and results/v21_params.json (V2.1) only.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
P1DIR = os.path.join(REPO, 'procedure1_refit')
SRKDIR = os.path.join(REPO, 'srk_refit')
SALTFREE = os.path.join(REPO, 'shared', 'data', 'solubility_points_saltfree.xlsx')
LEGACY = os.path.join(REPO, 'shared', 'data', 'solubility_points.xlsx')
V11 = os.path.join(HERE, 'results', 'v11_params.json')
V21 = os.path.join(HERE, 'results', 'v21_params.json')
HAVE_SRK = os.path.isdir(SRKDIR)  # V2/V2.1 (SRK) parts run only in the private repo, which holds srk_refit/
for d in (P1DIR, SRKDIR, os.path.join(REPO, 'shared', 'vle_engine')):
    if d not in sys.path:
        sys.path.insert(0, d)

import _lib_vle_engine as E  # noqa: E402

N2_OFFSET_PUB = 0.02
N2_OFFSET_NEW = 0.007
_ks_pub = E.get_sechenov_ks


def ks_new(gas, T_K, salinity_molal=1.0, P_bar=100.0, framework='proposed'):
    ks = _ks_pub(gas, T_K, salinity_molal, P_bar, framework)
    if gas == 'N2' and framework == 'proposed':
        ks += N2_OFFSET_NEW - N2_OFFSET_PUB
    return ks


def patch_sechenov(*modules):
    """Route E.get_sechenov_ks, and any module-level imported copy, to ks_new."""
    E.get_sechenov_ks = ks_new
    for m in modules:
        if hasattr(m, 'get_sechenov_ks'):
            m.get_sechenov_ks = ks_new


def load(path):
    with open(path) as f:
        return json.load(f)


def save(path, obj):
    with open(path, 'w') as f:
        json.dump(obj, f, indent=1)
