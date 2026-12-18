"""Build shared/data/solubility_points_saltfree.xlsx: every brine x on the salt-free basis.

Salt-free: x = n_gas / (n_gas + n_H2O) = m_gas / (m_gas + 55.508), m in mol per kg water. This is
what every S&W track returns (engine `_lib_vle_engine.py`, x = [1 - x_gas, x_gas] for the binary)
and what the Sechenov definition ks = log10(x_fresh / x_brine) / m uses.

Molecular basis (salt counted once per formula unit): x = m_gas / (m_gas + 55.508 + sum m_salt).
Conversion: m_gas = x (55.508 + m_s) / (1 - x), then salt-free x from m_gas.

The legacy file shared/data/solubility_points.xlsx is not touched (V0 reads it; printed numbers
reproduce). Freshwater rows are copied unchanged. Columns added: Basis_reported, x_reported, QC_note.
Evidence for each source basis: brine_basis_refit/README.md (basis table).
Run from brine_basis_refit/.
"""
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
SRC = os.path.join(REPO, 'shared', 'data', 'solubility_points.xlsx')
OUT = os.path.join(REPO, 'shared', 'data', 'solubility_points_saltfree.xlsx')
XIA = os.path.join(HERE, 'data', 'xia2000_table3_nacl.csv')
W = 55.508  # mol H2O per kg

GASES = ['CO2', 'H2S', 'N2', 'H2', 'CH4', 'C2H6', 'C3H8']

# (gas, source) -> reported basis. 'molecular' = salt counted once (Sal_m formula units per kg water).
BASIS = {
    ('CO2', 'Yan 2011'): 'salt-free',                 # Table 3 caption, x = m/(m + 55.5084)
    ('CO2', 'Ahmadi 2018'): 'salt-free',              # x = n_CO2/(n_CO2 + n_H2O), text after Eq. 8
    ('CO2', 'Stewart 1970'): 'molecular',             # compiler formula, seven salts counted once (sheet 'psia & F')
    ('CO2', 'Truche 2015'): 'molecular',              # authors' Pitzer-model column, compiled on molecular basis
    ('CO2', 'Prutton & Savage 1945'): 'molecular',    # CaCl2 counted once in the denominator (paper, method text)
    ('H2S', 'Barrett 1988'): 'molecular',             # m_H2S reproduced on molecular basis
    ('H2S', 'Xia 2000'): 'molality (Table 3)',        # converted from the printed molality, data/xia2000_table3_nacl.csv
    ('H2S', 'Koschel 2013'): 'molecular (inferred)',  # paper does not state; molar flow of 'aqueous solution'
    ('H2S', 'Suleimenov 1994'): 'molecular (inferred)',  # paper does not state; n_NaCl a mass-balance component
    ('N2', "O'Sullivan 1970"): 'molecular',           # 'as if the salt were undissociated'
    ('N2', "O'Sullivan 1966"): 'molecular (inferred)',  # SDS-10 sheet; 1966/1970 ratio equal in water and 1 m brine
    ('CH4', "O'Sullivan 1970"): 'molecular',
    ('CH4', 'McGee 1981'): 'molecular',               # molality reproduced on molecular basis
    ('CH4', 'Blount 1982'): 'salt-free (density ignored)',  # not converted: Sal_m and x both wrong; excluded
    ('H2', 'Chahab 2023'): 'salt-free',               # Chabab 2023 Table 3 x' (label typo kept: V1 code maps it)
    ('H2', 'Torín-Ollarves 2021'): 'salt-free',       # Table 4 x2 with b2
}

NOTES = {
    ('CO2', 'Truche 2015'): "authors' Pitzer-model values (Table 2 model column), not measurements",
    ('CO2', 'Stewart 1970'): 'synthetic sea water, seven salts; Sal_m = total salt formula units per kg water; '
                             'IUPAC SDS-62 judged the data about 6% low',
    ('CO2', 'Ahmadi 2018'): 'six-salt brine (NaCl 7.013 wt% of 7.998); Sal_m = total salt formula units',
    ('CH4', 'Blount 1982'): 'Sal_m 3-27% high and x 3-26% high (brine density ignored); excluded; not converted',
    ('H2S', 'Koschel 2013'): 'basis not stated in the paper; molecular inferred; sensitivity reported',
    ('H2S', 'Suleimenov 1994'): 'basis not stated in the paper; molecular inferred; sensitivity reported',
}


def molecular_to_saltfree(x, m_s):
    m_g = x * (W + m_s) / (1.0 - x)
    return m_g / (m_g + W)


def main():
    df = pd.read_excel(SRC, sheet_name='QCd Data', engine='openpyxl')
    n0 = len(df)
    df['Basis_reported'] = np.where(df.Sal_m > 0, '', 'n/a (no salt)')
    df['x_reported'] = np.nan
    df['QC_note'] = ''

    # Prutton & Savage: the 12 rows at 393.15 K / 1.012 m duplicate the 348.65 K / 1.012 m block
    # (same P and x, row for row). Removed. The source stays excluded from every fit and score.
    pr = df.Source == 'Prutton & Savage 1945'
    dup = pr & (df.T_K == 393.15) & (np.isclose(df.Sal_m, 1.012318, atol=1e-4))
    ref = df[pr & (df.T_K == 348.65) & np.isclose(df.Sal_m, 1.012318, atol=1e-4)].sort_values('P_bar')
    assert np.allclose(df[dup].sort_values('P_bar')[['P_bar', 'x_CO2']].values,
                       ref[['P_bar', 'x_CO2']].values), 'Prutton duplicate check failed'
    df = df[~dup].copy()
    df.loc[(df.Source == 'Prutton & Savage 1945') & (df.T_K == 394.15) & np.isclose(df.Sal_m, 3.898583, atol=1e-4),
           'QC_note'] = 'labelled 30.2% CaCl2; the 19 Dec 2026 audit reads it as the paper block V (10.1% CaCl2 with ' \
                        'solid CaCO3); not re-verified; source excluded'

    xia = pd.read_csv(XIA, comment='#')
    seen = set()
    for g in GASES:
        col = f'x_{g}'
        rows = (df.Sal_m > 0) & df[col].notna()
        for src in df.loc[rows, 'Source'].unique():
            key = (g, src)
            assert key in BASIS, f'no basis recorded for {key}'
            seen.add(key)
            idx = rows & (df.Source == src)
            b = BASIS[key]
            df.loc[idx, 'Basis_reported'] = b
            df.loc[idx, 'x_reported'] = df.loc[idx, col]
            if key in NOTES:
                df.loc[idx, 'QC_note'] = NOTES[key]
            if b.startswith('molecular'):
                df.loc[idx, col] = molecular_to_saltfree(df.loc[idx, col], df.loc[idx, 'Sal_m'])
            elif b == 'molality (Table 3)':
                for i in df.index[idx]:
                    r = df.loc[i]
                    c = xia[(abs(xia.T_K - r.T_K) < 0.015) & (abs(xia.p_bar - r.P_bar) < 0.006)
                            & (abs(xia.m_NaCl - r.Sal_m) < 0.01)]
                    assert len(c) == 1, f'Xia row not matched: {r.T_K} {r.P_bar} {r.Sal_m}'
                    m_g = c.m_H2S.iloc[0]
                    df.loc[i, col] = m_g / (m_g + W)
    assert seen == set(BASIS), f'unused basis entries: {set(BASIS) - seen}'

    # --- checks against the papers (rows quoted in the README basis table)
    def one(src, g, T, P, m, tolP=0.6):
        r = df[(df.Source == src) & df[f'x_{g}'].notna() & (abs(df.T_K - T) < 0.3) & (abs(df.P_bar - P) < tolP)
               & (abs(df.Sal_m - m) < 0.01)]
        assert len(r) >= 1, (src, T, P, m)
        return r.iloc[0]
    r = one('Yan 2011', 'CO2', 323.2, 50.0, 5.0)              # paper m 0.336, x 0.00602 (salt-free)
    assert abs(r.x_CO2 - 0.00602) < 5e-6 and abs(r.x_CO2 / (1 - r.x_CO2) * W - 0.336) < 0.002
    r = one('Xia 2000', 'H2S', 313.15, 3.429, 4.007, 0.01)    # paper m_H2S 0.129
    assert abs(r.x_H2S - 0.129 / (0.129 + W)) < 1e-12
    r = one("O'Sullivan 1970", 'N2', 324.65, 101.325, 1.0, 1.0)  # 51.5 C, 100 atm, paper 5.93e-4 molecular
    assert abs(r.x_reported - 5.93e-4) < 1e-9 and abs(r.x_N2 / r.x_reported - (W + 1) / W) < 1e-3

    for g in GASES:
        b = df[(df.Sal_m > 0) & df[f'x_{g}'].notna() & df.x_reported.notna()]
        if len(b):
            rat = (b[f'x_{g}'] / b.x_reported).groupby(b.Source).agg(['size', 'min', 'max'])
            print(f'{g}: salt-free / reported\n{rat.round(4).to_string()}\n')
    print(f'rows: {n0} in, {len(df)} out (12 Prutton duplicates removed)')

    basis_tab = pd.DataFrame([dict(Gas=g, Source=s, Basis_reported=b, Note=NOTES.get((g, s), ''))
                              for (g, s), b in BASIS.items()])
    with pd.ExcelWriter(OUT, engine='openpyxl') as w:
        df.to_excel(w, sheet_name='QCd Data', index=False)
        basis_tab.to_excel(w, sheet_name='Basis', index=False)
    print(f'wrote {OUT}')


if __name__ == '__main__':
    main()
