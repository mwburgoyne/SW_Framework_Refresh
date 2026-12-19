# Søreide-Whitson Framework Refresh

Code and data supporting a refresh of the Søreide-Whitson (S&W, 1992) Peng-Robinson framework for gas-water-brine phase equilibria, with a post-publication Soave-Redlich-Kwong version: updated binary interaction parameter (BIP) correlations for eight gases (CO₂, H₂S, CH₄, N₂, H₂, C₂H₆, C₃H₈, nC₄H₁₀), developed from approximately 2,000 pointwise-regressed BIP values, including extension of the framework to hydrogen for underground storage. The correlations retain the original S&W water alpha function and are drop-in compatible with existing simulator implementations: only the BIP correlation coefficients need updating.

> **Coefficients updated November 2026.** The tables below are the current recommendation: the paper's correlations refitted on the coupled S&W equilibrium, in which each phase carries its own BIP set (Whitson & Brulé 2000, §9.3). An updated manuscript on this basis, not peer reviewed, is here: **[refit paper draft (PDF)](procedure1_refit/manuscript_REFIT/sw_framework_refresh_REFIT_draft.pdf)**; its Section 3 sets out the equilibrium procedures in use and why this one is adopted. The paper regressed its aqueous BIPs with the vapour treated as dry gas, so its printed $k_{ij}^{\mathrm{AQ}}$ and embedded salinity coefficients differ from these; they are kept in [PUBLISHED_COEFFICIENTS.md](PUBLISHED_COEFFICIENTS.md) for anyone checking the paper, and [ERRATA](ERRATA.md) item 5 explains the change. Non-aqueous BIPs and component properties are as published. pyResToolbox 3.10.3 (19 December 2026) implements set V1.1, the November set with the December addendum below; pyResToolbox 3.10.0-3.10.2 implemented V1, whose N2 embedded salinity coefficients predate it. 3.10.3 also corrects the Spycher & Pruess (2010) salt term in its `CO2_Brine_Mixture`.

> **Addendum, December 2026 (set V1.1).** Part of the brine data behind the paper were stored as molecular mole fractions (salt counted once) and compared with the salt-free mole fraction every S&W calculation returns. Corrected, the N2 Sechenov offset is +0.007, not +0.02, and the N2 embedded salinity coefficients below are refitted; nothing else changes. [ERRATA](ERRATA.md) item 7 lists what moves in the paper, [`brine_basis_refit/`](brine_basis_refit/README.md) holds the record, and [Salinity: mole-fraction basis and units](#salinity-mole-fraction-basis-and-units) sets out how to handle salinity consistently. Version history: [VINTAGES.md](VINTAGES.md).

> **SRK version (set V2.1).** The framework is also refitted on the Soave-Redlich-Kwong EOS, with its own water alpha coefficients, for simulators and PVT programs built on SRK. Freshwater MAREs are within 0.7 points of the Peng-Robinson set for every gas except He, which improves by 1.7 points. The coefficients are in [SRK coefficients (set V2.1)](#srk-coefficients-set-v21) below, with the [SRK technical note (PDF)](brine_basis_refit/srk_note_v21/sw_srk_technical_note_v21.pdf).

The work is described in **Refreshed Søreide-Whitson framework for gas solubility in water and brine with extension to hydrogen** (Burgoyne & Nielsen, 2026, *Fluid Phase Equilibria*, 114824, [doi:10.1016/j.fluid.2026.114824](https://doi.org/10.1016/j.fluid.2026.114824)), referred to below as the paper. This README gives the recommended relationships; derivations, data treatment and validation detail are in the paper, and the refit is documented in the [refit paper draft](procedure1_refit/manuscript_REFIT/sw_framework_refresh_REFIT_draft.pdf).

## Framework summary

The S&W framework models gas-water-brine equilibria with the Peng-Robinson EOS, a modified water alpha function carrying temperature and salinity dependence, and two sets of binary interaction parameters: aqueous-phase BIPs ($k_{ij}^{\mathrm{AQ}}$) for the water-rich liquid and non-aqueous BIPs ($k_{ij}^{\mathrm{NA}}$) for every other phase. Solubility and water content come from **one equilibrium** in which the aqueous phase uses $k_{ij}^{\mathrm{AQ}}$ and the vapour uses $k_{ij}^{\mathrm{NA}}$ and carries its equilibrium water: S&W's phase-specific mixture parameters (1992, Eqs. 10a/10b) applied simultaneously, as Whitson & Brulé (2000, §9.3) describe. The 1992 paper does not state how its equilibrium was solved; Eclipse E300 (GASWAT option) and Equinor's NeqSim solve this coupled form. E300 accepts user aqueous BICs only as a quadratic in $T_r$ (BICAQ1-3) with no user salinity term, so there these correlations must be approximated by a quadratic over the model's temperature range at its salinity. In a multicomponent flash, give a phase $k_{ij}^{\mathrm{AQ}}$ only when it is on the liquid root and mostly water; a gas-rich phase evaluated with both sets can split spuriously. The coefficients below were fitted this way and are valid only in this procedure. The original S&W water alpha is retained unchanged:

$$\sqrt{\alpha_{\mathrm{H_2O}}} = 1 + 0.4530\left[1 - T_r\left(1 - 0.0103 c_{\mathrm{sw}}^{1.1}\right)\right] + 0.0034\left(T_r^{-3} - 1\right)$$

with $T_r = T/647.3~\mathrm{K}$ and $c_{\mathrm{sw}}$ the NaCl molality (mol/kg H₂O). The paper shows (its Table 1) that replacing this alpha with a higher-accuracy Mathias-Copeman form, or moving to a modular gamma-phi salting-out implementation, leaves solubility predictions unchanged once the BIP is refitted: the regressed $k_{ij}$ absorbs upstream model differences, which is why the simpler drop-in formulation is recommended.

## Why these differ from the paper

Three ways of combining the two BIP sets appear in practice. They differ only in how much water the vapour carries when its gas fugacity is equated to the aqueous phase's:

| Procedure | Non-aqueous phase | Used by |
|---|---|---|
| 0, dry vapour | pure gas at total pressure | the paper (regression and every MARE); [published coefficients](PUBLISHED_COEFFICIENTS.md) |
| 1, coupled | one equilibrium; aqueous phase $k_{ij}^{\mathrm{AQ}}$, vapour $k_{ij}^{\mathrm{NA}}$ | Whitson & Brulé (2000, §9.3); Eclipse E300 GASWAT; NeqSim; **the coefficients on this page** |
| 2, dual flash | $k_{ij}^{\mathrm{AQ}}$ in every phase for the solubility flash | Whitson & Brulé (2000, §9.3) shortcut for single-BIP EOS software |

The difference grows with temperature and falls with pressure. In a procedure-1 calculation the published $k_{ij}^{\mathrm{AQ}}$ underpredict solubility by 12-29% (bias) at 150-200 °C for CO₂, H₂S, CH₄ and H₂; the refit removes that bias (−6 to +3%). Below 60 °C the two sets agree within 2 percentage points of MARE. Every pointwise $k_{ij}^{\mathrm{AQ}}$ moves down, by less than 0.001 at or below 60 °C and by 0.013-0.086 (gas mean) at 150-200 °C.

Only the equilibrium procedure changed: same data and exclusions, 0-200 °C window, functional forms, L1 routine and Sechenov targets as the paper. Five CO₂ points (Wang 2021, 160-200 °C at 5-10 bar, below the water vapour pressure) cannot be evaluated on procedure 1 and are dropped. B. Younus (Whitson AS) raised the procedure question; the procedure-1 solver reproduces his independent water contents to the printed digits.

## Component properties

All correlations in this work were regressed against the following properties and are valid only in combination with them ($T_c$, $P_c$, $\omega$, $T_b$ from S&W Table 3; H₂ and He, absent from S&W, from NIST; helium is a post-publication extension, see [Helium](#helium-post-publication-extension)). $T_b$ enters only the Sechenov correlation.

| Component | $T_c$ (K) | $P_c$ (bar) | $\omega$ | $T_b$ (K) |
|---|---|---|---|---|
| CO₂ | 304.2 | 73.8 | 0.2273 | 194.7 |
| H₂S | 373.2 | 89.4 | 0.1081 | 212.8 |
| N₂ | 126.1 | 34.0 | 0.0403 | 77.3 |
| CH₄ | 190.6 | 46.0 | 0.0108 | 111.6 |
| H₂ | 33.145 | 12.964 | −0.219 | 20.3 |
| C₂H₆ | 305.4 | 48.8 | 0.0998 | 184.6 |
| C₃H₈ | 369.8 | 42.5 | 0.1517 | 231.1 |
| nC₄H₁₀ | 425.2 | 38.0 | 0.1931 | 272.7 |
| H₂O | 647.3 | 221.2 | 0.3434 | --- |
| He | 5.1953 | 2.28323 | −0.38354 | 4.2238 |

## Recommended aqueous-phase BIP correlations, $k_{ij}^{\mathrm{AQ}}(T)$

Fitted to freshwater data only (T ≤ 200 °C) on procedure 1; $T$ in K, $T_r = T/T_c$. Use every digit: the parameters are strongly correlated. MAE is against pointwise-regressed $k_{ij}$ values; MARE is on predicted solubility, and S&W MARE scores the original S&W correlations on the same points in the same procedure.

| Gas | Form | Coefficients | n | MAE($k_{ij}$) | MARE (%) | S&W MARE (%) |
|---|---|---|---|---|---|---|
| CO₂ | $c_0 + c_1T + c_2T^2 + c_3T^3$ | $c_0 = -1.5502105835$, $c_1 = 9.3227195169\times10^{-3}$, $c_2 = -1.9777020578\times10^{-5}$, $c_3 = 1.5277320676\times10^{-8}$ | 606 | 0.0087 | 12.4 | 15.3 |
| H₂S | $a/T + b e^{c/T} + d$ | $a = -82.780980134$, $b = 1.7394905144\times10^{6}$, $c = -8585.0633295$, $d = 0.25183060821$ | 405 | 0.0070 | 31.9 (6.8*) | 30.8 (8.0*) |
| CH₄ | $(A + T_r)/(B + C T_r)$, $T_c$ 190.6 K | $A = -2.1976782374$, $B = 0.71501536698$, $C = 0.89450296392$ | 115 | 0.0076 | 3.9 | 3.9 |
| N₂ | $a + bT$ | $a = -1.6210963968$, $b = 3.2952725039\times10^{-3}$ | 127 | 0.0104 | 5.3 | 7.2 |
| H₂ | $(A + T_r)/(B + C T_r)$, $T_c$ 33.145 K | $A = -16.019825768$, $B = 0.73123628347$, $C = 0.68136196802$ | 154 | 0.0350 | 11.3 | n/a |
| C₂H₆ | $(A + T_r)/(B + C T_r)$, $T_c$ 305.4 K | $A = -1.2713478883$, $B = -0.029271366247$, $C = 1.6371834535$ | 95 | 0.0063 | 8.4 | 11.3 |
| C₃H₈ | $(A + T_r)/(B + C T_r)$, $T_c$ 369.8 K | $A = -1.1567778736$, $B = 0.20894596747$, $C = 1.8106628711$ | 59 | 0.0015 | 3.4 | 8.9 |
| nC₄H₁₀ | $-0.9354 + 1.2615 T_r - 0.3696 T_r^2$, $T_c$ 425.2 K | S&W form retained | 27 | --- | --- | --- |
| He | $(A + T_r)/(B + C T_r)$, $T_c$ 5.1953 K | $A = -71.615504934$, $B = -0.16440701914$, $C = 0.50173713895$ | 130 | 0.0184 | 6.3 | n/a |

\* Excluding 18 H₂S points (Selleck 1952 at 37.8 °C, where solubility falls as pressure rises, and Suleimenov 1994 at or below 60 °C) that every model misses by 250-1,200%. MARE n for H₂ is 142 (the kij fit uses 154). Helium is a post-publication extension, not peer reviewed. Full-precision values: [`brine_basis_refit/results/v11_params.json`](brine_basis_refit/results/v11_params.json) (implementer file [`sw_v11_coefficients.json`](brine_basis_refit/results/sw_v11_coefficients.json)). Check values ($x_{\mathrm{gas}}$, $y_{\mathrm{H_2O}}$ at three states per gas) for verifying an implementation: [`brine_basis_refit/results/check_values_v11.csv`](brine_basis_refit/results/check_values_v11.csv).

## Recommended non-aqueous-phase BIPs, $k_{ij}^{\mathrm{NA}}$

Unchanged by the procedure-1 refit (the largest re-optimisation gain on procedure 1 is 0.9 percentage points, below the paper's 1.1-point rule). Original S&W constants are retained for six gases; two values are new or changed:

| Gas | $k_{ij}^{\mathrm{NA}}$ | Status |
|---|---|---|
| H₂S | **0.161** (constant) | Replaces S&W Eq. 17 ($0.19031 - 0.05965 T_r$); water-content MARE 11.7% → 8.6% |
| H₂ | **0.468** (constant) | New; consistent with the CH₄ (0.485) / N₂ (0.478) volatility trend |
| CO₂ | 0.190 | Retained from S&W Table 5 |
| CH₄ | 0.485 | Retained |
| N₂ | 0.478 | Retained |
| C₂H₆ | 0.492 | Retained |
| C₃H₈ | 0.5525 | Retained (S&W Table 5 as printed; the 0.5070 in earlier states of this repository was a transcription error - see ERRATA) |
| nC₄H₁₀ | 0.5091 | Retained (S&W Table 5 as printed; no quality-filtered water-content data) |
| He | 0.468 | Surrogate (the H₂ value); no helium water-content data found, so unvalidated |

## Recommended Sechenov (salting-out) models

Gas solubility in brine follows $\log_{10}(x_{\mathrm{fresh}}/x_{\mathrm{brine}}) = k_s \cdot m$ with $k_s$ in kg/mol and $m$ the NaCl molality. The S&W generalised correlation (their Eq. 8), converted to SI units,

$$k_s = 1.3012 + 4.45\times10^{-4} T_b - 8.769\times10^{-3} T + 2.0293\times10^{-5} T^2 - 1.5233\times10^{-8} T^3$$

($T$, $T_b$ in K), remains adequate for the non-polar gases but not for the acid gases. Recommendations:

| Gas | Recommended model | $k_s$ MAE (kg/mol) |
|---|---|---|
| CO₂ | Dubessy et al. (2005) − 0.011 | 0.020 |
| H₂S | Akinfiev et al. (2016) + 0.019 | 0.013 |
| CH₄ | S&W Eq. 8 | 0.007 |
| N₂ | S&W Eq. 8 + 0.007 (paper: + 0.02, see ERRATA item 7) | 0.0065 |
| H₂ | S&W Eq. 8 with $T_b = 20.3$ K | 0.009 |
| C₂H₆, C₃H₈, nC₄H₁₀ | S&W Eq. 8 (no reservoir-condition brine data; retained) | --- |
| He | S&W Eq. 8 with $T_b = 4.2238$ K | 0.0067 (n = 48) |

The Dubessy and Akinfiev model implementations are in `shared/vle_engine/_lib_salting_library.py`. H₂S had no salting-out support in the original framework.

## Embedded salinity BIP, $\Delta k_{ij}(T, m)$

For simulators where flash-routine modification is impractical, salinity is embedded directly in the aqueous BIP:

$$k_{ij}^{\mathrm{AQ}}(T, m) = k_{ij,\mathrm{fw}}(T) + \Delta k_{ij}(T, m)$$

with $\Delta k_{ij} = (a_0 + a_1 T_r + a_2 T_r^2) \cdot m$, and for CO₂ an added quadratic term $(b_0 + b_1 T_r) \cdot m^2$. Fitted on procedure 1 to the recommended Sechenov models; MAE and max are solubility deviations from those targets on the fitting grid:

| Gas | $T_c$ (K) | $a_0$ | $a_1$ | $a_2$ | $b_0$ | $b_1$ | MAE (%) | max (%) |
|---|---|---|---|---|---|---|---|---|
| CO₂ | 304.20 | 0.0408481 | −0.0789861 | 0.0502757 | 0.00676611 | −0.00735569 | 2.92 | 15.8 |
| H₂S | 373.20 | 0.0474380 | −0.0916139 | 0.0498240 | --- | --- | 2.35 | 19.1 |
| CH₄ | 190.60 | 0.134391 | −0.134258 | 0.0408428 | --- | --- | 0.98 | 3.7 |
| N₂ | 126.10 | 0.216303 | −0.146352 | 0.0294886 | --- | --- | 0.99 | 3.9 |
| H₂ | 33.145 | 0.376712 | −0.0647304 | 0.00315541 | --- | --- | 0.66 | 2.4 |
| C₂H₆ | 305.40 | 0.0777696 | −0.123360 | 0.0625866 | --- | --- | 1.09 | 3.6 |
| C₃H₈ | 369.80 | 0.0580567 | −0.111055 | 0.0692266 | --- | --- | 1.40 | 3.3 |
| nC₄H₁₀ | 425.20 | 0.0456416 | −0.100089 | 0.0729267 | --- | --- | 1.75 | 3.4 |
| He | 5.1953 | 0.363020 | −0.00963936 | 7.09302e-5 | --- | --- | 0.56 | 1.3 |

## Salinity: mole-fraction basis and units

**What the model returns.** Salt is not an EOS component. The S&W calculation is a water-gas binary in which salinity enters through the water alpha function ($c_{\mathrm{sw}}$) and through $\Delta k_{ij}$ (or, in the explicit form, a Sechenov factor), and it returns the **salt-free** aqueous mole fraction $x = n_{\mathrm{gas}}/(n_{\mathrm{gas}} + n_{\mathrm{H_2O}})$. Salinity is always NaCl molality $m$, mol per kg of water. From a mass fraction of salt in solution $w$ (ppm/10⁶), $m = 1000\,w/[58.44\,(1-w)]$.

**Three mole fractions in use.** With $m_{\mathrm{gas}}$ the gas molality and 55.508 mol water per kg:

| Basis | Definition | Who uses it |
|---|---|---|
| salt-free | $m_{\mathrm{gas}}/(m_{\mathrm{gas}} + 55.508)$ | S&W (this framework), Yan 2011, Chabab 2023, Torín-Ollarves 2021 |
| molecular | $m_{\mathrm{gas}}/(m_{\mathrm{gas}} + 55.508 + m)$ | O'Sullivan & Smith 1970 ("as if the salt were undissociated") |
| ionic | $m_{\mathrm{gas}}/(m_{\mathrm{gas}} + 55.508 + 2m)$ | Spycher & Pruess 2010 (`CO2_Brine_Mixture.x` in pyResToolbox) |

**Converting.** A source that counts salt in the denominator has $\nu$ = 1 (molecular) or 2 (ionic) salt species per formula unit of NaCl. Remove the salt's share and renormalise; this holds for any number of dissolved gases. With $S = \sum_j x_j$ over every dissolved gas the source reports:

$$x_{\mathrm{salt}} = \frac{\nu m (1 - S)}{55.508 + \nu m}, \qquad x_{i,\mathrm{sf}} = \frac{x_i}{1 - x_{\mathrm{salt}}}, \qquad m_i = \frac{x_i (55.508 + \nu m)}{1 - S}$$

For one gas, $S = x$ and this reduces to $m_{\mathrm{gas}} = x (55.508 + \nu m)/(1 - x)$. A gas left out of $S$ gives a relative error of about $x_{\mathrm{salt}}$ times its mole fraction (0.4% for $x_{\mathrm{CO_2}}$ = 0.03 omitted at 4 mol/kg, ionic). $m$ is per kg of water: convert from per kg of solution first. For mixed salts, $\nu m = \sum_k \nu_k m_k$ undoes the source's counting only; it is not an equivalent-NaCl rule (rule 5). At 1 mol/kg the bases differ by 1.8% (molecular) and 3.6% (ionic); at 4 mol/kg by 7.2% and 14%. Many papers report molality, which needs no basis decision.

**Rules.**

1. Put data and model on one basis before comparing them, and check each source's definition: the basis is often not stated, and compilations mix them. This repository's brine data on the salt-free basis, with the reported basis per source, are in `shared/data/solubility_points_saltfree.xlsx`.
2. The Sechenov coefficient $k_s = \log_{10}(x_{\mathrm{fresh}}/x_{\mathrm{brine}})/m$ is defined on salt-free mole fractions (for a dilute gas, equivalently on molalities). Forming it from molecular-basis brine data biases it high by $\log_{10}(1 + m/55.508)/m$, about 0.0077 kg/mol at 1-4 mol/kg, or 7-8% of a typical $k_s$ of 0.10. This is how the paper's N2 offset came out at +0.02.
3. Use the embedded $\Delta k_{ij}$ or a Sechenov factor, never both; keep the brine water alpha in either case, as the coefficients were fitted with it.
4. A flash with this framework reports phase compositions without salt. To report the aqueous phase with its salt, add $m$ mol of NaCl (molecular) or $2m$ mol of ions (ionic) per 55.508 mol of water, and say which.
5. Mixed brines: the framework is fitted to NaCl. The two multi-salt sources here (Stewart 1970, Ahmadi 2018) were scored with total salt formula units per kg water as $m$. Re-expressing that as ionic strength or as NaCl alone moves predictions by 2-4%, but no equivalent-NaCl rule has been validated.

## Fit quality against the paper

Freshwater solubility MARE (%), bias in brackets: published coefficients in the paper's dry-vapour solve (Pub-P0, as published), published coefficients on procedure 1 (Pub-P1), S&W 1992 on procedure 1 (SW-P1), and the recommended coefficients (New-P1).

| Gas | n | Pub-P0 | Pub-P1 | SW-P1 | New-P1 |
|---|---|---|---|---|---|
| CO₂ | 611 (606) | 16.4 (+10.7) | 14.9 (−1.0) | 15.3 (−6.3) | **12.4** (+4.8) |
| H₂S | 405 | 38.5 (+30.4) | 38.2 (+13.9) | 30.8 (+20.6) | 31.9 (+25.7) |
| H₂S, excl. 18 suspect | 387 | 13.8 | 13.8 | 8.0 | **6.8** |
| CH₄ | 115 | 4.8 (−0.3) | 4.7 (−3.0) | 3.9 (−0.6) | **3.9** (−0.7) |
| N₂ | 127 | 5.7 (+1.6) | 5.6 (−0.4) | 7.2 (+3.7) | **5.3** (+1.2) |
| H₂ | 142 | **10.2** (+3.0) | 12.0 (−1.1) | --- | 11.3 (+2.3) |
| C₂H₆ | 95 | 12.9 (+4.6) | 9.2 (−2.4) | 11.3 (−5.5) | **8.4** (+0.8) |
| C₃H₈ | 59 | 5.0 (+1.4) | 4.8 (−1.2) | 8.9 (+4.8) | **3.4** (+1.2) |

H₂ is the one gas where the refit scores worse than the published solve (11.3% vs 10.2%), all of it at 100-200 °C where the data are sparse. The paper's S&W column (23.0, 51.3, 5.8% for CO₂, H₂S, CH₄) scored S&W's coefficients in the dry-vapour solve, which penalised them (ERRATA item 5).

## SRK coefficients (set V2.1)

The same framework refitted on the Soave-Redlich-Kwong EOS ($\Omega_a$ 0.42748, $\Omega_b$ 0.08664, Soave's 1972 $m(\omega)$ for the gases) with the coupled procedure, component properties, data, functional forms, L1 routine and Sechenov targets of the Peng-Robinson set above. Post-publication, not peer reviewed. Use these together and only in SRK: the Peng-Robinson coefficients in SRK bias CH₄, N₂, H₂ and He solubility low by 26-62%. Derivation, validation and implementation notes: [SRK technical note (PDF)](brine_basis_refit/srk_note_v21/sw_srk_technical_note_v21.pdf). Full precision: [`sw_v21_coefficients.json`](brine_basis_refit/results/sw_v21_coefficients.json); check values: [`check_values_v21.csv`](brine_basis_refit/results/check_values_v21.csv). The SRK solver and fitting scripts are not in this repository.

**Water alpha**, the S&W form with SRK coefficients ($T_r = T/647.3$ K, $c_{\mathrm{sw}}$ NaCl molality); vapour-pressure MARE 0.30% at 10-200 °C (S&W's PR alpha 1.87%):

$$\sqrt{\alpha_{\mathrm{H_2O}}} = 1 + 0.5343970701\left[1 - T_r\left(1 - 0.0092111678\, c_{\mathrm{sw}}^{1.1}\right)\right] + 0.0017971985\left(T_r^{-3} - 1\right)$$

**Aqueous-phase BIPs, $k_{ij}^{\mathrm{AQ}}(T)$**, freshwater (T ≤ 200 °C), forms and $T$, $T_r$ as in the Peng-Robinson table. MARE (bias) on solubility over the same points; the PR column repeats the recommended Peng-Robinson set for comparison.

| Gas | Form | Coefficients | n | MAE($k_{ij}$) | MARE (%) SRK | MARE (%) PR |
|---|---|---|---|---|---|---|
| CO₂ | $c_0 + c_1T + c_2T^2 + c_3T^3$ | $c_0 = -1.4838261836$, $c_1 = 0.0088374882894$, $c_2 = -1.8863441455\times10^{-5}$, $c_3 = 1.4798602278\times10^{-8}$ | 606 | 0.0100 | 13.1 (+4.2) | 12.4 (+4.8) |
| H₂S | $a/T + b e^{c/T} + d$ | $a = -77.826493981$, $b = 120759.34651$, $c = -7211.3786008$, $d = 0.23262017172$ | 405 | 0.0074 | 32.3 (+26.1) | 31.9 (+25.7) |
| CH₄ | $(A + T_r)/(B + C T_r)$, $T_c$ 190.6 K | $A = -2.2813933948$, $B = 1.0964782444$, $C = 0.64853243265$ | 115 | 0.0093 | 4.5 (−0.9) | 3.9 (−0.7) |
| N₂ | $a + bT$ | $a = -1.7495224726$, $b = 0.003281632867$ | 127 | 0.0132 | 5.8 (+1.5) | 5.3 (+1.2) |
| H₂ | $(A + T_r)/(B + C T_r)$, $T_c$ 33.145 K | $A = -18.520981274$, $B = 2.4649999275$, $C = 0.41460188996$ | 154 | 0.0486 | 11.0 (+2.2) | 11.3 (+2.3) |
| C₂H₆ | $(A + T_r)/(B + C T_r)$, $T_c$ 305.4 K | $A = -1.2899619324$, $B = 0.25349348565$, $C = 1.3618777949$ | 95 | 0.0066 | 8.4 (+0.9) | 8.4 (+0.8) |
| C₃H₈ | $(A + T_r)/(B + C T_r)$, $T_c$ 369.8 K | $A = -1.1630073574$, $B = 0.53910782927$, $C = 1.4242518463$ | 59 | 0.0017 | 3.7 (+1.4) | 3.4 (+1.2) |
| He | $(A + T_r)/(B + C T_r)$, $T_c$ 5.1953 K | $A = -79.297099208$, $B = 2.8761130369$, $C = 0.34684853915$ | 130 | 0.0197 | 4.6 (−0.2) | 6.3 (+0.1) |
| nC₄H₁₀ and heavier | generalised, below | | | | | |

H₂S excluding the 18 flagged points (see the Peng-Robinson table): SRK 7.1%, PR 6.8%.

**Generalised hydrocarbon $k_{ij}^{\mathrm{AQ}}$** for nC₄H₁₀ and heavier components and pseudo-components (S&W 1992 Eq. 12 at $c_{\mathrm{sw}} = 0$, transferred from the PR model because no data beyond C₃H₈ were regressed; $T_r = T/T_c$ and $\omega$ of the component; tested over $\omega$ 0.011-0.490):

$$k_{ij}^{\mathrm{AQ}} = (1.197335 - 1.751394\,\omega^{-0.1}) + (0.963855 + 0.746562\,\omega)\,T_r + (-0.115686 - 0.870266\,\omega)\,T_r^2$$

**Non-aqueous BIPs, $k_{ij}^{\mathrm{NA}}$.** As the Peng-Robinson set except C₃H₈, refitted on water-content data, and the C₄+ values, set to reproduce the PR model's water content (SRK puts 8-14% more water into C₄+ phases at equal $k_{ij}^{\mathrm{NA}}$); the C₄+ values are therefore no better than the rounded PR values they reproduce. For C₁₀+ pseudo-components 0.526 is a suggestion, not a fitted value.

| CO₂ | H₂S | CH₄ | N₂ | H₂ | C₂H₆ | C₃H₈ | He | nC₄H₁₀ | iC₄H₁₀ | iC₅H₁₂ | nC₅H₁₂ | nC₆H₁₄ | nC₇H₁₆ | nC₈H₁₈ | nC₁₀H₂₂ |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.1896 | 0.161 | 0.485 | 0.4778 | 0.468 | 0.492 | 0.579 | 0.468 | 0.530 | 0.529 | 0.522 | 0.522 | 0.524 | 0.525 | 0.525 | 0.526 |

**Embedded salinity BIP**, same form as the Peng-Robinson set, fitted to the same Sechenov targets (N₂: S&W Eq. 8 + 0.007). nC₄H₁₀'s row applies to every C₄+ component. MAE is the solubility deviation from the targets on the fitting grid.

| Gas | $T_c$ (K) | $a_0$ | $a_1$ | $a_2$ | $b_0$ | $b_1$ | MAE (%) |
|---|---|---|---|---|---|---|---|
| CO₂ | 304.2 | 0.0438293 | −0.0862329 | 0.0549767 | 0.00738023 | −0.00798437 | 3.00 |
| H₂S | 373.2 | 0.0496459 | −0.09642 | 0.0525861 | --- | --- | 2.45 |
| CH₄ | 190.6 | 0.150316 | −0.152223 | 0.0465658 | --- | --- | 1.01 |
| N₂ | 126.1 | 0.263422 | −0.182352 | 0.0370931 | --- | --- | 1.04 |
| H₂ | 33.145 | 0.522599 | −0.0915606 | 0.00453888 | --- | --- | 0.68 |
| C₂H₆ | 305.4 | 0.0840024 | −0.134795 | 0.068511 | --- | --- | 1.12 |
| C₃H₈ | 369.8 | 0.0621238 | −0.120111 | 0.0748753 | --- | --- | 1.43 |
| nC₄H₁₀ | 425.2 | 0.0486911 | −0.107921 | 0.0784924 | --- | --- | 1.79 |
| He | 5.1953 | 0.513558 | −0.0136766 | 0.000100997 | --- | --- | 0.58 |

Brine solubility MARE on the salt-free data (V2.1 against V1.1): CO₂ 17.5 vs 16.8%, H₂S 10.1 vs 10.1%, CH₄ 6.6 vs 6.5%, N₂ 3.6 vs 3.4%, H₂ 5.8 vs 5.8%, He 12.3 vs 12.8%. The H₂ and He $k_{ij}^{\mathrm{AQ}}$ hold only with Soave's 1972 $m(\omega)$: with the Graboski-Daubert form their solubilities move by a median of 14-19% (up to 27%).

## Helium (post-publication extension)

Helium was added after publication. **It is not part of the published paper** and was not peer reviewed with it.

- Component constants are NIST (Ortiz-Vega et al. 2019 equation of state). These are not the helium constants of the 5-component Z-factor model, whose helium Tc is a deliberately non-standard 6.35 °R tuned for viscosity.
- Aqueous BIP fitted L1 to 130 fugacity-targeted pointwise values from Gardiner & Smith (1972, doi:10.1021/j100652a019), Gerth (1983, doi:10.1007/BF00648669), Abrosimov & Lebedeva (2013, evaluated values, doi:10.1134/S0036023613070024), Pray et al. (1952, doi:10.1021/ie50509a058) and Potter & Clynne (1978, doi:10.1007/BF00650811), 20-163 °C and 1-1000 bar. Not validated above 200 °C. Per-source errors are in the refit paper draft's helium appendix.
- S&W Eq. 8 matches measured helium Sechenov coefficients in NaCl to 0.0067 mean absolute deviation (n = 48, 25-100 °C).
- $k_{ij}^{\mathrm{NA}}$ = 0.468 is a surrogate, so the water content of helium-rich gas is unvalidated.
- Flash K-value initialisation uses a fitted Cross-form row (Wilson gives K < 1 for helium).

The helium data are in `shared/data/he_solubility.csv`. The October 2026 helium coefficients are in [PUBLISHED_COEFFICIENTS.md](PUBLISHED_COEFFICIENTS.md).

## Repository layout

```
shared/
  vle_engine/         the paper's VLE engine (SWBinaryVLE, multicomponent flash,
                      Sechenov model library, usage examples); procedure 0
  data/               experimental datasets and regressed results (see data/README.md),
                      including the helium data (he_solubility.csv)
framework_refresh/    the paper's analysis pipeline (code/00-12): pointwise kij regression,
                      correlation fitting, Sechenov analysis, embedded-salinity fits,
                      K-value initialisation, MARE validation, figures
procedure1_refit/     refit on procedure 1, coupled (V1: solver, refit, validation, results,
                      refit paper draft); see its README
brine_basis_refit/    the recommended coefficients (V1.1): V1 with the brine mole-fraction
                      basis corrected; data conversion, Sechenov re-check, refit, rescoring;
                      the SRK set (V2.1) with its technical note
VINTAGES.md           every coefficient set, what changed between them and why
PUBLISHED_COEFFICIENTS.md   the paper's coefficients as printed
```

## Reproducing the results

**The paper's published numbers.** The pipeline and `shared/vle_engine/` reproduce the paper on its dry-vapour solve (procedure 0), by design. Do not drop the recommended coefficients into this engine: it would mismatch them the other way round. Run from the pipeline's `code/` directory:

```bash
cd framework_refresh/code
python 10-Validate_MARE_All_Gases.py     # the paper's MARE table, all gases
python 12-Generate_Figures.py            # the paper's figures
```

**The recommended coefficients.** They come from, and run in, `procedure1_refit/` (procedure-1 solver `p1_solver.py`). Run from that directory in order 01, 02, 05, 07, 10_validate_fresh, 10_validate_brine, 11 (see `procedure1_refit/README.md`), then the brine-basis correction from `brine_basis_refit/` (run order in its README).

Dependencies: numpy, scipy, pandas, matplotlib, openpyxl.

## Authors

Mark Burgoyne (Santos Ltd) and Markus H. Nielsen (Whitson AS).
