# Errata

Corrections and reproducibility notes relative to the paper and earlier states of this repository.

## 1. CH4 embedded-salinity routing bug (fixed 2026-07-19, commit e1e2bbd)

`_SW_GASES_WITH_EMBEDDED_SALINITY` in `shared/vle_engine/_lib_vle_engine.py` omitted CH4. With `framework='sw_original'` and `salinity_method='auto'`, the engine applied the salinity-embedded S&W Eqs 11-12 k_ij and then multiplied by a Sechenov factor as well, double-counting salinity for CH4 in brine. The internal MARE report gave 46.5% for the original S&W framework on the CH4 brine data (O'Sullivan 1970, n = 32); the corrected value is 11.7%.

No number in the paper is affected. The parity figures construct the S&W-original brine comparison through a separate code path that did not carry the bug, and the 46.5% value appears nowhere in the manuscript. The 'proposed' and 'dropin' frameworks are unaffected.

## 2. Spycher & Pruess comparison values depend on pyrestoolbox version

The paper quotes Spycher & Pruess (2010) CO2 solubility MARE values computed with the `pyrestoolbox` implementation (`CO2_Brine_Mixture`): 11.7% on freshwater data (n = 611) and 9.0% on brine data (n = 109), with sub-breakdowns 17.2% (P < 50 bar), 6.4% (50-100 degC) and 7.3% (P >= 500 bar).

`CO2_Brine_Mixture` has since been revised upstream. pyrestoolbox 3.6+ returns 13.0% freshwater and 8.9% brine (sub-breakdowns 18.6%, 5.6% and 4.5%). Rerunning `framework_refresh/code/10-Validate_MARE_All_Gases.py` with a current pyrestoolbox therefore reproduces these values rather than the earlier ones. The comparison's conclusion is unchanged: the dedicated Spycher & Pruess model remains the most accurate option for pure CO2-brine solubility.

**Resolved:** the revised manuscript (R3, 2026-07-20, and the published version) quotes the current pyrestoolbox 3.6+ values (13.0% / 8.9% and matching sub-breakdowns), so the paper and this repository now agree.

## 3. Parity-figure legends: S&W-original brine series (fixed 2026-07-19)

The parity figures in the paper (Figures with panels for CO2, H2S, N2, CH4 brine data) computed the "S&W original" brine series with the freshwater water-alpha (csw = 0) while using the salinity-embedded S&W k_ij, dropping the csw term of the S&W alpha function. The figure legends therefore disagree with the correctly computed S&W-original MARE values quoted in the paper's text and tables:

| Series (brine) | Figure legend | Correct |
|---|---|---|
| CO2, n = 109 | 17.5% | 20.1% |
| H2S, n = 100 | 57.8% | 63.0% |
| N2, n = 45 | 11.4% | 4.2% |
| CH4, n = 32 | 6.5% | 11.7% |

The error affects only the S&W-original comparison series; the "This work" and "Explicit Sechenov" series are correct as published. The direction is mixed: the figures understate the original S&W error for CO2, H2S and CH4, and overstate it for N2. The text's quantitative claims use the correct values throughout. Relatedly, the H2 freshwater parity panel included Gillespie (1980) data (n = 160, 9.7%) whereas the paper's stated basis excludes that source; with the exclusion applied the panel reads n = 148, 10.0% (measured-point basis; the text's 10.2% over n = 142 uses the converged-fit basis).

`12-Generate_Figures.py` in this repository is fixed (S&W-original brine series constructed with the brine alpha; Gillespie exclusion added for H2), and regenerated figures match the text values. **Resolved:** the published version of the paper carries the regenerated figures with corrected legends.

## 4. Property standardisation and S&W Table 5 transcription corrections (2026-07-23)

A pre-submission source-verification audit of the accepted manuscript traced every S&W-attributed constant back to the original paper and corrected the following in this repository and in the final manuscript:

- **kij_NA transcription errors.** Earlier states of this repository (and the manuscript through R3) gave the "retained S&W Table 5" non-aqueous BIPs for C3H8 and nC4H10 as 0.5070 and 0.5080. S&W 1992 Table 5 actually prints **0.5525** and **0.5091**. The corrected C3H8 value is also effectively optimal against the water-content data (MARE 4.1% at 0.5525 vs 7.4% at the erroneous 0.5070; re-optimisation gains 0.0 pp). The engine, README and manuscript now carry the printed S&W values.
- **Acentric factors standardised on S&W Table 3.** The component database previously used omega = 0.0986 (C2H6) and 0.1524 (C3H8) from a different property lineage; these are now the S&W Table 3 values (0.0998, 0.1517), and the C2H6/C3H8 kij_AQ correlations were re-regressed and refitted against the standardised properties (function-level change below 0.005 in kij across the data range). A component-properties table was added to the README and the paper; the correlations are valid only with those properties.
- **C2H6 fit set n = 95.** The 12th point of the Rettich (1981) low-pressure family (275.45 K, 0.71 bar), missed in the January extraction, is restored; its 11 siblings were already in the fit set.
- **Water-content MAREs regenerated.** The kij_NA summary numbers in R3 were generated before the 2026-07-19 water-content solver hardening (erratum 1 era) and did not reproduce with the shipped code. All Table values (paper Table with recommended kij_NA) are regenerated with the current solver; the H2S recommendation is unchanged at 0.161 (MARE 11.7% for S&W Eq. 17 vs 8.6% at 0.161 over 162 filtered points).
- **kij_NA regression robustness.** The hardened water-content solver returns NaN where no valid root exists; NaN slipped past the objective guards in `01-Regress_Pointwise_Kij.py` and silently defeated the bounded minimiser for some high-temperature points. Fixed with an explicit isfinite guard and a valid-basin grid scan. Four C2H6 points (238-300 degC, above the framework's 200 degC ceiling) are genuinely unreachable under the hardened solver and are excluded; the single nC4H10 water-content point present in early data states is no longer available, and the nC4H10 kij_NA is adopted from S&W unchanged.

## 5. Equilibrium procedure: published coefficients are dry-vapour coefficients (2026-11-12)

The paper regressed every $k_{ij}^{\mathrm{AQ}}$ correlation, and computed every solubility MARE, with the vapour treated as pure, dry gas at total pressure (`SWBinaryVLE._calc_x_with_kij`, "procedure 0"). The S&W model applies its two BIP sets simultaneously in one equilibrium, the aqueous phase with $k_{ij}^{\mathrm{AQ}}$ and the vapour with $k_{ij}^{\mathrm{NA}}$ carrying its equilibrium water (Søreide & Whitson 1992, Eqs. 10a/10b; Whitson & Brulé 2000, §9.3; "procedure 1"). The 1992 paper does not state how its regression was solved; the [refit paper draft](procedure1_refit/manuscript_REFIT/sw_framework_refresh_REFIT_draft.pdf), Section 3, sets out the alternatives. The paper's Section 2.3 describes a dual flash (procedure 2), which is the scheme the engine's multicomponent flash implements, but the regression did not use it. B. Younus (Whitson AS) raised the procedure question in November 2026.

Consequences:

- **The published coefficients are self-consistent only in the dry-vapour solve.** Used in a procedure-1 calculation they underpredict solubility by 12-29% (bias) at 150-200 °C for CO₂, H₂S, CH₄ and H₂. Below 60 °C the procedure barely matters (within 2 percentage points of MARE).
- **The paper's comparison with S&W 1992 is overstated for CO₂, H₂S and CH₄.** Its S&W column scored S&W's coefficients in the dry-vapour solve rather than the procedure they were fitted with. On procedure 1, S&W 1992 gives 15.3% (CO₂), 30.8% (H₂S) and 3.9% (CH₄) against the paper's 23.0%, 51.3% and 5.8%; the procedure-1 refit gives 12.4%, 31.9% and 3.9%. For N₂, C₂H₆ and C₃H₈ the refit still improves on S&W by 1.9-5.5 points.
- **The non-aqueous BIPs and the Sechenov models are unaffected** (no $k_{ij}^{\mathrm{NA}}$ re-optimisation on procedure 1 gains more than 0.9 points).

A refit on procedure 1 with the paper's data, forms, routines and Sechenov targets is in `procedure1_refit/`, now the recommended set on the README front page (12 November 2026; the published coefficients moved to `PUBLISHED_COEFFICIENTS.md`), and documented in the refit paper draft (`procedure1_refit/manuscript_REFIT/sw_framework_refresh_REFIT_draft.pdf`), which replaces the earlier technical note (kept at tag `procedure1-2026-11`). The published path in `shared/vle_engine/` is unchanged so the paper's numbers still reproduce exactly. pyResToolbox 3.10 uses the procedure-1 coefficients (set V1) and solves procedure 1.

## 6. Helium: procedure-1 coefficients, data and documentation (2026-11-12)

Helium (added October 2026, not in the paper) is refitted on procedure 1 with the other gases. Its October correlation already targeted the helium fugacity, so the procedure-1 curve differs by −0.0002 on average (−0.0002 to +0.0008) even though the individual rational coefficients move (B −0.394962 to −0.164407). Freshwater MARE on procedure 1 is 6.3% (n = 130; 9.7% in the dry-vapour solve, where the 104-163 °C, 11-27 bar points carry 10-50% water in the vapour), brine 12.8% (n = 48). The helium data, previously held outside this repository, are now in `shared/data/he_solubility.csv`, and the refit paper draft has a helium appendix (properties, sources, per-source errors, kij_NA surrogate, salinity correction). The kij_NA value of 0.468 remains an unvalidated H₂ surrogate.

## 7. Brine mole-fraction basis; N2 Sechenov offset (2026-12-19)

**What was wrong.** The compiled brine data (`shared/data/solubility_points.xlsx`) mix two definitions of the gas mole fraction. Yan 2011, Ahmadi 2018, Chabab 2023 and Torín-Ollarves 2021 report the salt-free value, x = n_gas/(n_gas + n_H2O). O'Sullivan 1966 and 1970 (N2, CH4), Xia 2000 (H2S, reported as molality), Stewart 1970 and Truche 2016 (CO2; compiled as "Truche 2015"), and probably Koschel 2013 and Suleimenov 1994 (H2S, not stated in the papers) are on a molecular basis, with the salt counted once: x = n_gas/(n_gas + n_H2O + n_salt). Every S&W calculation returns the salt-free x, and the Sechenov coefficient is defined on salt-free x ratios, but the paper scored, and tuned its Sechenov offsets on, both kinds without conversion. The two differ by 1.8% at 1 mol/kg and 7.2% at 4 mol/kg. Freshwater data, every freshwater BIP and the non-aqueous BIPs are unaffected. A section on handling salinity consistently is in the [README](README.md#salinity-mole-fraction-basis-and-units).

**Consequences for the paper (V0; code and data left as published, so the printed numbers still reproduce):**

- **N2 Sechenov model (Section 5.4, Eq. (25), Table 6, Conclusions).** The +0.02 offset on S&W Eq. (12) was fitted to O'Sullivan's molecular-basis data. On salt-free data the experimental-ks MAE (n = 39) is 0.0116 kg/mol with +0.02, 0.0103 for the unmodified correlation and 0.0065 at the optimum, **+0.007**, which is the corrected recommendation: k_s,N2 = k_s,Eq.(12) + 0.007. The paper's "0.018 to 0.007" improvement is a basis artefact.
- **CH4 Sechenov MAE (Table 6):** 0.006 becomes 0.007 kg/mol on salt-free data; the unmodified correlation stays recommended.
- **H2S (+0.019) and CO2 (-0.011) offsets are unchanged**: neither improves on both the experimental-ks MAE and the brine MARE by the paper's 1.1-point rule.
- **Table 1 brine MAREs** on salt-free data (S&W alpha / MC-3 alpha): CO2 17.0 / 17.0, H2S 15.2 / 16.3, CH4 5.9 / 5.2, N2 7.1 / 8.3 (3.9 for MC-3 with the corrected N2 offset), H2 unchanged. The paper's conclusion that the alpha choice makes no material difference stands.
- **Section 7.3, Spycher & Pruess on brine:** "8.9% versus 17.3% for this work and 20.1% for the original S&W" becomes 8.1% versus 17.0% and 20.4%. Two things move the Spycher-Pruess figure: its output (ionic basis, Na+ and Cl- counted) is now converted to salt-free before scoring (8.9 to 9.3%), and the salt term of Spycher & Pruess (2010) Eq. 18, which pyResToolbox counted once per NaCl rather than per ion, is corrected (9.3 to 8.1%). The conclusion, that the dedicated model has about half the S&W error for CO2 in brine, is unchanged. Freshwater comparisons are unaffected. The pyResToolbox fix is released separately.
- **S&W 1992 on CH4 brine** (the paper's comparison column): 11.7% becomes 14.6%.
- **Embedded N2 Delta-kij (Section 6, Table 7)** reproduces the +0.02 target. For the corrected N2 brine treatment use the recommended coefficient set (V1.1 below), which carries a refitted N2 Delta-kij. No new procedure-0 coefficients are issued.

**Recommended coefficients (V1.1, replaces the November 2026 set V1).** The coupled-procedure set on the README front page is refitted with the N2 Sechenov target at +0.007; only the N2 embedded Delta-kij changes (a0, a1, a2 = 0.216303, -0.146352, 0.0294886). Brine MARE on salt-free data, V1 -> V1.1: N2 6.7 -> 3.4% (n = 45); CO2 16.8, H2S 10.1, CH4 6.5, H2 5.8 and He 12.8% unchanged. The SRK set changes the same way, V2 -> V2.1 (N2 a0, a1, a2 = 0.263422, -0.182352, 0.0370931; coefficients in the README, [SRK coefficients (set V2.1)](README.md#srk-coefficients-set-v21)). Full record, scripts and every number: [`brine_basis_refit/README.md`](brine_basis_refit/README.md); vintages: [`VINTAGES.md`](VINTAGES.md).

**Found while checking (no change to coefficients):**

- **CO2 brine MARE is mostly one source.** Stewart & Munjal 1970 (synthetic sea water, -5 to 25 °C) is 52 of the 109 points. On the NaCl-type measurements alone (Yan, Ahmadi; n = 55) V1.1 scores 6.2% and corrected Spycher-Pruess 4.1%; on Stewart 28.3% and 12.6%. Stewart's sea-water block implies a Sechenov coefficient 2-3 times that of its own concentrates and of every NaCl source, and IUPAC (SDS-62) judged the data about 6% low; it is reported separately and used in no fit.
- **Low-temperature CO2 limitation (all versions).** At or below 30 °C the CO2 freshwater BIP, a function of temperature only, over-predicts solubility increasingly with pressure: median bias -3 to -5% below 5 bar, +10% at 30-50 bar and +20% above 50 bar. Below 30 °C treat CO2 solubility above about 30 bar with that uncertainty. The paper's Sections 7.6-7.7 do not state it (Section 7.7 describes the opposite pattern across the whole range: over-prediction at low dissolved-gas fractions, under-prediction at high).
- **Truche 2016** rows (compiled as "Truche 2015"; CO2, 14 freshwater, 7 brine) are the authors' Pitzer-model values (Geochim. Cosmochim. Acta 177, 238-253, Table 2 column b), not measurements; 2 brine rows are scored. Flagged; selection unchanged.
- **Blount & Price 1982** (CH4, excluded): the compiled salinities are 3-27% high and the solubilities 3-26% high (brine density ignored in the conversion from per-barrel and per-litre units). Part of the ks "collapse" given as an exclusion reason in Section 5.5 is this compilation error; the exclusion stands.
- **Prutton & Savage 1945** (CO2, excluded): one block was duplicated at the wrong temperature; removed in the corrected data file.
