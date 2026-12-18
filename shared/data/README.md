# Data files

## Experimental data

### solubility_points.xlsx
Compiled experimental gas solubility and water-content data for the main gases (CO₂, H₂S, CH₄, N₂, H₂) from the literature sources cited in the paper (sheet `QCd Data`), as used by the paper. Brine mole fractions are on mixed bases (see `solubility_points_saltfree.xlsx`). Columns include temperature, pressure, phase mole fractions (x_gas, y_H2O), NaCl molality (`Sal_m`), and source attribution. H₂ sources span Wiebe & Gaddy (1934) to Chabab et al. (2023); see the paper for the full source lists, quality assessment, and exclusions.

### solubility_points_saltfree.xlsx
The same compilation with every brine mole fraction on the salt-free basis, x = n_gas/(n_gas + n_H2O), the basis every S&W calculation returns (December 2026). Added columns: `Basis_reported` (the source's own definition: salt-free, molecular with the salt counted once, or molality), `x_reported` (the value as compiled in `solubility_points.xlsx`) and `QC_note`; a `Basis` sheet lists the evidence per source. Freshwater rows are unchanged; 12 duplicated Prutton & Savage rows are removed. Built by `brine_basis_refit/00_convert_basis.py`; used by the V1.1 coefficient set. `solubility_points.xlsx` is kept as compiled so the paper's numbers reproduce. Known data issues are flagged in `QC_note`: Truche 2015 values are the authors' model output (the source is Truche et al. 2016, Geochim. Cosmochim. Acta 177, 238-253, doi:10.1016/j.gca.2015.12.033; the compiled x are its Table 2 Pitzer-model column, and the label keeps the compiled year because the scripts key on it); Stewart 1970 and Ahmadi 2018 are multi-salt brines with `Sal_m` as total salt formula units; Blount 1982 salinities and solubilities are 3-27% high (brine density ignored; excluded). See ERRATA item 7.

### extracted_solubility_data.csv
Hydrocarbon extension data (C₂H₆, C₃H₈, nC₄H₁₀), digitised from Reamer, Kobayashi and related sources; used by `02-Regress_HC_Kij.py`.

### extracted_ks_values.csv
Experimental Sechenov coefficients extracted from matched freshwater/brine pairs (573 pairs; log₁₀ convention, kg/mol). Output of `03-Extract_Ks_From_Data.py` and input to the salting-out analysis.

### blount_ch4_salinity_pair_ks.csv
Implied Sechenov coefficients from the Blount & Price (1982) CH₄ brine dataset. Retained for the exclusion diagnostics reported in the paper (Section 5.5); this source is excluded from validation.

### he_solubility.csv
Helium solubility in water and NaCl brine (post-publication extension, not in the paper): 346 points from Gardiner & Smith (1972), Gerth (1983), Abrosimov & Lebedeva (2013, evaluated values), Pray et al. (1952) and Potter & Clynne (1978), 20-163 °C, 1-1,000 bar, 0-6 mol/kg NaCl; each source block in the file header carries its DOI. Columns: helium partial pressure `p_He_bar`, `x_Gas`, `Sal_m`, and `Use` (fit / validate / exclude, as used for the helium kij fit). Read with `comment='#'`. Used by `procedure1_refit/`.

## Regressed results

### pointwise_kij_results_sw_alpha.csv
Pointwise-regressed kij values per experimental point using the original S&W water alpha. This is the basis of the recommended (drop-in) correlations and the MAE(kij) values quoted in the paper. Columns: gas, source, T, P, experimental x_gas / y_H2O, regressed kij_AQ and kij_NA with convergence flags.

### pointwise_kij_results.csv
Same regression using the Mathias-Copeman refitted water alpha; used in the alpha-function sensitivity study (paper Table 1).

### embedded_salinity_bip_all_gases.csv
Fitted embedded salinity BIP coefficients (a0, a1, a2 and, for CO₂, b0, b1) per gas, as tabulated in the root README.

### embedded_ks_band_cache.npz
Precomputed implied-Sechenov bands for the embedded BIP figures (regenerate with `08-Build_Ks_Cache.py`).
