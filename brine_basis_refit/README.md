# Brine mole-fraction basis correction (December 2026)

Change record for the correction that produces coefficient sets V1.1 (Peng-Robinson, procedure 1; the current recommendation) and V2.1 (SRK, procedure 1). It is an addendum to the November 2026 update (procedure-1 refit, set V1). See `VINTAGES.md` for the vintage register. The refit paper draft (`procedure1_refit/manuscript_REFIT/sw_framework_refresh_REFIT_draft.pdf`) is updated to V1.1 (the V1 draft is at tag `refit-draft-V1-2026-11`); the SRK set is described in `srk_note_v21/sw_srk_technical_note_v21.pdf`.

## What was wrong

`shared/data/solubility_points.xlsx` stores brine solubilities on two different bases, depending on the source. Some sources give the salt-free mole fraction, x = n_gas/(n_gas + n_H2O). Others give a molecular mole fraction with the salt counted once per formula unit, x = n_gas/(n_gas + n_H2O + n_salt). Every S&W calculation in this repository returns the salt-free x, and the Sechenov coefficient is defined on salt-free x ratios. Every brine score, and every Sechenov offset tuned on brine data, compared the two without conversion. At 1 mol/kg the two bases differ by 1.8%, at 4 mol/kg by 7.2% and at 6 mol/kg by 10.7%.

The finding came from an independent audit (19 December 2026). The checks below were redone before anything was changed.

## Source bases

| Gas | Source | Reported basis | Evidence |
|---|---|---|---|
| CO2 | Yan 2011 | salt-free | Table 3 caption, x = m/(m + 55.5084); 323.2 K, 5 m, 50 bar row m 0.336, x 0.00602 reproduced |
| CO2 | Ahmadi 2018 | salt-free | x = n_CO2/(n_CO2 + n_H2O), text after Eq. 8; six-salt brine, Sal_m is total formula units |
| CO2 | Stewart 1970 | molecular | compiler's formula (sheet `psia & F`) counts seven salts once; synthetic sea water; IUPAC SDS-62 judged the data about 6% low |
| CO2 | Truche 2016 (compiled as "Truche 2015") | molecular | stored values are Table 2 column b, the authors' Pitzer model, not measurements (all 21 rows matched; brine 200 °C, 29 bar, 1.4 m: x 0.001544 gives m 0.088 on the molecular basis = column b) |
| CO2 | Prutton & Savage 1945 | molecular (CaCl2) | method text; excluded as before |
| H2S | Xia 2000 | molality | Table 3 transcribed (`data/xia2000_table3_nacl.csv`, 73 rows); the compiled x matched the molecular basis to 0.4% mean, 0.9% max; converted from the printed molality |
| H2S | Koschel 2013 | molecular, inferred | the paper does not state it (x per mole of final mixture; molar flow of the aqueous solution from pump rates, densities and salt concentration). Sensitivity below |
| H2S | Suleimenov 1994 | molecular, inferred | Appendix B lists n_H2O, n_H2S, n_NaCl and X without a definition. Sensitivity below |
| H2S | Barrett 1988 | molecular | molality reproduced; excluded as before |
| N2, CH4 | O'Sullivan 1970 | molecular | "X2 was calculated for the salt solutions as if the salt were undissociated" |
| N2 | O'Sullivan 1966 | molecular, inferred | SDS-10 sheet; 1966/1970 ratio is 1.019 in water and 1.018 in 1 m brine |
| CH4 | McGee 1981 | molecular | molality reproduced; excluded as before |
| CH4 | Blount 1982 | salt-free with brine density ignored | Sal_m 3-27% high and x 3-26% high; excluded as before; not converted |
| H2 | Chabab 2023, Torín-Ollarves 2021 | salt-free | Table 3 x' and Table 4 x2 |
| He | Gardiner & Smith 1972, Gerth 1983 | salt-free | already converted when the helium data were compiled (`he_solubility.csv`); no change |

## Data file

`00_convert_basis.py` writes `shared/data/solubility_points_saltfree.xlsx`: every brine x converted to salt-free, the value as reported kept in `x_reported`, the reported basis in `Basis_reported`, data-quality notes in `QC_note`, and a `Basis` sheet. Freshwater rows are copied unchanged. The 12 Prutton & Savage rows at 393.15 K / 1.012 m, a duplicate of the 348.65 K block, are removed (the source is excluded anyway). The legacy file is unchanged, so the published (V0) numbers still reproduce.

## Sechenov offsets re-decided (`01_sechenov_offsets.py`, `02_ks_pairs.py`)

Decision rule, fixed before the numbers were run: an offset changes only if the salt-free optimum improves both the experimental-ks MAE (matched fresh/brine pairs, n as in the paper) and the procedure-1 brine MARE by at least 1.1 points (the paper's kij_NA rule).

Harness check: on the stored data it reproduces the published V0 Track 1 brine MAREs (CO2 17.2, H2S 14.6, N2 5.6, CH4 5.1, H2 5.2%) and the published N2 ks MAE (0.0072, n = 39).

| Gas | Offset | V1 brine MARE, salt-free, at published offset | at salt-free optimum | ks MAE salt-free at published | at candidate | Outcome |
|---|---|---|---|---|---|---|
| N2 | +0.02 | 6.7% | 3.3% (+0.007) | 0.0116 | 0.0065 (+0.007) | changes |
| H2S | +0.019 | 12.4% | 9.9% (+0.010) | 0.0123 | 0.0130 (+0.010) | stays: the ks pairs do not improve |
| CO2 | -0.011 | 16.9% | 16.6% (-0.016) | 0.0202 | 0.0165 | stays: MARE gain 0.3 points |
| CH4 | 0 (Eq. 8) | 6.5% | 6.3% (-0.003) | 0.0070 | - | stays |
| H2 | 0 (Eq. 8) | 5.8% | 4.9% (-0.007) | 0.0077 | - | stays (basis unaffected) |

N2 evidence by candidate offset (brine MARE %, n = 45):

| Offset | V0 stored | V0 salt-free | V1 stored | V1 salt-free |
|---|---|---|---|---|
| 0 | 5.42 | 3.06 | 7.84 | 4.37 |
| +0.005 | 3.63 | 3.43 | 5.39 | 3.38 |
| +0.007 | 3.11 | 3.91 | 4.56 | 3.33 |
| +0.020 (published) | 5.58 | 8.29 | 4.13 | 6.67 |

ks pairs, salt-free: MAE 0.0103 at 0, 0.0065 at +0.007, 0.0116 at +0.02; the median-optimal offset is +0.0085. Adopted: **+0.007** (19 December 2026), the optimum on the model-independent ks pairs and on procedure-1 brine MARE; zero offset is within the 1.1-point rule on MARE but worse on the pairs.

H2S: on salt-free data the explicit-Sechenov model underpredicts Xia 2000 (4-6 mol/kg) by 13% on average at +0.019, while Koschel and Suleimenov (1-5 mol/kg), the only sources with freshwater pairs, sit within 2-3%. A smaller offset would trade the pair agreement for the Xia points. This looks like the Sechenov form at high molality, not the offset, so the offset stays. Basis sensitivity: if Koschel and Suleimenov are salt-free rather than molecular, the V1 MARE at +0.019 moves from 12.44 to 12.75%.

## Refits (`03_refit_embedded_v11.py`, `04_refit_embedded_v21.py`)

Only the embedded N2 Delta-kij changes. The refits run V1's and V2's own fitting scripts (`procedure1_refit/07_embedded_p1.py`; for SRK, `srk_refit/05_embedded_srk.py`, which is not in this repository) unchanged, with the N2 Sechenov target replaced in memory. Control: the same call without the replacement reproduces V1's N2 coefficients to every digit.

| Vintage | a0 | a1 | a2 | MAE / max vs Sechenov target (%) |
|---|---|---|---|---|
| V1 (N2 target Eq. 8 + 0.02) | 0.219484 | -0.148600 | 0.0306167 | 1.04 / 4.2 |
| **V1.1** (Eq. 8 + 0.007) | **0.216303** | **-0.146352** | **0.0294886** | 0.99 / 3.9 |
| V2, SRK | 0.269460 | -0.187154 | 0.0388885 | 1.10 / - |
| **V2.1**, SRK | **0.263422** | **-0.182352** | **0.0370931** | 1.04 / 4.3 |

Delta-kij = (a0 + a1 Tr + a2 Tr^2) m, Tr = T/126.1 K. At 80 °C, 100 bar and 2 mol/kg NaCl the predicted N2 solubility rises 6.1% (check values `results/check_values_v11.csv`, `check_values_v21.csv`). The basis-B sensitivity set of V1 is refitted as well (0.210864, -0.142082, 0.028653).

## Brine MAREs rescored (`05_rescore_brine.py`, `logs/05_rescore_brine.txt`)

Stored basis -> salt-free basis, MARE %. The stored-basis column reproduces every published brine number (paper and refit draft).

| Gas | n | V0 Track 2 (paper) | S&W 1992, procedure 0 (paper's column) | S&W 1992, procedure 1 | V1 | **V1.1** | V2 | **V2.1** |
|---|---|---|---|---|---|---|---|---|
| CO2 | 109 | 17.3 -> 17.0 | 20.1 -> 20.4 | 18.4 -> 18.8 | 17.1 -> 16.8 | 16.8 | 17.8 -> 17.5 | 17.5 |
| H2S | 100 | 15.4 -> 15.2 | 63.0 -> 64.6 | 64.9 -> 66.8 | 11.0 -> 10.1 | 10.1 | 11.0 -> 10.1 | 10.1 |
| CH4 | 32 | 5.6 -> 5.9 | 11.7 -> 14.6 | 11.9 -> 14.8 | 6.5 -> 6.5 | 6.5 | 6.7 -> 6.6 | 6.6 |
| N2 | 45 | 4.6 -> 7.1 | 4.2 -> 4.6 | 4.3 -> 5.0 | 4.2 -> 6.7 | **3.4** | 4.3 -> 6.6 | **3.6** |
| H2 | 47 | 4.1 | 13.7 | - | 5.8 | 5.8 | 5.8 | 5.8 |
| He | 48 | 13.0 | - | - | 12.8 | 12.8 | 12.3 | 12.3 |

Published Track 1 (the paper's Table 1 brine column): CO2 17.2 -> 17.0, H2S 14.6 -> 16.3, CH4 5.1 -> 5.2, N2 5.6 -> 8.3 (3.9 with the N2 offset corrected to +0.007), H2 5.2 unchanged.

Spycher & Pruess (2010), CO2, n = 109: as published 8.9%; scored consistently (its ionic-basis x converted to salt-free) 9.3% with the pyResToolbox code as shipped and 8.1% with the Eq. 18 salt term counting Na+ and Cl- separately. The shipped factor counts NaCl once; the over-prediction it causes partly cancelled the basis mismatch in the published score. The library fix belongs to pyResToolbox.

## CO2 brine: Stewart 1970 and low temperature (`06_stewart_lowT.py`, `logs/06_stewart_lowT.txt`)

Stewart & Munjal (1970) is 52 of the 109 CO2 brine points (synthetic sea water and two concentrates, -5 to 25 °C, 1-46 bar). It is in no fit: the CO2 ks pairs are Yan 36, Ahmadi 9 and Truche 1, and the embedded Delta-kij targets are the Sechenov model, not data. CO2 brine MARE, salt-free basis:

| Subset | n | V0 Track 2 | S&W 1992 (proc. 1) | V1.1 | V2.1 | Spycher-Pruess as shipped | Spycher-Pruess corrected |
|---|---|---|---|---|---|---|---|
| NaCl-type measurements (Yan 2011, Ahmadi 2018) | 55 | 6.6 | 18.4 | 6.2 | 6.9 | 6.4 | 4.1 |
| Stewart 1970 (sea water; IUPAC SDS-62: about 6% low) | 52 | 27.1 | 19.8 | 28.3 | 29.0 | 12.6 | 12.6 |
| Truche 2016 (authors' model output) | 2 | 38.3 | 3.5 | 9.4 | 9.4 | 5.8 | 5.5 |
| All | 109 | 17.0 | 18.8 | 16.8 | 17.5 | 9.3 | 8.1 |

Two causes, neither from the basis correction:

1. **Freshwater, low temperature, rising pressure.** At or below 30 °C the CO2 kij_AQ (a function of T only) gives a solubility bias that rises with pressure: median -3 to -5% below 5 bar, +6% at 15-30 bar, +10% at 30-50 bar and +20% above 50 bar (Zel'venskii 1937, Hou 2012, Wiebe & Gaddy 1940; V0 and V1 alike). S&W 1992 has the same slope from a -26% start, which is why it scores better on Stewart without being better. This limitation is in the published framework and in every vintage; it is documented, not refitted here.
2. **Stewart's sea-water block is internally inconsistent.** Against V1's freshwater solubility the 0.549 mol/kg block implies ks 0.25-0.40 kg/mol, against 0.10-0.14 for Stewart's own 1.77 mol/kg concentrate, 0.065-0.08 at 3.2 mol/kg, and 0.10-0.13 in the Sechenov model. Spycher-Pruess, which shares nothing with these BIPs, also over-predicts that block increasingly with pressure (298 K: +12 to +39%), and every model under-predicts the 3.2 mol/kg block. Points at 0-10 °C above about 13 bar may also lie inside the CO2 hydrate field (not tested).

Multi-salt salinity: Stewart's and Ahmadi's Sal_m is total salt formula units per kg water. Re-expressing it as ionic strength or as NaCl alone moves a Sechenov-type prediction by 2-4%, so the published convention is kept and stated. Truche's rows are the authors' Pitzer-model values; the data selection is unchanged and they are reported separately.

## Files

| File | What |
|---|---|
| `shared/data/solubility_points_saltfree.xlsx` | brine data, salt-free basis (sheet `QCd Data`; `Basis` sheet) |
| `data/xia2000_table3_nacl.csv` | Xia et al. (2000) Table 3 transcription |
| `results/v11_params.json`, `results/v21_params.json` | full coefficient stores, V1.1 and V2.1 |
| `results/sw_v11_coefficients.json`, `results/sw_v21_coefficients.json` | implementer files |
| `results/check_values_v11.csv`, `results/check_values_v21.csv` | check values |
| `results/brine_rescored_points.csv` | every brine point, every vintage, both bases |
| `logs/` | reports from the scripts |
| `logs/09_draft_numbers.txt` | every brine number quoted in the V1.1 refit draft (09) |
| `srk_note_v21/sw_srk_technical_note_v21.pdf` | SRK technical note, V2.1 |

Run order, from this directory: 00, 01, 02, 03, 05 (with `PYRESTOOLBOX_NO_RUST=1`), 06, 07, 09. 01, 03 and 05 take 3-10 minutes each. The SRK parts (script 04, the V2 and V2.1 columns of 05 and 06, the V2.1 export in 07) need the SRK solver, which is not in this repository: without it the scripts skip those parts, so a rerun here rewrites `results/brine_rescored_points.csv` without the V2 and V2.1 columns. The committed results and logs are from the full run. Script 09 needs the figure data of the draft's figure script for its explicit-Sechenov column, and leaves it blank otherwise.
