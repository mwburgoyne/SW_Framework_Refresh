# Coefficient vintages

Every S&W coefficient set produced in this repo is one of the vintages below. Each has its own code directory and its own coefficient file, and none is ever recomputed through another vintage's code. Anything sent outside the repo names its vintage label (V0, V1, V1.1, V2, V2.1) and its file.

The public repository holds the code of V0, V1 and V1.1, and the coefficients and technical note of V2.1 (`brine_basis_refit/`); the SRK solver and the V2 code (`srk_refit/`) are not public.

| Label | What | EOS | Equilibrium procedure used for regression and MARE | Code | Coefficients | Date | Sent to / published as |
|---|---|---|---|---|---|---|---|
| SW92 | Søreide & Whitson (1992), reference only | PR | not stated in the 1992 paper (see refit draft Section 3) | engine `framework='sw_original'` | `shared/vle_engine/_lib_vle_engine.py` (S&W functions) | 1992 | Fluid Phase Equilibria 77, 217-240 |
| V0 | Published refresh paper (as submitted and as printed) | PR, S&W water alpha | procedure 0: dry pure-gas vapour at total P (the paper's Section 2.3 text describes the dual flash; the numbers are procedure 0) | `framework_refresh/code/`, engine `SWBinaryVLE._calc_x_with_kij` | `PUBLISHED_COEFFICIENTS.md`; engine `framework='dropin'` | submitted 2026, published 30 July 2026 | FPE 114824, doi:10.1016/j.fluid.2026.114824 |
| V1 | Procedure-1 refit, PR | PR, S&W water alpha (unchanged) | procedure 1: one coupled equilibrium, kij_AQ aqueous phase, kij_NA non-aqueous phase | `procedure1_refit/` (`p1_solver.py`) | `procedure1_refit/results/p1_params.json` | 11-14 November 2026 | B. Younus (Whitson) 12 Nov 2026; public tag `procedure1-2026-11`; refit draft PDF; pyResToolbox 3.10.0 `'default'` |
| V2 | Procedure-1 refit, SRK | SRK, water alpha refitted for SRK (S&W form) | procedure 1, as V1 | `srk_refit/` (`srk_solver.py`) | `srk_refit/results/srk_params.json` | 19 November 2026 | technical note `srk_refit/note/`; sent to Whitson (B. Younus), superseded by V2.1 |
| V1.1 | V1 with the brine mole-fraction basis corrected | PR, S&W water alpha (unchanged) | procedure 1 | `brine_basis_refit/` (imports V1's solver and fitting scripts) | `brine_basis_refit/results/v11_params.json`; implementer file `sw_v11_coefficients.json` | 19 December 2026 | supersedes V1 as the recommended set; public addendum to the November update; pyResToolbox 'default' (pending) |
| V2.1 | V2 with the brine mole-fraction basis corrected | SRK, V2 water alpha (unchanged) | procedure 1 | `brine_basis_refit/` (imports V2's solver and fitting scripts) | `brine_basis_refit/results/v21_params.json`; implementer file `sw_v21_coefficients.json` | 19 December 2026 | supersedes V2; V2.1 note sent to Whitson (B. Younus) |

## What changed between vintages

- **V0 -> V1 (November 2026):** equilibrium procedure. V0 regressed kij_AQ with a dry-vapour solve (procedure 0); V1 refits the same data, forms and targets on the coupled procedure 1. ERRATA item 5.
- **V1 -> V2 (November 2026):** EOS. Same method on SRK, with the water alpha refitted for SRK.
- **V1 -> V1.1, V2 -> V2.1 (December 2026):** brine data basis. Part of the brine data were stored as molecular mole fractions (salt counted once) and compared with the salt-free x every S&W calculation returns. On the corrected data the N2 Sechenov offset +0.02 becomes +0.007, so the embedded N2 Delta-kij is refitted; nothing else changes. V0 is corrected by erratum only. ERRATA item 7; `brine_basis_refit/README.md`.

## Equilibrium procedures

- **Procedure 0** (dry vapour): aqueous phase with kij_AQ against pure gas at total pressure. Gives kij_AQ only; water content computed separately with kij_NA in both phases.
- **Procedure 1** (coupled, single flash with phase-specific BIPs): one equilibrium; aqueous phase uses kij_AQ, the non-aqueous phase uses kij_NA and carries its equilibrium water. Whitson & Brulé (2000) §9.3; Eclipse E300 GASWAT; NeqSim.
- **Procedure 2** (dual flash): two ordinary flashes, kij_AQ in all phases for solubility, kij_NA in all phases for water content. Whitson & Brulé (2000) §9.3 shortcut for single-BIP software; Curtis Whitson's advice, 2 February 2026.

## Rules

- V0 code paths are frozen so the printed numbers reproduce.
- V1.1 and V2.1 score brine data from `shared/data/solubility_points_saltfree.xlsx`; V0, V1 and V2 keep reading `solubility_points.xlsx` so their recorded numbers reproduce.
- V1 and V2 share data selection, functional forms, L1 routine, Sechenov targets and decision rules; they differ in the EOS (and the water alpha coefficients that go with it). V2 reuses V1's data-selection code by import, never its coefficient file.
- Coefficients are valid only with the EOS, water alpha, component properties and procedure of their vintage.
