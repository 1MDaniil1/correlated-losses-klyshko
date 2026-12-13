# Calculation scripts for the article "Correlated Losses in the Collinear Scheme of the Klyshko Method"

All scripts are run from this directory; paths inside the scripts are relative. Figures are saved to `../fig_en/` with English labels and decimal points.

Dependencies (versions used to obtain the results of the article): Python 3.13, NumPy 2.5, SciPy 1.18, matplotlib 3.11.
The figures require the FreeSerif font (package `fonts-freefont`).

Full reproduction: `sh run_all.sh` (about 75 min on a single core). The full-model calculations take the longest (`run_hier.py`, `run_scan.py`, `pad_scan.py`, `accept.py`, `run_dist.py`, `run_detune.py`, `factorization_full_check.py`).

## Modules

| File | Contents |
|---|---|
| `bbo.py` | BBO dispersion (Kato 1986), exact phase mismatch Δk_z for types I and II, walk-off; prints Table S1 when run |
| `spectra.py` | phase-matching angles, frequency grid, angular distribution of single photons |
| `aperture.py` | thin-crystal, finite-length and full models (pump walk-off, frequency nondegeneracy); Monte Carlo for g |
| `quad.py` | deterministic quadrature for the radially symmetric Ḡ(r) (thin-crystal and finite-length models) |
| `pert.py` | κ_θ and estimate (16) |
| `accept.py` | objective pupils and detector active areas, Eq. (18) |
| `splitter.py` | general solution (9), polarizing beam splitter leakage |
| `filters.py` | spectral correction g_F |
| `figstyle.py` | figure styling |

## Correspondence "script → result of the article"

| Script | Result | Output |
|---|---|---|
| `bbo.py` | Table S1 (Supplementary) | stdout |
| `splitter.py` | Section 3.1, Eq. (12), Figure S1 (Supplementary) | stdout |
| `filters.py` | Section 3.4, Figure 5 | stdout |
| `pert.py` | c_θ (curvature, denoted κ_θ in the first submission), last column of Table 2 | stdout |
| `run_hier.py` | Table 2 (two samples of 2·10⁶) | `hier.json` |
| `run_hier2.py` | Figure 3a | `hier2.json` |
| `run_scan.py L`, `run_scan.py z` | Figures 3b, 3c | `scan_L.json`, `scan_z.json` |
| `pad_scan.py` | Figure 4 | `pad_scan.json` |
| `accept.py` | Section 3.3: pupils, active-area offset | `accept.json` |
| `run_dist.py` | Section 3.3: z = 0.75, 1.5, 3 m with M² = 1.5 | `dist.json` |
| `run_detune.py` | Section 4.1: aperture factor for crystal rotation by ±0.005° (a = 1.5–3 mm; used in `budget.py`) | stdout |
| `kappa_detuning.py` | Sections 3.2 and S6: c_θ vs. bandwidth and phase mismatch | stdout |
| `criterion_check.py` | Sections 3.2 and S6: range of validity of estimate (17) at exact phase matching | stdout |
| `criterion_detune_check.py` | Sections 3.2 and S6: validity of estimate (17) at nonzero phase mismatch | stdout |
| `pupil_check.py` | Sections 3.3 and S9: sensitivity of g to the pupil and aperture radii | stdout |
| `budget.py` | Sections 4.1–4.2: centering, sensitivity to a/w, inputs of Figure 6 (crystal-angle term includes the change of both g and g_F) | stdout |
| `event_check.py` | Sections 2.4 and S5: event-by-event check of Eqs. (5), (9), (11) | stdout |
| `typeII_check.py` | Sections 3.2 and S7: walk-off in type-II (and type-I) phase matching in the incoherent depth-summation approximation | stdout |
| `prism_check.py` | Sections 2.2 and S3: dispersion prism (fused silica, N-SF11) | stdout |
| `misc_checks.py` | Section 3.2, Sections S2, S9: growth of Ḡ, c_θ for type II, stationary-phase factor, spectral splitting | stdout |
| `factorization_check.py` | Sections 3.4 and S8: accuracy of the factorization g·g_F on a grid of phase mismatches and filter shifts of both signs | `factorization.json` |
| `factorization_full_check.py` | Sections 3.4 and S8: the same check in the full model (walk-off, nondegeneracy), Monte Carlo on a common sample; arguments DK0L2 A N NOM [SHIFTS] | stdout |
| `typeII_full.py` | Sections 3.2, 4.3 and S7 (revision): full model (walk-off at the amplitude level, nondegeneracy) for type II; g_a, g_b; validation against type I | stdout |
| `mc_budget.py` | Section 4.2 (revision): Monte Carlo propagation of the parameter distributions (base, tight, a/w 1%) | stdout |
| `fit_sim.py` | Section 4.1 (revision): simulated fits of N_C(a)/N_R(a); zero offset, ellipticity, setting repeatability; offset as a free parameter | stdout |
| `pump_shape.py` | Section 4.1 (revision): g0 for non-Gaussian virtual pump profiles at equal second moment | stdout |
| `defocus.py` | Section 3.3 (revision): sensitivity of g to an axial displacement of the active areas | stdout |
| `fig*.py` | Figures 2–6 and S1 (in Figure 6, the filter-center bar corresponds to shifts of both filters by ±1–5 nm) (the scripts for Figures 3 and 4 read the json files created above); the file names fig<N>_*.pdf follow the numbering of v68: fig2→S1, fig3→2, fig4→3, fig5→4, fig6→5, fig7→6 | `../fig_en/*.pdf` |

Order matters only for Figures 3 and 4 (files `fig4_aperture.py` and `fig5_objective.py`): first run `run_hier2.py`, `run_scan.py L`, `run_scan.py z`, `pad_scan.py`, then `fig4_aperture.py` and `fig5_objective.py`; `run_all.sh` follows this order. Each step writes a log to `out_*.txt`.

The auxiliary checks `kappa_detuning.py`, `criterion_check.py` and `factorization_check.py` use the same exact dispersion (`bbo.py`) as the main calculation. `factorization_check.py` works in the finite-length model (without walk-off and frequency nondegeneracy); because walk-off and nondegeneracy couple the spatial and spectral variables, the check is repeated in the full model by `factorization_full_check.py` (reference output `out_factorization_full.txt`).

## Reference results

The directory `reference_output/` contains the logs `out_*.txt` and the `*.json` files obtained in a full run of `run_all.sh` from a clean directory. You can compare your results with them; Figures 3 and 4 can be plotted without recomputation by copying the json files into this directory.
