# Table-Version Mismatch and Asymmetric Overlap Clamping in the Detrended GALAH DR4 Catalog (Kos et al. 2025)

## Abstract

We audit the published VizieR catalog `J/A+A/703/A104/catalog` (917,588 stars) from Kos et al. (2025, A&A, 703, A104) against both the original GALAH DR4 release (`J/other/PASA/42.51/allstar`; Buder et al. 2025) and the B-spline detrending tables published in the Version of Record PDF and `arXiv:2501.06140v2`. We identify two reproducible discrepancies that affect downstream chemical-abundance selections. First, all 55 B-spline rows printed in the published journal tables (24 dwarf and 31 giant elements) differ from the curves actually applied to the VizieR catalog, which instead matches an earlier set of 55 commented-out rows present in the `arXiv:2501.06140v2` LaTeX source to `<= 0.00049 dex` across all 28 tested elements, while discrepancies against the printed tables reach `1.44 dex` in `[Sr/Fe]` and `0.89 dex` in `[Rb/Fe]`. Second, in the dwarf-giant overlap regime (`detModel = 2`), out-of-range evaluations obey an asymmetric rule in which the dwarf spline drops to zero outside its knot support whereas the giant spline is clamped to its boundary coefficient (`0.5 * (dwarf_or_0 + giant_clamped)`). Across all 7 elements with out-of-range overlap stars in our matched 28-element sample (`[Rb/Fe]`, `[Sr/Fe]`, `[Al/Fe]`, `[Co/Fe]`, `[Cu/Fe]`, `[Nd/Fe]`, `[V/Fe]`), this rule reproduces the catalog differences to `<= 2e-5 dex`, introducing a `~0.195 dex` discontinuity at `5588 K` and a constant `+0.945975 dex` subtraction in 726 unflagged overlap stars hotter than `5588 K` for `[Rb/Fe]`, and a constant `-0.102358 dex` subtraction above `5299.9 K` for `[Sr/Fe]`.

## 1. Introduction

Kos et al. (2025, A&A, 703, A104; `doi:10.1051/0004-6361/202554112`) derived empirical `Teff`-dependent B-spline abundance corrections for GALAH DR4 using star clusters and released a detrended catalog (`J/A+A/703/A104/catalog`) already cited by subsequent chemical-abundance studies (e.g., `J/A+A/707/A260`). Because users may either adopt the VizieR catalog directly or apply the printed Appendix B-spline tables to GALAH DR4 abundances, exact consistency between the printed tables, the released catalog, and boundary handling in the dwarf-giant overlap zone (`detModel = 2`) is critical.

## 2. Finding 1: Published Tables vs. Released VizieR Catalog

Inspecting the Version of Record PDF of A&A 703, A104 (SHA-256 `eeacc73cb87e760914adfcf0ddba17c225bda8040f76cca509e9ecdb990b42cc`) confirms that all 55 printed B-spline rows match the active tables in `arXiv:2501.06140v2` (`55/55` first coefficients identical; `0/55` match the commented-out LaTeX rows). However, comparing unflagged (`flag = 0`) original GALAH DR4 abundances against `J/A+A/703/A104/catalog` on a matched 17,745-star slice (GALAH prefixes `18–19`) across 28 elements shows that the VizieR catalog was generated exclusively from the commented-out table family:

| Element | `N` (in-domain) | Median `|Δ|` vs. A&A Table (dex) | Max `|Δ|` vs. A&A Table (dex) | Max `|Δ|` vs. Commented TeX (dex) |
|---|---:|---:|---:|---:|
| `[Sr/Fe]` | 2,981 | 0.0396 | 1.4383 | 0.00004 |
| `[Rb/Fe]` | 4,650 | 0.0184 | 0.8906 | 0.00008 |
| `[Ru/Fe]` | 1,728 | 0.0399 | 0.5811 | 0.00015 |
| `[Mo/Fe]` | 1,559 | 0.0891 | 0.5734 | 0.00049 |
| `[Sm/Fe]` | 4,918 | 0.0105 | 0.1616 | 0.00001 |
| `[O/Fe]` | 17,016 | 0.0031 | 0.1290 | 0.00001 |
| `[Zr/Fe]` | 5,251 | 0.0029 | 0.1055 | 0.00003 |
| Remaining 21 elements | 3,072–17,707 | 0.0005–0.0079 | 0.0045–0.0998 | `<= 0.00003` |

For `[Rb/Fe]` across 156,292 common unflagged stars, applying the published A&A tables instead of the VizieR catalog changes 5,348 of the 7,814 stars in the top 5% `[Rb/Fe]` tail (shifting the dwarf count in that tail from 869 to 6,160; e.g., `GALAH 140114003701043` / `Gaia DR3 5295465088495676288`).

## 3. Finding 2: Asymmetric Boundary Clamping in Overlap Stars

In the dwarf-giant overlap zone (`detModel = 2`, `Teff < 6300 K`), Kos et al. (2025) average the dwarf and giant detrending splines. However, when `Teff` exceeds the upper knot of one or both splines in `J/A+A/703/A104/catalog`, the applied correction does not turn off or clamp symmetrically. Instead, across all 7 elements that exhibit out-of-range unflagged overlap stars in our 28-element sample (`[Rb/Fe]`, `[Sr/Fe]`, `[Al/Fe]`, `[Co/Fe]`, `[Cu/Fe]`, `[Nd/Fe]`, `[V/Fe]`), the observed catalog subtraction `DR4 - VizieR` matches:

$$\Delta_{\mathrm{overlap}}(T_{\mathrm{eff}}) = \frac{1}{2}\Big(S_{\mathrm{dwarf}}(T_{\mathrm{eff}})\,\mathbf{1}_{T_{\mathrm{eff}} \in [T_{\min,d}, T_{\max,d}]} + S_{\mathrm{giant}}(\mathrm{clip}(T_{\mathrm{eff}}, T_{\min,g}, T_{\max,g}))\Big)$$

to within `<= 2e-5 dex` on every star:

- **`[Rb/Fe]`** (`T_max,d = 5588.0 K`, `T_max,g = 5573.6 K`): Dropping the dwarf spline to zero at `5588 K` while clamping the giant spline at `1.891951 dex` creates a `~0.195 dex` discontinuity at `5588 K` and applies a constant `+0.945975–0.945976 dex` subtraction to 726 unflagged overlap stars hotter than `5588 K` across the catalog.
- **`[Sr/Fe]`** (`T_max,d = 5175.8 K`, `T_max,g = 5299.9 K`): The same asymmetric rule leaves unflagged overlap stars hotter than `5299.9 K` with a constant `-0.102358 dex` subtraction (`0.5 * -0.204716 dex`), while stars in `5175.8 < Teff <= 5299.9 K` receive `0.5 * S_giant(Teff)` with zero dwarf contribution.
- **`[Al/Fe]`, `[Co/Fe]`, `[Cu/Fe]`, `[Nd/Fe]`, `[V/Fe]`** (`T_max,g = 6291.6 K < 6300 K`): Overlap stars in `6291.6 < Teff < 6300 K` receive the clamped giant boundary value (`0.021–0.067 dex` offset relative to dropping out-of-range terms).

## 4. Recommendations

1. Users of `J/A+A/703/A104/catalog` should not mix the printed A&A 703, A104 Appendix tables with the VizieR catalog, and should filter or re-evaluate `detModel = 2` overlap stars above each element's commented upper knot (especially `[Rb/Fe]` for `Teff > 5573.6 K` and `[Sr/Fe]` for `Teff > 5175.8 K`).
2. An erratum or updated VizieR release aligning the published tables with the catalog and applying consistent boundary flags in `detModel = 2` would resolve both artifacts.

## Reproducibility

All numbers above are reproduced from primary VizieR and arXiv sources by `verify_audit.py`.
