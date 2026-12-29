# GALAH DR4 Detrending Audit (Kos et al. 2025, A&A 703, A104)

[Zenodo: 10.5281/zenodo.25721216](https://doi.org/10.5281/zenodo.25721216) · [Citation metadata](CITATION.cff)

Standalone reproducibility package, figure generator, and *Research Notes of the AAS* (RNAAS) manuscript documenting two reproducible discrepancies in the detrended GALAH DR4 VizieR catalog (`J/A+A/703/A104/catalog`; 917,588 stars) relative to original GALAH DR4 (`J/other/PASA/42.51/allstar`; Buder et al. 2025) and the published Version of Record (`A&A 703, A104`, `doi:10.1051/0004-6361/202554112`; `arXiv:2501.06140v2`).

## Key Findings

1. **Table-version mismatch (all 55 rows / 28 audited elements):** All 55 B-spline rows printed in A&A 703, A104 match the active tables in `arXiv:2501.06140v2` (`55/55`), whereas `J/A+A/703/A104/catalog` matches a separate block of 55 commented-out rows in the `arXiv:2501.06140v2` LaTeX source to `<= 4.9e-4 dex` across all 28 tested elements (`N = 17,745` matched unflagged stars). Discrepancies against the published A&A tables reach `1.4383 dex` in `[Sr/Fe]`, `0.8906 dex` in `[Rb/Fe]`, `0.5811 dex` in `[Ru/Fe]`, and `0.5734 dex` in `[Mo/Fe]`. On 156,292 common unflagged `[Rb/Fe]` stars, applying the published tables instead of VizieR replaces 5,348 of 7,814 stars in the upper 5% tail (shifting dwarf count from 869 to 6,160; e.g., `GALAH 140114003701043` / `Gaia DR3 5295465088495676288`).
2. **Asymmetric boundary clamping in overlap stars (`detModel = 2`):** Out-of-range evaluations across all 7 affected elements (`[Al/Fe]`, `[Co/Fe]`, `[Cu/Fe]`, `[Nd/Fe]`, `[Rb/Fe]`, `[Sr/Fe]`, `[V/Fe]`) obey `0.5 * (S_dwarf * 1_in + S_giant_clamped)` to `<= 2e-5 dex`. For `[Rb/Fe]`, this produces a `-0.195 dex` discontinuity at `5588.0 K` and a flat `+0.945975..0.945976 dex` subtraction across 726 unflagged overlap stars hotter than `5588 K` (pushing 517 of 726 into the bottom 5% tail vs. 1 in original DR4).

## Quick Reproduction (Zero External Dependencies)

```bash
python3 verify_audit.py
```

Run from the repository root with a non-optimized Python interpreter. The verifier
checks the five bundled files before parsing them, runs sections [1] through [4]
and ends with `ALL ASSERTIONS PASSED.` Missing files, checksum mismatches and
disabled assertions are errors. No catalog download or plotting package is needed.

```bash
python3 verify_audit.py --checksums-only
python3 -m unittest discover -s tests -v
```

The first command checks file integrity only. The second runs the packaging and
failure-path tests. Neither substitutes for the full audit. CI also runs the
full command from an unpacked Git archive on Python 3.12 and 3.15.

`--data-dir` and `--pdf-text` select copies of the original files. The expected
SHA-256 values come from commit `9eeb660` and cover the exact compressed bytes
and line endings. Recompressing a slice can change its digest without changing
the underlying rows.

All archival slices (`data/versions.json`, `data/original.json.gz`, `data/revised.json.gz`, `data/rubidium.json.gz`) and the extracted Version of Record PDF text (`kos2025_aa703_a104_extracted.txt`) are bundled with SHA-256 verification. Provenance URLs for reproducing the slices directly from VizieR (`J/other/PASA/42.51/allstar` and `J/A+A/703/A104/catalog`) and `arXiv:2501.06140v2` are embedded in `data/rubidium.json.gz` (`receipts`).

## Regenerate Figure 1

```bash
uv run --with matplotlib --with numpy python3 figures/make_figure1.py
```

Outputs `figures/figure1_galah_dr4_audit.pdf` and `figures/figure1_galah_dr4_audit.png` (350 DPI).

## Compile RNAAS Manuscript

```bash
cd rnaas && tectonic -X compile main.tex
```

Uses official AASTeX v7.0.1 (`aastex701.cls`, `aasjournalv7.bst`).

## Repository Structure

- `verify_audit.py` — Zero-dependency Python 3 verifier checking all assertions.
- `data/` — Bundled VizieR and arXiv TeX verification slices.
- `figures/` — Figure 1 generation script, vector PDF, and 350 DPI PNG.
- `rnaas/` — Submission-ready RNAAS LaTeX manuscript (`main.tex`, `refs.bib`, `main.pdf`, AASTeX v7.0.1 class files).
- `RNAAS_NOTE.md` — Markdown mirror of the findings.
- `LICENSE`, `CITATION.cff`, `.zenodo.json` — MIT license and Zenodo DOI metadata.
