#!/usr/bin/env python3
"""Standalone reproducibility script for the GALAH DR4 / Kos et al. (2025) A&A 703, A104 detrending audit.

Zero external dependencies (Python 3 standard library only).

Verifies:
  1. Published A&A 703, A104 Version of Record PDF text matches 55/55 active B-spline rows
     from arXiv:2501.06140v2 and 0/55 commented-out rows.
  2. All 28 tested elements in VizieR J/A+A/703/A104/catalog match the commented-out B-spline
     tables in arXiv:2501.06140v2 (max residual <= 4.9e-4 dex), NOT the active tables printed
     in A&A 703, A104 (discrepancies up to 1.4383 dex in [Sr/Fe] and 0.8906 dex in [Rb/Fe]).
  3. In the dwarf-giant overlap regime (detModel = 2), out-of-range evaluations across all
     7 affected elements ([Al/Fe], [Co/Fe], [Cu/Fe], [Nd/Fe], [Rb/Fe], [Sr/Fe], [V/Fe]) obey
     0.5 * (dwarf_or_0 + giant_clamped) to <= 2e-5 dex.
  4. Catalog-wide [Rb/Fe] impact across 158,772 unflagged stars outside prefixes 18-19:
     - Top 5% tail flip on 156,292 common-domain stars: 5,348/7,814 replaced (dwarfs 869 -> 6,160).
     - Worked example GALAH 140114003701043 / Gaia DR3 5295465088495676288.
     - 726 unflagged overlap stars with Teff > 5588 K receive a flat +0.945975..0.945976 dex
       subtraction (517/726 entering the bottom 5% [Rb/Fe] tail vs. 1 in original DR4).
"""
import argparse
import gzip
import hashlib
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PDF_TEXT = 'kos2025_aa703_a104_extracted.txt'
# Exact input bytes from 9eeb660, including gzip headers and original line endings.
INPUT_SHA256 = {
    'versions.json': 'ef6ba58af2d8eed7281081fabc56e4c78f88ccb0858237f2ef7c82840e34bfc8',
    'original.json.gz': 'de46cb0951777f90e6ee861c06ea0a65f1a435c10750708c0d0403c93e8aeddb',
    'revised.json.gz': 'd1cebdc3f17a8208e8075ebe27d43151ab3bd42931a345d9a030c10f0ec451b8',
    'rubidium.json.gz': '4a5e4c75986a97e46b054a45bbe76451b03f90a97110aa15984ba14e4f8a1e99',
    'kos2025_aa703_a104_extracted.txt': '156c6241bb14f17c080ac721d39de486f3f6bf8d81c951487eb6af19e06ff8a7',
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(1 << 16), b''):
            h.update(chunk)
    return h.hexdigest()


def parse_tables(rows):
    act_d, act_g, com_d, com_g = {}, {}, {}, {}
    act_reg = com_reg = 0
    for _lineno, text in rows:
        s = text.strip()
        is_c = s.startswith('%')
        clean = s.lstrip('%').strip()
        m = re.match(r'\{?\[([^\]]+)\]\}?\s*&\s*([^&]+)&\s*([^&\\]+)', clean)
        if not m:
            continue
        el = '[' + m.group(1).strip() + ']'
        knots = [float(x) for x in re.findall(r'[-+]?\d*\.\d+|\d+', m.group(2))]
        coefs = [float(x) for x in re.findall(r'[-+]?\d*\.\d+|\d+', m.group(3))]
        if is_c:
            if el == '[Fe/H]':
                com_reg += 1
            padded = [knots[0]] * 3 + knots + [knots[-1]] * 3
            (com_d if com_reg == 1 else com_g)[el] = (padded, coefs, knots[0], knots[-1])
        else:
            if el == '[Fe/H]':
                act_reg += 1
            (act_d if act_reg == 1 else act_g)[el] = (knots, coefs, knots[0], knots[-1])
    return act_d, act_g, com_d, com_g


def eval_bspline(u, c, T, clamp=False):
    if T < u[0]:
        if not clamp:
            return None
        T = u[0]
    elif T > u[-1]:
        if not clamp:
            return None
        T = u[-1]
    k = None
    if T == u[-1]:
        for j in range(len(u) - 5, 2, -1):
            if u[j] < u[j + 1]:
                k = j
                break
    else:
        for j in range(3, len(u) - 4):
            if u[j] <= T < u[j + 1]:
                k = j
                break
    if k is None:
        return None
    v = [c[k - 3 + i] for i in range(4)]
    for j in range(1, 4):
        for i in range(3, j - 1, -1):
            l = k - 3 + i
            h = l + 4 - j
            alpha = (T - u[l]) / (u[h] - u[l])
            v[i] = (1.0 - alpha) * v[i - 1] + alpha * v[i]
    return v[3]


def regime(T, g):
    a = 3.8 - 0.000158 * (T - 5670.0)
    b = 4.2 + 0.000459 * (T - 5670.0)
    c = 3.8 + 0.002 * (T - 4800.0)
    if T < 6300.0 and g < b:
        if g < a and g < c:
            return 'giant'
        if a <= g < a + 0.4:
            return 'overlap'
    return 'dwarf'


def verify_inputs(data_dir: Path, pdf_text: Path, *, checksums_only: bool):
    """Check all five archival inputs before parsing any tables or expanding gzip files."""
    for name, expected in INPUT_SHA256.items():
        path = pdf_text if name == PDF_TEXT else data_dir / name
        if not path.is_file():
            sys.exit(f'Missing required file: {path}')
        try:
            actual = sha256(path)
        except OSError as exc:
            sys.exit(f'Cannot read {path}: {exc}')
        if actual != expected:
            sys.exit(f'SHA-256 mismatch for {path}: expected {expected}, got {actual}')
        if checksums_only or name != PDF_TEXT:
            print(f'SHA-256 {name:18s}: {actual}')


def main():
    ap = argparse.ArgumentParser(description='Reproduce the GALAH DR4 / Kos et al. (2025) detrending audit.')
    ap.add_argument('--data-dir', type=Path, default=ROOT / 'data')
    ap.add_argument('--pdf-text', type=Path, default=ROOT / PDF_TEXT)
    ap.add_argument('--checksums-only', action='store_true',
                    help='verify the five inputs without running the scientific assertions')
    args = ap.parse_args()
    if not __debug__:
        ap.error('Assertions are disabled. Run without -O, -OO or PYTHONOPTIMIZE.')

    d = args.data_dir
    verify_inputs(d, args.pdf_text, checksums_only=args.checksums_only)
    if args.checksums_only:
        return

    v = json.loads((d / 'versions.json').read_text(encoding='utf-8'))
    act_d, act_g, com_d, com_g = parse_tables(v['rows'])
    assert len(act_d) == 24 and len(act_g) == 31 and len(com_d) == 24 and len(com_g) == 31

    with args.pdf_text.open(encoding='utf-8', errors='replace') as pdf:
        txt = pdf.read()
        act_hits = com_hits = act_tot = com_tot = 0
        for _ln, row in v['rows']:
            s = row.strip()
            is_c = s.startswith('%')
            clean = s.lstrip('%').strip()
            m = re.match(r'\{?\[([^\]]+)\]\}?\s*&\s*([^&]+)&\s*([^&\\]+)', clean)
            if not m:
                continue
            coefs = re.findall(r'[-+]?\d+\.\d{6}', m.group(3))
            if not coefs:
                continue
            if is_c:
                com_tot += 1
                com_hits += int(coefs[0] in txt)
            else:
                act_tot += 1
                act_hits += int(coefs[0] in txt)
        print(f'\n[1] Published A&A 703, A104 PDF vs TeX tables: active={act_hits}/{act_tot}, commented={com_hits}/{com_tot}')
        assert act_hits == 55 and com_hits == 0

    with gzip.open(d / 'original.json.gz', 'rt', encoding='utf-8') as f:
        orig = json.load(f)
    with gzip.open(d / 'revised.json.gz', 'rt', encoding='utf-8') as f:
        rev = json.load(f)

    oh, rh = orig['header'][1:], rev['header'][1:]
    omap = {c: (i, i + 1) for i, c in enumerate(oh) if c.startswith('[') and c.endswith(']')}
    rmap = {c: (i, i + 1) for i, c in enumerate(rh) if c.startswith('[') and c.endswith(']')}
    common_ids = sorted(set(orig['data']) & set(rev['data']))

    print(f'\n[2] 28-element Table Version Audit (N={len(common_ids)} common GALAH DR4 / VizieR stars, flag=0)')
    print(f'{"Element":9s} {"N_in":>6s} {"med_pub":>8s} {"max_pub":>8s} {"max_com":>8s}')
    rows_out = []
    for el in sorted(set(omap) & set(rmap) & (set(com_d) | set(com_g))):
        oi, of = omap[el]
        ri, rf = rmap[el]
        act_e, com_e = [], []
        for gid in common_ids:
            orow, rrow = orig['data'][gid], rev['data'][gid]
            if orow[oi] == '' or rrow[ri] == '' or orow[of] != '0' or rrow[rf] != '0':
                continue
            T, g = float(orow[1]), float(orow[2])
            diff = float(orow[oi]) - float(rrow[ri])
            reg = regime(T, g)
            cd = eval_bspline(*com_d[el][:2], T) if el in com_d else None
            cg = eval_bspline(*com_g[el][:2], T) if el in com_g else None
            ad = eval_bspline(*act_d[el][:2], T) if el in act_d else None
            ag = eval_bspline(*act_g[el][:2], T) if el in act_g else None
            if reg == 'dwarf' and cd is not None and ad is not None:
                com_e.append(abs(diff - cd))
                act_e.append(abs(diff - ad))
            elif reg == 'giant' and cg is not None and ag is not None:
                com_e.append(abs(diff - cg))
                act_e.append(abs(diff - ag))
            elif reg == 'overlap' and cd is not None and cg is not None and ad is not None and ag is not None:
                com_e.append(abs(diff - 0.5 * (cd + cg)))
                act_e.append(abs(diff - 0.5 * (ad + ag)))
        assert com_e and max(com_e) < 5e-4, f'{el}: max_com={max(com_e)}'
        rows_out.append((el, len(com_e), sorted(act_e)[len(act_e) // 2], max(act_e), max(com_e)))

    for el, n_in, med_a, max_a, max_c in sorted(rows_out, key=lambda x: -x[3]):
        print(f'{el:9s} {n_in:6d} {med_a:8.4f} {max_a:8.4f} {max_c:8.5f}')
    assert len(rows_out) == 28

    print('\n[3] Overlap Out-of-Bounds Asymmetric Clamping Audit (0.5 * (dwarf_or_0 + giant_clamped))')
    print(f'{"Element":9s} {"N_oob":>5s} {"d_max":>7s} {"g_max":>7s} {"err_0":>8s} {"err_gclamp":>10s} {"err_both":>9s}')
    oob_els = 0
    for el in sorted(set(omap) & set(rmap) & set(com_d) & set(com_g)):
        oi, of = omap[el]
        ri, rf = rmap[el]
        u_d, c_d, _dmin, dmax = com_d[el]
        u_g, c_g, _gmin, gmax = com_g[el]
        e0, eg, eb = [], [], []
        for gid in common_ids:
            orow, rrow = orig['data'][gid], rev['data'][gid]
            if orow[oi] == '' or rrow[ri] == '' or orow[of] != '0' or rrow[rf] != '0':
                continue
            T, g = float(orow[1]), float(orow[2])
            if regime(T, g) != 'overlap':
                continue
            cd = eval_bspline(u_d, c_d, T, clamp=False)
            cg = eval_bspline(u_g, c_g, T, clamp=False)
            if cd is not None and cg is not None:
                continue
            diff = float(orow[oi]) - float(rrow[ri])
            cd0 = 0.0 if cd is None else cd
            cg0 = 0.0 if cg is None else cg
            cdc = eval_bspline(u_d, c_d, T, clamp=True)
            cgc = eval_bspline(u_g, c_g, T, clamp=True)
            e0.append(abs(diff - 0.5 * (cd0 + cg0)))
            eg.append(abs(diff - 0.5 * (cd0 + cgc)))
            eb.append(abs(diff - 0.5 * (cdc + cgc)))
        if e0:
            oob_els += 1
            assert max(eg) < 3e-5, f'{el}: max err_gclamp={max(eg)}'
            print(f'{el:9s} {len(e0):5d} {dmax:7.1f} {gmax:7.1f} {max(e0):8.5f} {max(eg):10.5f} {max(eb):9.5f}')
    assert oob_els == 7

    # [4] Full-catalog [Rb/Fe] selection impact (outside prefixes 18-19)
    with gzip.open(d / 'rubidium.json.gz', 'rt', encoding='utf-8') as f:
        rb = json.load(f)
    rb_data = rb['data']
    assert len(rb_data) == 158772

    common_dom = []
    plateau_ids = set()
    plateau_diffs = set()
    all_rev = []
    all_orig = []
    for gid, row in rb_data.items():
        T = float(row[1])
        dm = row[4]
        orig_rb = float(row[5])
        rev_rb = float(row[7])
        all_rev.append((rev_rb, gid))
        all_orig.append((orig_rb, gid))
        if dm == '2' and T > 5588.0:
            plateau_ids.add(gid)
            plateau_diffs.add(round(orig_rb - rev_rb, 6))
        ad = eval_bspline(*act_d['[Rb/Fe]'][:2], T)
        ag = eval_bspline(*act_g['[Rb/Fe]'][:2], T)
        cd = eval_bspline(*com_d['[Rb/Fe]'][:2], T)
        cg = eval_bspline(*com_g['[Rb/Fe]'][:2], T)
        if dm == '0' and ad is not None and cd is not None:
            common_dom.append((gid, dm, orig_rb - ad, rev_rb))
        elif dm == '1' and ag is not None and cg is not None:
            common_dom.append((gid, dm, orig_rb - ag, rev_rb))
        elif dm == '2' and ad is not None and ag is not None and cd is not None and cg is not None:
            common_dom.append((gid, dm, orig_rb - 0.5 * (ad + ag), rev_rb))

    assert len(common_dom) == 156292
    k_top = int(0.05 * len(common_dom))
    assert k_top == 7814
    top_pub = sorted(common_dom, key=lambda x: (-x[2], x[0]))[:k_top]
    top_viz = sorted(common_dom, key=lambda x: (-x[3], x[0]))[:k_top]
    pub_set = {x[0] for x in top_pub}
    viz_set = {x[0] for x in top_viz}
    n_replaced = len(pub_set - viz_set)
    dwarfs_pub = sum(1 for x in top_pub if x[1] == '0')
    dwarfs_viz = sum(1 for x in top_viz if x[1] == '0')
    assert n_replaced == 5348 and dwarfs_viz == 869 and dwarfs_pub == 6160

    assert len(plateau_ids) == 726
    assert plateau_diffs == {0.945975, 0.945976}, f'Unexpected plateau diffs: {plateau_diffs}'
    k_bot = int(0.05 * len(rb_data))
    bot_rev_ids = {gid for _v, gid in sorted(all_rev)[:k_bot]}
    bot_orig_ids = {gid for _v, gid in sorted(all_orig)[:k_bot]}
    n_plat_bot_rev = len(plateau_ids & bot_rev_ids)
    n_plat_bot_orig = len(plateau_ids & bot_orig_ids)
    assert n_plat_bot_rev == 517 and n_plat_bot_orig == 1

    ex = rb_data['140114003701043']
    ex_pub = float(ex[5]) - eval_bspline(*act_d['[Rb/Fe]'][:2], float(ex[1]))
    print(f'\n[4] Full-Catalog [Rb/Fe] Selection Impact (N={len(rb_data)} unflagged stars)')
    print(f'    Common-domain top 5% tail (K={k_top}): {n_replaced} replaced; dwarfs {dwarfs_viz} (VizieR) -> {dwarfs_pub} (A&A tables)')
    print(f'    Example GALAH 140114003701043 (Gaia DR3 {ex[0]}): DR4={float(ex[5]):+.6f}, VizieR={float(ex[7]):+.6f}, A&A={ex_pub:+.6f}')
    print(f'    Overlap plateau Teff > 5588 K: N={len(plateau_ids)}, diff={sorted(plateau_diffs)} dex')
    print(f'    Plateau stars in bottom 5% tail (K={k_bot}): {n_plat_bot_rev} (VizieR) vs {n_plat_bot_orig} (original DR4)')
    print('\nALL ASSERTIONS PASSED.')


if __name__ == '__main__':
    main()
