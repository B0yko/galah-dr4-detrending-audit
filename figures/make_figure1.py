#!/usr/bin/env python3
"""Generate publication-grade 2-panel Figure 1 for the GALAH DR4 detrending audit."""
import gzip
import json
import re
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
OUT_DIR = Path(__file__).resolve().parent


def parse_tables(rows):
    act_d, act_g, com_d, com_g = {}, {}, {}, {}
    act_reg = com_reg = 0
    for _lineno, text in rows:
        s = text.strip()
        is_c = s.startswith("%")
        clean = s.lstrip("%").strip()
        m = re.match(r"\{?\[([^\]]+)\]\}?\s*&\s*([^&]+)&\s*([^&\\]+)", clean)
        if not m:
            continue
        el = "[" + m.group(1).strip() + "]"
        knots = [float(x) for x in re.findall(r"[-+]?\d*\.\d+|\d+", m.group(2))]
        coefs = [float(x) for x in re.findall(r"[-+]?\d*\.\d+|\d+", m.group(3))]
        if is_c:
            if el == "[Fe/H]":
                com_reg += 1
            padded = [knots[0]] * 3 + knots + [knots[-1]] * 3
            (com_d if com_reg == 1 else com_g)[el] = (padded, coefs, knots[0], knots[-1])
        else:
            if el == "[Fe/H]":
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
            return "giant"
        if a <= g < a + 0.4:
            return "overlap"
    return "dwarf"


def compute_panel_a(act_d, act_g, com_d, com_g):
    with gzip.open(DATA_DIR / "original.json.gz", "rt") as f:
        orig = json.load(f)
    with gzip.open(DATA_DIR / "revised.json.gz", "rt") as f:
        rev = json.load(f)
    oh, rh = orig["header"][1:], rev["header"][1:]
    omap = {c: (i, i + 1) for i, c in enumerate(oh) if c.startswith("[") and c.endswith("]")}
    rmap = {c: (i, i + 1) for i, c in enumerate(rh) if c.startswith("[") and c.endswith("]")}
    common_ids = sorted(set(orig["data"]) & set(rev["data"]))

    rows = []
    for el in sorted(set(omap) & set(rmap) & (set(com_d) | set(com_g))):
        oi, of = omap[el]
        ri, rf = rmap[el]
        act_e, com_e = [], []
        for gid in common_ids:
            orow, rrow = orig["data"][gid], rev["data"][gid]
            if orow[oi] == "" or rrow[ri] == "" or orow[of] != "0" or rrow[rf] != "0":
                continue
            T, g = float(orow[1]), float(orow[2])
            diff = float(orow[oi]) - float(rrow[ri])
            reg = regime(T, g)
            cd = eval_bspline(*com_d[el][:2], T) if el in com_d else None
            cg = eval_bspline(*com_g[el][:2], T) if el in com_g else None
            ad = eval_bspline(*act_d[el][:2], T) if el in act_d else None
            ag = eval_bspline(*act_g[el][:2], T) if el in act_g else None
            if reg == "dwarf" and cd is not None and ad is not None:
                com_e.append(abs(diff - cd))
                act_e.append(abs(diff - ad))
            elif reg == "giant" and cg is not None and ag is not None:
                com_e.append(abs(diff - cg))
                act_e.append(abs(diff - ag))
            elif reg == "overlap" and cd is not None and cg is not None and ad is not None and ag is not None:
                com_e.append(abs(diff - 0.5 * (cd + cg)))
                act_e.append(abs(diff - 0.5 * (ad + ag)))
        rows.append((el, len(com_e), float(np.median(act_e)), float(np.max(act_e)), float(np.max(com_e))))
    rows.sort(key=lambda x: x[3], reverse=True)
    return rows


def compute_panel_b():
    with gzip.open(DATA_DIR / "rubidium.json.gz", "rt") as f:
        rb = json.load(f)
    teff_ov, diff_ov = [], []
    teff_dw, diff_dw = [], []
    n_gt_5588 = 0
    for gid, row in rb["data"].items():
        # [gaia, teff, logg, snr, detModel, orig_rb, e_orig, rev_rb, e_rev]
        T = float(row[1])
        dm = row[4]
        diff = float(row[5]) - float(row[7])
        if dm == "2":
            if T > 5588.0:
                n_gt_5588 += 1
            if 5350.0 <= T <= 5890.0:
                teff_ov.append(T)
                diff_ov.append(diff)
        elif dm == "0" and 5450.0 <= T <= 5660.0:
            teff_dw.append(T)
            diff_dw.append(diff)
    return np.array(teff_ov), np.array(diff_ov), np.array(teff_dw), np.array(diff_dw), n_gt_5588


def main():
    v = json.loads((DATA_DIR / "versions.json").read_text())
    act_d, act_g, com_d, com_g = parse_tables(v["rows"])
    panel_a = compute_panel_a(act_d, act_g, com_d, com_g)
    teff_ov, diff_ov, teff_dw, diff_dw, n_gt_5588 = compute_panel_b()
    assert n_gt_5588 == 726, f"Expected 726 overlap stars > 5588 K, got {n_gt_5588}"

    mpl.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.5,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.0,
        "legend.fontsize": 8.0,
        "axes.linewidth": 0.8,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })

    fig = plt.figure(figsize=(11.8, 6.0), constrained_layout=True)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.06, 1.04], wspace=0.08)
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])

    # --- Panel A: 28-element discrepancy spectrum ---
    labels = [r[0] for r in panel_a]
    y = np.arange(len(labels))
    med_pub = np.array([r[2] for r in panel_a])
    max_pub = np.array([r[3] for r in panel_a])
    max_com = np.maximum(np.array([r[4] for r in panel_a]), 5e-6)

    ax1.axvspan(3e-6, 5e-4, color="#e8f4f2", alpha=0.85, zorder=0)
    ax1.axvline(5e-4, color="#2a7f75", linestyle="--", linewidth=0.9, zorder=1)
    ax1.text(4.2e-4, 26.8, "Commented TeX ceiling\n(<= 4.9e-4 dex)", color="#1f625a",
             fontsize=7.3, ha="right", va="bottom", linespacing=1.15)

    for i in range(len(labels)):
        ax1.plot([med_pub[i], max_pub[i]], [y[i], y[i]], color="#b5c4d6", linewidth=1.3, zorder=2)

    ax1.scatter(max_com, y, marker="^", s=24, color="#2a7f75", edgecolor="white", linewidth=0.3,
                label="Max |Δ| vs. commented TeX", zorder=3)
    ax1.scatter(med_pub, y, marker="s", s=24, color="#3569a4", edgecolor="white", linewidth=0.3,
                label="Median |Δ| vs. published A&A table", zorder=4)
    ax1.scatter(max_pub, y, marker="o", s=30, color="#c0392b", edgecolor="white", linewidth=0.35,
                label="Max |Δ| vs. published A&A table", zorder=5)

    # Highlight top 4 values
    for idx in range(4):
        el, _n, _med, mx, _mc = panel_a[idx]
        ax1.text(mx * 1.18, y[idx], f"{mx:.2f} dex", fontsize=7.5, fontweight="bold",
                 color="#8e1f14", va="center", ha="left")

    ax1.set_xscale("log")
    ax1.set_xlim(3.5e-6, 4.2)
    ax1.set_ylim(len(labels) - 0.3, -0.8)
    ax1.set_yticks(y)
    ax1.set_yticklabels(labels)
    ax1.set_xlabel("Absolute discrepancy |Δ| (dex, log scale)")
    ax1.set_title("A. VizieR vs. Published A&A 703, A104 Tables (28 Elements)", loc="left", fontweight="bold", pad=8)
    ax1.grid(axis="x", which="major", linestyle=":", linewidth=0.6, color="#cccccc")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.92, edgecolor="#d5d5d5")

    # --- Panel B: [Rb/Fe] overlap clamping ---
    u_d, c_d, _dmin, dmax = com_d["[Rb/Fe]"]
    u_g, c_g, _gmin, gmax = com_g["[Rb/Fe]"]

    T_grid_lo = np.linspace(5350.0, 5588.0, 400)
    T_grid_hi = np.linspace(5588.01, 5890.0, 300)

    def asym_curve(T_arr):
        out = []
        for T in T_arr:
            sd = eval_bspline(u_d, c_d, T, clamp=False)
            sg = eval_bspline(u_g, c_g, T, clamp=True)
            out.append(0.5 * ((0.0 if sd is None else sd) + sg))
        return np.array(out)

    def sym_clamp_curve(T_arr):
        out = []
        for T in T_arr:
            sd = eval_bspline(u_d, c_d, T, clamp=True)
            sg = eval_bspline(u_g, c_g, T, clamp=True)
            out.append(0.5 * (sd + sg))
        return np.array(out)

    def zero_drop_curve(T_arr):
        out = []
        for T in T_arr:
            sd = eval_bspline(u_d, c_d, T, clamp=False)
            sg = eval_bspline(u_g, c_g, T, clamp=False)
            out.append(0.5 * ((0.0 if sd is None else sd) + (0.0 if sg is None else sg)))
        return np.array(out)

    # Plot stars
    mask_hi = teff_ov > 5588.0
    mask_lo = ~mask_hi
    ax2.scatter(teff_ov[mask_lo], diff_ov[mask_lo], s=14, color="#3569a4", alpha=0.55,
                edgecolors="none", label="Overlap stars (detModel=2, Teff <= 5588 K)", zorder=3)
    ax2.scatter(teff_ov[mask_hi], diff_ov[mask_hi], s=16, color="#c0392b", alpha=0.65,
                edgecolors="none", label="Overlap stars (detModel=2, Teff > 5588 K; N=726)", zorder=4)

    # Plot model curves
    ax2.plot(T_grid_lo, asym_curve(T_grid_lo), color="#111827", linewidth=1.8,
             label="Recovered rule: 0.5 (S_d * 1_in + S_g,clamped)", zorder=5)
    ax2.plot(T_grid_hi, asym_curve(T_grid_hi), color="#111827", linewidth=1.8, zorder=5)
    ax2.plot([5588.0, 5588.0], [asym_curve([5588.0])[0], asym_curve([5588.01])[0]],
             color="#111827", linestyle=":", linewidth=1.2, zorder=5)

    ax2.plot(T_grid_hi, sym_clamp_curve(T_grid_hi), color="#d97706", linestyle="--", linewidth=1.5,
             label="Symmetric clamp: 0.5 (S_d,clamped + S_g,clamped)", zorder=4)
    ax2.plot(T_grid_hi, zero_drop_curve(T_grid_hi), color="#6b7280", linestyle="-.", linewidth=1.3,
             label="Zero out-of-range: 0.5 (S_d * 1_in + S_g * 1_in)", zorder=4)

    # Knot vertical lines
    ax2.axvline(gmax, color="#6b7280", linestyle=":", linewidth=1.0, zorder=2)
    ax2.axvline(dmax, color="#991b1b", linestyle="--", linewidth=1.0, zorder=2)
    ax2.text(gmax - 6, 0.12, "T_max,g\n5573.6 K", fontsize=7.4, color="#4b5563", ha="right", va="bottom")
    ax2.text(dmax + 6, 0.12, "T_max,d\n5588.0 K", fontsize=7.4, color="#991b1b", ha="left", va="bottom")

    # Step annotation
    y_pre = float(asym_curve([5588.0])[0])
    y_post = float(asym_curve([5588.01])[0])
    ax2.annotate(
        "",
        xy=(5588.0, y_post),
        xytext=(5588.0, y_pre),
        arrowprops=dict(arrowstyle="<->", color="#991b1b", lw=1.3),
        zorder=6,
    )
    ax2.annotate(
        "-0.195 dex step\nat 5588.0 K",
        xy=(5588.0, 0.5 * (y_pre + y_post)),
        xytext=(5650.0, 1.32),
        fontsize=8.0,
        fontweight="bold",
        color="#8e1f14",
        arrowprops=dict(arrowstyle="->", color="#991b1b", lw=1.0, connectionstyle="arc3,rad=0.15"),
        zorder=6,
    )

    # Plateau annotation
    ax2.annotate(
        "Flat +0.946 dex offset\n(726 unflagged stars,\nTeff > 5588 K)",
        xy=(5735.0, 0.946),
        xytext=(5665.0, 0.50),
        fontsize=8.0,
        fontweight="bold",
        color="#8e1f14",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#fff5f5", edgecolor="#e5a3a3", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#991b1b", lw=1.0),
        zorder=6,
    )

    # Symmetric clamp and zero-drop labels
    ax2.text(5885.0, 1.165, "+1.141 dex", fontsize=7.5, color="#b45309", ha="right", va="bottom")
    ax2.text(5885.0, 0.025, "0.000 dex", fontsize=7.5, color="#4b5563", ha="right", va="bottom")

    ax2.set_xlim(5350.0, 5895.0)
    ax2.set_ylim(-0.08, 1.58)
    ax2.set_xlabel("Effective temperature Teff (K)")
    ax2.set_ylabel("Catalog subtraction Δ[Rb/Fe] = DR4 - VizieR (dex)")
    ax2.set_title("B. [Rb/Fe] Overlap Clamping Artifact (detModel = 2)", loc="left", fontweight="bold", pad=8)
    ax2.grid(True, linestyle=":", linewidth=0.6, color="#cccccc")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.94,
               edgecolor="#d5d5d5", fontsize=7.2)

    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    leg_box = ax2.get_legend().get_window_extent(renderer)
    print("Panel B legend bbox (px):", [round(v, 1) for v in leg_box.extents])
    pdf_path = OUT_DIR / "figure1_galah_dr4_audit.pdf"
    png_path = OUT_DIR / "figure1_galah_dr4_audit.png"
    fig.savefig(pdf_path, bbox_inches="tight")
    fig.savefig(png_path, dpi=350, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {pdf_path} and {png_path}")


if __name__ == "__main__":
    main()
