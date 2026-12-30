#!/usr/bin/env python3
"""Generate publication-grade diagnostic figures for the 12 certified S^3 spherical t-designs."""
import glob
import json
import math
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image


ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIG_DIR = os.path.join(ROOT, "figures")

# Baselines (lifted to antipodal S^3 point counts N = 2M)
WOMERSLEY = {
    11: 120, 13: 308, 15: 458, 17: 650, 19: 890, 21: 1184,
    23: 1538, 25: 1954, 27: 2440, 29: 3000, 31: 3642,
}
GRAF = {
    11: 120, 13: 308, 15: 336, 17: 624, 19: 720, 23: 1344,
    27: 2352, 29: 2520, 31: 3552, 35: 5040, 39: 6600, 47: 11760,
}
ELZENAAR_WALDRON = {11: 120, 13: 308, 15: 458}
PR44 = {
    11: 120, 13: 308, 15: 336, 17: 600, 21: 1176, 25: 1932,
    27: 2310, 31: 3456, 33: 4416, 35: 4968, 37: 6000,
    41: 7920, 43: 8976, 45: 10944, 47: 11520,
}
T_ALL = list(range(13, 48, 2))


def best_live(t):
    cand = [
        (v, src, k)
        for src, tbl in (
            ("Womersley", WOMERSLEY),
            ("Graf", GRAF),
            ("Elzenaar-Waldron", ELZENAAR_WALDRON),
            ("PR44", PR44),
        )
        for k, v in tbl.items()
        if k >= t
    ]
    return min(cand, key=lambda x: (x[0], x[2]))


def load_certificates():
    certs = {}
    for p in sorted(glob.glob(os.path.join(ROOT, "certificates", "s3_t*_N*.json"))):
        with open(p) as fi:
            d = json.load(fi)
        assert d["krawczyk_pass"] and d["distinct_pass"]
        certs[d["t"]] = d
    assert len(certs) == 12
    return certs


def optimize_png(path, max_bytes=145000):
    img = Image.open(path)
    img.save(path, format="PNG", optimize=True)
    if os.path.getsize(path) > max_bytes:
        # Quantize cleanly with adaptive 256-color palette (lossless for clean scientific plots)
        qimg = img.convert("RGB").quantize(colors=256, method=Image.Quantize.MEDIANCUT)
        qimg.save(path, format="PNG", optimize=True)
    return os.path.getsize(path)


def make_figure_records(certs):
    BG = "#ffffff"
    INK = "#1a1a1a"
    SUB = "#555555"
    BLUE = "#1d6fd6"
    ORANGE = "#e86a1f"
    TEAL = "#009e73"
    PURPLE = "#7b4ea3"
    GRAY = "#4a4a4a"

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.size": 9.5,
        "text.color": INK,
        "axes.labelcolor": SUB,
        "xtick.color": SUB,
        "ytick.color": SUB,
        "axes.edgecolor": "#cccccc",
    })

    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(9.6, 7.6), dpi=160, facecolor=BG,
        gridspec_kw={"height_ratios": [1.18, 1.0], "hspace": 0.36},
    )

    norm = lambda t, N: N / ((t + 1) ** 3)

    # Panel A: Normalized cardinalities
    xw = [t for t in T_ALL if t in WOMERSLEY]
    ax1.plot(
        xw, [norm(t, WOMERSLEY[t]) for t in xw], ls="none", marker="s", ms=6.2,
        color=ORANGE, mec=BG, mew=1.0, label="Womersley (2017) S^3 table", zorder=3,
    )
    xg = [t for t in T_ALL if t in GRAF]
    ax1.plot(
        xg, [norm(t, GRAF[t]) for t in xg], ls="none", marker="D", ms=6.2,
        color=TEAL, mec=BG, mew=1.0, label="Graf (2013/2016) SO(3) table, lifted 2M", zorder=3.1,
    )
    xew = [t for t in T_ALL if t in ELZENAAR_WALDRON]
    ax1.plot(
        xew, [norm(t, ELZENAAR_WALDRON[t]) for t in xew], ls="none", marker="^", ms=6.8,
        color=PURPLE, mec=BG, mew=0.9, label="Elzenaar & Waldron (2025) Table 1", zorder=3.2,
    )
    xp = [t for t in T_ALL if t in PR44]
    ax1.plot(
        xp, [norm(t, PR44[t]) for t in xp], ls="none", marker="o", ms=8.5,
        mfc="none", mec=GRAY, mew=1.4, label="Open PR #44 (29 Dec 2026)", zorder=2.9,
    )
    xn = sorted(certs)
    ax1.plot(
        xn, [norm(t, certs[t]["N"]) for t in xn], ls="none", marker="o", ms=8.2,
        color=BLUE, mec=BG, mew=1.2, label="This work (384-bit Krawczyk certified)", zorder=4,
    )

    ax1.axhline(1.0 / 9.0, color="#b8b8b8", lw=1.0, ls="--", zorder=1)
    ax1.text(47.8, 1.0 / 9.0 + 0.0005, "1/9", va="bottom", ha="right", color=SUB, fontsize=8.5)

    ax1.annotate(
        "t = 13: N = 288 (M = 144)\nbreaks 4-source N = 308 plateau",
        xy=(13, norm(13, 288)),
        xytext=(16.5, 0.0975),
        fontsize=8.2,
        color=INK,
        bbox=dict(boxstyle="round,pad=0.3", fc="#f4f8fe", ec=BLUE, lw=0.8),
        arrowprops=dict(arrowstyle="->", color=BLUE, lw=1.1, connectionstyle="arc3,rad=-0.15"),
        zorder=5,
    )

    ax1.set_ylabel("Normalized size  N / (t + 1)^3")
    ax1.set_xticks(T_ALL)
    ax1.set_xlabel("Spherical design strength t on S^3")
    ax1.set_ylim(0.0805, 0.1155)
    ax1.legend(frameon=False, ncol=2, loc="lower right", fontsize=8.3, columnspacing=1.2)
    ax1.set_title(
        "A. Normalized size on S^3 across odd strengths t = 13..47 (lower is better)",
        loc="left", fontsize=11, fontweight="bold", color=INK, pad=20,
    )

    # Secondary top axis for SO(3) degree L = (t - 1)/2
    ax1_top = ax1.twiny()
    ax1_top.set_xlim(11.6, 48.4)
    ax1_top.set_xticks(T_ALL)
    ax1_top.set_xticklabels([str((t - 1) // 2) for t in T_ALL], fontsize=8.2, color=SUB)
    ax1_top.set_xlabel("Equivalent SO(3) Chebyshev degree  L = (t - 1) / 2", fontsize=8.8, color=SUB, labelpad=4)
    ax1_top.spines["top"].set_color("#dddddd")
    ax1_top.spines["right"].set_visible(False)
    ax1_top.spines["left"].set_visible(False)
    ax1_top.tick_params(length=0)

    # Panel B: Percentage reduction vs smallest live prior design
    for t in T_ALL:
        B_val = best_live(t)[0]
        if t in certs:
            n_val = certs[t]["N"]
            pct = 100.0 * (B_val - n_val) / B_val
            ax2.bar(t, pct, width=1.18, color=BLUE, zorder=3)
            ax2.text(
                t, pct + 0.14, "%d\n(%d)" % (n_val, B_val),
                ha="center", va="bottom", fontsize=7.4, color=INK,
            )
        else:
            lbl = "tie\n%d" % B_val if t == 17 else "no gain\n%d" % B_val
            ax2.text(t, 0.14, lbl, ha="center", va="bottom", fontsize=7.2, color="#777777")

    max_pct = max(100.0 * (best_live(t)[0] - certs[t]["N"]) / best_live(t)[0] for t in certs)
    ax2.set_ylim(0, max_pct * 1.24)
    ax2.set_xticks(T_ALL)
    ax2.set_xlabel("Spherical design strength t on S^3")
    ax2.set_ylabel("Points saved vs live best (%)")
    ax2.set_title(
        "B. Cardinality reduction against smallest live prior design of strength >= t (prior N in parentheses)",
        loc="left", fontsize=11, fontweight="bold", color=INK, pad=8,
    )

    for ax in (ax1, ax2):
        ax.set_facecolor(BG)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.grid(axis="y", color="#ebebeb", lw=0.8, zorder=0)
        ax.tick_params(length=0)
        ax.set_xlim(11.6, 48.4)

    out_path = os.path.join(FIG_DIR, "s3_design_records.png")
    fig.savefig(out_path, bbox_inches="tight", facecolor=BG, pad_inches=0.14)
    plt.close(fig)
    sz = optimize_png(out_path)
    print("Wrote", out_path, "bytes=", sz)


def hopf_project(q):
    """Hopf projection q -> q k conj(q) onto S^2 in R^3."""
    a, b, c, d = q
    return np.array([
        2.0 * (b * d + a * c),
        2.0 * (c * d - a * b),
        a * a - b * b - c * c + d * d,
    ])


def make_figure_hopf_krawczyk(certs):
    BG = "#ffffff"
    INK = "#1a1a1a"
    SUB = "#555555"
    COLORS = ["#1d6fd6", "#e86a1f", "#009e73"]

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.size": 9.3,
        "text.color": INK,
        "axes.labelcolor": SUB,
        "xtick.color": SUB,
        "ytick.color": SUB,
        "axes.edgecolor": "#cccccc",
    })

    fig = plt.figure(figsize=(10.6, 4.7), dpi=160, facecolor=BG)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.08, 1.0], wspace=0.26)

    # Panel A: Mollweide projection of the 24 Hopf-projected S^2 base points at t = 13
    ax_m = fig.add_subplot(gs[0, 0], projection="mollweide")
    ax_m.set_facecolor("#fafbfd")

    c13 = certs[13]
    pts = np.array([[float(x) for x in p] for p in c13["points_mod_sign"]])
    # Three orbits of 48 points each -> each orbit projects onto 8 distinct S^2 points (fiber size 6)
    coset_labels = ["Coset D4 (8 pts x 6 fibers)", "Coset g D4 (8 pts x 6 fibers)", "Coset g^2 D4 (8 pts x 6 fibers)"]
    coset_markers = ["o", "s", "D"]
    all_base = []
    for orb_idx in range(3):
        orb_pts = pts[48 * orb_idx : 48 * (orb_idx + 1)]
        proj = np.array([hopf_project(q) for q in orb_pts])
        uniq = []
        counts = []
        for v in proj:
            found = False
            for ui, u in enumerate(uniq):
                if np.linalg.norm(v - u) < 1e-6:
                    counts[ui] += 1
                    found = True
                    break
            if not found:
                uniq.append(v)
                counts.append(1)
        assert len(uniq) == 8 and all(c == 6 for c in counts), (len(uniq), counts)
        uniq = np.array(uniq)
        all_base.append(uniq)
        lon = np.arctan2(uniq[:, 1], uniq[:, 0])
        lat = np.arcsin(np.clip(uniq[:, 2], -1.0, 1.0))
        ax_m.scatter(
            lon, lat, s=58, color=COLORS[orb_idx], marker=coset_markers[orb_idx],
            edgecolors=BG, linewidths=0.9, label=coset_labels[orb_idx], zorder=4,
        )

    all_base_arr = np.vstack(all_base)
    assert all_base_arr.shape == (24, 3)

    ax_m.grid(True, color="#d8dee8", lw=0.7)
    ax_m.set_xticklabels(["-150", "-120", "-90", "-60", "-30", "0", "30", "60", "90", "120", "150"], fontsize=7.5)
    ax_m.tick_params(axis="y", labelsize=7.5)
    ax_m.legend(
        loc="lower center", bbox_to_anchor=(0.5, -0.36),
        frameon=False, ncol=1, fontsize=8.1,
    )
    ax_m.set_title(
        "A. t = 13 (N = 288) Hopf projection onto S^2\nMcLaren 24-point snub cube (3 x 8 cosets, fiber size 6)",
        fontsize=10.2, fontweight="bold", color=INK, pad=12,
    )

    # Panel B: Krawczyk contraction, preconditioned residual, and relative image radius across all 12 designs
    ax_k = fig.add_subplot(gs[0, 1])
    ax_k.set_facecolor(BG)

    ts = sorted(certs.keys())
    contr = [certs[t]["contraction"] for t in ts]
    # Parse preconditioned residual upper bound from Arb string "[mid +/- rad]"
    resids = []
    for t in ts:
        s = certs[t]["preconditioned_residual"].strip("[]")
        parts = s.split("+/-")
        mid_v = float(parts[0].strip())
        rad_v = float(parts[1].strip()) if len(parts) > 1 else 0.0
        resids.append(abs(mid_v) + rad_v)
    rel_r = [certs[t]["krawczyk_relative_radius"] for t in ts]

    ax_k.semilogy(
        ts, contr, marker="o", ms=5.8, lw=1.4, color="#1d6fd6",
        label="Contraction factor q = ||I - Y J(box)||_inf", zorder=4,
    )
    ax_k.semilogy(
        ts, resids, marker="s", ms=5.5, lw=1.4, color="#009e73",
        label="Preconditioned residual d = ||Y F(c)||_inf", zorder=4,
    )
    ax_k.semilogy(
        ts, rel_r, marker="^", ms=5.8, lw=1.4, color="#e86a1f",
        label="Relative Krawczyk radius (d + q R) / R", zorder=4,
    )

    R_val = 2.0 ** (-200)
    ax_k.axhline(1.0, color="#c0392b", lw=1.0, ls=":", zorder=2)
    ax_k.text(47.2, 2.0, "Inclusion threshold = 1", ha="right", va="bottom", fontsize=7.6, color="#c0392b")

    ax_k.axhline(R_val, color="#666666", lw=0.95, ls="--", zorder=2)
    ax_k.text(47.2, R_val * 0.08, "Box radius R = 2^-200 (~6.2e-61)", ha="right", va="top", fontsize=7.8, color=SUB)

    ax_k.set_ylim(1e-80, 1e4)
    ax_k.set_xlim(11.5, 48.5)
    ax_k.set_xticks(ts)
    ax_k.set_xticklabels([str(t) for t in ts], fontsize=8.0)
    ax_k.set_xlabel("Spherical design strength t on S^3")
    ax_k.set_ylabel("Rigorous upper bound (log scale)")
    ax_k.spines["top"].set_visible(False)
    ax_k.spines["right"].set_visible(False)
    ax_k.grid(axis="y", color="#ebebeb", lw=0.8, zorder=0)
    ax_k.tick_params(length=0)
    ax_k.legend(
        loc="lower center", bbox_to_anchor=(0.5, -0.34),
        frameon=False, ncol=1, fontsize=8.1,
    )
    ax_k.set_title(
        "B. 384-bit Arb Krawczyk verification margins\nAll 12 designs satisfy (d + q R) / R < 1.7e-15 << 1",
        fontsize=10.2, fontweight="bold", color=INK, pad=12,
    )

    out_path = os.path.join(FIG_DIR, "t13_hopf_and_krawczyk.png")
    fig.savefig(out_path, bbox_inches="tight", facecolor=BG, pad_inches=0.14)
    plt.close(fig)
    sz = optimize_png(out_path)
    print("Wrote", out_path, "bytes=", sz)


def main():
    certs = load_certificates()
    make_figure_records(certs)
    make_figure_hopf_krawczyk(certs)


if __name__ == "__main__":
    main()
