#!/usr/bin/env python3
"""
Generate the 3-column comparison diagnostic figure (figures/diagnostic.png)
comparing Li & Su (JHEP 12 (2026) 075, Table 5, L_max = 12), the earlier
conditional release (DOI 10.5281/zenodo.25772646, L_max = 14, kappa <= 50),
and the present kappa-free exact-rational bounds (L_max = 14 for D = 6..10
and restricted L_max = 16 for D = 7..10).
"""

import pathlib
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

REPO_ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT_PNG = REPO_ROOT / "figures" / "diagnostic.png"

DIMS = [6, 7, 8, 9, 10]

# Exact interval endpoints [lo, hi]
# 1. Li & Su, JHEP 12 (2026) 075 (arXiv:2510.06704v3), Table 5 (L_max = 12)
T5_XX = {
    6: (0.3630, 0.3730),
    7: (0.3238, 0.3292),
    8: (0.2947, 0.2983),
    9: (0.2723, 0.2747),
    10: (0.25420, 0.25610),
}
T5_X4 = {
    6: (0.2720, 0.2876),
    7: (0.2149, 0.2233),
    8: (0.1778, 0.1824),
    9: (0.1511, 0.1545),
    10: (0.1315, 0.1337),
}

# 2. Prior release: zenodo.25772646 (L_max = 14, kappa <= 50)
Z14_XX = {
    6: (0.367328, 0.372693),
    7: (0.326384, 0.329365),
    8: (0.296530, 0.298371),
    9: (0.273556, 0.274782),
    10: (0.255184, 0.256046),
}
Z14_X4 = {
    6: (0.277741, 0.286965),
    7: (0.218379, 0.223043),
    8: (0.179700, 0.182371),
    9: (0.152565, 0.154232),
    10: (0.132504, 0.133611),
}

# 3. Present work: exact-rational kappa-free L_max = 14 (outward 12d)
Q14_XX = {
    6: (0.367409663050, 0.370797369578),
    7: (0.326419815806, 0.328229004494),
    8: (0.296548543633, 0.297638118591),
    9: (0.273569270380, 0.274278602502),
    10: (0.255194998248, 0.255683999731),
}
Q14_X4 = {
    6: (0.277795047007, 0.283352286502),
    7: (0.218380764585, 0.221097059709),
    8: (0.179700937594, 0.181210355243),
    9: (0.152565079288, 0.153488067191),
    10: (0.132501006284, 0.133108000452),
}

# 4. Present work: exact-rational kappa-free restricted L_max = 16 (D = 7..10)
Q16_XX = {
    7: (0.326447315735, 0.327145935794),
    8: (0.296551975673, 0.297091501870),
    9: (0.273573809661, 0.273904049945),
    10: (0.255198499706, 0.255418988064),
}
Q16_X4 = {
    7: (0.218503172692, 0.219593080499),
    8: (0.179736687139, 0.180487556854),
    9: (0.152586534972, 0.153017557807),
    10: (0.132518549301, 0.132784775973),
}

# Published large-N Monte Carlo: Kawahara, Nishimura & Takeuchi (arXiv:0710.2188)
KNT_XX = {6: (0.36764, 0.00016), 10: (0.255278, 0.000011)}
KNT_X4 = {6: (0.27868, 0.00005), 10: (0.13257, 0.00005)}


def widths(dmap, dims):
    return [dmap[d][1] - dmap[d][0] for d in dims]


def norm_pair(pair, ref):
    mid = 0.5 * (ref[0] + ref[1])
    half = 0.5 * (ref[1] - ref[0])
    return (pair[0] - mid) / half, (pair[1] - mid) / half


def main():
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9.0,
            "axes.titlesize": 10.5,
            "axes.labelsize": 9.5,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "legend.frameon": True,
            "legend.framealpha": 0.92,
            "legend.edgecolor": "#cccccc",
        }
    )

    c_t5 = "#6e7781"
    c_z14 = "#d97706"
    c_q14 = "#0d9488"
    c_q16 = "#1d4ed8"
    c_mc = "#dc2626"

    fig, axes = plt.subplots(2, 2, figsize=(11.2, 7.8), dpi=120)
    fig.subplots_adjust(
        left=0.075, right=0.975, top=0.775, bottom=0.08, wspace=0.22, hspace=0.35
    )

    fig.suptitle(
        "Bosonic D-Matrix Yang-Mills (IKKT) Bootstrap Bounds: Three-Column Narrowing (D = 6..10)",
        fontsize=12.5,
        fontweight="bold",
        y=0.968,
    )
    fig.text(
        0.5,
        0.928,
        "Li & Su (JHEP 12 (2026) 075, L_max=12) vs. Prior Release (zenodo.25772646, L_max=14, kappa<=50) "
        "vs. This Work (Exact-Q, Kappa-Free: D=6 at L_max=14; D=7..10 at L_max=16)",
        ha="center",
        fontsize=8.5,
        color="#374151",
    )

    # Top row: Interval widths on log scale
    for col, (title, t5, z14, q14, q16) in enumerate(
        [
            ("(a) <tr X^2> Certified Interval Widths", T5_XX, Z14_XX, Q14_XX, Q16_XX),
            ("(b) <tr X^4> Certified Interval Widths", T5_X4, Z14_X4, Q14_X4, Q16_X4),
        ]
    ):
        ax = axes[0, col]
        ax.set_title(title, fontweight="bold", pad=10)

        w_t5 = widths(t5, DIMS)
        w_z14 = widths(z14, DIMS)
        w_q14 = widths(q14, DIMS)
        dims16 = [7, 8, 9, 10]
        w_q16 = widths(q16, dims16)

        ax.plot(DIMS, w_t5, "o-", color=c_t5, lw=1.8, ms=6, label="Li & Su 2026 (L_max=12)")
        ax.plot(DIMS, w_z14, "s--", color=c_z14, lw=1.6, ms=5.5, label="zenodo.25772646 (L_max=14, kappa<=50)")
        ax.plot(DIMS, w_q14, "^-", color=c_q14, lw=1.8, ms=6, label="This work (L_max=14, exact-Q)")
        ax.plot(dims16, w_q16, "D-", color=c_q16, lw=2.2, ms=6.5, label="This work (L_max=16, exact-Q, D=7..10)")

        ax.set_yscale("log")
        ax.set_xticks(DIMS)
        ax.set_xticklabels([f"D={d}" for d in DIMS])
        ax.set_ylabel("Certified interval width (log scale)")
        ax.grid(True, which="major", ls=":", alpha=0.5)
        ax.set_xlim(5.55, 10.45)
        ymin = min(w_q16) * 0.24
        ymax = max(w_t5) * 1.95
        ax.set_ylim(ymin, ymax)

        # Annotate best narrowing ratio cleanly below the best point
        for d in DIMS:
            best_w = q16[d][1] - q16[d][0] if d in q16 else q14[d][1] - q14[d][0]
            ratio_t5 = (t5[d][1] - t5[d][0]) / best_w
            ratio_z = (z14[d][1] - z14[d][0]) / best_w
            col_txt = c_q16 if d in q16 else c_q14
            lbl = f"{ratio_t5:.2f}x\n({ratio_z:.2f}x)"
            ax.annotate(
                lbl,
                xy=(d, best_w),
                xytext=(0, -14),
                textcoords="offset points",
                ha="center",
                va="top",
                fontsize=7.6,
                fontweight="bold",
                color=col_txt,
            )

        ax.annotate(
            "D=6 stops\nat L_max=14",
            xy=(6.0, q14[6][1] - q14[6][0]),
            xytext=(0, -44),
            textcoords="offset points",
            ha="center",
            va="top",
            fontsize=7.2,
            style="italic",
            color="#4b5563",
        )
        if col == 0:
            ax.text(
                5.68,
                ymin * 1.25,
                "Ratio labels: vs Li & Su\n(parentheses: vs zenodo.25772646)",
                ha="left",
                va="bottom",
                fontsize=7.3,
                color="#374151",
                bbox=dict(boxstyle="round,pad=0.28", fc="#f9fafb", ec="#d1d5db", lw=0.7),
            )

    # Bottom row: Relative interval nesting inside Li & Su Table 5 [-1, +1]
    for col, (title, t5, z14, q14, q16, knt) in enumerate(
        [
            ("(c) <tr X^2> Nesting Relative to Li & Su Table 5", T5_XX, Z14_XX, Q14_XX, Q16_XX, KNT_XX),
            ("(d) <tr X^4> Nesting Relative to Li & Su Table 5", T5_X4, Z14_X4, Q14_X4, Q16_X4, KNT_X4),
        ]
    ):
        ax = axes[1, col]
        ax.set_title(title, fontweight="bold", pad=8)
        ax.axvspan(-1.0, 1.0, color="#f3f4f6", zorder=0)
        ax.axvline(-1.0, color=c_t5, ls="--", lw=1.0, alpha=0.8)
        ax.axvline(1.0, color=c_t5, ls="--", lw=1.0, alpha=0.8)
        ax.axvline(0.0, color="#d1d5db", ls=":", lw=0.9)

        y_positions = np.arange(len(DIMS))[::-1]
        for idx, d in enumerate(DIMS):
            yc = y_positions[idx]
            ref = t5[d]

            # zenodo.25772646 (upper row +0.20)
            zl, zh = norm_pair(z14[d], ref)
            ax.plot([zl, zh], [yc + 0.21, yc + 0.21], color=c_z14, lw=3.2, solid_capstyle="butt", zorder=3)
            ax.plot([zl, zh], [yc + 0.21, yc + 0.21], "|", color=c_z14, ms=7, mew=1.5, zorder=3)

            # This work L_max = 14 (middle row 0.0)
            ql, qh = norm_pair(q14[d], ref)
            ax.plot([ql, qh], [yc, yc], color=c_q14, lw=3.6, solid_capstyle="butt", zorder=4)
            ax.plot([ql, qh], [yc, yc], "|", color=c_q14, ms=7, mew=1.5, zorder=4)

            # This work L_max = 16 (lower row -0.21, D = 7..10 only)
            if d in q16:
                l16, h16 = norm_pair(q16[d], ref)
                ax.plot([l16, h16], [yc - 0.21, yc - 0.21], color=c_q16, lw=4.2, solid_capstyle="butt", zorder=5)
                ax.plot([l16, h16], [yc - 0.21, yc - 0.21], "|", color=c_q16, ms=8, mew=1.6, zorder=5)
            else:
                ax.text(
                    0.55,
                    yc - 0.21,
                    "L_max=14 max gauge-free",
                    va="center",
                    ha="left",
                    fontsize=7.2,
                    style="italic",
                    color="#4b5563",
                )

            # KNT 2007 large-N MC marker (D=6, 10)
            if d in knt:
                mc_val, mc_err = knt[d]
                m_c, _ = norm_pair((mc_val, mc_val), ref)
                m_e = mc_err / (0.5 * (ref[1] - ref[0]))
                y_mc = (yc - 0.21) if d in q16 else yc
                ax.errorbar(
                    m_c,
                    y_mc,
                    xerr=m_e,
                    fmt="o",
                    color=c_mc,
                    ms=4.2,
                    capsize=2.5,
                    elinewidth=1.2,
                    zorder=6,
                )

        ax.set_yticks(y_positions)
        ax.set_yticklabels([f"D = {d}" for d in DIMS])
        ax.set_xlim(-1.18, 1.24)
        ax.set_ylim(-0.55, len(DIMS) - 0.45)
        ax.set_xlabel("Position in Li & Su Table 5 interval ([-1, +1] = Table 5 endpoints)")
        ax.grid(True, axis="x", ls=":", alpha=0.4)

    # Unified clean legend below subtitle
    handles = [
        Line2D([0], [0], color=c_t5, lw=1.8, marker="o", ms=5.5, label="Li & Su 2026 (L_max=12, Table 5)"),
        Line2D([0], [0], color=c_z14, lw=2.2, ls="--", marker="s", ms=5.5, label="zenodo.25772646 (L_max=14, kappa<=50)"),
        Line2D([0], [0], color=c_q14, lw=2.4, marker="^", ms=5.5, label="This work (L_max=14, exact-Q)"),
        Line2D([0], [0], color=c_q16, lw=2.6, marker="D", ms=5.5, label="This work (L_max=16, exact-Q, D=7..10)"),
        Line2D([0], [0], color=c_mc, lw=0, marker="o", ms=5.0, label="KNT 2007 large-N MC (D=6, 10)"),
    ]
    fig.legend(
        handles=handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.902),
        ncol=3,
        fontsize=8.2,
        columnspacing=1.2,
        handlelength=2.2,
    )

    OUT_PNG.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_PNG, dpi=120)
    plt.close(fig)

    # Lossless/palette PNG optimization to keep repo figure crisp and <= 150 KB
    try:
        from PIL import Image

        im = Image.open(OUT_PNG).convert("RGB").quantize(colors=256, method=Image.Quantize.MEDIANCUT)
        im.save(OUT_PNG, format="PNG", optimize=True)
    except ImportError:
        pass

    sz = OUT_PNG.stat().st_size
    print(f"Wrote {OUT_PNG} ({sz} bytes, {sz/1024:.1f} KB)")


if __name__ == "__main__":
    main()
