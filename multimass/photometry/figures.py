"""Make the three reading figures from the archived tables, without images."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter, ScalarFormatter
import numpy as np

from profiles import HERE, read, EDGES, LABELS

INK = "#152b44"
MUTED = "#476076"
BLUE = "#2365a1"
TEAL = "#087e72"
RUST = "#ba512b"
PALETTE = [BLUE, TEAL, RUST]
plt.rcParams.update(
    {
        "font.size": 10,
        "text.color": INK,
        "axes.labelcolor": MUTED,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#a4b4bf",
        "xtick.color": MUTED,
        "ytick.color": MUTED,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "axes.titlepad": 13,
        "axes.titlesize": 12,
        "legend.frameon": False,
        "legend.fontsize": 9.5,
    }
)


def canvas(title, subtitle, split=0.5):
    fig = plt.figure(figsize=(11, 5.5))
    fig.text(0.066, 0.929, title, fontsize=17, weight="bold")
    fig.text(0.067, 0.875, subtitle, fontsize=10.8, color=MUTED)
    axes = [
        fig.add_axes([0.075, 0.19, split - 0.132, 0.545]),
        fig.add_axes([split + 0.077, 0.19, 0.875 - split, 0.545]),
    ]
    for ax in axes:
        ax.grid(axis="y", color="#e1e8ec", lw=0.7)
        ax.set_axisbelow(True)
    return fig, *axes


def export(fig, name, note):
    fig.text(0.067, 0.038, note, fontsize=9.3, color=MUTED)
    fig.savefig(HERE / name, dpi=160)
    plt.close(fig)


def mass_scale():
    fig, a, b = canvas(
        "Which stars have measured motions?",
        "NGC 3201    /    The deep Hubble images reach much lower stellar masses than either motion sample.",
        0.445,
    )
    a.set_title("Hubble colour and brightness")
    h = read("hugs_masses.csv.gz")
    seq = read("sequence.csv")
    a.scatter(h["colour"], h["fitted_mag"], s=2, alpha=0.18, c=BLUE, linewidths=0)
    a.plot(seq["empirical_colour"], seq["F606W"], lw=1.6, color=INK)
    for mass in EDGES:
        m = np.interp(mass, seq["mass_msun"][::-1], seq["F606W"][::-1])
        c = np.interp(m, seq["F606W"], seq["empirical_colour"])
        a.plot(c, m, "o", mec="white", ms=7, color=RUST)
        a.text(
            c + 0.095,
            m - 0.22,
            f"{mass:.3f} " + r"$M_\odot$",
            color=INK,
            fontsize=9,
            weight="bold",
            bbox=dict(facecolor="white", edgecolor="none", pad=1, alpha=0.90),
        )
    a.set(
        xlim=(0.46, 2.03),
        ylim=(24.65, 16.25),
        xlabel="Colour  (F606W − F814W)",
        ylabel="F606W magnitude   ·   brighter at top",
    )
    b.set_title("Estimated mass of the primary star")
    b.grid(axis="y", visible=False)
    b.grid(axis="x", color="#e1e8ec", lw=0.7)
    labels = [
        "Hubble  ·  bright",
        "Gaia  ·  bright",
        "Hubble  ·  faint",
        "Gaia  ·  faint",
        "Deep Hubble",
    ]
    data = [read(n + "_masses.csv.gz") for n in ("hacks", "gaia")] + [h]
    for i, (index, bright) in enumerate(
        [(0, True), (1, True), (0, False), (1, False), (2, None)]
    ):
        s = data[index]
        use = s["usable"] == 1
        if bright is not None:
            use &= (s["observed_mag"] <= 18) == bright
        lo, med, hi = np.percentile(s["primary"][use], [10, 50, 90])
        col = [RUST, BLUE, TEAL][i // 2]
        b.plot([lo, hi], [i, i], lw=4, c=col, solid_capstyle="round")
        b.scatter(med, i, color=col, edgecolor="white", zorder=4, s=90)
        b.text(
            0.86, i, f"{med:.3f}", va="center", color=col, fontsize=10, weight="bold"
        )
    for i, old in [(0, 0.80), (2, 0.65)]:
        b.plot([old, old], [i - 0.4, i + 1.4], ls="--", color=MUTED, lw=1.15)
        b.text(
            old - 0.014,
            i + 0.5,
            f"Old {old:.2f}",
            color=MUTED,
            ha="right",
            va="center",
            fontsize=9,
        )
    b.set(
        yticks=range(5),
        yticklabels=labels,
        xlim=(0.19, 0.938),
        ylim=(4.65, -0.6),
        xlabel="Present mass in solar masses",
        xticks=[0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8],
    )
    export(
        fig,
        "mass_scale.png",
        "Bars span the middle 80% of usable stars. Dots show medians. The three catalogues overlap. Bright and faint split at magnitude 18 in each band.",
    )


def published():
    fig, a, b = canvas(
        "Heavier stars are more common towards the centre",
        "NGC 3201    /    Published Hubble counts, corrected for missed stars and the area covered by each field.",
        0.512,
    )
    a.set_title("Stars per square arcminute")
    b.set_title("Heavier stars per 100 lighter stars")
    p = read("corrected_profiles.csv")
    x = p["mean_arcmin"]
    for ax in [a, b]:
        ax.axvspan(2.0, 3.667, color="#eef2f4", zorder=-2)
        ax.text(
            2.83,
            0.49,
            "No field",
            color=MUTED,
            ha="center",
            va="center",
            transform=ax.get_xaxis_transform(),
            rotation=90,
            fontsize=9,
        )
        ax.set(
            xlim=(-0.07, 8.48), xlabel="Projected radius  (arcminutes)", xticks=range(9)
        )
    for j, (label, colour) in enumerate(zip(LABELS, PALETTE)):
        value = p[label + "_per_arcmin2"]
        name = f"{EDGES[j]:.3f}–{EDGES[j + 1]:.3f} " + r"$M_\odot$"
        for k, use in enumerate([x < 2, x > 3]):
            a.errorbar(
                x[use],
                value[use],
                yerr=p[label + "_error_per_arcmin2"][use],
                color=colour,
                fmt=["o-", "s-", "^-"][j],
                lw=1.5,
                ms=5,
                label=name if k == 0 else None,
            )
    a.set_yscale("log")
    a.set_ylim(16, 1750)
    a.set_yticks([20, 50, 100, 200, 500, 1000])
    a.yaxis.set_major_formatter(ScalarFormatter())
    a.legend(loc="upper right", handlelength=1.7)
    r = 100 * p["ratio_high_low"]
    for i in range(len(p)):
        col = RUST if x[i] < 2 else BLUE
        b.hlines(r[i], p["inner_arcmin"][i], p["outer_arcmin"][i], color=col, lw=2.3)
        b.errorbar(
            x[i],
            r[i],
            yerr=r[i] * p["se_log_ratio"][i],
            color=col,
            fmt="o",
            ms=6,
            capsize=3,
            markeredgecolor="white",
            markeredgewidth=1.0,
        )
    b.set_ylim(10, 87)
    pooled = read("published_contrasts.csv")
    result = pooled[pooled["regions"] == "central_vs_outer"][0]
    for height, title, key, colour in [
        (73, "Inside 1.5′", "inside_ratio", RUST),
        (54, "Outer fields", "outside_ratio", BLUE),
    ]:
        b.text(3.98, height, title, color=colour, fontsize=10)
        b.text(
            3.98,
            height - 8,
            f"{100 * result[key]:.0f} per 100",
            color=colour,
            weight="bold",
            fontsize=13,
        )
    export(
        fig,
        "profiles.png",
        "The ratio compares the highest and lowest mass ranges. Horizontal lines span the rings. Vertical bars show illustrative counting errors only.",
    )


def image_check():
    fig, a, b = canvas(
        "How crowding changes the count",
        "NGC 3201    /    We added stars to Hubble images one at a time, then checked which ones passed our selection.",
    )
    a.set_title("Fraction of planted stars recovered")
    d = read("recovery.csv")
    for l, h, color, marker in [
        (0, 6, RUST, "o"),
        (20, 40, TEAL, "s"),
        (60, 90, BLUE, "^"),
    ]:
        q = d[(d["inner_arcsec"] == l) & (d["group"] != "guard")]
        a.plot(
            (q["bright"] + q["faint"]) / 2,
            q["fraction_kept"],
            marker + "-",
            color=color,
            ms=4,
            lw=1.5,
            label=f"{l}–{h} arcsec",
        )
    a.set(
        xlim=(18.2, 23.28),
        ylim=(0.40, 1.02),
        xlabel="F606W magnitude   ·   fainter to the right",
    )
    a.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    a.legend(loc="lower left")
    b.set_title("Heavier stars per 100 lighter stars")
    d = read("image_profiles.csv")
    row = read("image_contrasts.csv")[:2]
    x = np.arange(len(d))
    b.plot(
        x - 0.09,
        d["raw_ratio"] * 100,
        "o",
        mfc="white",
        mec=MUTED,
        mew=1.7,
        label="As counted",
        ms=6,
    )
    value = d["ratio"]
    b.errorbar(
        x + 0.09,
        value * 100,
        yerr=100 * np.array([value - d["ratio_p025"], d["ratio_p975"] - value]),
        color=TEAL,
        fmt="o",
        capsize=3,
        ms=6,
        label="Corrected",
    )
    labels = [f"{l:.0f}–{h:.0f}" for l, h in zip(d["inner_arcsec"], d["outer_arcsec"])]
    b.set(
        xticks=x,
        xticklabels=labels,
        xlabel="Projected radius  (arcseconds)",
        xlim=(-0.48, 4.48),
    )
    b.legend(loc="upper right")
    raw, adjusted = row["ratio_of_ratios"]
    export(
        fig,
        "recovery.png",
        f"Comparing 0–40 with 40–90 arcsec, the inner-to-outer contrast changes from {raw:.2f} to {adjusted:.2f}. Bars span 95% of count and injection resamples.",
    )


if __name__ == "__main__":
    mass_scale()
    published()
    image_check()
