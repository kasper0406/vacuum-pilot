"""Render the two independent studies directly from the saved numerical results."""
import csv
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter, ScalarFormatter
import numpy as np

OUT = Path(__file__).resolve().parent / "results"
INK, MUTED, GRID = "#122e40", "#47606f", "#dce6e9"
TEAL, ORANGE, VIOLET = "#00796d", "#bf4a1d", "#755199"
mpl.rcParams.update({
    "font.size": 10, "text.color": INK, "axes.labelcolor": MUTED,
    "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False,
    "axes.spines.right": False, "axes.spines.left": False, "axes.spines.bottom": False,
    "xtick.major.size": 0, "ytick.major.size": 0, "axes.axisbelow": True,
    "axes.labelpad": 7, "legend.frameon": False, "legend.fontsize": 9,
    "axes.titleweight": "bold", "axes.titlelocation": "left", "axes.titlepad": 12,
    "pdf.fonttype": 42,
})


def table(name):
    with (OUT / name).open() as f:
        return list(csv.DictReader(f))


def column(rows, key):
    return np.array([float(r[key]) for r in rows])


def canvas(title, caption):
    fig = plt.figure(figsize=(12, 6.8), facecolor="white")
    fig.text(.067, .90, title, size=21, weight="bold")
    fig.text(.067, .847, caption, size=11, color=MUTED)
    for y in (.80, .125):
        fig.add_artist(mpl.lines.Line2D([.067, .96], [y, y],
                       transform=fig.transFigure, color=GRID, lw=1.2))
    left = fig.add_axes([.09, .265, .39, .415])
    right = fig.add_axes([.582, .265, .365, .415])
    for ax in (left, right):
        ax.grid(axis="y", color=GRID)
    return fig, left, right


def finish(fig, name, note, source):
    fig.text(.067, .073, note, weight="bold", size=10)
    fig.text(.067, .033, source, color=MUTED, size=9)
    fig.savefig(OUT / (name + ".png"), dpi=160)
    fig.savefig(OUT / (name + ".pdf"))
    plt.close(fig)


def detector():
    fig, a, b = canvas("A binary fit can also subtract a log chirp",
                       "One known merger and 30 finite software signals, all tested with the same two-detector binary fit.")
    rows = [r for r in table("binary_trace.csv") if r["event"] == "GW150914" and r["case"] == "full"]
    x = column(rows, "start_s")
    a.set_title("GW150914  /  Log-chirp score")
    a.set(xlim=(16., 17.), ylim=(0, 14), xlabel="Seconds from GPS 1126259446",
          ylabel="Coincidence score")
    a.axhline(column(table("binary.csv"), "before_off")[0], ls="--", color=MUTED, lw=1)
    for key, name, color in (("before", "Original strain", ORANGE), ("after", "After subtraction", TEAL)):
        y = column(rows, key)
        a.stairs(y, np.append(x, x[-1]+1/64), color=color, label=name, lw=1.7)
        sl = np.flatnonzero((x >= 16) & (x < 17))
        i = sl[np.argmax(y[sl])]
        a.text(x[i]+1/128, y[i]+.55, f"{y[i]:.2f}", ha="center", weight="bold", color=color)
    a.text(16.01, 4.3, "Off-source maximum", color=MUTED, size=9)
    a.legend(loc="upper left", handlelength=1.3, borderaxespad=0)
    rows = [r for r in table("injections.csv") if r["signal"].startswith("log_")]
    b.set_title("Synthetic log chirps  /  No added noise")
    b.set(xlim=(1.1, 10.25), ylim=(0, 1.03), xticks=[1.5, 2, 3, 4, 5, 6, 7, 8, 9, 10],
          xlabel="Log-chirp parameter a", ylabel="Weighted power removed")
    b.yaxis.set_major_formatter(PercentFormatter(1))
    b.xaxis.set_major_formatter("{x:g}")
    for beta, color, marker in ((-.5, VIOLET, "^"), (0., TEAL, "o"), (.5, ORANGE, "s")):
        data = [r for r in rows if float(r["signal"].split("_")[2]) == beta]
        x = [float(r["signal"].split("_")[1]) for r in data]
        y = column(data, "noiseless_power_removed")
        b.plot(x, y, marker=marker, lw=1.5, ms=5, label=f"β = {beta:g}", color=color)
        if beta == 0:
            b.text(2.28, y[1]+.01, f"{y[1]:.1%}", weight="bold", color=TEAL)
    b.legend(loc="upper right", ncol=1)
    finish(fig, "detector", "At a = 2 and β = 0, the binary fit removes most of the synthetic signal. A lower score alone cannot identify the source.",
           "LOSC tutorial strain and template  •  32–400 Hz  •  Left panel shows maxima in 1/64 s bins  •  25 s off source, no calibrated significance")


def physics():
    fig, a, b = canvas("Light crosses a focus in a rotating vacuum wave",
                       "A point-source beam in a finite plane pulse and a separate curvature check for two colliding packets.")
    data = np.genfromtxt(OUT / "pulse_trace.csv", delimiter=",", names=True)
    a.set_title("Rotating pulse  /  Signed displacement")
    a.set(xlim=(0, 8), ylim=(-1.95, 2.3), xlabel="Affine parameter u", ylabel="Screen component D₁₁")
    a.axhline(0, color=MUTED, lw=.85)
    a.axvline(float(table("pulse.csv")[-1]["focus_limit"]), ymax=.87, color=MUTED, lw=.9, ls=":")
    a.text(4.62, .77, "Averaged focus\nu ≈ 4.479", color=MUTED, size=9)
    for field, label, c, lw, ls in (("D11_16", "ω = 16", ORANGE, 1.3, "-"),
                                     ("D11_64", "ω = 64", TEAL, 1., "-"),
                                     ("limit", "Averaged", INK, 1.5, "--")):
        a.plot(data["u"], data[field], label=label, color=c, lw=lw, ls=ls)
    a.legend(loc="upper left", ncol=3, borderaxespad=0)
    b.set_title("Collision  /  Curvature disagreement")
    for case, label, c, m in (("same", "Same sign", TEAL, "o"),
                               ("opposite", "Opposite signs", ORANGE, "+"), ("KP", "Khan–Penrose", VIOLET, "s")):
        block = [r for r in table("curvature.csv") if r["case"] == case]
        b.loglog(column(block, "n"), column(block, "scaled_max_diff"), color=c,
                 marker=m, ms=7, mew=1.5, fillstyle="none", lw=1.5,
                 ls="--" if case == "opposite" else "-", label=label)
    b.set(xlim=(145, 1420), ylim=(1e-5, .10), xlabel="Grid intervals per null direction",
          ylabel="Maximum difference / maximum |$K_{\\mathrm{full}}$|")
    b.set_xticks([160, 320, 640, 1280])
    b.xaxis.set_major_formatter(ScalarFormatter())
    b.minorticks_off()
    b.legend(loc="lower left", borderaxespad=0)
    finish(fig, "physics", "Both crossings approach the averaged focus. The curvature discrepancy falls about fourfold per mesh doubling.",
           "Dimensionless units  •  Full metric vs. warped product on 361 fixed interior points per grid  •  These plane geometries do not predict detector strain.")


if __name__ == "__main__":
    detector()
    physics()
