#!/usr/bin/env python3
"""Compare a simulated infected trajectory with simulated wastewater measurements.

Plots the infected population size as a line and the daily wastewater concentrations
as x markers, and prints the correlation between the two.

Usage:
    python plot_infected_vs_wastewater.py [infected_I.csv] [measurements.csv] [-o out.png] [--show]
                                          [--sequencing-delay DAYS]

Input formats
    infected_I.csv     columns: date, size           (one row per event, irregular timestamps)
    measurements.csv   columns: date, concentration  (one row per day)

How the correlation is computed
    The infected file is event-level, so it is turned into a step function (the count stays
    constant until the next event). It is read off at each measurement timestamp, which gives
    one (infected, concentration) pair per measurement day. Only days covered by both files
    are used.

Sequencing delay
    --sequencing-delay D (days, default 14): the dates in the measurements file are D days
    earlier than the days the concentrations actually describe, i.e. the concentration
    listed for day x reflects the infected population on day x + D. Each measurement is
    therefore moved forward by D days (it is plotted on, and correlated with, the day it
    describes). With D = 14 the first measurement (2001-12-18) lands on 2002-01-01.
    Use 0 for no shift. A negative value shifts the other way (a negative number needs the
    form --sequencing-delay=-14).
"""
import argparse

import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FuncFormatter
import pandas as pd
from scipy import stats

BLUE, ORANGE = "#257de0", "#f47230"
INK, INK_MUTED, GRID = "#191919", "#666666", "#e6e6e6"


def load(infected_path, measurements_path):
    inf = pd.read_csv(infected_path, parse_dates=["date"]).set_index("date")["size"]
    inf = inf[~inf.index.duplicated(keep="last")].sort_index()
    meas = pd.read_csv(measurements_path, parse_dates=["date"]).set_index("date")["concentration"]

    # The supplied infected file ends with a row that drops from ~25,600 to 0 in one step,
    # while every other step is +/-1. That looks like an end-of-run artefact, so drop it.
    if len(inf) > 1 and inf.iloc[-1] == 0 and inf.iloc[-2] > 1:
        print(f"Note: dropped final infected row ({inf.index[-1]}): {inf.iloc[-2]:.0f} -> 0 in one step")
        inf = inf.iloc[:-1]
    return inf, meas


def infected_at(inf, times):
    """Infected count at each timestamp = value of the last event at or before it."""
    return inf.reindex(inf.index.union(times)).ffill().reindex(times)


def correlations(inf, meas):
    pairs = pd.DataFrame({"infected": infected_at(inf, meas.index), "conc": meas}).dropna()
    positive = pairs[(pairs.infected > 0) & (pairs.conc > 0)]
    return {
        "n": len(pairs),
        "pearson": stats.pearsonr(pairs.infected, pairs.conc)[0],
        "pearson_log": stats.pearsonr(np.log10(positive.infected), np.log10(positive.conc))[0],
        "spearman": stats.spearmanr(pairs.infected, pairs.conc)[0],
    }


N_STEPS = 5  # equal steps on each y axis of the linear panel


def nice_top(vmax):
    """Round axis top (>= vmax plus 3% headroom) made of N_STEPS equal, round-numbered steps."""
    raw = vmax * 1.03 / N_STEPS
    mag = 10 ** np.floor(np.log10(raw))
    step = next(m * mag for m in (1, 2, 2.5, 3, 4, 5, 6, 8, 10) if m * mag >= raw)
    return step * N_STEPS, step


def plot(inf, meas, corr, out_path, delay=0, show=False):
    shift_note = f", dates shifted {delay:+d} d" if delay else ""
    fig, axes = plt.subplots(2, 1, figsize=(11, 8.5), sharex=True, dpi=150)
    # Plain figure text (not suptitle) so tight_layout does not reserve extra space for it.
    fig.text(0.07, 0.968, "Simulated wastewater concentration vs. infected population",
             ha="left", fontsize=14, color=INK)
    fig.text(0.07, 0.938,
             f"Pearson r = {corr['pearson']:.3f}   |   Pearson r on log10 values = {corr['pearson_log']:.3f}   |   "
             f"Spearman ρ = {corr['spearman']:.3f}   |   n = {corr['n']} days with both",
             ha="left", fontsize=10, color=INK_MUTED)

    twins = []
    for ax, scale, title in zip(axes, ["linear", "log"], ["Linear scale", "Log scale (shows the early phase)"]):
        ax2 = ax.twinx()  # concentration gets its own axis on the right
        twins.append(ax2)
        ax.step(inf.index, inf.values, where="post", color=BLUE, lw=1.2,
                label="Infected individuals (event-level, left axis)")
        ax2.plot(meas.index, meas.values, linestyle="none", marker="x", ms=6, mew=1.3, color=ORANGE,
                 label=f"Wastewater concentration (daily{shift_note}, right axis)")

        if scale == "log":
            # Same decades on both axes, so slopes and the offset between the series stay readable.
            both = np.concatenate([inf[inf > 0].values, meas[meas > 0].values])
            lo, hi = 10 ** np.floor(np.log10(both.min())), 10 ** np.ceil(np.log10(both.max()))
            for a in (ax, ax2):
                a.set_yscale("log")
                a.set_ylim(lo, hi)
        else:
            # Each axis is scaled to its own series, with the same number of equal steps so the
            # gridlines (drawn from the left axis) line up with the ticks on both sides.
            for a, vmax in ((ax, inf.max()), (ax2, meas.max())):
                top, step = nice_top(vmax)
                a.set_ylim(-0.03 * top, top)
                a.set_yticks(np.arange(0, N_STEPS + 1) * step)
                a.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:,.0f}"))

        ax.set_title(title, loc="left", fontsize=10, color=INK_MUTED)
        ax.set_ylabel("Infected individuals (count)", color=INK_MUTED, fontsize=9)
        ax2.set_ylabel("Wastewater concentration (a.u.)", color=INK_MUTED, fontsize=9)
        ax.grid(True, color=GRID, lw=0.8)
        ax.set_axisbelow(True)
        ax.tick_params(axis="x", colors=INK_MUTED, labelsize=9)
        # Colour the spine and tick marks (not the text) to show which axis belongs to which series.
        for a, colour, side in ((ax, BLUE, "left"), (ax2, ORANGE, "right")):
            a.tick_params(axis="y", color=colour, labelcolor=INK_MUTED, labelsize=9)
            for s in ("top", "left", "right", "bottom"):
                a.spines[s].set_visible(s == side or (a is ax and s == "bottom"))
            a.spines[side].set_color(colour)
            a.spines[side].set_linewidth(1.2)
        ax.spines["bottom"].set_color(GRID)

    h1, l1 = axes[0].get_legend_handles_labels()
    h2, l2 = twins[0].get_legend_handles_labels()
    twins[0].legend(h1 + h2, l1 + l2, loc="upper left", frameon=False, fontsize=9, labelcolor=INK)
    axes[1].xaxis.set_major_locator(mdates.MonthLocator())
    axes[1].xaxis.set_major_formatter(mdates.DateFormatter("%b %Y"))
    fig.tight_layout(rect=(0.02, 0, 1, 0.92))
    fig.savefig(out_path, facecolor="white")
    print(f"Saved {out_path}")
    if show:
        plt.show()


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("infected", nargs="?", default="infected_I.csv")
    p.add_argument("measurements", nargs="?", default="measurements.csv")
    p.add_argument("-o", "--out", default="infected_vs_wastewater.png")
    p.add_argument("--sequencing-delay", type=int, default=0, metavar="DAYS",
                   help="dates in the measurements file are DAYS days earlier than the days they "
                        "describe (concentration listed for day x reflects the infected population "
                        "on day x + DAYS), so measurements are moved forward by DAYS days (default: 14)")
    p.add_argument("--show", action="store_true", help="also open an interactive window")
    args = p.parse_args()

    inf, meas = load(args.infected, args.measurements)
    print(f"Measurements: {meas.index.min().date()} -> {meas.index.max().date()}  ({len(meas)} days, as in file)")
    meas = meas.copy()
    meas.index = meas.index + pd.Timedelta(days=args.sequencing_delay)
    corr = correlations(inf, meas)
    print(f"Sequencing delay: {args.sequencing_delay} days -> measurements now cover "
          f"{meas.index.min().date()} -> {meas.index.max().date()}")
    print(f"Infected:     {inf.index.min()} -> {inf.index.max()}  ({len(inf)} events)")
    print(f"Days with both: {corr['n']}")
    print(f"Pearson r (raw):          {corr['pearson']:.4f}")
    print(f"Pearson r (log10 values): {corr['pearson_log']:.4f}")
    print(f"Spearman rho:             {corr['spearman']:.4f}")
    plot(inf, meas, corr, args.out, args.sequencing_delay, args.show)


if __name__ == "__main__":
    main()
