#!/usr/bin/env python3
"""Compare a simulated infected trajectory with simulated wastewater measurements.

Plots the infected population size as a line and the daily wastewater concentrations
as x markers against time (in years since the start of the simulation), and prints the
correlation between the two.

Usage:
    python plot_infected_vs_wastewater.py [infected_I.csv] [measurements.csv] [-o out.png] [--show]

Input formats
    infected_I.csv     columns: time, size           (one row per event, irregular times)
    measurements.csv   columns: time, concentration  (one row per day)
    `time` is the time since the start of the simulation in years (1.0 = one simulated year).

How the correlation is computed
    The infected file is event-level, so it is turned into a step function (the count stays
    constant until the next event). It is read off at each measurement time, which gives
    one (infected, concentration) pair per measurement. Only measurements that fall inside
    the infected series are used. Times are used exactly as they appear in the files.
"""
import argparse

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FuncFormatter
import pandas as pd
from scipy import stats

TIME_TOL = 1e-9  # years (~30 ms): keeps float rounding from dropping a measurement that
                 # falls exactly on an infected event time

BLUE, ORANGE = "#257de0", "#f47230"
INK, INK_MUTED, GRID = "#191919", "#666666", "#e6e6e6"


def read_series(path, value_col):
    df = pd.read_csv(path)
    if "time" not in df.columns or value_col not in df.columns:
        raise SystemExit(f"{path}: expected columns 'time' and '{value_col}', found {list(df.columns)}")
    s = df.set_index("time")[value_col]
    return s[~s.index.duplicated(keep="last")].sort_index()


def load(infected_path, measurements_path):
    inf = read_series(infected_path, "size")
    meas = read_series(measurements_path, "concentration")

    # The supplied infected file ends with a row that drops from ~25,600 to 0 in one step,
    # while every other step is +/-1. That looks like an end-of-run artefact, so drop it.
    if len(inf) > 1 and inf.iloc[-1] == 0 and inf.iloc[-2] > 1:
        print(f"Note: dropped final infected row (t = {inf.index[-1]:.4f}): {inf.iloc[-2]:.0f} -> 0 in one step")
        inf = inf.iloc[:-1]
    return inf, meas


def infected_at(inf, times):
    """Infected count at each time = value of the last event at or before it (NaN before the first)."""
    pos = np.searchsorted(inf.index.values, np.asarray(times) + TIME_TOL, side="right") - 1
    return np.where(pos >= 0, inf.values[np.clip(pos, 0, None)], np.nan)


def correlations(inf, meas):
    pairs = pd.DataFrame({"infected": infected_at(inf, meas.index.values), "conc": meas.values}).dropna()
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


def plot(inf, meas, corr, out_path, show=False):
    fig, axes = plt.subplots(2, 1, figsize=(11, 8.5), sharex=True, dpi=150)
    # Plain figure text (not suptitle) so tight_layout does not reserve extra space for it.
    fig.text(0.07, 0.968, "Simulated wastewater concentration vs. infected population",
             ha="left", fontsize=14, color=INK)
    fig.text(0.07, 0.938,
             f"Pearson r = {corr['pearson']:.3f}   |   Pearson r on log10 values = {corr['pearson_log']:.3f}   |   "
             f"Spearman ρ = {corr['spearman']:.3f}   |   n = {corr['n']} measurements with both",
             ha="left", fontsize=10, color=INK_MUTED)

    twins = []
    for ax, scale, title in zip(axes, ["linear", "log"], ["Linear scale", "Log scale (shows the early phase)"]):
        ax2 = ax.twinx()  # concentration gets its own axis on the right
        twins.append(ax2)
        ax.step(inf.index, inf.values, where="post", color=BLUE, lw=1.2,
                label="Infected individuals (event-level, left axis)")
        ax2.plot(meas.index, meas.values, linestyle="none", marker="x", ms=6, mew=1.3, color=ORANGE,
                 label="Wastewater concentration (daily, right axis)")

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
    axes[1].set_xlabel("Time since start of simulation (years)", color=INK_MUTED, fontsize=9)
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
    p.add_argument("--show", action="store_true", help="also open an interactive window")
    args = p.parse_args()

    inf, meas = load(args.infected, args.measurements)
    corr = correlations(inf, meas)
    print(f"Infected:     t = {inf.index.min():.4f} -> {inf.index.max():.4f} years  ({len(inf)} events)")
    print(f"Measurements: t = {meas.index.min():.4f} -> {meas.index.max():.4f} years  ({len(meas)} measurements)")
    print(f"Measurements with both: {corr['n']}")
    print(f"Pearson r (raw):          {corr['pearson']:.4f}")
    print(f"Pearson r (log10 values): {corr['pearson_log']:.4f}")
    print(f"Spearman rho:             {corr['spearman']:.4f}")
    plot(inf, meas, corr, args.out, args.show)


if __name__ == "__main__":
    main()