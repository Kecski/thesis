#!/usr/bin/env python3
"""Plot a normal distribution with a given mean and standard deviation,
optionally truncated from below.

With --lower L the density is exactly 0 for x < L and is renormalised so that
the area over x >= L is 1 (a truncated normal). Use e.g. --lower 0 for a
variable that cannot be negative. Note that --mean and --sd are then the
parameters of the underlying normal; the mean of the truncated distribution is
larger than --mean and is drawn as well.

The x-axis covers the central 99.9% of the plotted distribution, so the plot
stays focused on the meaningful part even for very large means.

Vertical lines (mean etc.) are off by default; add --show-lines to draw them.

Usage:
    python plot_normal.py --mean 0 --sd 1
    python plot_normal.py --mean 100 --sd 15 --out normal.png
    python plot_normal.py --mean 2 --sd 3 --lower 0
    python plot_normal.py --mean 1 --sd 0.1 --lower 0 --show-lines
"""
import argparse

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FuncFormatter
from scipy import stats


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--mean", type=float, default=0.0, help="mean of the underlying normal (default: 0)")
    parser.add_argument("--sd", type=float, default=1.0, help="standard deviation (default: 1)")
    parser.add_argument("--lower", type=float, default=None,
                        help="only put density at x >= LOWER (e.g. 0 for non-negative variables); "
                             "default: no truncation")
    parser.add_argument("--title", type=str, default="Informative prior", help="plot title (default: Informative prior)")
    parser.add_argument("--xlabel", type=str, default=r"$R_t$", help="x-axis label (default: R_t, rendered with a subscript)")
    parser.add_argument("--show-lines", action="store_true",
                        help="draw vertical lines (mean, and with --lower also the lower bound and the "
                             "truncated mean); off by default")
    parser.add_argument("--out", type=str, default=None, help="save figure to this path instead of showing it")
    args = parser.parse_args()

    if args.sd <= 0:
        parser.error("--sd must be positive")

    truncated = args.lower is not None
    if truncated:
        # scipy's truncnorm takes the bounds in standard-deviation units
        a = (args.lower - args.mean) / args.sd
        dist = stats.truncnorm(a=a, b=np.inf, loc=args.mean, scale=args.sd)
    else:
        dist = stats.norm(loc=args.mean, scale=args.sd)

    # Central 99.9% of the plotted distribution, plus a small margin
    q_lo, q_hi = dist.ppf([0.0005, 0.9995])
    pad = 0.05 * (q_hi - q_lo)
    x_lo, x_hi = q_lo - pad, q_hi + pad
    x = np.linspace(x_lo, x_hi, 1000)
    if truncated and x_lo < args.lower < x_hi:
        # The cut-off lies inside the plotted range: include it exactly so the
        # jump from 0 is drawn cleanly. (If it lies outside the range, it is
        # not added, so it can never stretch the axis away from the mass.)
        x = np.union1d(x, [args.lower - 1e-9 * (x_hi - x_lo), args.lower])
    y = dist.pdf(x)  # exactly 0 below the lower bound

    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.plot(x, y, color="#d62728", lw=2,
            label="Truncated normal PDF" if truncated else "Normal PDF")
    ax.fill_between(x, y, color="#d62728", alpha=0.12)

    if args.show_lines:
        if truncated:
            if x_lo < args.lower < x_hi:
                ax.axvline(args.lower, color="#7a7a7a", lw=1.5, ls=":", label=f"Lower bound = {args.lower:.10g}")
            ax.axvline(args.mean, color="#7a7a7a", lw=1.5, ls="-.",
                       label=f"Mean = {args.mean:.10g}")
            # ax.axvline(dist.mean(), color="#1a1a1a", lw=2, ls="--",
            #            label=f"Mean of truncated distribution = {dist.mean():.10g}")
        else:
            ax.axvline(args.mean, color="#1a1a1a", lw=2, ls="--", label=f"Mean = {args.mean:.10g}")

    ax.set_xlim(x[0], x[-1])
    ax.set_ylim(bottom=0)
    ax.set_xlabel(args.xlabel)
    ax.set_ylabel("Probability density")
    ax.set_title(args.title)
    ax.spines[["top", "right"]].set_visible(False)

    # For large x values, label ticks with enough digits to tell them apart
    # instead of matplotlib's hard-to-read offset notation.
    x_big = max(abs(x[0]), abs(x[-1]))
    if x_big >= 1e6:
        def fmt(val, _pos):
            ticks = ax.get_xticks()
            step = np.min(np.diff(ticks)) if len(ticks) > 1 else x_big
            decimals = max(0, int(np.ceil(np.log10(x_big / step))))
            return f"{val:.{decimals}e}"
        ax.xaxis.set_major_formatter(FuncFormatter(fmt))

    # Legend only when vertical lines are shown; placed below the axes so it
    # never covers the curve
    if args.show_lines:
        ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=2)
    fig.tight_layout()

    if args.out:
        fig.savefig(args.out, dpi=150, bbox_inches="tight")
        print(f"Saved {args.out}")
    else:
        plt.show()


if __name__ == "__main__":
    main()
