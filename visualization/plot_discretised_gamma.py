#!/usr/bin/env python3
"""Discretized gamma distribution with a given mean and standard deviation,
truncated at a maximum day (the probability is exactly 0 after that day).

The gamma parameters are obtained from the mean m and standard deviation s:
    shape = (m / s)^2
    scale = s^2 / m

Day d (d = 0, 1, ..., max_day) gets the probability mass of the continuous
gamma that rounds to d, i.e. the interval [d - 0.5, d + 0.5):
    p[d] = F(d + 0.5) - F(d - 0.5)        (F = 0 for negative arguments)
This keeps the mean of the discretized distribution close to the requested one.
The masses are then renormalised so that they sum to 1 over days 0..max_day,
i.e. each value is the proportion of the total load that falls on that day.

Usage:
    python discretized_gamma.py --mean 5 --std 2 --max-day 14
    python discretized_gamma.py --mean 5 --std 2 --max-day 14 --out dist.png

As a module:
    from discretized_gamma import discretized_gamma
    days, proportion = discretized_gamma(mean=5, std=2, max_day=14)
"""
import argparse

import matplotlib.pyplot as plt
import numpy as np
from scipy import stats


def discretized_gamma(mean, std, max_day):
    """Return (days, proportion) for a truncated, discretized gamma distribution.

    days       : integer array 0, 1, ..., max_day
    proportion : array of the same length that sums to 1
    """
    if mean <= 0 or std <= 0:
        raise ValueError("mean and std must both be positive")
    if int(max_day) != max_day or max_day < 0:
        raise ValueError("max_day must be a non-negative integer")
    max_day = int(max_day)

    shape = (mean / std) ** 2
    scale = std ** 2 / mean
    dist = stats.gamma(a=shape, scale=scale)

    days = np.arange(max_day + 1)
    # Probability mass of each one-day bin [d - 0.5, d + 0.5); the first bin is
    # effectively [0, 0.5) because the gamma has no mass below 0.
    edges = np.arange(max_day + 2) - 0.5
    mass = np.diff(dist.cdf(edges))

    total = mass.sum()
    if total <= 0:
        raise ValueError("no probability mass within the first max_day + 1 days; "
                         "increase max_day or decrease the mean")
    return days, mass / total  # renormalise: truncated tail is redistributed


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--mean", type=float, default=5.0, help="mean of the gamma distribution (default: 5)")
    parser.add_argument("--std", type=float, default=2.0, help="standard deviation (default: 2)")
    parser.add_argument("--max-day", type=int, default=14,
                        help="last day with non-zero probability; 0 afterwards (default: 14)")
    parser.add_argument("--out", type=str, default=None, help="save figure to this path instead of showing it")
    args = parser.parse_args()

    try:
        days, proportion = discretized_gamma(args.mean, args.std, args.max_day)
    except ValueError as e:
        parser.error(str(e))

    # Summary of what was actually produced (truncation/discretization shift these a little)
    disc_mean = np.sum(days * proportion)
    disc_std = np.sqrt(np.sum((days - disc_mean) ** 2 * proportion))
    print(f"Requested  mean = {args.mean:.4g}, std = {args.std:.4g}")
    print(f"Discretized mean = {disc_mean:.4g}, std = {disc_std:.4g} (days 0..{args.max_day})")
    print(f"Sum of proportions = {proportion.sum():.6f}")

    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.bar(days, proportion, width=0.8, color="#2a6fbb")
    ax.set_xlabel("Days since infection")
    ax.set_ylabel("Proportion of total load shedded")
    ax.set_title("Shedding profile")
    ax.set_xlim(-0.7, args.max_day + 0.7)
    ax.set_ylim(bottom=0)
    ax.spines[["top", "right"]].set_visible(False)
    # Keep integer day ticks, thinned out if there are many days
    ax.xaxis.set_major_locator(plt.MaxNLocator(integer=True, nbins=15))
    fig.tight_layout()

    if args.out:
        fig.savefig(args.out, dpi=150, bbox_inches="tight")
        print(f"Saved {args.out}")
    else:
        plt.show()


if __name__ == "__main__":
    main()
