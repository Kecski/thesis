#!/usr/bin/env python3
"""Plot a gamma distribution with a given mean, shape = mean * k, scale = 1 / k.

With shape = mean * k and scale = 1 / k:
    mean     = shape * scale   = mean
    variance = shape * scale^2 = mean / k
so k controls the spread (larger k -> narrower distribution) while the mean
stays fixed.

The plot shows the PDF, a vertical line at the distribution mean, and a
vertical line at one random draw from the distribution.

Usage:
    python plot_gamma.py --mean 5 --k 2
    python plot_gamma.py --mean 5 --k 2 --seed 42 --out gamma.png
"""
import argparse

import matplotlib.pyplot as plt
import numpy as np
from scipy import stats


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--mean", type=float, default=5.0, help="mean of the distribution (default: 5)")
    parser.add_argument("--k", type=float, default=2.0, help="k; shape = mean*k, scale = 1/k (default: 2)")
    parser.add_argument("--seed", type=int, default=None, help="random seed for the sample (default: random)")
    parser.add_argument("--out", type=str, default=None, help="save figure to this path instead of showing it")
    args = parser.parse_args()

    if args.mean <= 0 or args.k <= 0:
        parser.error("--mean and --k must both be positive")

    shape = args.mean * args.k
    scale = 1.0 / args.k
    dist = stats.gamma(a=shape, scale=scale)

    # One random draw from the distribution
    rng = np.random.default_rng(args.seed)
    sample = dist.rvs(random_state=rng)

    # x-range: cover the bulk of the distribution, and always include the sample
    x_max = max(dist.ppf(0.999), sample * 1.05)
    x = np.linspace(0, x_max, 1000)

    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.plot(x, dist.pdf(x), color="#2a6fbb", lw=2, label="Gamma PDF")
    ax.fill_between(x, dist.pdf(x), color="#2a6fbb", alpha=0.12)

    ax.axvline(args.mean, color="#1a1a1a", lw=2, ls="--", label="Expected load")
    ax.axvline(sample, color="#d95f02", lw=2, ls="-", label=f"Random individual: expected load * {sample:.3g}")

    ax.set_xlim(0, x_max)
    ax.set_ylim(bottom=0)
    ax.set_xlabel("Relative shedding load")
    ax.set_ylabel("Probability density")
    ax.set_title("Shedding load distribution")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False)
    fig.tight_layout()

    if args.out:
        fig.savefig(args.out, dpi=150)
        print(f"Saved {args.out}")
    else:
        plt.show()


if __name__ == "__main__":
    main()