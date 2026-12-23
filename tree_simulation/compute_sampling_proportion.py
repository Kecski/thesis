"""
Compute the realized sampling proportion per section, after the weekly tip sampling.

Sampling is no longer done by a reaction inside ReMASTER with a known rate, so the sampling
proportion is not a parameter of the simulation any more: it is whatever the weekly draw of
`sample_weekly_tips.py` happened to produce. It is therefore measured here, per section of the
observed period, as

    sampling proportion = (tips drawn in the section) / (individuals removed in the section)

The numerator comes from the csv of drawn tips, the denominator from the trajectory file: every
row-to-row transition in which the infected population drops by one is one removal (a death or,
if ReMASTER still samples, a sampling). The PunctualReaction that ends the simulation removes
many individuals in one step and is therefore not counted, the same way compute_rt_test.py
classifies its transitions.

This is exactly the quantity BDMM-Prime's samplingProportion means (the fraction of removals
that are sampled), so the result can be written straight into the BEAST config as a skyline.

The output has the same columns as the EpiSewer summaries and compute_rt_test.py's section csv
(section, variable, start, end, mean, sd), so make_beast_config.py can read it.

Example:
    python compute_sampling_proportion.py data/remaster_trees/logs/sim.traj \\
        --sampled-times data/sampled_trees/tree_0/sampling_times.csv \\
        --sample 0 --period-start 0.2 --period-end 0.7 --n-sections 10 \\
        -o data/sampled_trees/tree_0/sampling_proportion_sections.csv
"""

import argparse
import csv
import sys
from pathlib import Path

import numpy as np
import pandas as pd

VARIABLE = "sampling_proportion"


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("traj", help=".traj file of the simulation")
    p.add_argument("--sampled-times", "--sampled_times", required=True,
                   help="csv with the drawn tips (name,time,week) from sample_weekly_tips.py")
    p.add_argument("--sample", type=int, default=0,
                   help="which trajectory to use: the id in the 'Sample' column (default: 0)")
    p.add_argument("--period-start", "--period_start", type=float, default=0.0,
                   help="start of the observed period in simulation time, in years (default: 0)")
    p.add_argument("--period-end", "--period_end", type=float, required=True,
                   help="end of the observed period in simulation time, in years")
    p.add_argument("--n-sections", "--n_sections", type=int, required=True,
                   help="number of equally long sections of the observed period")
    p.add_argument("--infected", default="I", help="infected population name (default: I)")
    p.add_argument("--sampled", default="sampled",
                   help="name of ReMASTER's sampled population, if the file has one "
                        "(default: sampled)")
    p.add_argument("--sd", type=float, default=None,
                   help="value written to the sd column for every section. Default: the "
                        "binomial standard error sqrt(p(1-p)/n) of the section")
    p.add_argument("--min-sd", "--min_sd", type=float, default=1e-3,
                   help="smallest sd written, so that a section with a proportion of 0 or 1 "
                        "still gets a usable prior width (default: 0.001)")
    p.add_argument("-o", "--out", required=True, help="output csv")
    return p.parse_args()


def load_trajectory(path, sample, infected, sampled):
    """Long-format .traj -> one row per logged time of this sample, with a column per population."""
    df = pd.read_csv(path, sep="\t")
    needed = {"Sample", "t", "population", "value"}
    if not needed.issubset(df.columns):
        sys.exit(f"{path}: expected columns {sorted(needed)}, found {list(df.columns)}")
    df = df[df["Sample"].astype(float).astype(int) == sample]
    if df.empty:
        sys.exit(f"{path}: no rows for Sample {sample}.")
    wide = (df.pivot_table(index="t", columns="population", values="value", aggfunc="sum")
              .reset_index()
              .sort_values("t", kind="stable")
              .reset_index(drop=True))
    if infected not in wide.columns:
        sys.exit(f"{path}: population '{infected}' not found. "
                 f"Found: {[c for c in wide.columns if c != 't']}.")
    if sampled not in wide.columns:
        wide[sampled] = 0.0
    return wide.rename(columns={infected: "I", sampled: "sampled"})


def removal_times(wide):
    """Times of the individual removal events of the process.

    A removal is a transition in which I drops by exactly one (a death, or a sampling if
    ReMASTER still samples). Bigger drops are the PunctualReaction at the end of the
    simulation, which removes everyone still infected at once, and are left out.
    The time of a removal is the time of the row it leads to.
    """
    t = wide["t"].to_numpy(dtype=float)
    I = wide["I"].to_numpy(dtype=float)
    diff = np.diff(I)
    is_removal = np.isclose(diff, -1.0)
    big = int(np.sum(diff < -1.5))
    return t[1:][is_removal], big


def read_sampled_times(path):
    with open(path, newline="") as f:
        reader = csv.DictReader(f)
        if not reader.fieldnames or "time" not in reader.fieldnames:
            sys.exit(f"{path} needs a 'time' column (got {reader.fieldnames}).")
        times = [float(row["time"]) for row in reader]
    if not times:
        sys.exit(f"{path} has no rows: no tip was drawn, so there is no sampling proportion.")
    return np.array(sorted(times))


def count_in_sections(values, edges):
    """How many of `values` fall into each section [edges[k], edges[k+1]); the last section
    also contains its right edge."""
    counts = np.zeros(len(edges) - 1, dtype=int)
    for k, (lo, hi) in enumerate(zip(edges[:-1], edges[1:])):
        last = k == len(edges) - 2
        inside = (values >= lo) & (values <= hi if last else values < hi)
        counts[k] = int(np.sum(inside))
    return counts


def main():
    args = parse_args()
    if args.n_sections < 1:
        sys.exit("--n-sections must be at least 1.")
    if args.period_end <= args.period_start:
        sys.exit(f"--period-end ({args.period_end}) must be greater than "
                 f"--period-start ({args.period_start}).")
    if args.sd is not None and args.sd <= 0:
        sys.exit("--sd must be positive.")
    if args.min_sd <= 0:
        sys.exit("--min-sd must be positive.")

    wide = load_trajectory(args.traj, args.sample, args.infected, args.sampled)
    removals, n_big_drops = removal_times(wide)
    drawn = read_sampled_times(args.sampled_times)

    edges = np.linspace(args.period_start, args.period_end, args.n_sections + 1)
    n_drawn = count_in_sections(drawn, edges)
    n_removed = count_in_sections(removals, edges)

    outside = len(drawn) - int(n_drawn.sum())
    if outside:
        print(f"WARNING: {outside} drawn tip(s) lie outside [{args.period_start:g}, "
              f"{args.period_end:g}] and are not counted.", file=sys.stderr)
    if np.any(n_drawn > n_removed):
        bad = [k + 1 for k in range(len(n_drawn)) if n_drawn[k] > n_removed[k]]
        sys.exit(f"More tips drawn than removals in the trajectory in section(s) {bad}: "
                 f"drawn {n_drawn.tolist()} vs removed {n_removed.tolist()}. The tips and the "
                 "trajectory probably do not belong to the same simulation (check --sample).")

    proportion = np.divide(n_drawn, n_removed, out=np.zeros(len(n_drawn)),
                           where=n_removed > 0).astype(float)
    if args.sd is not None:
        sd = np.full(len(proportion), args.sd)
    else:
        sd = np.sqrt(np.divide(proportion * (1 - proportion), n_removed,
                               out=np.zeros(len(proportion)), where=n_removed > 0))
    sd = np.maximum(sd, args.min_sd)

    total_drawn, total_removed = int(n_drawn.sum()), int(n_removed.sum())
    whole = total_drawn / total_removed if total_removed else 0.0
    whole_sd = (max(np.sqrt(whole * (1 - whole) / total_removed), args.min_sd)
                if total_removed else args.min_sd)
    if args.sd is not None:
        whole_sd = args.sd

    rows = [{"section": f"section_{k + 1}", "variable": VARIABLE,
             "start": round(float(edges[k]), 10), "end": round(float(edges[k + 1]), 10),
             "mean": proportion[k], "sd": sd[k],
             "n_sampled": int(n_drawn[k]), "n_removed": int(n_removed[k])}
            for k in range(args.n_sections)]
    rows.append({"section": "whole_period", "variable": VARIABLE,
                 "start": round(float(edges[0]), 10), "end": round(float(edges[-1]), 10),
                 "mean": whole, "sd": whole_sd,
                 "n_sampled": total_drawn, "n_removed": total_removed})

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(out, index=False)

    print(f"Wrote {args.n_sections} sections + whole_period to {out}", file=sys.stderr)
    for row in rows:
        print(f"  {row['section']:<14} [{row['start']:.4f}, {row['end']:.4f}]  "
              f"{row['n_sampled']:>5} / {row['n_removed']:>7} = {row['mean']:.6f}  "
              f"(sd {row['sd']:.6f})", file=sys.stderr)
    if n_big_drops:
        print(f"  ({n_big_drops} transition(s) removing more than one infected at once, "
              "e.g. the PunctualReaction at the end, were not counted)", file=sys.stderr)
    empty = [k + 1 for k in range(args.n_sections) if n_removed[k] == 0]
    if empty:
        print(f"  WARNING: no removal at all in section(s) {empty}; their proportion is "
              "written as 0.", file=sys.stderr)


if __name__ == "__main__":
    main()
