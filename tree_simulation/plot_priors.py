#!/usr/bin/env python3
"""
Plot the prior distributions stored in section CSVs (as written by compute_rt.py).

Every row of a CSV is one section with a Normal(mean, sd) prior. This script draws these
normal distributions over time, one density shape per section, centred on the section's
mean. Several CSVs can be given; their distributions are then drawn next to each other
inside every section, one colour per file.

Input columns (one row per section):  section, variable, start_date, end_date, mean, sd
Dates are YYYY-MM-DD (as compute_rt.py writes them) or decimal years (2002.5, older
files). The FIRST file defines the sections: its start_date / end_date are the section
boundaries of the plot. The other files only contribute their mean and sd, matched to
the sections by position (sorted by start_date), so their dates may differ by a few days
(rounding); a note reports any difference, and a warning appears if it exceeds 25% of a
section. All files need the same number of sections and the same variable (R or
growth_rate); section names are not compared.

A CSV may hold several variables (EpiSewer's episewer_summary.csv has both R and
growth_rate, plus a 'whole_period' row per variable). Choose one with --variable R or
--variable growth_rate; rows of the other variable and 'whole_period' rows are ignored.

Examples
--------
python plot_priors.py sections.csv -o priors.png

# EpiSewer summary (R and growth_rate in one file) next to a compute_rt.py CSV
python plot_priors.py rt_sections.csv episewer_summary.csv --variable R \
    --labels simulation episewer -o priors_R.png

# compare scenarios side by side in every section
python plot_priors.py a/sections.csv b/sections.csv c/sections.csv \
    --labels "baseline" "lockdown" "vaccination" -o compare.png

Drawing
-------
Shapes are true densities on a common scale: the tallest density (the smallest sd of all
rows in all files) fills 90% of its slot, so a wider prior (larger sd) looks flatter and
spreads further vertically. Each is shown over mean +- --sigma-range sds (default 3).
A solid bar marks every mean.
"""
import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

COLUMNS = ["section", "variable", "start_date", "end_date", "mean", "sd"]


def read_sections(path):
    try:
        df = pd.read_csv(path)
    except (OSError, pd.errors.ParserError, pd.errors.EmptyDataError) as e:
        sys.exit(f"Cannot read {path}: {e}")
    missing = [c for c in COLUMNS if c not in df.columns]
    if missing:
        sys.exit(f"{path}: missing column(s) {missing}. Expected {COLUMNS}.")
    if df.empty:
        sys.exit(f"{path}: no rows.")
    df = df[COLUMNS].copy()
    for c in ("mean", "sd"):
        df[c] = pd.to_numeric(df[c], errors="coerce")
    # dates: decimal years (2002.5) or calendar dates (2002-07-02)
    try:
        for c in ("start_date", "end_date"):
            df[c] = pd.to_numeric(df[c])
        mode = "decimal"
    except (ValueError, TypeError):
        try:
            for c in ("start_date", "end_date"):
                df[c] = mdates.date2num(
                    pd.to_datetime(df[c], format="%Y-%m-%d").to_numpy())
        except (ValueError, TypeError):
            sys.exit(f"{path}: start_date / end_date must all be decimal years (2002.5) "
                     f"or dates written as YYYY-MM-DD.")
        mode = "date"
    if df[["start_date", "end_date"]].isna().any().any():
        sys.exit(f"{path}: start_date / end_date must not be empty.")
    if (df["end_date"] <= df["start_date"]).any():
        sys.exit(f"{path}: every section needs end_date > start_date.")
    return df, mode


def select_rows(df, path, variable):
    """Keep the rows of the requested variable; drop 'whole_period' rows.

    Without a requested variable the file must hold exactly one variable."""
    whole = df["section"] == "whole_period"
    if whole.any():
        print(f"Note: {path}: ignoring {int(whole.sum())} 'whole_period' row(s) "
              f"(they span all sections).", file=sys.stderr)
        df = df[~whole]
    present = sorted(df["variable"].dropna().unique())
    if variable is not None:
        df = df[df["variable"] == variable]
        if df.empty:
            sys.exit(f"{path}: no rows with variable '{variable}'. "
                     f"It contains: {present or 'no variable'}.")
    elif len(present) > 1:
        sys.exit(f"{path} contains several variables {present}; choose one with "
                 f"--variable R or --variable growth_rate.")
    return df.reset_index(drop=True)


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("csvs", nargs="+", help="one or more section CSVs of the same format")
    p.add_argument("--variable", choices=["R", "growth_rate"],
                   help="which variable to plot when the CSVs hold both (like EpiSewer's "
                        "episewer_summary.csv): only rows with this variable are used. "
                        "Without it, every CSV must contain a single variable")
    p.add_argument("--labels", nargs="+", metavar="NAME",
                   help="legend label per CSV (default: the file name without extension)")
    p.add_argument("-o", "--out", default="priors.png", help="output image (default priors.png)")
    p.add_argument("--title", help="plot title")
    p.add_argument("--sigma-range", type=float, default=3.0, metavar="K",
                   help="draw each density over mean +- K sd (default 3)")
    p.add_argument("--alpha", type=float, default=0.18,
                   help="opacity of the filled shapes, 0-1 (default 0.18)")
    p.add_argument("--ylim", type=float, nargs=2, metavar=("LO", "HI"),
                   help="y axis limits (default: automatic)")
    p.add_argument("--no-means", action="store_true", help="do not draw the mean bars")
    p.add_argument("--figsize", type=float, nargs=2, default=[9, 4.5], metavar=("W", "H"),
                   help="figure size in inches (default 9 4.5)")
    p.add_argument("--dpi", type=int, default=150)
    a = p.parse_args()

    if a.labels is not None and len(a.labels) != len(a.csvs):
        sys.exit(f"--labels: got {len(a.labels)} label(s) for {len(a.csvs)} CSV(s).")
    if a.sigma_range <= 0:
        sys.exit("--sigma-range must be > 0.")
    if not 0 < a.alpha <= 1:
        sys.exit("--alpha must be in (0, 1].")
    labels = a.labels or [Path(c).stem for c in a.csvs]
    if len(set(labels)) != len(labels):
        print("Note: some legend labels are identical; use --labels to tell the files apart.",
              file=sys.stderr)

    read = [read_sections(c) for c in a.csvs]
    dfs = [select_rows(d, c, a.variable) for (d, _), c in zip(read, a.csvs)]
    modes = [m for _, m in read]
    date_mode = modes[0] == "date"                 # the first file defines the time axis
    dfs = [d.sort_values("start_date", kind="stable").reset_index(drop=True) for d in dfs]

    # ---- one variable; the same number of sections (matched by position) ----------------
    ref = dfs[0]
    variable = ref["variable"].iloc[0]
    for path, d, mode in zip(a.csvs, dfs, modes):
        if d["variable"].nunique() != 1 or d["variable"].iloc[0] != variable:
            sys.exit(f"{path}: 'variable' is {sorted(d['variable'].unique())}, expected "
                     f"only '{variable}' (the first file's). Do not mix R and growth_rate.")
        if len(d) != len(ref):
            sys.exit(f"{path} has {len(d)} section(s) but {a.csvs[0]} has {len(ref)}. "
                     f"Sections are matched by position, so every file needs the same "
                     f"number of sections.")
        if path is a.csvs[0]:
            continue
        if mode != modes[0]:
            print(f"Note: {path} writes its dates differently from {a.csvs[0]}; its sections "
                  f"are matched by position.", file=sys.stderr)
            continue
        dev = max(np.abs(d["start_date"] - ref["start_date"]).max(),
                  np.abs(d["end_date"] - ref["end_date"]).max())
        if dev > 1e-9:
            width = float((ref["end_date"] - ref["start_date"]).median())
            amount = f"{dev:.0f} day(s)" if date_mode else f"{dev:.4f} year(s)"
            level = "WARNING" if dev > 0.25 * width else "Note"
            print(f"{level}: the section dates of {path} deviate by up to {amount} from "
                  f"those of {a.csvs[0]}; the dates of {a.csvs[0]} are used"
                  + (" (that is more than 25% of a section: are these the same sections?)"
                     if level == "WARNING" else "") + ".", file=sys.stderr)

    starts, ends = ref["start_date"].to_numpy(), ref["end_date"].to_numpy()
    n_files = len(dfs)

    # common density scale: the tallest pdf (smallest sd) fills 90% of its slot
    all_sd = np.concatenate([d["sd"].to_numpy() for d in dfs])
    all_sd = all_sd[np.isfinite(all_sd) & (all_sd > 0)]
    if len(all_sd) == 0:
        sys.exit("No row has a positive, numeric sd; nothing to draw.")
    pdf_max = 1.0 / (all_sd.min() * np.sqrt(2 * np.pi))

    fig, ax = plt.subplots(figsize=tuple(a.figsize))
    for e in np.append(starts, ends[-1]):
        ax.axvline(e, color="grey", lw=0.4, alpha=0.5)

    z = np.linspace(-a.sigma_range, a.sigma_range, 241)
    skipped = 0
    for i, (d, label) in enumerate(zip(dfs, labels)):
        color = f"C{i % 10}"
        first = True
        for k, row in enumerate(d.itertuples(index=False)):
            if not (np.isfinite(row.mean) and np.isfinite(row.sd) and row.sd > 0):
                skipped += 1
                continue
            width = ends[k] - starts[k]
            slot = width / n_files
            centre = starts[k] + (i + 0.5) * slot
            yy = row.mean + row.sd * z
            pdf = np.exp(-z ** 2 / 2) / (row.sd * np.sqrt(2 * np.pi))
            half = 0.45 * slot * pdf / pdf_max
            ax.fill_betweenx(yy, centre - half, centre + half, color=color, alpha=a.alpha,
                             lw=0, label=label if first else None)
            ax.plot(np.concatenate([centre - half, (centre + half)[::-1]]),
                    np.concatenate([yy, yy[::-1]]), color=color, lw=0.6, alpha=0.6)
            if not a.no_means:
                ax.hlines(row.mean, centre - 0.45 * slot, centre + 0.45 * slot,
                          colors=color, lw=2.2)
            first = False
    if skipped:
        print(f"Note: {skipped} row(s) with a missing mean or a non-positive sd were skipped.",
              file=sys.stderr)

    # reference line (R = 1 or growth rate = 0): shown if it falls in the data range, but it
    # must not stretch the axis on its own
    lo, hi = ax.get_ylim()
    ax.axhline(1 if variable == "R" else 0, color="grey", ls="--", lw=0.8)
    ax.set_ylim(lo, hi)
    ax.set_xlim(starts[0], ends[-1])
    if date_mode:
        locator = mdates.AutoDateLocator()
        ax.xaxis.set_major_locator(locator)
        ax.xaxis.set_major_formatter(mdates.ConciseDateFormatter(locator))
    else:
        ax.ticklabel_format(axis="x", useOffset=False)   # decimal years, no "+2.002e3"
    if a.ylim:
        ax.set_ylim(*a.ylim)
    ax.set_xlabel("date" if date_mode else "year")
    ax.set_ylabel("$R_t$ prior" if variable == "R" else "growth rate prior")
    if a.title:
        ax.set_title(a.title)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=min(n_files, 5),
              frameon=False)                             # below the axis: never covers data
    fig.tight_layout()
    try:
        Path(a.out).parent.mkdir(parents=True, exist_ok=True)   # create the output folder
    except OSError as e:
        sys.exit(f"Cannot create the output folder {Path(a.out).parent}: {e}")
    fig.savefig(a.out, dpi=a.dpi, bbox_inches="tight")
    print(f"Saved {a.out}: {len(ref)} sections x {n_files} file(s), variable {variable}",
          file=sys.stderr)


if __name__ == "__main__":
    main()