#!/usr/bin/env python3
r"""
Analyse BEAST 2 log files: Tracer-style statistics, trace plots,
histograms with 95% HPD, box/violin comparisons between runs and, for
birth-death skyline models (BDMM-Prime), the reproduction number Rt:
a comparison of every Rt interval between the runs and Rt skyline plots
(posterior median + 95% HPD per interval).

Example
-------
    python analyse_beast_logs.py /path/to/logs -o results
    python analyse_beast_logs.py /path/to/logs --pattern "^.+_combined\.log$" --burnin 0.1
    python analyse_beast_logs.py /path/to/logs --truth-rt 2.0 1.6 1.2 0.9 1.4

Reproduction number (Rt) skyline
--------------------------------
* Rt columns are found with --rt-regex (default: BDMM-Prime's "Re..." columns such as
  ReSPEpi.i0, ReSPEpi.i1, ... or ReSPEpi.1, ReSPEpi.2, ... and reproductiveNumber...).
  Every run must have the same
  number of Rt intervals; otherwise the Rt comparison is skipped with a warning.
* Intervals are always numbered in CHRONOLOGICAL order: Rt_01 is the oldest interval
  (starting at the origin of the process), the last one ends at the present.
  BDMM-Prime orders the values in the log newest-first when "times are ages"
  (BEAUti default) and oldest-first otherwise: use --times-are-ages / --no-times-are-ages
  to match your XML. The mapping column -> Rt_XX is printed for every run.
* Interval boundaries are taken from (first match wins):
    1. --rt-times   : the interior change times, written like in the XML (ages if
                      --times-are-ages, otherwise time since the origin)
    2. the log      : '.endtime' columns of the skyline parameter, if BDMM-Prime logged them
    3. equal spacing over the process length (posterior median of the origin column,
       --origin-param, or --rt-duration)
    4. nothing known: the x axis is just the interval number.
* --rt-axis chooses "since-origin" (default) or "before-present" tick labels.
* --truth-rt gives the true Rt of each interval, oldest first (drawn as a black dashed
  step line and as black marks in the interval comparison).
"""
import argparse
import re
import sys
from collections import namedtuple
from pathlib import Path

import matplotlib
matplotlib.use("Agg")  # no display needed
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

# Parameters compared across files (matched case-insensitively, so the
# "samplingProportionSPEPi" spelling also finds "samplingProportionSPEpi").
COMPARE_PARAMS = [
    "posterior", "likelihood", "prior", "Tree.height", "clockRate",
    "originBDMMPrime", "samplingProportionSPEPi",
]

MAX_LAG = 2000  # same cap Tracer uses for the autocorrelation sum

# Rt columns: BDMM-Prime's "Re" parameter (e.g. ReSPEpi.1) or "reproductiveNumber...".
# Case-sensitive on purpose: "Re" must not be followed by a lower-case letter, so
# "removalProb" or "rewards" are not picked up.
RT_REGEX = r"^(?:Re(?![a-z])|[rR]eproductiveNumber)"
ORIGIN_PARAM = "origin"

_warned = set()


def warn_once(msg):
    if msg not in _warned:
        _warned.add(msg)
        print(f"  WARNING: {msg}")


# --------------------------------------------------------------------------- #
# Reading
# --------------------------------------------------------------------------- #
def read_log(path):
    """Read a BEAST log (lines starting with '#' are comments). Returns a DataFrame."""
    df = pd.read_csv(path, sep="\t", comment="#", skip_blank_lines=True)
    df.columns = [c.strip() for c in df.columns]
    # keep only numeric columns
    df = df.apply(pd.to_numeric, errors="coerce")
    df = df.dropna(axis=1, how="all").dropna(axis=0, how="any")
    return df


def apply_burnin(df, burnin_frac):
    n_burn = int(len(df) * burnin_frac)
    return df.iloc[n_burn:].reset_index(drop=True), n_burn


# --------------------------------------------------------------------------- #
# Statistics (Tracer definitions)
# --------------------------------------------------------------------------- #
def hpd_interval(x, mass=0.95):
    """Shortest interval containing `mass` of the samples (as in Tracer)."""
    s = np.sort(np.asarray(x))
    n = len(s)
    k = int(np.floor(mass * n))
    if k < 1 or n < 2:
        return np.nan, np.nan
    widths = s[k:] - s[: n - k]
    i = int(np.argmin(widths))
    return s[i], s[i + k]


def autocorr_time(x, step_size):
    """
    Integrated autocorrelation time and variance estimate, following Tracer's
    IntegerAutocorrelation approach (Geyer-style pairing of lags).
    Returns (ACT in states, var_stat).
    """
    x = np.asarray(x, dtype=float)
    n = len(x)
    xc = x - x.mean()
    max_lag = min(n - 1, MAX_LAG)
    if n < 3 or np.all(xc == 0):
        return np.nan, np.nan

    # autocovariance via FFT, normalised by (n - lag) like Tracer
    nfft = 1 << (2 * n - 1).bit_length()
    f = np.fft.rfft(xc, nfft)
    acov = np.fft.irfft(f * np.conj(f), nfft)[: max_lag + 1]
    gamma = acov / (n - np.arange(max_lag + 1))

    var_stat = gamma[0]
    for lag in range(1, max_lag + 1):
        if lag % 2 == 0:
            pair = gamma[lag - 1] + gamma[lag]
            if pair > 0:
                var_stat += 2.0 * pair
            else:
                break
    act = step_size * var_stat / gamma[0]
    return act, var_stat


def compute_stats(x, step_size):
    x = np.asarray(x, dtype=float)
    n = len(x)
    mean = x.mean()
    var = x.var(ddof=1) if n > 1 else np.nan
    act, var_stat = autocorr_time(x, step_size)
    ess = (step_size * n) / act if act and np.isfinite(act) and act > 0 else np.nan
    stderr = np.sqrt(var_stat / n) if np.isfinite(var_stat) else np.nan
    lo, hi = hpd_interval(x)
    geo = np.exp(np.mean(np.log(x))) if np.all(x > 0) else np.nan  # Tracer: positive data only
    return {
        "mean": mean,
        "stderr_of_mean": stderr,
        "stdev": np.sqrt(var) if np.isfinite(var) else np.nan,
        "variance": var,
        "median": np.median(x),
        "min": x.min(),
        "max": x.max(),
        "range": x.max() - x.min(),
        "geometric_mean": geo,
        "hpd95_lower": lo,
        "hpd95_upper": hi,
        "ACT": act,
        "ESS": ess,
        "n_samples": n,
    }


# --------------------------------------------------------------------------- #
# Plotting
# --------------------------------------------------------------------------- #
def safe_name(s):
    return re.sub(r"[^A-Za-z0-9._-]+", "_", s)


def plot_trace(full_x, full_samples, n_burn, name, run, stats, path):
    fig, ax = plt.subplots(figsize=(9, 3.5))
    ax.plot(full_samples, full_x, lw=0.6, color="tab:blue")
    if n_burn > 0:
        ax.axvspan(full_samples[0], full_samples[n_burn - 1], color="grey", alpha=0.25,
                   label=f"burn-in ({n_burn} samples)")
    ax.axhline(stats["mean"], color="red", ls="--", lw=1, label=f"mean = {stats['mean']:.4g}")
    ax.axhspan(stats["hpd95_lower"], stats["hpd95_upper"], color="red", alpha=0.08,
               label="95% HPD")
    ax.set_xlabel("State")
    ax.set_ylabel(name)
    ax.set_title(f"{run}: trace of {name} (ESS = {stats['ESS']:.0f})")
    ax.legend(loc="best", fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_hist(x, name, run, stats, path):
    fig, ax = plt.subplots(figsize=(6, 4))
    sns.histplot(x, bins=40, kde=len(np.unique(x)) > 1, ax=ax, color="tab:blue")
    ax.axvline(stats["mean"], color="red", ls="--", lw=1.2, label=f"mean = {stats['mean']:.4g}")
    ax.axvline(stats["hpd95_lower"], color="black", ls=":", lw=1.2,
               label=f"95% HPD [{stats['hpd95_lower']:.4g}, {stats['hpd95_upper']:.4g}]")
    ax.axvline(stats["hpd95_upper"], color="black", ls=":", lw=1.2)
    ax.axvspan(stats["hpd95_lower"], stats["hpd95_upper"], color="black", alpha=0.06)
    ax.set_xlabel(name)
    ax.set_title(f"{run}: {name}")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_comparison(long_df, param, kind, path):
    n_runs = long_df["run"].nunique()
    fig, ax = plt.subplots(figsize=(max(6, 0.6 * n_runs + 3), 5))
    if kind == "box":
        sns.boxplot(data=long_df, x="run", y="value", ax=ax, color="lightsteelblue",
                    fliersize=1.5)
    else:
        sns.violinplot(data=long_df, x="run", y="value", ax=ax, color="lightsteelblue",
                       inner="quartile", cut=0)
    ax.set_xlabel("Run")
    ax.set_ylabel(param)
    ax.set_title(f"{param} ({'boxplot' if kind == 'box' else 'violin plot'})")
    plt.setp(ax.get_xticklabels(), rotation=45, ha="right")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


# --------------------------------------------------------------------------- #
# Reproduction number (Rt): finding the columns, the time grid, skyline plots
# --------------------------------------------------------------------------- #
# cols: Rt columns in CHRONOLOGICAL order (oldest interval first)
# stem: common name of the columns; endtime_cols: logged interval end times (log order)
RtColumns = namedtuple("RtColumns", "cols stem endtime_cols")

AXIS_LABEL = {"since-origin": "Time since origin",
              "before-present": "Time before present",
              "interval": "Rt interval (1 = oldest)"}


def rt_label(i):
    """Name of the i-th Rt interval (1 = oldest), e.g. Rt_01."""
    return f"Rt_{i:02d}"


def _split_index(name):
    """'ReSPEpi.3' or 'ReSPEpi.i3' -> ('ReSPEpi', 3); names without a trailing index ->
    (name, None). Both 0-based (.i0, .i1, ...) and 1-based indices work: only the order matters."""
    m = re.match(r"^(.*?)[._][A-Za-z]?(\d+)$", name)
    return (m.group(1), int(m.group(2))) if m else (name, None)


def find_rt_columns(columns, pattern=RT_REGEX, times_are_ages=True):
    """Locate the Rt columns of one log.

    BDMM-Prime writes the values of a skyline parameter as <id>.i0, <id>.i1, ... (or
    <id>.1, <id>.2, ...; or just <id> when there is a single value). With 'times are ages' the first value
    is the MOST RECENT interval, otherwise the oldest; the returned `cols` are always
    chronological (oldest first) so that interval i means the same thing in every run.
    """
    rx = re.compile(pattern)
    groups, singles = {}, []
    for c in columns:
        lc = c.lower()
        if c == "Sample" or not rx.search(c) or "prior" in lc or "endtime" in lc:
            continue
        stem, idx = _split_index(c)
        if idx is None:
            singles.append(c)
        else:
            groups.setdefault(stem, []).append((idx, c))
    if groups:
        stem = sorted(groups, key=lambda s: (-len(groups[s]), s))[0]
        if len(groups) > 1:
            warn_once(f"several Rt-like column groups {sorted(groups)}; using '{stem}'. "
                      f"Use --rt-regex to pick another one.")
        cols = [c for _, c in sorted(groups[stem])]
    elif len(singles) == 1:
        stem, cols = singles[0], singles
    else:
        if len(singles) > 1:
            warn_once(f"several Rt-like columns {singles} without interval index; "
                      f"use --rt-regex to select one.")
        return RtColumns([], "", [])

    # logged interval end times (BDMM-Prime '.endtime' values), if any
    end_groups = {}
    for c in columns:
        if "endtime" in c.lower():
            s, idx = _split_index(c)
            end_groups.setdefault(s, []).append((idx if idx is not None else 0, c))
    fits = [s for s, v in end_groups.items() if len(v) == len(cols)]
    fits.sort(key=lambda s: (not s.lower().startswith(stem.lower()), s))
    ends = [c for _, c in sorted(end_groups[fits[0]])] if fits else []

    chron = cols[::-1] if times_are_ages else cols
    return RtColumns(chron, stem, ends)


def rt_edges(k, duration=None, change_times=None, times_are_ages=True, logged_ends=None):
    """Boundaries of the k Rt intervals as time since the origin (length k+1, ascending).
    Returns (edges, description) or (None, None) if the time grid is unknown."""
    has_t = duration is not None and np.isfinite(duration) and duration > 0
    if change_times:
        ct = np.asarray(change_times, dtype=float)
        if len(ct) != k - 1:
            sys.exit(f"--rt-times needs {k - 1} interior change times for {k} Rt intervals, "
                     f"got {len(ct)}")
        if times_are_ages:
            if not has_t:
                sys.exit("--rt-times with --times-are-ages needs the process length: no origin "
                         "column found, give --rt-duration")
            inner = np.sort(duration - ct)
        else:
            inner = np.sort(ct)
        if has_t and inner[-1] < duration:
            end = duration
        else:
            end = inner[-1] + float(np.median(np.diff(np.concatenate([[0.0], inner]))))
            warn_once("change times do not fit inside the process length; last interval "
                      "end is a guess")
        return np.concatenate([[0.0], inner, [end]]), "--rt-times"
    if logged_ends is not None and len(logged_ends) == k and np.all(np.isfinite(logged_ends)):
        return np.concatenate([[0.0], np.sort(logged_ends)]), "logged .endtime columns"
    if has_t:
        return np.linspace(0.0, duration, k + 1), "equal spacing over the origin (assumed)"
    return None, None


def rt_time_axis(k, post, rt, args):
    """Time grid of one run -> dict(edges, axis, duration, source)."""
    ocol = find_column(post.columns, args.origin_param, prefix_ok=True)
    duration = args.rt_duration if args.rt_duration else (
        float(np.median(post[ocol])) if ocol else np.nan)
    ends = [float(np.median(post[c])) for c in rt.endtime_cols] if rt.endtime_cols else None
    edges, source = rt_edges(k, duration, args.rt_times, args.times_are_ages, ends)
    if edges is None:
        return {"edges": np.arange(k + 1, dtype=float), "axis": "interval",
                "duration": np.nan, "source": "interval number only (no origin/change times)"}
    if not np.isfinite(duration):
        duration = float(edges[-1])
    return {"edges": edges, "axis": args.rt_axis, "duration": duration, "source": source}


def skyline_x(edges, duration, axis):
    """Plot coordinates of the interval boundaries."""
    return duration - edges if axis == "before-present" else np.asarray(edges, dtype=float)


def draw_skyline(ax, x, med, lo=None, hi=None, color="tab:blue", label=None, lw=1.6,
                 alpha=0.18, ls="-", zorder=3):
    """Step function (value held over each interval) with an optional uncertainty band.
    `x` has one more entry than `med`."""
    med = np.asarray(med, dtype=float)
    ax.step(x, np.append(med, med[-1]), where="post", color=color, lw=lw, ls=ls,
            label=label, zorder=zorder)
    if lo is not None and hi is not None:
        ax.fill_between(x, np.append(lo, np.asarray(lo, dtype=float)[-1]),
                        np.append(hi, np.asarray(hi, dtype=float)[-1]),
                        step="post", color=color, alpha=alpha, lw=0, zorder=zorder - 1)


def finish_skyline_axes(ax, axis, k, x=None, ylabel="Rt", show_edges=False):
    ax.axhline(1.0, color="0.5", ls=":", lw=1, zorder=1)      # Rt = 1: epidemic threshold
    if show_edges and x is not None:
        for xe in x[1:-1]:
            ax.axvline(xe, color="0.88", lw=0.7, zorder=0)
    ax.set_xlabel(AXIS_LABEL[axis])
    ax.set_ylabel(ylabel)
    if axis == "interval":
        ax.set_xticks(np.arange(k) + 0.5)
        ax.set_xticklabels([str(i) for i in range(1, k + 1)])
    elif axis == "before-present" and not ax.xaxis_inverted():
        ax.invert_xaxis()                                      # oldest on the left
    ax.margins(x=0.01)


def _save(fig, path):
    fig.tight_layout()
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def plot_skyline_overlay(series, truth, truth_x, axis, k, title, path, legend_title=None,
                         ylabel="Rt", note=None):
    """Several skylines in one panel. `series`: list of dicts with label, color, x, med, lo, hi."""
    fig, ax = plt.subplots(figsize=(9, 4.8))
    for s in series:
        draw_skyline(ax, s["x"], s["med"], s["lo"], s["hi"], color=s["color"],
                     label=s.get("display", s["label"]), lw=1.5, alpha=0.15)
    if truth is not None:
        draw_skyline(ax, truth_x, truth, color="black", ls="--", lw=1.4, label="true Rt", zorder=5)
    finish_skyline_axes(ax, axis, k, ylabel=ylabel)
    ax.set_title(title if note is None else f"{title}\n{note}", fontsize=10)
    ax.legend(fontsize=8, title=legend_title, title_fontsize=8, loc="upper left",
              bbox_to_anchor=(1.01, 1))
    _save(fig, path)


def plot_run_skyline(table, tax, run, truth, path):
    """Rt skyline of a single run: posterior median (line) and 95% HPD (band)."""
    x = skyline_x(tax["edges"], tax["duration"], tax["axis"])
    k = len(table)
    fig, ax = plt.subplots(figsize=(8, 4.2))
    draw_skyline(ax, x, table["median"].values, table["hpd95_lower"].values,
                 table["hpd95_upper"].values, color="tab:blue",
                 label="posterior median and 95% HPD")
    if truth is not None:
        draw_skyline(ax, x, truth, color="black", ls="--", lw=1.4, label="true Rt", zorder=5)
    finish_skyline_axes(ax, tax["axis"], k, x=x, show_edges=True)
    ax.set_title(f"{run}: Rt skyline", fontsize=10)
    ax.legend(fontsize=8, loc="best")
    _save(fig, path)


def plot_rt_by_interval(data, hue, value, kind, truth, ylabel, title, path,
                        hue_order=None, palette=None, showfliers=True):
    """Every Rt interval side by side, one box/violin per run (or kind) within an interval.
    `data` needs the columns 'interval' (1 = oldest), `hue` and `value`."""
    n_int = data["interval"].nunique()
    n_hue = data[hue].nunique()
    fig, ax = plt.subplots(figsize=(max(7, 0.5 * n_int * n_hue + 3), 5))
    kw = dict(data=data, x="interval", y=value, hue=hue, hue_order=hue_order,
              palette=palette, ax=ax)
    if kind == "box":
        sns.boxplot(**kw, showfliers=showfliers, fliersize=1.5)
    else:
        sns.violinplot(**kw, cut=0, inner="quartile")
    pos = {iv: p for p, iv in enumerate(sorted(data["interval"].unique()))}
    if truth is not None:
        for iv, p in pos.items():
            ax.plot([p - 0.42, p + 0.42], [truth[iv - 1]] * 2, color="black", ls="--", lw=1.6,
                    zorder=6)
        title += "\n(black dashes = true Rt)"
    ax.axhline(1.0, color="0.5", ls=":", lw=1, zorder=0)
    ax.set_xlabel("Rt interval (1 = oldest)")
    ax.set_ylabel(ylabel)
    ax.set_title(title, fontsize=10)
    if ax.get_legend() is not None:
        sns.move_legend(ax, "upper left", bbox_to_anchor=(1.01, 1), fontsize=8, title=hue)
    _save(fig, path)


def rt_table(file_name, run, rt, col_stats, tax):
    """One row per Rt interval of a run (chronological) with Tracer-style summary values."""
    e = tax["edges"] if tax["axis"] != "interval" else np.full(len(rt.cols) + 1, np.nan)
    rows = []
    for i, c in enumerate(rt.cols, 1):
        st = col_stats[c]
        rows.append({"file": file_name, "run": run, "interval": i, "parameter": rt_label(i),
                     "log_column": c, "t_start_since_origin": e[i - 1], "t_end_since_origin": e[i],
                     "median": st["median"], "mean": st["mean"],
                     "hpd95_lower": st["hpd95_lower"], "hpd95_upper": st["hpd95_upper"],
                     "ESS": st["ESS"]})
    return pd.DataFrame(rows)


def add_rt_arguments(ap):
    """Command-line options for the Rt analysis (shared by both scripts)."""
    g = ap.add_argument_group("reproduction number (Rt) skyline")
    g.add_argument("--rt-regex", default=RT_REGEX,
                   help=f"regex that selects the Rt columns (default {RT_REGEX!r}); the columns "
                        "<id>.i0, <id>.i1, ... (or <id>.1, <id>.2, ...) of the first matching <id> are used")
    g.add_argument("--times-are-ages", action=argparse.BooleanOptionalAction, default=True,
                   help="the analysis used timesAreAges=true (BEAUti default): Rt value 1 in the "
                        "log is the most RECENT interval and --rt-times are ages. Use "
                        "--no-times-are-ages if value 1 is the oldest interval (default: on)")
    g.add_argument("--rt-times", type=float, nargs="*", default=None, metavar="T",
                   help="interior change times of the Rt skyline (number of intervals - 1 values), "
                        "as in the XML: ages if --times-are-ages, else time since the origin. "
                        "Default: logged .endtime columns, else equal spacing over the origin")
    g.add_argument("--origin-param", default=ORIGIN_PARAM,
                   help="column with the origin / process length (case-insensitive prefix "
                        "match, default 'origin' -> originBDMMPrime)")
    g.add_argument("--rt-duration", type=float, default=None,
                   help="process length (origin to present) to use instead of the origin column")
    g.add_argument("--rt-axis", choices=["since-origin", "before-present"], default="since-origin",
                   help="how the time axis of the skyline plots is labelled (default since-origin)")
    g.add_argument("--truth-rt", type=float, nargs="*", default=None, metavar="RT",
                   help="true Rt of every interval, OLDEST FIRST, drawn in the plots")


# --------------------------------------------------------------------------- #
# Main
# --------------------------------------------------------------------------- #
def find_column(columns, wanted, prefix_ok=False):
    """Case-insensitive column lookup (optionally falling back to a prefix match)."""
    lookup = {c.lower(): c for c in columns}
    hit = lookup.get(wanted.lower())
    if hit is None and prefix_ok:
        hit = next((c for c in columns if c.lower().startswith(wanted.lower())), None)
    return hit


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("folder", type=Path, help="folder containing the log files")
    ap.add_argument("-o", "--output", type=Path, default=Path("data/results/posterior_analysis"),
                    help="output folder (default: beast_analysis)")
    ap.add_argument("--pattern", default=r"^.+_combined\.log$",
                    help=r"regex the file NAME must match (default: ^.+_combined\.log$)")
    ap.add_argument("--burnin", type=float, default=0.1,
                    help="burn-in fraction to discard (default 0.1, like Tracer)")
    ap.add_argument("--compare", nargs="*", default=COMPARE_PARAMS,
                    help="parameters for box/violin comparison")
    add_rt_arguments(ap)
    args = ap.parse_args()

    rx = re.compile(args.pattern)
    files = sorted(p for p in args.folder.iterdir() if p.is_file() and rx.match(p.name))
    if not files:
        sys.exit(f"No files in {args.folder} match pattern {args.pattern!r}")
    print(f"Analysing {len(files)} file(s)")

    out = args.output
    (out / "stats").mkdir(parents=True, exist_ok=True)
    (out / "comparison").mkdir(exist_ok=True)
    sns.set_theme(style="whitegrid")

    all_stats = []
    samples_by_run = {}  # run -> post-burn-in DataFrame
    rt_info = {}         # run -> dict(rt, tax, table, post) for runs that have Rt columns

    for f in files:
        run = f.stem
        print(f"  {f.name}")
        df = read_log(f)
        if "Sample" not in df.columns or len(df) < 10:
            print(f"    skipped: no 'Sample' column or too few rows")
            continue
        step = float(np.median(np.diff(df["Sample"]))) if len(df) > 1 else 1.0
        post, n_burn = apply_burnin(df, args.burnin)
        samples_by_run[run] = post

        trace_dir = out / "traces" / run
        hist_dir = out / "histograms" / run
        trace_dir.mkdir(parents=True, exist_ok=True)
        hist_dir.mkdir(parents=True, exist_ok=True)

        col_stats = {}
        for col in df.columns:
            if col == "Sample":
                continue
            st = compute_stats(post[col].values, step)
            col_stats[col] = st
            all_stats.append({"file": f.name, "parameter": col, **st})
            plot_trace(df[col].values, df["Sample"].values, n_burn, col, run, st,
                       trace_dir / f"{safe_name(col)}.png")
            plot_hist(post[col].values, col, run, st, hist_dir / f"{safe_name(col)}.png")

        # ---- Rt skyline of this run ------------------------------------------
        rt = find_rt_columns(post.columns, args.rt_regex, args.times_are_ages)
        if not rt.cols:
            print("    no Rt columns found (see --rt-regex)")
            continue
        k = len(rt.cols)
        tax = rt_time_axis(k, post, rt, args)
        table = rt_table(f.name, run, rt, col_stats, tax)
        rt_info[run] = {"rt": rt, "tax": tax, "table": table, "post": post}
        order = "newest first in the log" if args.times_are_ages else "oldest first in the log"
        print(f"    Rt: {k} intervals ({rt.stem}.*, {order}); time grid: {tax['source']}"
              + ("" if tax["axis"] == "interval"
                 else f" {np.round(tax['edges'], 3).tolist()}"))
        print("        " + ", ".join(f"{rt_label(i)}={c}" for i, c in enumerate(rt.cols, 1)))
        if args.truth_rt is not None and len(args.truth_rt) != k:
            sys.exit(f"--truth-rt has {len(args.truth_rt)} values but {run} has {k} Rt intervals")
        (out / "skyline").mkdir(exist_ok=True)
        plot_run_skyline(table, tax, run, args.truth_rt,
                         out / "skyline" / f"{safe_name(run)}_Rt_skyline.png")

    stats_df = pd.DataFrame(all_stats)
    stats_df.to_csv(out / "stats" / "all_statistics.csv", index=False)
    # one CSV per file as well
    for fname, sub in stats_df.groupby("file"):
        sub.drop(columns="file").to_csv(out / "stats" / f"{Path(fname).stem}_statistics.csv",
                                        index=False)

    # ---- comparison plots ---------------------------------------------------
    for wanted in args.compare:
        rows = []
        actual = None
        for run, post in samples_by_run.items():
            col = find_column(post.columns, wanted)
            if col is None:
                print(f"  note: '{wanted}' not in {run}; run left out of that comparison")
                continue
            actual = col
            rows.append(pd.DataFrame({"run": run, "value": post[col].values}))
        if not rows:
            print(f"  '{wanted}' not found in any file, skipping")
            continue
        long_df = pd.concat(rows, ignore_index=True)
        for kind in ("box", "violin"):
            plot_comparison(long_df, actual, kind,
                            out / "comparison" / f"{safe_name(actual)}_{kind}.png")

    # focus summary for the key parameter
    sp = stats_df[stats_df["parameter"].str.lower().str.startswith("samplingproportion")]
    if not sp.empty:
        sp.to_csv(out / "stats" / "samplingProportion_summary.csv", index=False)

    # ---- Rt: compare every interval between the runs ------------------------
    if rt_info:
        pd.concat([v["table"] for v in rt_info.values()], ignore_index=True).to_csv(
            out / "stats" / "Rt_summary.csv", index=False)
        n_int = {run: len(v["rt"].cols) for run, v in rt_info.items()}
        missing = [r for r in samples_by_run if r not in rt_info]
        if missing:
            print(f"  WARNING: no Rt columns in {missing}; they are left out of the Rt comparison")
        if len(set(n_int.values())) > 1:
            print("\n  WARNING: the runs have different numbers of Rt intervals "
                  f"{n_int}; the Rt comparison and the combined skyline are skipped "
                  "(the individual skylines were made).")
        else:
            compare_rt_runs(rt_info, args, out)

    print(f"Done. Results in {out.resolve()}")


def compare_rt_runs(rt_info, args, out):
    """Box/violin plots per Rt interval across the runs and one overlay skyline plot."""
    runs = sorted(rt_info)
    k = len(rt_info[runs[0]]["rt"].cols)
    cdir = out / "comparison" / "Rt"
    cdir.mkdir(parents=True, exist_ok=True)

    parts = []
    for run in runs:
        info = rt_info[run]
        for i, c in enumerate(info["rt"].cols, 1):
            parts.append(pd.DataFrame({"run": run, "interval": i,
                                       "value": info["post"][c].values}))
    long_rt = pd.concat(parts, ignore_index=True)

    for i in range(1, k + 1):                       # one comparison plot per interval
        sub = long_rt[long_rt["interval"] == i]
        for kind in ("box", "violin"):
            plot_comparison(sub, rt_label(i), kind, cdir / f"{rt_label(i)}_{kind}.png")
    for kind in ("box", "violin"):                  # all intervals in one figure
        plot_rt_by_interval(long_rt, "run", "value", kind, args.truth_rt, "Rt",
                            f"Rt per interval: posterior of every run ({kind}plot)",
                            out / "comparison" / f"Rt_all_intervals_{kind}.png",
                            hue_order=runs, showfliers=True)

    # skyline overlay: every run (setup) of this tree in one panel
    pal = sns.color_palette("tab10" if len(runs) <= 10 else "husl", len(runs))
    series = []
    for run, color in zip(runs, pal):
        t, tax = rt_info[run]["table"], rt_info[run]["tax"]
        series.append({"label": run, "color": color,
                       "x": skyline_x(tax["edges"], tax["duration"], tax["axis"]),
                       "med": t["median"].values, "lo": t["hpd95_lower"].values,
                       "hi": t["hpd95_upper"].values})
    taxes = [rt_info[r]["tax"] for r in runs]
    axis = "interval" if any(t["axis"] == "interval" for t in taxes) else args.rt_axis
    if axis == "interval" and not all(t["axis"] == "interval" for t in taxes):
        print("  note: time grid unknown for some runs; overlay uses the interval number")
        for s in series:
            s["x"] = np.arange(k + 1, dtype=float)
    med_edges = np.median([t["edges"] for t in taxes], axis=0)
    med_dur = float(np.nanmedian([t["duration"] for t in taxes])) if axis != "interval" else np.nan
    tx = skyline_x(med_edges, med_dur, axis) if axis != "interval" else np.arange(k + 1.0)
    plot_skyline_overlay(series, args.truth_rt, tx, axis, k,
                         "Rt skyline of all runs: posterior median and 95% HPD",
                         out / "comparison" / "Rt_skyline_all_runs.png", legend_title="run")


if __name__ == "__main__":
    main()