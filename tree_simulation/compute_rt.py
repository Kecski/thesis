#!/usr/bin/env python3
"""
Effective reproductive number R_t and growth rate for remaster simulations, either
for an SIR model (from a .traj trajectory log) or for a birth-death(-skyline) model.

Models
------
sir          S + I -> 2I (per-pair rate beta), I -> removed (gamma),
             I -> sampled + removed (psi).
                 R_t         = beta(t) * S(t) / (gamma(t) + psi(t))
                 growth_rate = beta(t) * S(t) - gamma(t) - psi(t)
             S(t) comes from the trajectory, so the .traj file is required.

birth_death  births with rate lambda, deaths with rate mu, sampling (with removal) with
             rate psi; each may change at specific times (birth-death skyline).
                 R_t         = lambda(t) / (mu(t) + psi(t))
                 growth_rate = lambda(t) - mu(t) - psi(t)
             R_t depends on the rates only, so no trajectory is needed (a .traj path may
             still be passed; it is ignored). --period-end is required: it is the length
             of the examined period in years.

The model is taken from --model, or else from the config's  type = "sir" / "birth_death";
without either it is "sir". For birth_death, --beta/--gamma/--psi are lambda/mu/psi
(aliases --birth/--death/--sampling exist too). The config's birth_rate is divided by
population_size for sir (it is per capita there, the script's beta is per pair) and used
as lambda unchanged for birth_death.

Rates
-----
Every rate may be piecewise constant with any number of change points, using the same
convention as remaster's  rate="a b c" changeTimes="t1 t2":
n change times <-> n+1 values; value k applies on [t_k, t_{k+1}).
A rate given with a single value (and no times) is constant.

Examples
--------
# SIR, constant rates (beta is the per-pair rate from the <reaction>, i.e. already / N)
python compute_rt.py sir.traj --beta 3.65e-4 --gamma 29.63 --psi 0.79

# SIR, beta changes at t=0.1, 0.25 and 0.4; psi switches off at t=0.5
python compute_rt.py sir.traj \
    --beta 6e-4 2e-4 4.5e-4 2.5e-4 --beta-times 0.1 0.25 0.4 \
    --gamma 29.63 --psi 0.79 0 --psi-times 0.5 -o rt.csv --plot rt.png

# SIR, unknown rates: give the change times, estimate the values from the trajectory
python compute_rt.py sir.traj --estimate --beta-times 0.1 0.25 0.4 --psi-times 0.5

# birth-death skyline: R_t over 0.5 years with lambda changing at 0.2 and 0.4
python compute_rt.py --model birth_death --period-end 0.5 \
    --beta 99.6 60 40 --beta-times 0.2 0.4 --gamma 71.175 --psi 1.825 -o rt.csv

Reading the rates from the simulation config
--------------------------------------------
--config sim.toml reads birth_rate, death_rate, sampling_rate, change_times_birth,
change_times_death, change_times_sampling, type and (sir only) population_size.
Everything else is passed on the command line as usual. For a rate, anything given on
the command line (--X and/or --X-times) replaces that rate's config entry as a whole.
The config does not say when sampling stops (max_time minus the sequencing delay), so
tell the script with --sampling-stop (works for both models).

python compute_rt.py sir.traj --config sim.toml --sampling-stop 0.5 \
    --period-end 0.5 --n-sections 10 --start-date 2002.0 -o sections.csv --plot rt.png

Several trajectories in one file (sir)
--------------------------------------
The id in the "Sample" column selects the trajectory; --sample ID (default 0) picks it.
Only that trajectory is used for everything, so samples are never mixed.

Section averages and the plot (both models, in the same run)
------------------------------------------------------------
Give --n-sections, --period-end and --start-date. [0, period_end] is cut into equally
long sections (the first starts at 0, the last ends at period_end) and the TIME-WEIGHTED
mean of --variable (R or growth_rate) is computed in each one. --start-date is the date
of simulation time 0 as a decimal year (e.g. 2002.0); simulation time is in years, so
the last section ends at start + period_end.

Dates in the CSV are written as YYYY-MM-DD. A decimal year is converted to the calendar
day that contains that instant: the integer part is the year, the fraction is the elapsed
share of that year (365 or 366 days), so 2002.0 -> 2002-01-01 and 2002.5 -> 2002-07-02.
The end_date of one section is the start_date of the next.

Dates identical to episewer.R
-----------------------------
A decimal year has no exact day count (365 or 366 days), so converting it can land one day
away from the dates EpiSewer uses. To get exactly the same section dates as episewer.R,
give the same date range instead of --start-date. episewer.R cuts min(date) + delay ...
max(date) of flows.csv into n sections with seq(first, last, length.out = n + 1) and
truncates fractional days; boundary k is therefore  first + floor(k * days / n)  days.
  --dates-from flows.csv [--date-column date] [--sequencing-delay N]
  or --first-day YYYY-MM-DD --last-day YYYY-MM-DD
The section MEANS still use simulation time (--period-end); only the dates change.

python compute_rt.py sir.traj --config sim.toml --period-end 0.5 --n-sections 10 \
    --dates-from wastewater/tree_3/flows.csv --sequencing-delay 5 -o sections.csv

Output columns:  section (section_1, ...), variable (R / growth_rate), start_date,
                 end_date (YYYY-MM-DD), mean, sd
  * sd is not measured: it is the constant given by --sd (default 0.05).
  * Time with no infecteds (I = 0) is ignored (sir).
  * Rate changes inside a section are handled exactly.
  * --timepoints-out FILE also saves the underlying table: per logged time point (sir) or
    per constant-rate interval (birth_death).
  * --plot FILE.png draws R_t (or growth rate) over time with the section means on top.
    The x axis is in years since the start, or in decimal years if --start-date is given.
  * --plot-priors adds each section's prior, Normal(section mean, --sd), as a density
    shape centred in the section (drawn over mean +- 3 sd), i.e. exactly the mean and sd
    columns of the CSV.

Without --n-sections the script writes the table itself (default rt.csv) instead.

Input columns of a .traj: Sample, t, population, index, value (tab separated).
"""
import argparse
import calendar
import datetime as dt
import sys
from pathlib import Path

import numpy as np
import pandas as pd

RATES = ("beta", "gamma", "psi")


def ensure_parent(path):
    """Create the parent folder of an output file if it does not exist yet."""
    parent = Path(path).parent
    try:
        parent.mkdir(parents=True, exist_ok=True)
    except OSError as e:
        sys.exit(f"Cannot create the output folder {parent}: {e}")
MODELS = ("sir", "birth_death")
BD_NAMES = {"beta": "lambda", "gamma": "mu", "psi": "psi"}   # column names in birth_death tables


# ----------------------------------------------------------------------------
# Input (sir)
# ----------------------------------------------------------------------------
def load_wide(path, sus, inf, rem, smp, need_sus=True):
    """Long-format .traj -> one row per (Sample, t) with a column per population.

    With need_sus=False a missing susceptible population is tolerated (the result then has
    no 'S' column), so that the caller can recognise a birth-death trajectory."""
    df = pd.read_csv(path, sep="\t")
    needed = {"Sample", "t", "population", "value"}
    if not needed.issubset(df.columns):
        sys.exit(f"Expected columns {sorted(needed)}, found {list(df.columns)}")
    wide = (
        df.pivot_table(index=["Sample", "t"], columns="population",
                       values="value", aggfunc="sum")
        .reset_index()
        .sort_values(["Sample", "t"], kind="stable")
        .reset_index(drop=True)
    )
    found = [c for c in wide.columns if c not in ("Sample", "t")]
    for name in ((sus,) if need_sus else ()) + (inf, rem):
        if name not in wide.columns:
            hint = (" A trajectory without a susceptible population is a birth-death "
                    "simulation: use --model birth_death (or type = \"birth_death\" in the "
                    "config)." if name == sus else "")
            sys.exit(f"Population '{name}' not in file. Found: {found}.{hint}")
    if smp not in wide.columns:
        wide[smp] = 0.0
    return wide.rename(columns={sus: "S", inf: "I", rem: "removed", smp: "sampled"})


# ----------------------------------------------------------------------------
# Piecewise-constant rates
# ----------------------------------------------------------------------------
class PiecewiseRate:
    """values[k] applies on [times[k-1], times[k]); right-continuous at change times."""

    def __init__(self, name, values, times):
        self.name = name
        self.times = np.asarray(times, dtype=float)
        self.values = None if values is None else np.asarray(values, dtype=float)
        if np.any(np.diff(self.times) <= 0):
            sys.exit(f"--{name}-times must be strictly increasing.")
        if self.values is not None and len(self.values) != len(self.times) + 1:
            sys.exit(f"--{name}: got {len(self.values)} value(s) but {len(self.times)} change "
                     f"time(s); need exactly one more value than change times.")

    def at(self, t):
        return self.values[np.searchsorted(self.times, t, side="right")]

    def intervals(self):
        return np.concatenate([[-np.inf], self.times, [np.inf]])


# ----------------------------------------------------------------------------
# Estimation (sir: event counts / exposure, per interval)
# ----------------------------------------------------------------------------
def transitions(w):
    """Consecutive-row transitions, classified by the exact change they make.

    Classifying by the pattern of the jump (rather than e.g. dropping the last row)
    automatically excludes the PunctualReaction at maxTime, which removes many
    infecteds at once.
    """
    g = w.groupby("Sample", sort=False)
    nxt = g[["t", "S", "I", "removed", "sampled"]].shift(-1)
    valid = nxt["t"].notna().to_numpy()
    d = {c: (nxt[c] - w[c]).to_numpy()[valid] for c in ("S", "I", "removed", "sampled")}
    return {
        "t0": w["t"].to_numpy()[valid],
        "t1": nxt["t"].to_numpy()[valid],
        "S": w["S"].to_numpy()[valid],
        "I": w["I"].to_numpy()[valid],
        "beta": (d["S"] == -1) & (d["I"] == 1),                                   # infection
        "gamma": (d["I"] == -1) & (d["removed"] == 1) & (d["sampled"] == 0),      # removal
        "psi": (d["I"] == -1) & (d["sampled"] == 1),                              # sampling
    }


def estimate_piecewise(tr, rate):
    """MLE per interval: (#events with event time in interval) / (exposure in interval).

    Exposure is split exactly at the change times, so a long gap between two logged
    events that straddles a change time contributes to both intervals.
    """
    weight = tr["S"] * tr["I"] if rate.name == "beta" else tr["I"]
    edges = rate.intervals()
    est, counts = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        overlap = np.clip(np.minimum(tr["t1"], hi) - np.maximum(tr["t0"], lo), 0, None)
        exposure = np.sum(weight * overlap)
        n = int(np.sum(tr[rate.name] & (tr["t1"] >= lo) & (tr["t1"] < hi)))
        est.append(n / exposure if exposure > 0 else np.nan)
        counts.append(n)
    return np.array(est), counts


# ----------------------------------------------------------------------------
# Helpers
# ----------------------------------------------------------------------------
def add_change_rows(w, times):
    """Insert a row at each change time inside a sample's time range (state carried forward),
    so that R_t is also reported exactly where a rate steps."""
    ranges = w.groupby("Sample")["t"].agg(["min", "max"])
    extra = [{"Sample": s, "t": ct}
             for s, r in ranges.iterrows() for ct in times if r["min"] < ct < r["max"]]
    if not extra:
        return w
    out = pd.concat([w, pd.DataFrame(extra)], ignore_index=True)
    out = out.drop_duplicates(["Sample", "t"], keep="first")
    out = out.sort_values(["Sample", "t"], kind="stable").reset_index(drop=True)
    cols = ["S", "I", "removed", "sampled"]
    out[cols] = out.groupby("Sample")[cols].ffill()
    return out


def section_means(w, col, edges):
    """(sir) Time-weighted mean of w[col] in each [edges[k], edges[k+1]), one row per sample.

    The value in a row holds until the next row of the same sample (state and rates are
    constant in between, as long as rows exist at every change time). Time where the value
    is NaN (no infecteds) counts neither in the numerator nor the denominator. Sections
    a sample does not cover come out as NaN.
    """
    out = []
    for _, d in w.groupby("Sample", sort=True):
        t = d["t"].to_numpy()
        v = d[col].to_numpy()
        t_end = np.append(t[1:], t[-1])            # the last row holds for zero time
        ok = np.isfinite(v)
        v0 = np.where(ok, v, 0.0)
        res = np.full(len(edges) - 1, np.nan)
        for k, (lo, hi) in enumerate(zip(edges[:-1], edges[1:])):
            dur = np.clip(np.minimum(t_end, hi) - np.maximum(t, lo), 0, None) * ok
            total = dur.sum()
            if total > 0:
                res[k] = np.sum(dur * v0) / total
        out.append(res)
    return np.array(out)


def bd_intervals(rates, breakpoints):
    """(birth_death) One row per interval between consecutive breakpoints; rates are
    constant inside each interval as long as every change time is a breakpoint."""
    bp = np.asarray(breakpoints, dtype=float)
    t0, t1 = bp[:-1], bp[1:]
    mid = (t0 + t1) / 2
    tab = pd.DataFrame({"t_start": t0, "t_end": t1})
    for r in RATES:
        tab[BD_NAMES[r]] = rates[r].at(mid)
    tab["Rt"] = tab["lambda"] / (tab["mu"] + tab["psi"])
    tab["growth_rate"] = tab["lambda"] - tab["mu"] - tab["psi"]
    return tab


def interval_means(tab, col, edges):
    """(birth_death) Exact time-weighted mean of tab[col] over each [edges[k], edges[k+1])."""
    s, e, v = tab["t_start"].to_numpy(), tab["t_end"].to_numpy(), tab[col].to_numpy()
    res = np.full(len(edges) - 1, np.nan)
    for k, (lo, hi) in enumerate(zip(edges[:-1], edges[1:])):
        dur = np.clip(np.minimum(e, hi) - np.maximum(s, lo), 0, None)
        if dur.sum() > 0:
            res[k] = np.sum(dur * v) / dur.sum()
    return res


CONFIG_KEYS = {  # script rate -> (values key, change-times key) in the simulation config
    "beta": ("birth_rate", "change_times_birth"),
    "gamma": ("death_rate", "change_times_death"),
    "psi": ("sampling_rate", "change_times_sampling"),
}


def read_config(path):
    """Read type, birth/death/sampling rates and change times from the simulation TOML config.

    Returns (model, {rate: (values, times)}, population_size or None).
    For sir, birth_rate is per capita in the config while the script's beta is the per-pair
    rate used in the remaster reaction (X + I -> 2I), so beta = birth_rate / population_size.
    For birth_death, birth_rate is lambda and is used as is.
    """
    try:
        import tomllib
    except ImportError:
        sys.exit("--config needs Python 3.11+ (module tomllib).")
    try:
        with open(path, "rb") as f:
            cfg = tomllib.load(f)
    except (OSError, tomllib.TOMLDecodeError) as e:
        sys.exit(f"Cannot read config {path}: {e}")

    model = cfg.get("type", "sir")
    if model not in MODELS:
        sys.exit(f"Config type is '{model}'; this script supports: {', '.join(MODELS)}.")
    n = None
    if model == "sir":
        n = cfg.get("population_size")
        if not isinstance(n, (int, float)) or isinstance(n, bool) or n <= 0:
            sys.exit(f"Config {path}: 'population_size' must be a positive number "
                     f"for the SIR model.")
        n = float(n)

    def as_list(key, val):
        val = [val] if isinstance(val, (int, float)) and not isinstance(val, bool) else val
        if not isinstance(val, list) or not all(
                isinstance(x, (int, float)) and not isinstance(x, bool) for x in val):
            sys.exit(f"Config {path}: '{key}' must be a number or a list of numbers.")
        return [float(x) for x in val]

    out = {}
    for r, (vkey, tkey) in CONFIG_KEYS.items():
        if vkey not in cfg:
            continue
        vals = as_list(vkey, cfg[vkey])
        if not vals:
            continue
        times = as_list(tkey, cfg.get(tkey, []))
        if r == "beta" and model == "sir":
            vals = [v / n for v in vals]
        out[r] = (vals, times)
    return model, out, n


def fmt(x):
    return "nan" if np.isnan(x) else f"{x:.6g}"


def decimal_year_to_date(x):
    """Calendar day containing the instant given as a decimal year.

    2002.0 is 1 Jan 2002 00:00; the fraction is the elapsed share of that calendar year
    (365 or 366 days), so 2002.5 is noon on 2 Jul 2002 -> 2002-07-02. Instants map to the
    day that contains them (no rounding up).
    """
    year = int(np.floor(x))
    ndays = 366 if calendar.isleap(year) else 365
    day = int(np.floor((x - year) * ndays + 1e-6))      # 1e-6: float noise at exact days
    return dt.date(year, 1, 1) + dt.timedelta(days=day)


def resolve_day_range(a):
    """(first_day, last_day) of the examined period as datetime.date, defined like episewer.R:
    first = min(date) + sequencing delay and last = max(date) of the date column of a CSV
    (--dates-from, e.g. the flows.csv EpiSewer reads), or both given explicitly."""
    def parse(s, what):
        try:
            return dt.datetime.strptime(s, "%Y-%m-%d").date()
        except ValueError:
            sys.exit(f"{what} must be a date written as YYYY-MM-DD, got '{s}'.")

    if a.dates_from:
        if a.first_day or a.last_day:
            sys.exit("Use either --dates-from or --first-day/--last-day, not both.")
        try:
            col = pd.read_csv(a.dates_from, usecols=[a.date_column])[a.date_column]
        except (OSError, ValueError) as e:
            sys.exit(f"Cannot read column '{a.date_column}' from {a.dates_from}: {e}")
        try:
            days = pd.to_datetime(col, format="%Y-%m-%d")
        except (ValueError, TypeError):
            sys.exit(f"Column '{a.date_column}' of {a.dates_from} must hold dates written "
                     f"as YYYY-MM-DD.")
        if days.isna().any():
            sys.exit(f"Column '{a.date_column}' of {a.dates_from} has empty dates.")
        first = days.min().date() + dt.timedelta(days=a.sequencing_delay)
        last = days.max().date()
    else:
        if not (a.first_day and a.last_day):
            sys.exit("--first-day and --last-day must be given together.")
        if a.sequencing_delay:
            sys.exit("--sequencing-delay only applies to --dates-from; with --first-day "
                     "give the first day with the delay already added.")
        first, last = parse(a.first_day, "--first-day"), parse(a.last_day, "--last-day")
    if last <= first:
        sys.exit(f"The examined period is empty: first day {first} is not before last day {last}.")
    print(f"Section dates follow the day range {first} to {last} (as in episewer.R).",
          file=sys.stderr)
    return first, last


def section_dates_by_days(first, last, n):
    """n+1 section boundaries between two dates: first + floor(k * days / n) whole days.

    This is exactly what episewer.R does with seq(first, last, length.out = n + 1) whose
    fractional dates are truncated to whole days; integer arithmetic gives the same values.
    """
    span = (last - first).days
    return [first + dt.timedelta(days=(k * span) // n) for k in range(n + 1)]


def write_sections(path, edges, means, variable, dates, sd):
    """Write the section CSV (dates as YYYY-MM-DD) and echo it to stderr.
    dates: the n+1 section boundaries as datetime.date."""
    n = len(means)
    ensure_parent(path)
    pd.DataFrame({
        "section": [f"section_{k + 1}" for k in range(n)],
        "variable": variable,
        "start_date": [d.isoformat() for d in dates[:-1]],
        "end_date": [d.isoformat() for d in dates[1:]],
        "mean": means,
        "sd": sd,
    }).to_csv(path, index=False)
    print(f"Wrote {n} sections to {path}", file=sys.stderr)
    if any(dates[k] == dates[k + 1] for k in range(n)):
        print("WARNING: some sections are shorter than one day, so their start_date and "
              "end_date are the same calendar day.", file=sys.stderr)
    for k in range(n):
        note = "" if np.isfinite(means[k]) else "   (no infecteds / no data)"
        print(f"  section_{k + 1}  [{edges[k]:.4f}, {edges[k + 1]:.4f}) y  "
              f"{dates[k]} -> {dates[k + 1]}  mean {variable} = {fmt(means[k])}{note}",
              file=sys.stderr)


def make_plot(path, x, y, variable, x0, has_start, xmax, change_times, edges, means,
              prior_sd=None):
    """Step plot of R_t (or growth rate) with optional section means and priors.

    x, y are the step vertices (value y[i] holds from x[i] to x[i+1]), in simulation
    time; x0 shifts the axis to decimal years. With prior_sd, the Normal(mean, prior_sd)
    of every section is drawn as a vertical density shape centred in the section (shown
    over mean +- 3 sd, its peak is scaled to 90% of the section's width).
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    label = "$R_t$" if variable == "R" else "growth rate"
    fig, ax = plt.subplots(figsize=(8, 4.2))
    ax.step(x0 + np.asarray(x, float), y, where="post", lw=1.2, color="C0", label=label)
    ax.axhline(1 if variable == "R" else 0, color="grey", ls="--", lw=0.8)
    for ct in change_times:
        ax.axvline(x0 + ct, color="grey", ls=":", lw=0.6)
    if means is not None:
        first = True
        for k in range(len(means)):
            if np.isfinite(means[k]):
                ax.hlines(means[k], x0 + edges[k], x0 + edges[k + 1], colors="k", lw=2.5,
                          label="section mean" if first else None)
                first = False
        for e in edges:
            ax.axvline(x0 + e, color="grey", lw=0.4, alpha=0.5)
        if prior_sd is not None:
            z = np.linspace(-3, 3, 121)
            shape = np.exp(-z ** 2 / 2)                  # density relative to its peak
            first = True
            for k in range(len(means)):
                if not np.isfinite(means[k]):
                    continue
                mid = x0 + (edges[k] + edges[k + 1]) / 2
                half = 0.45 * (edges[k + 1] - edges[k]) * shape
                yy = means[k] + prior_sd * z
                ax.fill_betweenx(yy, mid - half, mid + half, color="C1", alpha=0.15, lw=0,
                                 label=f"prior: Normal(mean, sd={prior_sd:g})" if first else None)
                ax.plot(np.concatenate([mid - half, (mid + half)[::-1]]),
                        np.concatenate([yy, yy[::-1]]), color="C1", lw=0.6, alpha=0.5)
                first = False
    if xmax is not None:
        ax.set_xlim(x0, x0 + xmax)
    ax.ticklabel_format(axis="x", useOffset=False)     # no "+2.002e3" offset on decimal years
    ax.set_xlabel("year" if has_start else "time (years since start)")
    ax.set_ylabel(label)
    ax.legend()
    fig.tight_layout()
    ensure_parent(path)
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(f"Saved plot to {path}", file=sys.stderr)


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("traj", nargs="?",
                   help=".traj file (required for sir, ignored for birth_death)")
    p.add_argument("--model", choices=MODELS,
                   help="sir or birth_death (default: the config's 'type', else sir)")
    aliases = {"beta": ("--birth", "per-pair infection rate for sir (the remaster reaction "
                                   "rate, i.e. already / N); lambda for birth_death"),
               "gamma": ("--death", "removal rate (sir) / death rate mu (birth_death)"),
               "psi": ("--sampling", "sampling rate (I -> sampled + removed)")}
    for r, (alias, what) in aliases.items():
        p.add_argument(f"--{r}", alias, dest=r, type=float, nargs="+", metavar="V",
                       help=f"{what}; one value per interval")
        p.add_argument(f"--{r}-times", f"{alias}-times", dest=f"{r}_times", type=float,
                       nargs="+", default=None, metavar="T",
                       help=f"change times for {r} (one fewer than the number of values)")
    p.add_argument("--config", metavar="TOML",
                   help="simulation config (TOML). Reads type, birth_rate / death_rate / "
                        "sampling_rate and change_times_birth / _death / _sampling, and for "
                        "sir population_size (beta = birth_rate / population_size). For a "
                        "rate, anything given on the command line (--X and/or --X-times) "
                        "replaces that rate's config entry completely")
    p.add_argument("--sampling-stop", type=float, metavar="T",
                   help="sampling is switched off from time T on: appends a change time T "
                        "and a sampling rate 0 to psi (whether psi came from the config or "
                        "the command line)")
    p.add_argument("--estimate", action="store_true",
                   help="sir only: estimate every rate whose values are not given, per "
                        "interval, from the trajectory")
    p.add_argument("--no-change-rows", action="store_true",
                   help="sir only: do not insert extra output rows at the change times")
    p.add_argument("--susceptible", default="S", help="susceptible population name (default S)")
    p.add_argument("--infected", default="I", help="infected population name (default I)")
    p.add_argument("--removed", default="removed", help="removed population name (default removed)")
    p.add_argument("--sampled", default="sampled", help="sampled population name (default sampled)")
    p.add_argument("--start-date", type=float, metavar="YEAR",
                   help="date of simulation time 0 as a decimal year, e.g. 2002.0 (section "
                        "dates are then derived from decimal years; also shifts the plot's "
                        "time axis). Alternative to the day range below")
    p.add_argument("--dates-from", metavar="CSV",
                   help="section dates exactly as in episewer.R: read the dates of this CSV "
                        "(the flows.csv EpiSewer uses). The period runs from min(date) + "
                        "--sequencing-delay to max(date)")
    p.add_argument("--date-column", default="date", metavar="NAME",
                   help="column of --dates-from holding the dates (default date)")
    p.add_argument("--sequencing-delay", type=int, default=0, metavar="DAYS",
                   help="days added to the first date of --dates-from (default 0; same as "
                        "episewer.R's --sequencing_delay)")
    p.add_argument("--first-day", metavar="YYYY-MM-DD",
                   help="alternative to --dates-from: first day of the examined period "
                        "(needs --last-day)")
    p.add_argument("--last-day", metavar="YYYY-MM-DD",
                   help="last day of the examined period (needs --first-day)")
    p.add_argument("--period-end", type=float, metavar="T",
                   help="end of the examined period in years (it starts at 0). Required "
                        "for birth_death and for sections; for sir without sections it "
                        "only limits the plot")
    p.add_argument("--n-sections", type=int, metavar="N",
                   help="section mode: number of equally long sections of [0, period-end]")
    p.add_argument("--variable", choices=["R", "growth_rate"], default="R",
                   help="section mode / plot: variable to use (default R)")
    p.add_argument("--sd", type=float, default=0.05,
                   help="section mode: value written to the sd column; it is not measured "
                        "(default 0.05)")
    p.add_argument("--sample", type=int, default=0, metavar="ID",
                   help="sir: which trajectory to examine: the id in the 'Sample' column of "
                        "the .traj file (default 0). Everything uses only this trajectory; "
                        "samples are never mixed")
    p.add_argument("--plot-priors", action="store_true",
                   help="with --plot and --n-sections: also draw each section's prior, a "
                        "Normal(section mean, --sd), as a density shape centred in the "
                        "section on top of the R_t curve")
    p.add_argument("--timepoints-out", metavar="CSV",
                   help="section mode: also write the underlying table here (per logged "
                        "time point for sir, per constant-rate interval for birth_death)")
    p.add_argument("-o", "--out", default=None,
                   help="output CSV (default rt.csv, or sections.csv in section mode)")
    p.add_argument("--plot", metavar="PNG",
                   help="save a plot of R_t (or growth rate) over time; with --n-sections "
                        "the section means are drawn on top")
    a = p.parse_args()

    section_mode = a.n_sections is not None
    day_mode = bool(a.dates_from or a.first_day or a.last_day)
    if day_mode and a.start_date is not None:
        sys.exit("Give the section dates either as --start-date (decimal year) or as a day "
                 "range (--dates-from, or --first-day and --last-day), not both.")
    if section_mode:
        if a.period_end is None:
            sys.exit("Section mode needs both --n-sections and --period-end.")
        if a.n_sections < 1:
            sys.exit("--n-sections must be >= 1.")
        if a.start_date is None and not day_mode:
            sys.exit("Section mode needs the dates of the sections: --start-date YEAR (a "
                     "decimal year such as 2002.0), or a day range (--dates-from FILE, or "
                     "--first-day and --last-day).")
    if a.period_end is not None and a.period_end <= 0:
        sys.exit("--period-end must be > 0.")
    if a.start_date is not None:
        if not np.isfinite(a.start_date):
            sys.exit("--start-date must be a finite number such as 2002.0.")
        if section_mode and not (1 <= a.start_date and a.start_date + a.period_end < 9999):
            sys.exit("--start-date + --period-end must fall between the years 1 and 9998 "
                     "to be written as calendar dates.")
    sec_dates = None                       # the n+1 section boundaries as calendar dates
    if section_mode:
        if day_mode:
            sec_dates = section_dates_by_days(*resolve_day_range(a), a.n_sections)
        else:
            e = np.linspace(0.0, a.period_end, a.n_sections + 1)
            sec_dates = [decimal_year_to_date(float(x)) for x in np.round(a.start_date + e, 10)]
    if a.plot_priors:
        if not (a.plot and section_mode):
            sys.exit("--plot-priors needs --plot FILE and section mode (--n-sections).")
        if not a.sd > 0:
            sys.exit("--sd must be > 0 to draw the priors.")
    out_path = a.out or ("sections.csv" if section_mode else "rt.csv")
    var_col = {"R": "Rt", "growth_rate": "growth_rate"}[a.variable]

    # ---- model ----------------------------------------------------------------
    cfg_model, cfg_rates, cfg_n = read_config(a.config) if a.config else (None, {}, None)
    if a.model and cfg_model and a.model != cfg_model:
        sys.exit(f"--model {a.model} contradicts the config's type = \"{cfg_model}\".")
    model = a.model or cfg_model
    implicit = model is None                      # neither --model nor a config type given
    model = model or "sir"

    w = None
    if model == "sir":
        if a.traj is None:
            sys.exit("The sir model needs the .traj file (first argument).")
        w = load_wide(a.traj, a.susceptible, a.infected, a.removed, a.sampled,
                      need_sus=not implicit)
        if "S" not in w.columns:                  # only possible when the model was implicit
            print(f"Note: the trajectory has no '{a.susceptible}' population, so this is "
                  f"a birth-death simulation; using model birth_death. (Say so with "
                  f"--model birth_death or type = \"birth_death\" in the config.)",
                  file=sys.stderr)
            model, w = "birth_death", None
    print(f"Model: {model}", file=sys.stderr)

    if model == "sir":
        available = sorted(w["Sample"].unique().tolist())
        if a.sample not in available:
            shown = available if len(available) <= 20 else f"{available[:10]} ... {available[-5:]}"
            sys.exit(f"--sample {a.sample} not found. The file contains {len(available)} "
                     f"trajectory id(s): {shown}")
        w = w[w["Sample"] == a.sample].reset_index(drop=True)
        print(f"Using trajectory (Sample) {a.sample} "
              f"[{len(available)} in file, {len(w)} logged time points]", file=sys.stderr)
        if cfg_n is not None:
            n_traj = float(w[["S", "I", "removed"]].iloc[0].sum())
            if abs(n_traj - cfg_n) > 0.5:
                print(f"WARNING: config population_size = {cfg_n:g}, but the trajectory "
                      f"starts with S + I + removed = {n_traj:g}.", file=sys.stderr)
    else:
        if a.period_end is None:
            sys.exit("The birth_death model needs --period-end (length of the examined "
                     "period in years).")
        if a.traj:
            print("Note: birth_death does not use the trajectory; ignoring it.", file=sys.stderr)

    # ---- rates: command line > config > (estimation) ---------------------------
    spec, source = {}, {}
    for r in RATES:
        vals, times = getattr(a, r), getattr(a, f"{r}_times")
        if vals is not None or times is not None:      # command line wins, as a pair
            spec[r], source[r] = (vals, times or []), "given"
            if r in cfg_rates:
                print(f"Note: --{r}/--{r}-times given, so the config's {CONFIG_KEYS[r][0]} "
                      f"is ignored.", file=sys.stderr)
        elif r in cfg_rates:
            spec[r] = cfg_rates[r]
            how = ("birth_rate / population_size" if (r == "beta" and model == "sir")
                   else CONFIG_KEYS[r][0])
            source[r] = f"from config: {how}"
        else:
            spec[r], source[r] = (None, []), "given"
    if a.sampling_stop is not None:
        vals, times = spec["psi"]
        if times and a.sampling_stop <= times[-1]:
            sys.exit(f"--sampling-stop ({a.sampling_stop}) must be after the last psi change "
                     f"time ({times[-1]}).")
        spec["psi"] = (None if vals is None else list(vals) + [0.0], list(times) + [a.sampling_stop])
        source["psi"] += f"; sampling stops at t={a.sampling_stop:g}"
    rates = {r: PiecewiseRate(r, *spec[r]) for r in RATES}

    # ---- fill in missing values by estimation (sir only) -----------------------
    missing = [r for r in RATES if rates[r].values is None]
    if missing:
        if model != "sir":
            sys.exit(f"Missing rate(s): {', '.join(missing)}. The birth_death model cannot "
                     f"estimate rates; give them with --beta/--gamma/--psi (lambda, mu, psi) "
                     f"or in --config.")
        if not a.estimate:
            sys.exit(f"Missing --{' --'.join(missing)}. Provide the values or add --estimate.")
        tr = transitions(w)
        for r in missing:
            vals, counts = estimate_piecewise(tr, rates[r])
            rates[r].values = vals
            source[r] = "estimated, events per interval = " + ",".join(map(str, counts))

    names = BD_NAMES if model == "birth_death" else {r: r for r in RATES}
    print("Rates used (value per interval; change times in brackets):", file=sys.stderr)
    for r in RATES:
        rt = rates[r]
        print(f"  {names[r]:<6} [{', '.join(fmt(x) for x in rt.times)}]  "
              f"values = [{', '.join(fmt(x) for x in rt.values)}]   ({source[r]})",
              file=sys.stderr)
    change_times = np.unique(np.concatenate([rates[r].times for r in RATES]))
    edges = means = None
    plot_x = plot_y = None
    xmax = a.period_end

    if model == "birth_death":
        # ---- birth-death skyline: R_t is a step function of the rates --------------
        horizon = a.period_end
        inside = change_times[(change_times > 0) & (change_times < horizon)]
        if len(inside) < len(change_times):
            print(f"Note: change time(s) outside (0, {horizon:g}) do not affect the examined "
                  f"period.", file=sys.stderr)
        tab = bd_intervals(rates, np.concatenate([[0.0], inside, [horizon]]))
        if not np.all(np.isfinite(tab["Rt"])):
            sys.exit("R_t is undefined: mu + psi is 0 in some interval.")
        print("R_t per constant-rate interval:", file=sys.stderr)
        for _, row in tab.iterrows():
            print(f"  [{row.t_start:.4f}, {row.t_end:.4f})  R = {fmt(row.Rt)}  "
                  f"growth rate = {fmt(row.growth_rate)}", file=sys.stderr)
        if section_mode:
            edges = np.linspace(0.0, horizon, a.n_sections + 1)
            fine = bd_intervals(rates, np.unique(np.concatenate(
                [[0.0], inside, [horizon], edges])))
            means = interval_means(fine, var_col, edges)
            write_sections(out_path, edges, means, a.variable, sec_dates, a.sd)
            if a.timepoints_out:
                ensure_parent(a.timepoints_out)
                tab.to_csv(a.timepoints_out, index=False)
                print(f"Wrote interval table to {a.timepoints_out}", file=sys.stderr)
        else:
            ensure_parent(out_path)
            tab.to_csv(out_path, index=False)
            print(f"Wrote {len(tab)} intervals to {out_path}", file=sys.stderr)
        plot_x = np.append(tab["t_start"].to_numpy(), horizon)
        plot_y = np.append(tab[var_col].to_numpy(), tab[var_col].iloc[-1])
        plot_changes = inside
    else:
        # ---- SIR: R_t from the trajectory --------------------------------------------
        # Section means need a row at every change time to be exact, so section mode always adds them.
        if (section_mode or not a.no_change_rows) and len(change_times):
            w = add_change_rows(w, change_times)

        t = w["t"].to_numpy()
        for r in RATES:
            w[r] = rates[r].at(t)
        w["Rt"] = w["beta"] * w["S"] / (w["gamma"] + w["psi"])
        w["growth_rate"] = w["beta"] * w["S"] - w["gamma"] - w["psi"]
        w.loc[w["I"] <= 0, ["Rt", "growth_rate"]] = np.nan   # undefined once the epidemic is over

        cols = ["Sample", "t", "S", "I", "beta", "gamma", "psi", "Rt", "growth_rate"]
        if section_mode:
            if w["t"].max() < a.period_end:
                print(f"WARNING: trajectory {a.sample} ends at t={w['t'].max():.4f}, before "
                      f"--period-end ({a.period_end}); sections beyond that are empty.",
                      file=sys.stderr)
            edges = np.linspace(0.0, a.period_end, a.n_sections + 1)
            means = section_means(w, var_col, edges)[0]
            write_sections(out_path, edges, means, a.variable, sec_dates, a.sd)
            if a.timepoints_out:
                ensure_parent(a.timepoints_out)
                w[cols].to_csv(a.timepoints_out, index=False)
                print(f"Wrote per-time-point table to {a.timepoints_out}", file=sys.stderr)
        else:
            ensure_parent(out_path)
            w[cols].to_csv(out_path, index=False)
            print(f"Wrote {len(w)} rows to {out_path}", file=sys.stderr)

        # ---- threshold crossings (R_t can go back up when rates change) ----------
        for s, d in w.dropna(subset=["Rt"]).groupby("Sample"):
            above = (d["Rt"] >= 1).to_numpy()
            idx = np.flatnonzero(above[1:] != above[:-1]) + 1
            if len(idx) == 0:
                print(f"Sample {s}: R_t stays {'>= 1' if above[0] else '< 1'} throughout "
                      f"(starts at {d['Rt'].iloc[0]:.3f})", file=sys.stderr)
                continue
            msgs = [f"t={d['t'].iloc[i]:.4f} {'up' if above[i] else 'down'}" for i in idx[:10]]
            more = f" (+{len(idx) - 10} more)" if len(idx) > 10 else ""
            print(f"Sample {s}: R_t starts at {d['Rt'].iloc[0]:.3f}; crosses 1 at "
                  f"{'; '.join(msgs)}{more}", file=sys.stderr)
        plot_x, plot_y, plot_changes = w["t"].to_numpy(), w[var_col].to_numpy(), change_times

    # ---- plot -----------------------------------------------------------------
    if a.plot:
        has_start = a.start_date is not None
        make_plot(a.plot, plot_x, plot_y, a.variable, a.start_date if has_start else 0.0,
                  has_start, xmax, plot_changes, edges, means,
                  prior_sd=a.sd if a.plot_priors else None)


if __name__ == "__main__":
    main()