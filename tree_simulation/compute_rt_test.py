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
             S(t) comes from the trajectory, so the .traj file is required. These formulas
             give the expected R_t; the section values in section mode are counted from the
             events of the trajectory instead (see "Counting the events of a trajectory").

birth_death  births with rate lambda, deaths with rate mu, sampling (with removal) with
             rate psi; each may change at specific times (birth-death skyline).
                 R_t         = lambda(t) / (mu(t) + psi(t))
                 growth_rate = lambda(t) - mu(t) - psi(t)
             The rates alone give R_t, but a simulated tree is one random draw, so what
             happened in it differs from the rates. If a .traj is given, the section means
             are therefore taken from the events in the trajectory (see "Counting the events
             of a trajectory" below); without one, or with --rates-only, they come from the
             rates.
             --period-end is required: it is the length of the examined period in years.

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

# birth-death with its trajectory: section means from the events of the simulated tree
python compute_rt.py bd.traj --model birth_death --config bd.toml --sampling-stop 0.5 \
    --period-end 0.5 --n-sections 10 --start-date 2002.0 -o sections.csv --plot rt.png

# trajectory plots (I, sampled, R_t with I; for sir also S, R and S/I/R together)
python compute_rt.py sir.traj --config sir.toml --sampling-stop 0.5 --period-end 0.5 \
    --n-sections 10 --start-date 2002.0 -o sections.csv --plot-dir plots/

Reading the rates from the simulation config
--------------------------------------------
--config sim.toml reads birth_rate, death_rate, sampling_rate, change_times_birth,
change_times_death, change_times_sampling, type and (sir only) population_size.
Everything else is passed on the command line as usual. For a rate, anything given on
the command line (--X and/or --X-times) replaces that rate's config entry as a whole.
The config does not say when sampling stops (max_time minus the sequencing delay), so
tell the script with --sampling-stop (works for both models). From that time on psi is 0
and the death rate (gamma, or mu in the birth-death model) is higher by the sampling rate
that stopped: sampled individuals become plain deaths, so gamma + psi and R_t do not jump.

python compute_rt.py sir.traj --config sim.toml --sampling-stop 0.5 \
    --period-end 0.5 --n-sections 10 --start-date 2002.0 -o sections.csv --plot rt.png

Several trajectories in one file (sir)
--------------------------------------
The id in the "Sample" column selects the trajectory; --sample ID (default 0) picks it.
Only that trajectory is used for everything, so samples are never mixed.

Counting the events of a trajectory (birth_death with a .traj; sir in section mode)
-----------------------------------------------------------------------------------
A simulation is one random draw, so what happened in it differs from what the rates say. In
each section the script therefore counts the events in the trajectory and reports the
realized values
    R           = births / (deaths + samplings)
    growth_rate = (births - deaths - samplings) / integral of I dt
These go into the mean column. Every jump of the logged trajectory is one event:
    birth_death:  birth = I +1;  death = I -1 without a new sampled;  sampling = I -1 with
                  sampled +1.
    sir:          infection (the births) = S -1 and I +1;  removal (the deaths) = I -1 and
                  removed +1 without a new sampled;  sampling = I -1 with sampled +1.
For birth_death this is lambda / (mu + psi) and lambda - mu - psi with every rate estimated
from that section alone. For sir the infection rate per infected is beta * S, which falls as
S does, so R is the average of beta * S(t) / (gamma + psi) over the section weighted by the
number of infecteds I(t) (it is not the time-weighted mean of the old S(t) formula).
The rates (config / command line) still draw the step curve in --plot (sir: the curve from
S(t)), with the realized section means on top, and the counts are printed next to each
section on stderr together with the value the rates (and S(t)) give. Notes:
  * Few events make a noisy section; the counts show how much to trust it. R is empty (nan)
    where a section has no deaths/removals or samplings, growth_rate where it has no
    infecteds.
  * The trajectory must be logged at every event. If jumps other than single births /
    infections / deaths / removals / samplings are found, a warning says how many were
    missed.
  * --estimate also works (rates per change-time interval from the trajectory, when they are
    not given). --rates-only brings back the old behaviour: birth_death takes the means from
    the rates alone, sir takes the time-weighted means of beta * S(t) / (gamma + psi).
  * birth_death: --timepoints-out (or the CSV without --n-sections) gets the columns
    n_births, n_deaths, n_samplings, exposure, Rt_realized and growth_rate_realized per
    constant-rate interval. sir keeps its table per logged time point (the counts per
    interval and section are on stderr).
  * Without --n-sections sir has no sections: the table per logged time point and the curve
    from S(t) are as before.

Section averages and the plot (both models, in the same run)
------------------------------------------------------------
Give --n-sections, --period-end and --start-date. The examined period (simulation time 0
to period_end, or see "Sequencing delay" below) is cut into equally long sections and the
TIME-WEIGHTED mean of --variable (R or growth_rate) is computed in each one. --start-date
is the date on which section_1 starts, as a decimal year (e.g. 2002.0); simulation time
is in years, so the last section ends at start + period_end.

Dates in the CSV are written as YYYY-MM-DD. A decimal year is converted to the calendar
day that contains that instant: the integer part is the year, the fraction is the elapsed
share of that year (365 or 366 days), so 2002.0 -> 2002-01-01 and 2002.5 -> 2002-07-02.
The end_date of one section is the start_date of the next.

Sequencing delay
----------------
--sequencing-delay DAYS (default 0) models a perfect wastewater surveillance whose data
arrive DAYS days before the sequencing data. With l = --period-end (the length of the
sequencing period, in years) and delta = DAYS / 365 years, the simulation lasts l + delta:
  * simulation time 0 is the date --start-date minus DAYS days (2002.0 and 14 days: the
    outbreak starts on 2001-12-18). The plots and the dates in DIR/stats/ start there.
  * the sections cover simulation time delta to delta + l: the first DAYS days are not used
    (wastewater data) and the DAYS days after time l are. Section_1 starts on --start-date
    and the last section ends on --start-date + l, so the dates in the CSV do not change.
  * every time-series plot shows the whole simulation with two vertical lines: at time delta
    (= --start-date) "Earliest used wastewater data" and at time l (= --start-date + l -
    DAYS days) "Latest possible sequenced sample".
--sampling-stop is a time in the simulation and is not changed; if sampling stops DAYS
days before the end of the simulation, that time is l = --period-end, the second line.

Output columns:  section (section_1, ...), variable (R / growth_rate), start_date,
                 end_date (YYYY-MM-DD), mean, sd
  * sd is not measured: it is the constant given by --sd (default 0.05).
  * Time with no infecteds (I = 0) is ignored (sir).
  * Rate changes inside a section are handled exactly.
  * --timepoints-out FILE also saves the underlying table: per logged time point (sir) or
    per constant-rate interval (birth_death).
  * --plot FILE.png draws R_t (or growth rate) over time with the section means on top.
    The x axis shows calendar dates if --start-date is given, else years since the start.
  * --plot-priors adds each section's prior, Normal(section mean, --sd), as a density
    shape centred in the section (drawn over mean +- 3 sd), i.e. exactly the mean and sd
    columns of the CSV.
  * --plot-dir DIR (any model, section mode or not; needs the .traj) writes the trajectory
    plots of the chosen --sample into DIR, creating it if needed:
        infected_I.png                I over time
        sampled.png                   cumulative number sampled
        Rt_and_I.png                  R_t above I, two panels on one time axis (named
                                      growth_rate_and_I.png with --variable growth_rate)
        susceptible_S.png, removed_R.png, SIR.png      (sir only; SIR.png has S, I, R)
        Rt_given.png                  the given R_t over time with the section means on top
                                      (the CSV's mean column; none without --n-sections).
                                      birth_death: lambda / (mu + psi) from the rates, a step
                                      curve; sir: beta * S(t) / (gamma + psi) at every logged
                                      time point, i.e. the R_t curve of the epidemic
      (growth_rate_given.png with --variable growth_rate)
    In the population plots the whole trajectory is drawn and a vertical line marks
    --period-end if given; the R_t plot looks like --plot and stops at the end of the
    examined period. The x axis follows --start-date like --plot does. Dotted lines mark rate
    change times.
    The plotted populations are also written to DIR/stats/ as tables with two columns:
        infected_I.csv, sampled.csv, removed_R.csv (sir only)      columns: date, size
    One row per logged time point, date with the time of day (YYYY-MM-DD HH:MM:SS; if several
    points fall in the same second the last one is kept), size the number of individuals
    (sampled and removed are cumulative). Without --start-date the first column is 'time'
    (years since the start) instead of 'date'.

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
# Input (.traj)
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
    has_sampled = smp in wide.columns
    if not has_sampled:
        wide[smp] = 0.0
    wide = wide.rename(columns={sus: "S", inf: "I", rem: "removed", smp: "sampled"})
    wide.attrs["has_sampled"] = has_sampled        # lets the plots skip a population that is absent
    return wide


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
# Estimation from the trajectory (event counts / exposure, per window of time)
# ----------------------------------------------------------------------------
def transitions(w, model="sir"):
    """Consecutive-row transitions, classified by the exact change they make.

    Classifying by the pattern of the jump (rather than e.g. dropping the last row)
    automatically excludes the PunctualReaction at maxTime, which removes many
    infecteds at once.

    sir:          infection = S -1, I +1;  removal = I -1, removed +1, no sampling;
                  sampling = I -1, sampled +1.
    birth_death:  birth = I +1;  death = I -1, no sampling;  sampling = I -1, sampled +1.
                  (There is no S, and 'removed' is not needed to recognise a death.)

    "weight_beta" is what the birth rate is multiplied with: S*I for sir (beta is per pair),
    I for birth_death (lambda is per infected). "changed" marks every row-to-row jump of
    any population, "classified" those that are a birth/infection, death or sampling.
    """
    sir = model == "sir"
    cols = (["S"] if sir else []) + ["I", "removed", "sampled"]
    g = w.groupby("Sample", sort=False)
    nxt = g[["t"] + cols].shift(-1)
    valid = nxt["t"].notna().to_numpy()
    d = {c: (nxt[c] - w[c]).to_numpy()[valid] for c in cols}
    I = w["I"].to_numpy()[valid]
    S = w["S"].to_numpy()[valid] if sir else None
    tr = {
        "t0": w["t"].to_numpy()[valid],
        "t1": nxt["t"].to_numpy()[valid],
        "I": I,
        "beta": (d["S"] == -1) & (d["I"] == 1) if sir else (d["I"] == 1),         # infection / birth
        "gamma": ((d["I"] == -1) & (d["removed"] == 1) & (d["sampled"] == 0) if sir  # removal
                  else (d["I"] == -1) & (d["sampled"] == 0)),                        # death
        "psi": (d["I"] == -1) & (d["sampled"] == 1),                              # sampling
        "weight_beta": S * I if sir else I,
        "changed": np.any([d[c] != 0 for c in cols], axis=0),
    }
    if sir:
        tr["S"] = S
    tr["classified"] = tr["beta"] | tr["gamma"] | tr["psi"]
    return tr


def window_stats(tr, edges):
    """Events and exposure in each window [edges[k], edges[k+1]) (edges may be +-inf).

    An event belongs to the window that contains the time of the row it leads to. Exposure is
    the time integral of the logged state, split exactly at the window edges, so a long gap
    between two logged events that straddles an edge contributes to both windows.
    Returns arrays (one entry per window): n_beta, n_gamma, n_psi (event counts), exposure_beta
    (integral of weight_beta dt), exposure (integral of I dt) and n_unclassified (jumps that
    are not a single birth/infection, death/removal or sampling).
    """
    keys = ("n_beta", "n_gamma", "n_psi", "exposure_beta", "exposure", "n_unclassified")
    out = {k: np.zeros(len(edges) - 1) for k in keys}
    for k, (lo, hi) in enumerate(zip(edges[:-1], edges[1:])):
        overlap = np.clip(np.minimum(tr["t1"], hi) - np.maximum(tr["t0"], lo), 0, None)
        here = (tr["t1"] >= lo) & (tr["t1"] < hi)
        out["exposure_beta"][k] = np.sum(tr["weight_beta"] * overlap)
        out["exposure"][k] = np.sum(tr["I"] * overlap)
        for r in RATES:
            out[f"n_{r}"][k] = np.sum(tr[r] & here)
        out["n_unclassified"][k] = np.sum(tr["changed"] & ~tr["classified"] & here)
    return out


def estimate_piecewise(tr, rate):
    """MLE per interval: (#events with event time in interval) / (exposure in interval)."""
    st = window_stats(tr, rate.intervals())
    exposure = st["exposure_beta"] if rate.name == "beta" else st["exposure"]
    n = st[f"n_{rate.name}"]
    est = np.divide(n, exposure, out=np.full(len(n), np.nan), where=exposure > 0)
    return est, [int(x) for x in n]


def realized(st):
    """Realized R and growth rate in each window, from the events that happened in it.

    R = births / (deaths + samplings): the exposure cancels, so this is the plain ratio of
    counts (equal to lambda_hat / (mu_hat + psi_hat)). growth_rate = (births - deaths -
    samplings) / (integral of I dt) = lambda_hat - mu_hat - psi_hat. NaN when the window holds
    no deaths or samplings (R), or no infecteds at all (growth_rate).
    """
    n_out = st["n_gamma"] + st["n_psi"]
    nan = np.full(len(n_out), np.nan)
    R = np.divide(st["n_beta"], n_out, out=nan.copy(), where=n_out > 0)
    growth = np.divide(st["n_beta"] - n_out, st["exposure"], out=nan.copy(),
                       where=st["exposure"] > 0)
    return R, growth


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


def decimal_year_to_datetime(x):
    """Instants given as decimal years -> numpy datetime64[s] (array or scalar).

    Same convention as decimal_year_to_date, but keeps the time of day: the fraction is the
    elapsed share of the calendar year, so 2002.5 -> 2002-07-02 12:00:00."""
    x = np.asarray(x, dtype=float)
    year = np.floor(x).astype("int64")
    leap = (year % 4 == 0) & ((year % 100 != 0) | (year % 400 == 0))
    seconds = np.round((x - year) * np.where(leap, 366, 365) * 86400).astype("int64")
    jan1 = (year - 1970).astype("datetime64[Y]").astype("datetime64[s]")
    return jan1 + seconds.astype("timedelta64[s]")


DAYS_PER_YEAR = 365.0     # a sequencing delay of d days is d / 365 years of simulation time


def time_axis(t, x0, has_start, delay=0):
    """Simulation time t (years) as it is plotted: calendar datetimes if the start date (x0,
    a decimal year) is known, else the plain number of years since the start of the
    simulation. With a sequencing delay (days) the start date belongs to simulation time
    delay / 365, not to time 0: time 0, the start of the outbreak, is `delay` days earlier."""
    t = np.asarray(t, dtype=float)
    if not has_start:
        return t
    return decimal_year_to_datetime(x0 + t - delay / DAYS_PER_YEAR)


WASTEWATER_LABEL = "Earliest used wastewater data"
SEQUENCED_LABEL = "Latest possible sequenced sample"


LINE_EXT = 8          # points by which the two lines reach above the axes (they carry the text)
LABEL_PAD = 24        # points of room above the axes for lines + text (the title is lifted)


def mark_delay_lines(ax, T, delay, length, color, label=True, lw=0.8):
    """Draw the two lines that a sequencing delay (days) adds to a time axis, as vertical lines:
    at simulation time delta = delay / 365 ("Earliest used wastewater data": the date
    --start-date, where section_1 starts) and at simulation time `length` = --period-end
    ("Latest possible sequenced sample": --start-date + length - delay). The simulation lasts
    length + delta. T maps simulation time to the plotted x value. With label=True the lines
    reach LINE_EXT points above the axes and carry their text there (the title has to leave
    LABEL_PAD points of room); otherwise only the lines are drawn."""
    delta = delay / DAYS_PER_YEAR
    for when, text, side in ((delta, WASTEWATER_LABEL, 1), (length, SEQUENCED_LABEL, -1)):
        ax.axvline(T(when), color=color, lw=lw, zorder=1)
        if label:        # the text sits above the axes, on the examined-period side of its line
            ax.annotate("", xy=(T(when), 1), xycoords=("data", "axes fraction"),
                        xytext=(0, LINE_EXT), textcoords="offset points",
                        arrowprops=dict(arrowstyle="-", color=color, lw=lw, shrinkA=0,
                                        shrinkB=0), annotation_clip=False)
            ax.annotate(text, xy=(T(when), 1), xycoords=("data", "axes fraction"),
                        xytext=(3 * side, LINE_EXT), textcoords="offset points",
                        ha="left" if side > 0 else "right", va="bottom", fontsize=8,
                        color=color, annotation_clip=False)


def format_time_axis(ax, has_start):
    """Date ticks written as YYYY-MM-DD on a date axis; otherwise plain numbers."""
    if has_start:
        import matplotlib.dates as mdates
        ax.xaxis.set_major_locator(mdates.AutoDateLocator(minticks=3, maxticks=6))
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y-%m-%d"))
    else:
        ax.ticklabel_format(axis="x", useOffset=False)


def write_sections(path, edges, means, variable, dates, sd, notes=None):
    """Write the section CSV (dates as YYYY-MM-DD) and echo it to stderr.
    dates: the n+1 section boundaries as datetime.date; notes: optional text per section
    that is only echoed to stderr (not written to the CSV)."""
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
        if notes is not None:
            note += f"   {notes[k]}"
        print(f"  section_{k + 1}  [{edges[k]:.4f}, {edges[k + 1]:.4f}) y  "
              f"{dates[k]} -> {dates[k + 1]}  mean {variable} = {fmt(means[k])}{note}",
              file=sys.stderr)


def make_plot(path, x, y, variable, x0, has_start, xmax, change_times, edges, means,
              prior_sd=None, mean_label="section mean", curve_label=None, title=None,
              delay=0, period_end=None):
    """Step plot of R_t (or growth rate) with optional section means and priors.

    x, y are the step vertices (value y[i] holds from x[i] to x[i+1]), in simulation
    time; the x axis runs from time 0 to xmax (if given). If the start date is known
    (has_start, x0 = its decimal year) the x axis shows calendar dates, otherwise years
    since the start of the simulation. delay is the sequencing delay in days (see
    time_axis); with a delay and period_end (the length l of the sequencing period) the two
    lines of mark_delay_lines are drawn. With prior_sd, the Normal(mean, prior_sd) of every
    section is drawn as a vertical density shape centred in the section (shown over
    mean +- 3 sd, its peak is scaled to 90% of the section's width).
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    def T(t):                                            # simulation time -> plotted x value
        return time_axis(t, x0, has_start, delay)

    label = "$R_t$" if variable == "R" else "growth rate"
    fig, ax = plt.subplots(figsize=(8, 4.2))
    ax.step(T(x), y, where="post", lw=1.2, color="C0", label=curve_label or label)
    ax.axhline(1 if variable == "R" else 0, color="grey", ls="--", lw=0.8)
    for ct in change_times:
        ax.axvline(T(ct), color="grey", ls=":", lw=0.6)
    marked = delay > 0 and period_end is not None
    if marked:
        mark_delay_lines(ax, T, delay, period_end, "dimgray")
    if means is not None:
        first = True
        for k in range(len(means)):
            if np.isfinite(means[k]):
                ax.hlines(means[k], T(edges[k]), T(edges[k + 1]), colors="k", lw=2.5,
                          label=mean_label if first else None)
                first = False
        for e in edges:
            ax.axvline(T(e), color="grey", lw=0.4, alpha=0.5)
        if prior_sd is not None:
            z = np.linspace(-3, 3, 121)
            shape = np.exp(-z ** 2 / 2)                  # density relative to its peak
            first = True
            for k in range(len(means)):
                if not np.isfinite(means[k]):
                    continue
                mid = (edges[k] + edges[k + 1]) / 2
                half = 0.45 * (edges[k + 1] - edges[k]) * shape
                left, right = T(mid - half), T(mid + half)
                yy = means[k] + prior_sd * z
                ax.fill_betweenx(yy, left, right, color="C1", alpha=0.15, lw=0,
                                 label=f"prior: Normal(mean, sd={prior_sd:g})" if first else None)
                ax.plot(np.concatenate([left, right[::-1]]),
                        np.concatenate([yy, yy[::-1]]), color="C1", lw=0.6, alpha=0.5)
                first = False
    if xmax is not None:
        ax.set_xlim(T(0.0), T(xmax))
    format_time_axis(ax, has_start)
    ax.set_xlabel("date" if has_start else "time (years since start)")
    ax.set_ylabel(label)
    if title:
        ax.set_title(title, fontsize=10, pad=LABEL_PAD if marked else 6)
    ax.legend()
    fig.tight_layout()
    ensure_parent(path)
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(f"Saved plot to {path}", file=sys.stderr)


# One fixed colour per population, the same in every figure (categorical slots 1-3 of the
# reference palette, which validate against each other, plus violet for the sampled count).
POP_COLOR = {"S": "#257de0", "I": "#f47230", "removed": "#00b894", "sampled": "#6a4ce2"}
RT_COLOR = "#257de0"
INK, INK_2, GRID, BASELINE = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
POP_NAME = {"S": "Susceptible (S)", "I": "Infected (I)", "removed": "Removed (R)",
            "sampled": "Sampled, cumulative"}
POP_YLABEL = {"S": "individuals", "I": "individuals", "removed": "individuals",
              "sampled": "individuals sampled so far"}


def spread_labels(ys, gap):
    """Move label heights apart so that neighbours are at least `gap` apart (order is kept)."""
    out = np.asarray(ys, float).copy()
    order = np.argsort(out, kind="stable")
    for a, b in zip(order[:-1], order[1:]):
        if out[b] - out[a] < gap:
            out[b] = out[a] + gap
    return out


def make_population_plots(plot_dir, w, model, sample, x0, has_start, period_end, rt_x, rt_y,
                          variable, change_times, has_sampled=True, delay=0):
    """Trajectory plots, one PNG each, all written to plot_dir:

      infected_I.png, sampled.png               (both models)
      susceptible_S.png, removed_R.png, SIR.png (sir only; SIR.png has S, I and R together)
      Rt_and_I.png / growth_rate_and_I.png      (R_t resp. growth rate above the infecteds, two
                                                 panels that share the time axis)

    w holds the logged trajectory of one sample (columns t, I, sampled, and for sir S and
    removed). rt_x, rt_y are the step vertices of R_t (or the growth rate) in simulation time.
    With has_start (x0 = the start date as a decimal year) the x axis shows calendar dates,
    otherwise years since the start of the simulation; delay is the sequencing delay in days
    (see time_axis). period_end is the length l of the examined period (--period-end), or
    None: with a delay two grey lines mark "Earliest used wastewater data" (time delay/365)
    and "Latest possible sequenced sample" (time l), see mark_delay_lines; without a delay
    one line marks the end of the examined period.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    sir = model == "sir"
    t = w["t"].to_numpy()

    def T(s):                                            # simulation time -> plotted x value
        return time_axis(s, x0, has_start, delay)

    x = T(t)
    t_hi = max(float(t.max()),
               period_end + delay / DAYS_PER_YEAR if period_end is not None else 0.0)
    xlabel = "date" if has_start else "time (years since start)"
    where = f"trajectory {sample}"
    var_label = "$R_t$" if variable == "R" else "growth rate (per year)"

    def style(ax, mark_end=False):
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        for side in ("left", "bottom"):
            ax.spines[side].set_color(BASELINE)
        ax.grid(axis="y", color=GRID, lw=0.6)
        ax.set_axisbelow(True)
        ax.tick_params(colors=INK_2, labelsize=9, color=BASELINE)
        ax.xaxis.label.set_color(INK_2)
        ax.yaxis.label.set_color(INK_2)
        format_time_axis(ax, has_start)
        ax.set_xlim(T(0.0), T(t_hi))
        for ct in change_times:
            ax.axvline(T(ct), color=BASELINE, ls=":", lw=0.8, zorder=0)
        if period_end is not None:
            if delay > 0:
                mark_delay_lines(ax, T, delay, period_end, INK_2, label=mark_end)
            else:
                ax.axvline(T(period_end), color=INK_2, lw=0.8, zorder=1)
                if mark_end:
                    ax.annotate("end of examined period", xy=(T(period_end), 1),
                                xycoords=("data", "axes fraction"), xytext=(-4, -4),
                                textcoords="offset points", ha="right", va="top",
                                fontsize=8, color=INK_2)

    def title(ax, text):                  # with the two delay labels the title sits higher
        pad = LABEL_PAD if delay > 0 and period_end is not None else 6.0
        ax.set_title(text, loc="left", fontsize=10, color=INK, pad=pad)

    def save(fig, name):
        path = Path(plot_dir) / name
        ensure_parent(path)
        fig.tight_layout()
        fig.savefig(path, dpi=150, facecolor="white")
        plt.close(fig)
        print(f"Saved plot to {path}", file=sys.stderr)

    def single(col, name):
        fig, ax = plt.subplots(figsize=(8, 3.6))
        ax.step(x, w[col].to_numpy(), where="post", lw=1.2, color=POP_COLOR[col])
        style(ax, mark_end=True)
        ax.set_ylim(bottom=0)
        ax.set_xlabel(xlabel)
        ax.set_ylabel(POP_YLABEL[col])
        title(ax, f"{POP_NAME[col]}, {where}")
        save(fig, name)

    single("I", "infected_I.png")
    if has_sampled:
        single("sampled", "sampled.png")
    else:
        print("Note: the trajectory has no sampled population, so sampled.png is skipped.",
              file=sys.stderr)

    if sir:
        single("S", "susceptible_S.png")
        single("removed", "removed_R.png")

        # S, I and R together: one axis (all three are numbers of individuals), a legend and a
        # short name at the end of each line (colour alone never carries the identity).
        fig, ax = plt.subplots(figsize=(8, 4.2))
        cols = ("S", "I", "removed")
        for c in cols:
            ax.step(x, w[c].to_numpy(), where="post", lw=1.2, color=POP_COLOR[c],
                    label=POP_NAME[c])
        labelled = delay > 0 and period_end is not None      # the two delay labels
        style(ax, mark_end=labelled)
        top = max(float(w[c].max()) for c in cols)
        ends = [float(w[c].iloc[-1]) for c in cols]
        # keep each label inside the axes (a line ending at 0 would put its label on the axis)
        placed = spread_labels(np.maximum(ends, 0.03 * top), 0.06 * top)
        for c, y_end, y_lab in zip(("S", "I", "R"), ends, placed):
            ax.annotate(c, xy=(x[-1], y_lab), xytext=(6, 0), textcoords="offset points",
                        ha="left", va="center", fontsize=9, color=INK_2, annotation_clip=False)
            if abs(y_lab - y_end) > 1e-9:                    # label was moved: add a leader
                ax.plot([x[-1], x[-1]], [y_end, y_lab], color=BASELINE, lw=0.6)
        ax.set_ylim(0, max(top, float(np.max(placed))) * 1.05)
        ax.set_xlim(T(0.0), T(1.04 * t_hi))                  # room for the end labels
        ax.set_xlabel(xlabel)
        ax.set_ylabel("individuals")
        title(ax, f"S, I and R, {where}")
        legend_at = ax.transAxes
        if labelled:                         # one row higher, the labels use the row above the axes
            from matplotlib.transforms import ScaledTranslation
            legend_at = ax.transAxes + ScaledTranslation(0, LABEL_PAD / 72, fig.dpi_scale_trans)
        ax.legend(loc="lower right", bbox_to_anchor=(1.0, 1.0), bbox_transform=legend_at,
                  ncol=3, frameon=False, fontsize=9, labelcolor=INK_2, handlelength=1.6)
        save(fig, "SIR.png")

    # R_t (or growth rate) above the infecteds. Two measures on different scales get two
    # panels with a shared time axis rather than two y-axes on one panel.
    fig, (ax1, ax2) = plt.subplots(2, 1, sharex=True, figsize=(8, 5.6))
    ax1.step(T(rt_x), rt_y, where="post", lw=1.2, color=RT_COLOR)
    ax1.axhline(1 if variable == "R" else 0, color="#9c9c9c", ls="--", lw=0.8)
    style(ax1, mark_end=True)
    ax1.set_ylabel(var_label)
    title(ax1, f"{var_label} and infected (I), {where}")
    ax2.step(x, w["I"].to_numpy(), where="post", lw=1.2, color=POP_COLOR["I"])
    style(ax2)
    ax2.set_ylim(bottom=0)
    ax2.set_ylabel("infected (I)")
    ax2.set_xlabel(xlabel)
    save(fig, "Rt_and_I.png" if variable == "R" else "growth_rate_and_I.png")


def save_population_stats(plot_dir, w, model, x0, has_start, has_sampled=True,
                          change_times=(), delay=0):
    """Write the trajectories that the population plots show, one CSV per population, into
    <plot_dir>/stats: infected_I.csv, sampled.csv (cumulative) and, for sir, removed_R.csv.

    Columns: date, size. One row per logged time point, the date with the time of day
    (YYYY-MM-DD HH:MM:SS; with a sequencing delay the file starts `delay` days before the
    start date, see time_axis); if several logged points fall in the same second the last
    one is kept. Without a start date there
    are no dates: the first column is then `time`, in years since the start of the
    simulation. The rows that the sir calculation inserts at the rate change times (state
    carried forward, not logged by the simulation) are left out."""
    w = w[~w["t"].isin(change_times)]
    t = w["t"].to_numpy()
    if has_start:
        when = pd.Series(time_axis(t, x0, True, delay)).dt.strftime("%Y-%m-%d %H:%M:%S")
        first = "date"
    else:
        when, first = pd.Series(t), "time"
    parts = [("I", "infected_I")] + ([("sampled", "sampled")] if has_sampled else []) \
        + ([("removed", "removed_R")] if model == "sir" else [])
    for col, name in parts:
        size = w[col].reset_index(drop=True)
        if size.notna().all() and (size % 1 == 0).all():
            size = size.astype("int64")                  # counts of individuals, not 3.0
        out = pd.DataFrame({first: when, "size": size}).drop_duplicates(first, keep="last")
        path = Path(plot_dir) / "stats" / f"{name}.csv"
        ensure_parent(path)
        out.to_csv(path, index=False)
        print(f"Saved trajectory to {path} ({len(out)} rows)", file=sys.stderr)


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("traj", nargs="?",
                   help=".traj file (required for sir; for birth_death it gives the realized "
                        "section values, see --rates-only)")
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
                        "and a sampling rate 0 to psi, and raises the death rate gamma from T "
                        "on by the sampling rate that stops, so that gamma + psi (and R_t) "
                        "does not jump (rates from the config or the command line; an "
                        "estimated gamma needs no raise, and a gamma that already has a "
                        "change time at T is taken as given)")
    p.add_argument("--estimate", action="store_true",
                   help="estimate every rate whose values are not given, per interval, from "
                        "the trajectory (sir; birth_death if a .traj is given). The section "
                        "values themselves are counted from the events either way")
    p.add_argument("--rates-only", action="store_true",
                   help="take the section means from the rates instead of from the events in "
                        "the .traj: birth_death from the rates alone (the trajectory is then "
                        "only used for --plot-dir), sir the time-weighted means of "
                        "beta * S(t) / (gamma + psi)")
    p.add_argument("--no-change-rows", action="store_true",
                   help="sir only: do not insert extra output rows at the change times")
    p.add_argument("--susceptible", default="S", help="susceptible population name (default S)")
    p.add_argument("--infected", default="I", help="infected population name (default I)")
    p.add_argument("--removed", default="removed", help="removed population name (default removed)")
    p.add_argument("--sampled", default="sampled", help="sampled population name (default sampled)")
    p.add_argument("--start-date", type=float, metavar="YEAR",
                   help="date on which the examined period starts (= section_1 starts), as a "
                        "decimal year, e.g. 2002.0. Simulation time 0 is this date, or "
                        "--sequencing-delay days earlier. Needed in section mode for the "
                        "dates in the CSV; also puts calendar dates on the x axis of the "
                        "plots and in the files written by --plot-dir")
    p.add_argument("--sequencing-delay", type=int, default=0, metavar="DAYS",
                   help="days by which the wastewater data arrive before the sequencing data "
                        "(default 0). The simulation then lasts --period-end + DAYS/365 "
                        "years and starts DAYS days before --start-date. The sections "
                        "skip the first DAYS/365 years and use the last ones, but still "
                        "start on --start-date. The plots show two lines, 'Earliest used "
                        "wastewater data' (--start-date) and 'Latest possible sequenced "
                        "sample' (--start-date + --period-end - DAYS days)")
    p.add_argument("--period-end", type=float, metavar="T",
                   help="length l of the sequencing period in years; the examined period "
                        "(the sections) is as long. It starts at simulation time 0 or, with "
                        "--sequencing-delay, at DAYS/365. Required for birth_death and for "
                        "sections; for sir without sections it only limits the plot")
    p.add_argument("--n-sections", type=int, metavar="N",
                   help="section mode: number of equally long sections of the examined period "
                        "(simulation time 0 to --period-end; see --sequencing-delay)")
    p.add_argument("--variable", choices=["R", "growth_rate"], default="R",
                   help="section mode / plot: variable to use (default R)")
    p.add_argument("--sd", type=float, default=0.05,
                   help="section mode: value written to the sd column; it is not measured "
                        "(default 0.05)")
    p.add_argument("--sample", type=int, default=0, metavar="ID",
                   help="which trajectory to examine: the id in the 'Sample' column of "
                        "the .traj file (default 0). Everything uses only this trajectory; "
                        "samples are never mixed")
    p.add_argument("--plot-priors", action="store_true",
                   help="with --plot and --n-sections: also draw each section's prior, a "
                        "Normal(section mean, --sd), as a density shape centred in the "
                        "section on top of the R_t curve")
    p.add_argument("--timepoints-out", metavar="CSV",
                   help="section mode: also write the underlying table here (per logged "
                        "time point for sir, per constant-rate interval for birth_death, with "
                        "the realized counts and estimates added if a .traj is used)")
    p.add_argument("-o", "--out", default=None,
                   help="output CSV (default rt.csv, or sections.csv in section mode)")
    p.add_argument("--plot", metavar="PNG",
                   help="save a plot of R_t (or growth rate) over time; with --n-sections "
                        "the section means are drawn on top")
    p.add_argument("--plot-dir", metavar="DIR",
                   help="folder (created if needed) for the trajectory plots: infected_I.png, "
                        "sampled.png, Rt_and_I.png (R_t, or growth_rate_and_I.png, above I), "
                        "Rt_given.png (the given R_t over time, section means on top: from "
                        "the rates for birth_death, beta * S(t) / (gamma + psi) for sir) and, "
                        "for sir, susceptible_S.png, removed_R.png and SIR.png. The plotted populations "
                        "are also saved as date,size tables in DIR/stats/ (infected_I.csv, "
                        "sampled.csv, and for sir removed_R.csv). Needs the .traj file")
    a = p.parse_args()

    section_mode = a.n_sections is not None
    if section_mode:
        if a.period_end is None:
            sys.exit("Section mode needs both --n-sections and --period-end.")
        if a.n_sections < 1:
            sys.exit("--n-sections must be >= 1.")
        if a.start_date is None:
            sys.exit("Section mode needs --start-date YEAR (the date on which section_1 "
                     "starts, as a decimal year such as 2002.0) for the dates of the sections.")
    if a.period_end is not None and a.period_end <= 0:
        sys.exit("--period-end must be > 0.")
    if a.plot_dir and a.traj is None:
        sys.exit("--plot-dir plots the trajectory, so it needs the .traj file (first argument).")
    if a.sequencing_delay < 0:
        sys.exit("--sequencing-delay must be >= 0 (days).")
    if a.start_date is not None:
        if not np.isfinite(a.start_date):
            sys.exit("--start-date must be a finite number such as 2002.0.")
        if section_mode and not (1 <= a.start_date and a.start_date + a.period_end < 9999):
            sys.exit("--start-date + --period-end must fall between the years 1 and 9998 "
                     "to be written as calendar dates.")
    sec_dates = None                       # the n+1 section boundaries as calendar dates
    if section_mode:
        e = np.linspace(0.0, a.period_end, a.n_sections + 1)
        sec_dates = [decimal_year_to_date(float(x)) for x in np.round(a.start_date + e, 10)]
    # The examined period in simulation time [t_lo, t_hi]. A sequencing delay skips the first
    # delay / 365 years of the simulation (the sections start on --start-date all the same).
    delta = a.sequencing_delay / DAYS_PER_YEAR
    t_lo, t_hi = (delta, delta + a.period_end) if a.period_end is not None else (0.0, None)
    if a.sequencing_delay:
        if t_hi is None:
            print("Note: without --period-end the sequencing delay changes no numbers; it only "
                  "moves the dates of the plots and of DIR/stats/.", file=sys.stderr)
        else:
            print(f"Sequencing delay {a.sequencing_delay} days = {delta:.5f} years: the simulation "
                  f"is expected to last {t_hi:.4f} years (period {a.period_end:g} + delay); the "
                  f"sections use simulation time {t_lo:.4f} to {t_hi:.4f}.", file=sys.stderr)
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
            model = "birth_death"                 # the trajectory is kept: birth_death uses it
    elif a.traj and (a.plot_dir or not a.rates_only):
        w = load_wide(a.traj, a.susceptible, a.infected, a.removed, a.sampled, need_sus=False)
    print(f"Model: {model}", file=sys.stderr)

    has_sampled = w.attrs.get("has_sampled", True) if w is not None else True
    if w is not None:
        available = sorted(w["Sample"].unique().tolist())
        if a.sample not in available:
            shown = available if len(available) <= 20 else f"{available[:10]} ... {available[-5:]}"
            sys.exit(f"--sample {a.sample} not found. The file contains {len(available)} "
                     f"trajectory id(s): {shown}")
        w = w[w["Sample"] == a.sample].reset_index(drop=True)
        print(f"Using trajectory (Sample) {a.sample} "
              f"[{len(available)} in file, {len(w)} logged time points]", file=sys.stderr)
    if model == "sir" and cfg_n is not None:
        n_traj = float(w[["S", "I", "removed"]].iloc[0].sum())
        if abs(n_traj - cfg_n) > 0.5:
            print(f"WARNING: config population_size = {cfg_n:g}, but the trajectory "
                  f"starts with S + I + removed = {n_traj:g}.", file=sys.stderr)
    if model == "birth_death":
        if a.period_end is None:
            sys.exit("The birth_death model needs --period-end (length of the examined "
                     "period in years).")
        if a.traj and a.rates_only:
            print("Note: --rates-only, so the section means come from the rates and not "
                  "from the events in the trajectory.", file=sys.stderr)
    elif a.rates_only and section_mode:
        print("Note: --rates-only, so the section means are time-weighted means of beta * S(t) / "
              "(gamma + psi) and not calculated from the events in the trajectory.",
              file=sys.stderr)
    # Section values from the events (counts) of the trajectory: always for birth_death with a
    # .traj, for sir in section mode; --rates-only switches both back to the rates.
    sir_counts = model == "sir" and section_mode and not a.rates_only
    use_traj = (model == "birth_death" and w is not None and not a.rates_only) or sir_counts
    tr = transitions(w, model) if use_traj else None      # else built below, only if needed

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
    death_takes_over = False       # gamma still has to be raised by the sampling rate that stops
    if a.sampling_stop is not None:
        vals, times = spec["psi"]
        if times and a.sampling_stop <= times[-1]:
            sys.exit(f"--sampling-stop ({a.sampling_stop}) must be after the last psi change "
                     f"time ({times[-1]}).")
        spec["psi"] = (None if vals is None else list(vals) + [0.0], list(times) + [a.sampling_stop])
        source["psi"] += f"; sampling stops at t={a.sampling_stop:g}"
        # What psi loses the death rate gains, so gamma + psi (and R_t) does not jump. gamma
        # gets a change time at the stop in any case (an estimate then sees both sides of it).
        gvals, gtimes = spec["gamma"]
        if any(np.isclose(a.sampling_stop, gtimes)):
            print(f"Note: gamma already has a change time at t={a.sampling_stop:g}, so it is "
                  f"taken as given: gamma is not raised by the sampling rate.", file=sys.stderr)
        else:
            new_times = sorted(list(gtimes) + [a.sampling_stop])
            if gvals is None:                      # estimated from the trajectory: no raise needed
                spec["gamma"] = (None, new_times)
            else:
                old_gamma = PiecewiseRate("gamma", gvals, gtimes)
                starts = np.concatenate([[-np.inf], new_times])
                spec["gamma"] = ([float(old_gamma.at(x)) for x in starts], new_times)
                death_takes_over = True
    rates = {r: PiecewiseRate(r, *spec[r]) for r in RATES}

    # ---- fill in missing values by estimation (needs the trajectory) -----------
    missing = [r for r in RATES if rates[r].values is None]
    if missing:
        if model == "birth_death" and not use_traj:
            sys.exit(f"Missing rate(s): {', '.join(missing)}. Give them with --beta/--gamma/"
                     f"--psi (lambda, mu, psi) or in --config, or give the .traj file and "
                     f"--estimate (without --rates-only) to estimate them from the trajectory.")
        if not a.estimate:
            sys.exit(f"Missing --{' --'.join(missing)}. Provide the values or add --estimate.")
        if tr is None:
            tr = transitions(w, model)
        for r in missing:
            vals, counts = estimate_piecewise(tr, rates[r])
            rates[r].values = vals
            source[r] = "estimated, events per interval = " + ",".join(map(str, counts))

    if death_takes_over:
        # psi's last change time is the stop, so its next-to-last value is the rate that stops
        psi_stopped = float(rates["psi"].values[-2])
        starts = rates["gamma"].intervals()[:-1]
        rates["gamma"].values = rates["gamma"].values + psi_stopped * (starts >= a.sampling_stop)
        source["gamma"] += (f"; + {psi_stopped:g} (the sampling rate that stops) from "
                            f"t={a.sampling_stop:g}")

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
    xmax = t_hi                          # the plots end with the examined period

    if model == "birth_death":
        # ---- birth-death skyline: R_t is a step function of the rates --------------
        horizon = t_hi
        inside = change_times[(change_times > t_lo) & (change_times < horizon)]
        if len(inside) < len(change_times):
            print(f"Note: change time(s) not inside ({t_lo:g}, {horizon:g}) do not split the "
                  f"examined period (the values in force at its start apply).", file=sys.stderr)
        breakpoints = np.concatenate([[t_lo], inside, [horizon]])
        tab = bd_intervals(rates, breakpoints)
        if not np.all(np.isfinite(tab["Rt"])):
            sys.exit("R_t is undefined: mu + psi is 0 in some interval (or a rate could not "
                     "be estimated because there were no infecteds in it).")
        if use_traj:
            # What actually happened in the trajectory, per interval: events and exposure
            # (integral of I dt) give realized rates; R = births / (deaths + samplings).
            st = window_stats(tr, breakpoints)
            tab["n_births"], tab["n_deaths"], tab["n_samplings"] = (
                st["n_beta"].astype(int), st["n_gamma"].astype(int), st["n_psi"].astype(int))
            tab["exposure"] = st["exposure"]
            tab["Rt_realized"], tab["growth_rate_realized"] = realized(st)
            n_jumps = int(np.sum(tr["changed"] & (tr["t1"] < horizon)))
            n_other = int(st["n_unclassified"].sum())
            if n_other:
                print(f"WARNING: {n_other} of {n_jumps} changes of the trajectory before "
                      f"t={horizon:g} are not a single birth, death or sampling (is the "
                      f"trajectory logged at every event?); the realized estimates miss them.",
                      file=sys.stderr)
        print("R_t per constant-rate interval:", file=sys.stderr)
        for k, row in tab.iterrows():
            extra = ""
            if use_traj:
                extra = (f"   realized: R = {fmt(row.Rt_realized)}  growth rate = "
                         f"{fmt(row.growth_rate_realized)}  ({int(row.n_births)} births, "
                         f"{int(row.n_deaths)} deaths, {int(row.n_samplings)} samplings)")
            print(f"  [{row.t_start:.4f}, {row.t_end:.4f})  R = {fmt(row.Rt)}  "
                  f"growth rate = {fmt(row.growth_rate)}{extra}", file=sys.stderr)
        if section_mode:
            edges = np.linspace(t_lo, horizon, a.n_sections + 1)
            fine = bd_intervals(rates, np.unique(np.concatenate(
                [[t_lo], inside, [horizon], edges])))
            means = nominal = interval_means(fine, var_col, edges)
            notes = None
            if use_traj:
                # Section values from the events of the trajectory itself, not from the rates.
                if horizon > float(w["t"].max()):
                    print(f"WARNING: trajectory {a.sample} ends at t={w['t'].max():.4f}, "
                          f"before the end of the examined period (t={horizon:.4f}); sections "
                          f"beyond that are empty.", file=sys.stderr)
                st = window_stats(tr, edges)
                r_real, g_real = realized(st)
                means = r_real if a.variable == "R" else g_real
                notes = [f"({int(st['n_beta'][k])} births, {int(st['n_gamma'][k])} deaths, "
                         f"{int(st['n_psi'][k])} samplings; from the rates: {fmt(nominal[k])})"
                         for k in range(len(means))]
            write_sections(out_path, edges, means, a.variable, sec_dates, a.sd, notes)
            if a.timepoints_out:
                ensure_parent(a.timepoints_out)
                tab.to_csv(a.timepoints_out, index=False)
                print(f"Wrote interval table to {a.timepoints_out}", file=sys.stderr)
        else:
            ensure_parent(out_path)
            tab.to_csv(out_path, index=False)
            print(f"Wrote {len(tab)} intervals to {out_path}", file=sys.stderr)
        # The plots show the whole simulation, from time 0; with a sequencing delay that
        # includes the first delta years, which the sections do not use.
        plot_changes = change_times[(change_times > 0) & (change_times < horizon)]
        tab_plot = tab
        if t_lo > 0:
            bp_plot = np.concatenate([[0.0], plot_changes, [horizon]])
            tab_plot = bd_intervals(rates, bp_plot)
        plot_x = np.append(tab_plot["t_start"].to_numpy(), horizon)
        plot_y = np.append(tab_plot[var_col].to_numpy(), tab_plot[var_col].iloc[-1])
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
            if w["t"].max() < t_hi:
                print(f"WARNING: trajectory {a.sample} ends at t={w['t'].max():.4f}, before "
                      f"the end of the examined period (t={t_hi:.4f}); sections beyond that "
                      f"are empty.", file=sys.stderr)
            edges = np.linspace(t_lo, t_hi, a.n_sections + 1)
            means = section_means(w, var_col, edges)[0]         # beta * S(t) / (gamma + psi)
            notes = None
            if sir_counts:
                # What actually happened in each section: infections, removals and samplings
                # give R = infections / (removals + samplings) (same as for birth_death).
                nominal = means
                st = window_stats(tr, edges)
                r_real, g_real = realized(st)
                means = r_real if a.variable == "R" else g_real
                n_jumps = int(np.sum(tr["changed"] & (tr["t1"] >= t_lo) & (tr["t1"] < t_hi)))
                n_other = int(st["n_unclassified"].sum())
                if n_other:
                    print(f"WARNING: {n_other} of {n_jumps} changes of the trajectory in the "
                          f"examined period are not a single infection, removal or sampling "
                          f"(is the trajectory logged at every event?); the counts miss them.",
                          file=sys.stderr)
                notes = [f"({int(st['n_beta'][k])} infections, {int(st['n_gamma'][k])} removals, "
                         f"{int(st['n_psi'][k])} samplings; from the rates and S(t): "
                         f"{fmt(nominal[k])})" for k in range(len(means))]
            write_sections(out_path, edges, means, a.variable, sec_dates, a.sd, notes)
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

    # ---- plots ----------------------------------------------------------------
    has_start = a.start_date is not None
    x0 = a.start_date if has_start else 0.0
    if (a.plot or a.plot_dir) and not has_start:
        print("Note: without --start-date the plots' x axis is in years since the start"
              + (" and the files in stats/ have a 'time' column instead of 'date'."
                 if a.plot_dir else "."), file=sys.stderr)
    delay = a.sequencing_delay
    mean_label = "section mean (from trajectory)" if use_traj else "section mean"
    if a.plot:
        make_plot(a.plot, plot_x, plot_y, a.variable, x0, has_start, xmax, plot_changes, edges,
                  means, prior_sd=a.sd if a.plot_priors else None, mean_label=mean_label,
                  delay=delay, period_end=a.period_end)
    if a.plot_dir:
        make_population_plots(a.plot_dir, w, model, a.sample, x0, has_start, a.period_end,
                              plot_x, plot_y, a.variable, plot_changes, has_sampled, delay)
        save_population_stats(a.plot_dir, w, model, x0, has_start, has_sampled, change_times,
                              delay)

        # The R_t plot of the folder: the given R_t over time (birth_death: lambda / (mu + psi)
        # from the rates; sir: beta * S(t) / (gamma + psi) at every logged time point) with the
        # section means (the CSV's mean column) highlighted.
        name = "Rt" if a.variable == "R" else "growth_rate"
        vlab = "$R_t$" if a.variable == "R" else "growth rate"
        given = "the rates and S(t)" if model == "sir" else "the rates"
        make_plot(Path(a.plot_dir) / f"{name}_given.png", plot_x, plot_y, a.variable, x0,
                  has_start, xmax, plot_changes, edges, means, mean_label=mean_label,
                  curve_label=f"{vlab} given by {given}", title=f"{vlab} given by {given}",
                  delay=delay, period_end=a.period_end)


if __name__ == "__main__":
    main()