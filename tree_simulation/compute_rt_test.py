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
             --period-end is required: the end of the observed period (simulation time, years).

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

# SIR, beta changes at t=0.1, 0.25 and 0.4; psi switches off at t=0.5 and gamma rises by the
# sampling rate that stops (sampled individuals are now plain removals, so R_t does not jump)
python compute_rt.py sir.traj \
    --beta 6e-4 2e-4 4.5e-4 2.5e-4 --beta-times 0.1 0.25 0.4 \
    --gamma 29.63 30.42 --gamma-times 0.5 --psi 0.79 0 --psi-times 0.5 \
    -o rt.csv --plot rt.png

# SIR, unknown rates: give the change times, estimate the values from the trajectory
python compute_rt.py sir.traj --estimate --beta-times 0.1 0.25 0.4 --psi-times 0.5

# birth-death skyline: R_t from the start to 0.5 years, lambda changing at 0.2 and 0.4
python compute_rt.py --model birth_death --period-end 0.5 \
    --beta 99.6 60 40 --beta-times 0.2 0.4 --gamma 71.175 --psi 1.825 -o rt.csv

# birth-death with its trajectory: section means from the events of the simulated tree
python compute_rt.py bd.traj --model birth_death --config bd.toml \
    --period-end 0.5 --n-sections 10 -o sections.csv --plot rt.png

# observe only the middle of a simulation that lasts 1 year: simulation time 0.25 to 0.75
python compute_rt.py sir.traj --config sir.toml --period-start 0.25 --period-end 0.75 \
    --n-sections 10 -o sections.csv --plot rt.png

# trajectory plots (I, sampled, R_t with I; for sir also S, R and S/I/R together); the plots
# and DIR/stats/ get calendar dates if --start-date (the date of simulation time 0) is given
python compute_rt.py sir.traj --config sir.toml --period-start 0.25 --period-end 0.75 \
    --n-sections 10 --start-date 2002.0 -o sections.csv --plot-dir plots/

Reading the rates from the simulation config
--------------------------------------------
--config sim.toml reads birth_rate, death_rate, sampling_rate, change_times_birth,
change_times_death, change_times_sampling, type and (sir only) population_size.
Everything else is passed on the command line as usual. For a rate, anything given on
the command line (--X and/or --X-times) replaces that rate's config entry as a whole.
Everything the script needs about the rates is in the config: if sampling stops towards the
end of the simulation (the last --sequencing-delay days), the config has that change of the
sampling rate and the matching rise of the death rate as change times, and the last values
simply go on to the end of the simulation. The script assumes that the parameters do not
change otherwise, e.g. in the small last part that the sequencing delay adds.

python compute_rt.py sir.traj --config sim.toml \
    --period-end 0.5 --n-sections 10 -o sections.csv --plot rt.png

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
The observed period is the part of the simulation that is examined. It runs from
--period-start (default 0) to --period-end, both in simulation time, in years from the start
of the simulation (0 is the start). For a simulation that lasts 1 year, observing the middle
half is --period-start 0.25 --period-end 0.75. With --n-sections the period is cut into
equally long sections and the mean of --variable (R or growth_rate) is computed in each one
(from the events of the trajectory, see above). Only the observed period is used for the
numbers; everything before --period-start and after --period-end is ignored.

--start-date YEAR is the calendar date of the start of the simulation (simulation time 0), as
a decimal year (e.g. 2002.0). It is optional and only decides how the time axis of the
plots and of DIR/stats/ is written: with it as dates, without it as years since the start.
The section CSV never contains dates: its start and end columns are simulation time.

Sequencing delay
----------------
--sequencing-delay DAYS (default 0) is kept for now but changes nothing: the simulation is
DAYS days longer than the sequencing period (wastewater data arrive DAYS days before the
sequencing data), but simulation time 0 stays the start of the simulation (and --start-date),
the observed period is exactly --period-start to --period-end, and the plots have no extra
line for it. The rates are assumed not to change in the small last part of the simulation
that the delay adds, except as written in the config.

Output columns:  section (section_1, ...), variable (R / growth_rate), start, end
                 (the limits of the section in simulation time, years: the first section
                 starts at --period-start and the last one ends at --period-end), mean, sd
  * sd is not measured: it is the constant given by --sd (default 0.05).
  * Time with no infecteds (I = 0) is ignored (sir).
  * Rate changes inside a section are handled exactly.
  * --timepoints-out FILE also saves the underlying table: per logged time point (sir) or
    per constant-rate interval (birth_death).
  * --plot FILE.png draws R_t (or growth rate) over the whole simulation with the section
    means on top and two vertical lines, "Start of observed period" and "End of observed
    period". The x axis shows calendar dates if --start-date is given, else years since the
    start.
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
    All plots show the whole simulation with the two vertical lines of the observed period,
    like --plot; the section means are only inside the observed period. The x axis follows
    --start-date like --plot does. Dotted lines mark rate change times.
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


def time_axis(t, x0, has_start):
    """Simulation time t (years) as it is plotted: calendar datetimes if the start date (x0,
    a decimal year: the date of simulation time 0) is known, else the plain number of years
    since the start of the simulation."""
    t = np.asarray(t, dtype=float)
    if not has_start:
        return t
    return decimal_year_to_datetime(x0 + t)


START_LABEL = "Start of observed period"
END_LABEL = "End of observed period"

LINE_EXT = 8          # points by which a marked line reaches above the axes (it carries its text)
ROW_PT = 11           # height of one row of text above the axes
CHAR_PT = 4.3         # width of one character of the 8 pt labels, for placing them


def observed_marks(period_start, period_end):
    """The vertical lines of the time-series plots as (simulation time, text, side) with side
    +1 = the text runs to the right of its line, -1 = to the left: the start and the end of the
    observed period (none if the end is not given)."""
    if period_end is None:
        return []
    return [(period_start, START_LABEL, 1), (period_end, END_LABEL, -1)]


def plan_marks(marks, xmax, width_pt=500.0):
    """Place the texts of the vertical lines above the axes so that nothing overlaps.

    marks: the (time, text, side) of observed_marks; the time axis runs from 0 to xmax.
    Returns (time, text, side, row) for every mark: the row (1 = lowest, 2, ...) of its text
    above the axes and the side its text runs to (the wanted one, or the other if that gives
    fewer rows). A mark's line reaches up to its own row, so a text must not be crossed by the
    line of a mark in a higher row, and two texts in one row must not touch."""
    import itertools
    n = len(marks)
    best, best_cost = None, None
    for rows in itertools.product(range(1, n + 1), repeat=n):
        for flips in itertools.product((1, -1), repeat=n):
            sides = [m[2] * f for m, f in zip(marks, flips)]
            spans = []
            for m, side in zip(marks, sides):
                pos, size = m[0] / xmax, len(m[1]) * CHAR_PT / width_pt
                spans.append((pos, pos + size) if side > 0 else (pos - size, pos))
            ok = all(-0.02 <= lo and hi <= 1.02 for lo, hi in spans)
            for i in range(n):
                for j in range(n):
                    if not ok or i == j:
                        continue
                    lo, hi = spans[i]
                    if rows[i] == rows[j] and i < j and lo < spans[j][1] + 0.01 \
                            and spans[j][0] - 0.01 < hi:
                        ok = False                       # two texts in one row touch
                    if rows[j] > rows[i] and lo - 0.005 < marks[j][0] / xmax < hi + 0.005:
                        ok = False                       # the line j crosses the text i
            if ok:
                cost = (max(rows), sum(f < 0 for f in flips), sum(rows))
                if best_cost is None or cost < best_cost:
                    best, best_cost = (rows, sides), cost
    rows, sides = best if best else ([1 + k for k in range(n)], [m[2] for m in marks])
    return [(m[0], m[1], side, row) for m, side, row in zip(marks, sides, rows)]


def label_pad(placed):
    """Points above the axes that the lines and their texts need (the title sits above)."""
    return 6.0 if not placed else LINE_EXT + 16 + ROW_PT * (max(m[3] for m in placed) - 1)


def mark_lines(ax, T, placed, color, label=True, lw=0.8):
    """Draw the vertical lines of plan_marks. With label=True they reach above the axes and
    carry their texts there, in their rows (the title has to leave label_pad(placed) points of
    room); otherwise only the lines are drawn."""
    for when, text, side, row in placed:
        ax.axvline(T(when), color=color, lw=lw, zorder=1)
        if label:
            top = LINE_EXT + ROW_PT * (row - 1)
            ax.annotate("", xy=(T(when), 1), xycoords=("data", "axes fraction"),
                        xytext=(0, top), textcoords="offset points",
                        arrowprops=dict(arrowstyle="-", color=color, lw=lw, shrinkA=0,
                                        shrinkB=0), annotation_clip=False)
            ax.annotate(text, xy=(T(when), 1), xycoords=("data", "axes fraction"),
                        xytext=(3 * side, top), textcoords="offset points",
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


def write_sections(path, edges, means, variable, sd, notes=None):
    """Write the section CSV and echo it to stderr. start and end are the section limits in
    simulation time (years); notes: optional text per section that is only echoed to stderr
    (not written to the CSV)."""
    n = len(means)
    ensure_parent(path)
    pd.DataFrame({
        "section": [f"section_{k + 1}" for k in range(n)],
        "variable": variable,
        "start": np.round(edges[:-1], 10),
        "end": np.round(edges[1:], 10),
        "mean": means,
        "sd": sd,
    }).to_csv(path, index=False)
    print(f"Wrote {n} sections to {path}", file=sys.stderr)
    for k in range(n):
        note = "" if np.isfinite(means[k]) else "   (no infecteds / no data)"
        if notes is not None:
            note += f"   {notes[k]}"
        print(f"  section_{k + 1}  [{edges[k]:.4f}, {edges[k + 1]:.4f})  "
              f"mean {variable} = {fmt(means[k])}{note}", file=sys.stderr)


def make_plot(path, x, y, variable, x0, has_start, xmax, change_times, edges, means,
              prior_sd=None, mean_label="section mean", curve_label=None, title=None,
              marks=()):
    """Step plot of R_t (or growth rate) with optional section means and priors.

    x, y are the step vertices (value y[i] holds from x[i] to x[i+1]), in simulation
    time; the x axis runs from time 0 to xmax (if given). If the start date is known
    (has_start, x0 = the decimal year of simulation time 0) the x axis shows calendar dates,
    otherwise years since the start of the simulation. marks: the vertical lines of
    observed_marks. With prior_sd, the Normal(mean, prior_sd) of every section is drawn as a
    vertical density shape centred in the section (shown over mean +- 3 sd, its peak is
    scaled to 90% of the section's width).
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    def T(t):                                            # simulation time -> plotted x value
        return time_axis(t, x0, has_start)

    label = "$R_t$" if variable == "R" else "growth rate"
    fig, ax = plt.subplots(figsize=(8, 4.2))
    ax.step(T(x), y, where="post", lw=1.2, color="C0", label=curve_label or label)
    ax.axhline(1 if variable == "R" else 0, color="grey", ls="--", lw=0.8)
    for ct in change_times:
        ax.axvline(T(ct), color="grey", ls=":", lw=0.6)
    placed = plan_marks(list(marks), xmax) if marks else []
    mark_lines(ax, T, placed, "dimgray")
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
        ax.set_title(title, fontsize=10, pad=label_pad(placed))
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


def make_population_plots(plot_dir, w, model, sample, x0, has_start, marks, rt_x, rt_y,
                          variable, change_times, has_sampled=True):
    """Trajectory plots, one PNG each, all written to plot_dir:

      infected_I.png, sampled.png               (both models)
      susceptible_S.png, removed_R.png, SIR.png (sir only; SIR.png has S, I and R together)
      Rt_and_I.png / growth_rate_and_I.png      (R_t resp. growth rate above the infecteds, two
                                                 panels that share the time axis)

    w holds the logged trajectory of one sample (columns t, I, sampled, and for sir S and
    removed). rt_x, rt_y are the step vertices of R_t (or the growth rate) in simulation time.
    With has_start (x0 = the decimal year of simulation time 0) the x axis shows calendar
    dates, otherwise years since the start of the simulation. The whole trajectory is drawn;
    marks are the vertical lines of observed_marks (start and end of the observed period).
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    sir = model == "sir"
    t = w["t"].to_numpy()

    def T(s):                                            # simulation time -> plotted x value
        return time_axis(s, x0, has_start)

    x = T(t)
    t_hi = max([float(t.max())] + [m[0] for m in marks])
    placed = plan_marks(list(marks), t_hi) if marks else []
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
        mark_lines(ax, T, placed, INK_2, label=mark_end)

    def title(ax, text):                  # with the labels of the lines the title sits higher
        ax.set_title(text, loc="left", fontsize=10, color=INK, pad=label_pad(placed))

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
        style(ax, mark_end=True)
        top = max(float(w[c].max()) for c in cols)
        ends = [float(w[c].iloc[-1]) for c in cols]
        # keep each label inside the axes (a line ending at 0 would put its label on the axis)
        label_y = spread_labels(np.maximum(ends, 0.03 * top), 0.06 * top)
        for c, y_end, y_lab in zip(("S", "I", "R"), ends, label_y):
            ax.annotate(c, xy=(x[-1], y_lab), xytext=(6, 0), textcoords="offset points",
                        ha="left", va="center", fontsize=9, color=INK_2, annotation_clip=False)
            if abs(y_lab - y_end) > 1e-9:                    # label was moved: add a leader
                ax.plot([x[-1], x[-1]], [y_end, y_lab], color=BASELINE, lw=0.6)
        ax.set_ylim(0, max(top, float(np.max(label_y))) * 1.05)
        ax.set_xlim(T(0.0), T(1.04 * t_hi))                  # room for the end labels
        ax.set_xlabel(xlabel)
        ax.set_ylabel("individuals")
        title(ax, f"S, I and R, {where}")
        legend_at = ax.transAxes
        if placed:                           # one row higher, the labels use the rows above the axes
            from matplotlib.transforms import ScaledTranslation
            legend_at = ax.transAxes + ScaledTranslation(0, label_pad(placed) / 72,
                                                         fig.dpi_scale_trans)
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
                          change_times=()):
    """Write the trajectories that the population plots show, one CSV per population, into
    <plot_dir>/stats: infected_I.csv, sampled.csv (cumulative) and, for sir, removed_R.csv.

    Columns: date, size. One row per logged time point, the date with the time of day
    (YYYY-MM-DD HH:MM:SS, simulation time 0 being the start date); if several logged points
    fall in the same second the last one is kept. Without a start date there are no dates: the first column is then `time`, in years since the start of the
    simulation. The rows that the sir calculation inserts at the rate change times (state
    carried forward, not logged by the simulation) are left out."""
    w = w[~w["t"].isin(change_times)]
    t = w["t"].to_numpy()
    if has_start:
        when = pd.Series(time_axis(t, x0, True)).dt.strftime("%Y-%m-%d %H:%M:%S")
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
                   help="date of the start of the simulation (simulation time 0) as a decimal "
                        "year, e.g. 2002.0. Optional: it only puts calendar dates on the x axis "
                        "of the plots and in the files written by --plot-dir (without it the "
                        "x axis is in years since the start of the simulation). The section "
                        "CSV does not contain dates")
    p.add_argument("--period-start", type=float, default=0.0, metavar="T",
                   help="start of the observed period in simulation time (years), e.g. 0.25 "
                        "for a simulation that lasts 1 year (default 0)")
    p.add_argument("--period-end", type=float, metavar="T",
                   help="end of the observed period in simulation time (years), e.g. 0.75. "
                        "Required for birth_death and for sections; for sir without sections "
                        "it only marks the period in the plots")
    p.add_argument("--n-sections", type=int, metavar="N",
                   help="section mode: number of equally long sections of the observed "
                        "period, from --period-start to --period-end")
    p.add_argument("--sequencing-delay", type=int, default=0, metavar="DAYS",
                   help="days by which the wastewater data arrive before the sequencing data "
                        "(default 0). Kept for now but without any effect: the start of the "
                        "simulation stays at time 0 and the observed period is exactly "
                        "--period-start to --period-end")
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
    if not np.isfinite(a.period_start) or a.period_start < 0:
        sys.exit("--period-start must be a number >= 0 (simulation time in years).")
    if a.period_end is not None and not (np.isfinite(a.period_end)
                                         and a.period_end > a.period_start):
        sys.exit(f"--period-end must be a number greater than --period-start "
                 f"({a.period_start:g}).")
    if a.period_end is None and a.period_start > 0:
        sys.exit("--period-start needs --period-end.")
    if a.plot_dir and a.traj is None:
        sys.exit("--plot-dir plots the trajectory, so it needs the .traj file (first argument).")
    if a.sequencing_delay < 0:
        sys.exit("--sequencing-delay must be >= 0 (days).")
    if a.start_date is not None and not np.isfinite(a.start_date):
        sys.exit("--start-date must be a finite number such as 2002.0.")
    if a.start_date is not None and not (1 <= a.start_date < 9998):
        sys.exit("--start-date must be a year between 1 and 9997.")
    # The observed period in simulation time [t_lo, t_hi] (t_hi is None if it is not given).
    t_lo, t_hi = a.period_start, a.period_end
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
    # The plots show the whole simulation: from time 0 to the end of the trajectory (birth_death
    # without a trajectory: to the end of the observed period).
    sim_end = float(w["t"].max()) if w is not None else None
    xmax = max(x for x in (sim_end, t_hi) if x is not None)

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
            n_jumps = int(np.sum(tr["changed"] & (tr["t1"] >= t_lo) & (tr["t1"] < horizon)))
            n_other = int(st["n_unclassified"].sum())
            if n_other:
                print(f"WARNING: {n_other} of {n_jumps} changes of the trajectory between "
                      f"t={t_lo:g} and t={horizon:g} are not a single birth, death or sampling (is the "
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
            write_sections(out_path, edges, means, a.variable, a.sd, notes)
            if a.timepoints_out:
                ensure_parent(a.timepoints_out)
                tab.to_csv(a.timepoints_out, index=False)
                print(f"Wrote interval table to {a.timepoints_out}", file=sys.stderr)
        else:
            ensure_parent(out_path)
            tab.to_csv(out_path, index=False)
            print(f"Wrote {len(tab)} intervals to {out_path}", file=sys.stderr)
        # The plots show the whole simulation, from time 0, not only the observed period.
        plot_changes = change_times[(change_times > 0) & (change_times < xmax)]
        tab_plot = tab
        if t_lo > 0 or xmax > horizon:
            tab_plot = bd_intervals(rates, np.concatenate([[0.0], plot_changes, [xmax]]))
        plot_x = np.append(tab_plot["t_start"].to_numpy(), xmax)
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
            write_sections(out_path, edges, means, a.variable, a.sd, notes)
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
    marks = observed_marks(t_lo, t_hi)
    mean_label = "section mean (from trajectory)" if use_traj else "section mean"
    if a.plot:
        make_plot(a.plot, plot_x, plot_y, a.variable, x0, has_start, xmax, plot_changes, edges,
                  means, prior_sd=a.sd if a.plot_priors else None, mean_label=mean_label,
                  marks=marks)
    if a.plot_dir:
        make_population_plots(a.plot_dir, w, model, a.sample, x0, has_start, marks,
                              plot_x, plot_y, a.variable, plot_changes, has_sampled)
        save_population_stats(a.plot_dir, w, model, x0, has_start, has_sampled, change_times)

        # The R_t plot of the folder: the given R_t over time (birth_death: lambda / (mu + psi)
        # from the rates; sir: beta * S(t) / (gamma + psi) at every logged time point) with the
        # section means (the CSV's mean column) highlighted.
        name = "Rt" if a.variable == "R" else "growth_rate"
        vlab = "$R_t$" if a.variable == "R" else "growth rate"
        given = "the rates and S(t)" if model == "sir" else "the rates"
        make_plot(Path(a.plot_dir) / f"{name}_given.png", plot_x, plot_y, a.variable, x0,
                  has_start, xmax, plot_changes, edges, means, mean_label=mean_label,
                  curve_label=f"{vlab} given by {given}", title=f"{vlab} given by {given}",
                  marks=marks)


if __name__ == "__main__":
    main()