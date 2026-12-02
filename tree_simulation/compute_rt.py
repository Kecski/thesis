#!/usr/bin/env python3
"""
Compute the effective reproductive number R_t at every logged time point of a
remaster StochasticTrajectory log (.traj).

Model (matches the remaster reactions):
    S + I -> 2I             per-pair rate  beta(t)   (propensity = beta * S * I)
    I -> removed            rate           gamma(t)
    I -> sampled + removed  rate           psi(t)     (sampling with removal)

    R_t = beta(t) * S(t) / (gamma(t) + psi(t))

Every rate may be piecewise constant with any number of change points, using the
same convention as remaster's  rate="a b c" changeTimes="t1 t2":
n change times <-> n+1 values; value k applies on [t_k, t_{k+1}).
A rate given with a single value (and no times) is constant.

Examples
--------
# constant rates (beta is the per-pair rate from the <reaction>, i.e. already divided by N)
python compute_rt.py sir.traj --beta 3.65e-4 --gamma 29.63 --psi 0.79

# beta changes at t=0.1, 0.25 and 0.4; psi switches off at t=0.5
python compute_rt.py sir.traj \
    --beta 6e-4 2e-4 4.5e-4 2.5e-4 --beta-times 0.1 0.25 0.4 \
    --gamma 29.63 \
    --psi 0.79 0 --psi-times 0.5 \
    -o rt.csv --plot rt.png

# unknown rates: give the change times, estimate the values from the trajectory
python compute_rt.py sir.traj --estimate --beta-times 0.1 0.25 0.4 --psi-times 0.5

Reading the rates from the simulation config
--------------------------------------------
--config sim.toml reads birth_rate, death_rate, sampling_rate, change_times_birth,
change_times_death, change_times_sampling and population_size (type must be "sir").
The config's birth_rate is per capita, so beta = birth_rate / population_size.
Everything else is passed on the command line as usual. For a rate, anything given on
the command line (--X and/or --X-times) replaces that rate's config entry as a whole.
The config does not say when sampling stops (max_time minus the sequencing delay), so
tell the script with --sampling-stop:

python compute_rt.py sir.traj --config sim.toml --sampling-stop 0.5 \
    --period-end 0.5 --n-sections 10 --variable R -o sections.csv

Several trajectories in one file
--------------------------------
The id in the "Sample" column selects the trajectory; --sample ID (default 0) picks it.
Only that trajectory is used for everything, so samples are never mixed:

python compute_rt.py sir.traj --estimate --psi-times 0.5 --sample 3

Section averages
----------------
Give the end of the examined period and a number of sections. [0, period_end] is cut
into equally long sections (the first starts at 0, the last ends at period_end) and the
TIME-WEIGHTED mean of the chosen variable is computed in each one:

python compute_rt.py sir.traj --estimate --psi-times 0.5 \
    --period-end 0.5 --n-sections 10 --variable R -o sections.csv

Dates: --start-date is the date at simulation time 0, as a decimal year (e.g. 2002.0, or
2002.5 for mid-2002). Simulation time is in years, so section boundaries are simply
start + elapsed years, and the last section ends exactly --period-end years after the
start (--start-date 2002.0 --period-end 0.5 -> 2002.5). start_date / end_date in the CSV
are decimal years too; end_date of one section = start_date of the next.

python compute_rt.py sir.traj --config sim.toml --sampling-stop 0.5 \
    --period-end 0.5 --n-sections 10 --start-date 2002.0 -o sections.csv

Output columns:  section (section_1, ...), variable (R / growth_rate), start_date,
                 end_date, mean, sd
  * sd is not measured: it is the constant given by --sd (default 0.05).
  * R           = beta * S / (gamma + psi)
  * growth_rate = beta * S - gamma - psi     (per time unit; = (gamma + psi) * (R - 1))
  * Time with no infecteds (I = 0) is ignored.
  * Rate changes inside a section are handled exactly (rows are added at change times).
  * Add --timepoints-out FILE to also save the per-time-point table.

Put the .traj path first. Input columns: Sample, t, population, index, value (tab separated).
"""
import argparse
import sys

import numpy as np
import pandas as pd

RATES = ("beta", "gamma", "psi")


# ----------------------------------------------------------------------------
# Input
# ----------------------------------------------------------------------------
def load_wide(path, sus, inf, rem, smp):
    """Long-format .traj -> one row per (Sample, t) with a column per population."""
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
    for name in (sus, inf, rem):
        if name not in wide.columns:
            sys.exit(f"Population '{name}' not in file. Found: "
                     f"{[c for c in wide.columns if c not in ('Sample', 't')]}")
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
# Estimation (event counts / exposure, per interval)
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
    """Time-weighted mean of w[col] in each [edges[k], edges[k+1]), one row per sample.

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


CONFIG_KEYS = {  # script rate -> (values key, change-times key) in the simulation config
    "beta": ("birth_rate", "change_times_birth"),
    "gamma": ("death_rate", "change_times_death"),
    "psi": ("sampling_rate", "change_times_sampling"),
}


def read_config(path):
    """Read birth/death/sampling rates and change times from the simulation TOML config.

    Returns ({rate: (values, times)}, population_size). birth_rate is a per-capita rate in
    the config; the script's beta is the per-pair rate used in the remaster reaction
    (X + I -> 2I), so beta = birth_rate / population_size.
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

    if cfg.get("type", "sir") != "sir":
        sys.exit(f"Config type is '{cfg.get('type')}', but this script needs the SIR model "
                 f"(it uses the susceptible count S).")
    n = cfg.get("population_size")
    if not isinstance(n, (int, float)) or isinstance(n, bool) or n <= 0:
        sys.exit(f"Config {path}: 'population_size' must be a positive number for the SIR model.")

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
        if r == "beta":
            vals = [v / n for v in vals]
        out[r] = (vals, times)
    return out, float(n)


def fmt(x):
    return "nan" if np.isnan(x) else f"{x:.6g}"


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("traj", help="path to .traj file")
    for r, what in (("beta", "per-pair infection rate (remaster reaction rate)"),
                    ("gamma", "removal rate (I -> removed)"),
                    ("psi", "sampling rate (I -> sampled + removed)")):
        p.add_argument(f"--{r}", type=float, nargs="+", metavar="V",
                       help=f"{what}; one value per interval")
        p.add_argument(f"--{r}-times", type=float, nargs="+", default=None, metavar="T",
                       help=f"change times for {r} (one fewer than the number of values)")
    p.add_argument("--config", metavar="TOML",
                   help="simulation config (TOML). Reads birth_rate / death_rate / "
                        "sampling_rate and change_times_birth / _death / _sampling, and "
                        "population_size (beta = birth_rate / population_size). For a rate, "
                        "anything given on the command line (--X and/or --X-times) replaces "
                        "that rate's config entry completely")
    p.add_argument("--sampling-stop", type=float, metavar="T",
                   help="sampling is switched off from time T on: appends a change time T "
                        "and a sampling rate 0 to psi (whether psi came from the config or "
                        "the command line)")
    p.add_argument("--estimate", action="store_true",
                   help="estimate every rate whose values are not given, per interval, "
                        "from the trajectory")
    p.add_argument("--no-change-rows", action="store_true",
                   help="do not insert extra output rows at the change times")
    p.add_argument("--susceptible", default="S", help="susceptible population name (default S)")
    p.add_argument("--infected", default="I", help="infected population name (default I)")
    p.add_argument("--removed", default="removed", help="removed population name (default removed)")
    p.add_argument("--sampled", default="sampled", help="sampled population name (default sampled)")
    p.add_argument("--start-date", type=float, metavar="YEAR",
                   help="section mode (required): date of simulation time 0 as a decimal "
                        "year, e.g. 2002.0 (simulation time is in years)")
    p.add_argument("--period-end", type=float, metavar="T",
                   help="section mode: end of the examined period (it starts at 0)")
    p.add_argument("--n-sections", type=int, metavar="N",
                   help="section mode: number of equally long sections of [0, period-end]")
    p.add_argument("--variable", choices=["R", "growth_rate"], default="R",
                   help="section mode: variable to average per section (default R)")
    p.add_argument("--sd", type=float, default=0.05,
                   help="section mode: value written to the sd column; it is not measured "
                        "(default 0.05)")
    p.add_argument("--sample", type=int, default=0, metavar="ID",
                   help="which trajectory to examine: the id in the 'Sample' column of the "
                        ".traj file (default 0). Everything (rate estimation, R_t, sections, "
                        "plot) uses only this trajectory; samples are never mixed")
    p.add_argument("--timepoints-out", metavar="CSV",
                   help="section mode: also write the per-time-point table here")
    p.add_argument("-o", "--out", default=None,
                   help="output CSV (default rt.csv, or sections.csv in section mode)")
    p.add_argument("--plot", metavar="PNG",
                   help="optional: save a plot of R_t (or growth rate) vs time")
    a = p.parse_args()

    section_mode = a.period_end is not None or a.n_sections is not None
    if section_mode:
        if a.period_end is None or a.n_sections is None:
            sys.exit("Section mode needs both --period-end and --n-sections.")
        if a.period_end <= 0 or a.n_sections < 1:
            sys.exit("--period-end must be > 0 and --n-sections must be >= 1.")
        if a.start_date is None:
            sys.exit("Section mode needs --start-date YEAR, a decimal year such as 2002.0 "
                     "(date of simulation time 0).")
        if not np.isfinite(a.start_date):
            sys.exit("--start-date must be a finite number such as 2002.0.")
    out_path = a.out or ("sections.csv" if section_mode else "rt.csv")
    var_col = {"R": "Rt", "growth_rate": "growth_rate"}[a.variable]

    w = load_wide(a.traj, a.susceptible, a.infected, a.removed, a.sampled)
    available = sorted(w["Sample"].unique().tolist())
    if a.sample not in available:
        shown = available if len(available) <= 20 else f"{available[:10]} ... {available[-5:]}"
        sys.exit(f"--sample {a.sample} not found. The file contains {len(available)} "
                 f"trajectory id(s): {shown}")
    w = w[w["Sample"] == a.sample].reset_index(drop=True)
    print(f"Using trajectory (Sample) {a.sample} "
          f"[{len(available)} in file, {len(w)} logged time points]", file=sys.stderr)

    # ---- rates: command line > config > (estimation) ---------------------------
    cfg_rates, cfg_n = read_config(a.config) if a.config else ({}, None)
    if cfg_n is not None:
        n_traj = float(w[["S", "I", "removed"]].iloc[0].sum())
        if abs(n_traj - cfg_n) > 0.5:
            print(f"WARNING: config population_size = {cfg_n:g}, but the trajectory starts "
                  f"with S + I + removed = {n_traj:g}.", file=sys.stderr)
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
            how = "birth_rate / population_size" if r == "beta" else CONFIG_KEYS[r][0]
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

    # ---- fill in missing values by estimation --------------------------------
    missing = [r for r in RATES if rates[r].values is None]
    if missing:
        if not a.estimate:
            sys.exit(f"Missing --{' --'.join(missing)}. Provide the values or add --estimate.")
        tr = transitions(w)
        for r in missing:
            vals, counts = estimate_piecewise(tr, rates[r])
            rates[r].values = vals
            source[r] = "estimated, events per interval = " + ",".join(map(str, counts))

    print("Rates used (value per interval; change times in brackets):", file=sys.stderr)
    for r in RATES:
        rt = rates[r]
        print(f"  {r:<5} [{', '.join(fmt(x) for x in rt.times)}]  "
              f"values = [{', '.join(fmt(x) for x in rt.values)}]   ({source[r]})",
              file=sys.stderr)

    # ---- rows at change times, R_t and growth rate -----------------------------
    change_times = np.unique(np.concatenate([rates[r].times for r in RATES]))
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
    edges = means = None
    if section_mode:
        if w["t"].max() < a.period_end:
            print(f"WARNING: trajectory {a.sample} ends at t={w['t'].max():.4f}, before "
                  f"--period-end ({a.period_end}); sections beyond that are empty.",
                  file=sys.stderr)
        edges = np.linspace(0.0, a.period_end, a.n_sections + 1)
        means = section_means(w, var_col, edges)[0]
        n_ok = np.isfinite(means).astype(int)
        dates = np.round(a.start_date + edges, 10)     # decimal years; rounding removes float noise
        pd.DataFrame({
            "section": [f"section_{k + 1}" for k in range(a.n_sections)],
            "variable": a.variable,
            "start_date": dates[:-1],
            "end_date": dates[1:],
            "mean": means,
            "sd": a.sd,
        }).to_csv(out_path, index=False)
        print(f"Wrote {a.n_sections} sections to {out_path}", file=sys.stderr)
        for k in range(a.n_sections):
            note = "" if n_ok[k] else "   (no infecteds / no data)"
            print(f"  section_{k + 1}  [{edges[k]:.4f}, {edges[k + 1]:.4f}) y  "
                  f"{dates[k]:g} -> {dates[k + 1]:g}  mean {a.variable} = "
                  f"{fmt(means[k])}{note}",
                  file=sys.stderr)
        if a.timepoints_out:
            w[cols].to_csv(a.timepoints_out, index=False)
            print(f"Wrote per-time-point table to {a.timepoints_out}", file=sys.stderr)
    else:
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

    # ---- plot -----------------------------------------------------------------
    if a.plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(7, 4))
        for s, d in w.groupby("Sample"):
            if a.sample is None or s == a.sample:
                ax.step(d["t"], d[var_col], where="post", lw=1, label=f"sample {s}")
        ax.axhline(1 if a.variable == "R" else 0, color="grey", ls="--", lw=0.8)
        for ct in change_times:
            ax.axvline(ct, color="grey", ls=":", lw=0.6)
        if means is not None:
            for k in range(len(means)):
                ax.hlines(means[k], edges[k], edges[k + 1], colors="k", lw=2.5,
                          label="section mean" if k == 0 else None)
            for e in edges:
                ax.axvline(e, color="grey", lw=0.4, alpha=0.5)
        ax.set_xlabel("time")
        ax.set_ylabel("$R_t$" if a.variable == "R" else "growth rate")
        if w["Sample"].nunique() <= 10:
            ax.legend()
        fig.tight_layout()
        fig.savefig(a.plot, dpi=150)
        print(f"Saved plot to {a.plot}", file=sys.stderr)


if __name__ == "__main__":
    main()