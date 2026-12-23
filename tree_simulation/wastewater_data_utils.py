"""
Utilities to simulate wastewater measurements from a simulation TRAJECTORY
(every infection is a transmission event in the trajectory).

Generative chain:

  trajectory file --> infection times (days) --> daily incidence I_t
      --> shedding (kernel x per-person load multiplier)
      --> sewer decay + transport delay
      --> concentration = load / flow
      --> noisy lab measurement (lognormal, replicates, limit of detection)
      --> values on discrete sampling dates

All default parameter values are PLACEHOLDERS: replace them with the values
from the paper / your pathogen.

Requirements: numpy, pandas, scipy
"""
import io
import os
from dataclasses import dataclass
from typing import Optional, Union

import numpy as np
import pandas as pd
from scipy import stats


# --------------------------------------------------------------------------
# 1. Trajectory -> infection times -> daily incidence
# --------------------------------------------------------------------------
TRAJ_COLUMNS = ["Sample", "t", "population", "index", "value"]


def _first_line_at_or_after(f, pos: int, data_start: int):
    """Offset and Sample id of the first complete line starting at or after `pos`."""
    if pos > data_start:
        f.seek(pos - 1)
        f.readline()                      # finish the line containing byte pos-1
    else:
        f.seek(data_start)
    start = f.tell()
    line = f.readline()
    if not line:
        return start, None
    return start, int(line.split(b"\t", 1)[0])


def _lower_bound(f, size: int, data_start: int, sample: int) -> int:
    """Byte offset of the first line whose Sample is >= `sample` (binary search)."""
    lo, hi = data_start, size
    while lo < hi:
        mid = (lo + hi) // 2
        _, s = _first_line_at_or_after(f, mid, data_start)
        if s is None or s >= sample:
            hi = mid
        else:
            lo = mid + 1
    start, _ = _first_line_at_or_after(f, lo, data_start)
    return start


def read_sample_block(path: str, sample: int) -> bytes:
    """
    Raw bytes of all trajectory rows of one Sample, without reading the rest
    of the file. The file must be sorted by Sample (rows of one Sample
    contiguous), as written by the simulator.
    """
    size = os.path.getsize(path)
    with open(path, "rb") as f:
        header = f.readline()
        if header.decode().strip().split("\t") != TRAJ_COLUMNS:
            raise ValueError(f"'{path}' is not a trajectory file: expected the "
                             f"header {TRAJ_COLUMNS}, found {header[:80]!r}")
        data_start = f.tell()
        a = _lower_bound(f, size, data_start, sample)
        b = _lower_bound(f, size, data_start, sample + 1)
        if b <= a:
            raise ValueError(f"Sample {sample} not found in '{path}' "
                             f"(rows must be sorted by Sample)")
        f.seek(a)
        return f.read(b - a)


def infection_times_from_trajectory(path: str,
                                    sample: int,
                                    root_day: float = 0.0,
                                    include_index_case: bool = True,
                                    branch_length_unit_days: float = 365.0
                                    ) -> np.ndarray:
    """
    One infection time per infected individual, from the trajectory of one
    simulation.

    Every increase of the population `I` is a new infection (a transmission
    event); the first row (I: 0 -> 1) is the index case. Only the `I` rows
    are used.

    Day `root_day` is the start of the simulation (trajectory time t = 0),
    which is also when the index case is infected.

    Parameters
    ----------
    path : str
        Trajectory file with columns Sample, t, population, index, value,
        sorted by Sample.
    sample : int
        Value of the `Sample` column to use.
    root_day : float
        Day on the simulation axis assigned to the start of the simulation,
        t = 0 (default 0).
    include_index_case : bool
        If True (default), the index case (infected at t = 0) is counted as an
        infection; if False it is left out.
    branch_length_unit_days : float
        Number of days per time unit of the trajectory column `t`: 365 if
        t is in years of 365 days (default), 7 for weeks, 1 for days.

    Returns
    -------
    np.ndarray
        Infection times in days, one entry per infection (may be
        fractional).
    """
    block = read_sample_block(path, sample)
    df = pd.read_csv(io.BytesIO(block), sep="\t", header=None, names=TRAJ_COLUMNS,
                     usecols=["Sample", "t", "population", "value"],
                     dtype={"Sample": np.int64, "t": np.float64,
                            "population": "category", "value": np.float64})
    del block
    if not (df["Sample"].to_numpy() == sample).all():
        raise ValueError(f"'{path}' is not sorted by Sample")
    m = (df["population"] == "I").to_numpy()
    t = df["t"].to_numpy()[m]
    n_infected = df["value"].to_numpy()[m]
    del df

    new = np.diff(n_infected, prepend=0.0)        # +1 at each new infection
    n_new = np.where(new > 0, new, 0).astype(np.int64)
    times = np.repeat(t, n_new)                   # [0] is the index case (t = 0)
    if len(times) == 0:
        raise ValueError(f"Sample {sample}: no infection in '{path}'")
    if not include_index_case:
        times = times[1:]
    return root_day + times * branch_length_unit_days


def daily_incidence(infection_times: np.ndarray,
                    n_days: int,
                    start_day: Optional[int] = None) -> np.ndarray:
    """
    Count infections per day (exact; no thinning, since every infection is
    in the trajectory).

    Parameters
    ----------
    infection_times : np.ndarray
        Infection times in days, e.g. from `infection_times_from_trajectory`.
    n_days : int
        Length of the simulated time axis (days).
    start_day : int, optional
        Day corresponding to index 0 of the output. Infections before it
        are dropped (not shifted). Default: the floor of the earliest
        infection time. Use 0 to align with `root_day=0`.

    Returns
    -------
    np.ndarray of shape (n_days,)
        Number of new infections on each day.
    """
    if start_day is None:
        start_day = int(np.floor(infection_times.min()))
    days = np.floor(infection_times - start_day).astype(int)
    days = days[(days >= 0) & (days < n_days)]
    return np.bincount(days, minlength=n_days).astype(float)


# --------------------------------------------------------------------------
# 2. Shedding / transport model
# --------------------------------------------------------------------------
def discretised_gamma(mean: float, sd: float, max_days: int) -> np.ndarray:
    """
    Gamma probability mass function discretised to whole days.

    Parameters
    ----------
    mean : float
        Mean of the continuous gamma distribution (days).
    sd : float
        Standard deviation of the gamma distribution (days).
    max_days : int
        Number of daily bins; the pmf covers days 0 .. max_days-1
        (bin d = probability mass in [d, d+1)).

    Returns
    -------
    np.ndarray of shape (max_days,)
        Probabilities summing to 1 (mass beyond max_days is renormalised).
    """
    shape = (mean / sd) ** 2
    scale = sd ** 2 / mean
    edges = np.arange(0, max_days + 1, dtype=float)
    pmf = np.diff(stats.gamma.cdf(edges, a=shape, scale=scale))
    return pmf / pmf.sum()


@dataclass
class WastewaterParams:
    """
    Parameters of the wastewater model.

    Shedding
    --------
    total_load_per_infection : float
        Total gene copies shed by one infected person over the whole
        infection (mean over people).
    shed_mean, shed_sd : float
        Mean and sd (days) of the gamma-shaped distribution of shedding
        over days since infection.
    shed_max_days : int
        Maximum number of days after infection that shedding is modelled.
    indiv_shape : float
        Shape k of the per-person load multiplier ~ Gamma(k, scale=1/k)
        (mean 1). Small k = strong between-person heterogeneity, large k =
        nearly identical people, inf = no heterogeneity.

    Sewer transport
    ---------------
    decay_fraction : float
        Fraction of the shed load that survives (decay, losses) until it
        reaches the sampling point, between 0 and 1.
    transport_mean, transport_sd : float
        Mean and sd (days) of the gamma-distributed delay between shedding
        and sampling.

    Flow
    ----
    flow_mean : float
        Mean wastewater flow at the plant (litres per day).
    flow_cv : float
        Coefficient of variation of day-to-day flow (lognormal, mean
        `flow_mean`). Set 0 for constant flow.

    Measurement
    -----------
    meas_cv : float
        Coefficient of variation of multiplicative lognormal laboratory
        noise (mean 1). Set 0 for no noise.
    n_replicates : int
        Number of technical replicates measured per sampling day.
    lod : float
        Limit of detection (copies per litre). Replicate values below it
        are reported as NaN and flagged in `below_lod_<r>`.
    sample_days_every : int
        Sampling interval in days (1 = daily, 2 = every second day, ...),
        counted from `start_date`.
    """
    total_load_per_infection: float = 1e9
    shed_mean: float = 8.0
    shed_sd: float = 5.0
    shed_max_days: int = 21
    indiv_shape: float = 1.0
    decay_fraction: float = 0.5
    transport_mean: float = 0.5
    transport_sd: float = 0.5
    flow_mean: float = 1e8
    flow_cv: float = 0.10
    meas_cv: float = 0.3
    n_replicates: int = 1
    lod: float = 1.0
    sample_days_every: int = 1


def expected_load(incidence: np.ndarray, p: WastewaterParams,
                  rng: np.random.Generator) -> np.ndarray:
    """
    Gene-copy load (copies/day) arriving at the sampling point.

    For each infection day s, the cohort of n_s infected people has a summed
    load multiplier M_s = sum of n_s iid Gamma(k, 1/k), which is exactly
    Gamma(n_s * k, 1/k) with mean n_s. All people in a cohort share the same
    shedding-time kernel, so this reproduces between-person variability
    without simulating individuals. Load = M convolved with
    (shedding kernel * transport kernel * decay * total load).

    Parameters
    ----------
    incidence : np.ndarray of shape (n_days,)
        New infections per day.
    p : WastewaterParams
        Model parameters (see class docstring).
    rng : np.random.Generator
        Random number generator (used for individual heterogeneity).

    Returns
    -------
    np.ndarray of shape (n_days,)
        Load arriving at the sampler per day (gene copies/day).
    """
    n = len(incidence)
    if np.isinf(p.indiv_shape):
        mult = incidence.copy()
    else:
        mult = np.zeros(n)
        pos = incidence > 0
        mult[pos] = rng.gamma(shape=incidence[pos] * p.indiv_shape,
                              scale=1.0 / p.indiv_shape)

    shed = discretised_gamma(p.shed_mean, p.shed_sd, p.shed_max_days)
    transport = discretised_gamma(p.transport_mean, p.transport_sd, 3)  # Assuming all the shedded gene copies reach the ww plant in no more than 3 days
    kernel = (np.convolve(shed, transport)
              * p.decay_fraction * p.total_load_per_infection)
    return np.convolve(mult, kernel)[:n]


def simulate_wastewater(incidence: np.ndarray,
                        start_date: Union[str, pd.Timestamp],
                        p: Optional[WastewaterParams] = None,
                        seed: Optional[int] = None,
                        days_per_time_unit: float = 365.0) -> pd.DataFrame:
    """
    Simulate wastewater measurements from a daily incidence series.

    Parameters
    ----------
    incidence : np.ndarray of shape (n_days,)
        Number of new infections per day (index 0 = `start_date`).
    start_date : str or pd.Timestamp
        Calendar date of the first entry of `incidence`, e.g. "2020-03-01".
        With `root_day=0`, this is the date the simulation starts (t = 0).
    p : WastewaterParams, optional
        Model parameters; defaults to `WastewaterParams()`.
    seed : int, optional
        Seed for reproducibility.
    days_per_time_unit : float
        Days per time unit of the `time` column: 365 for years of 365 days
        (default). Use the same value as for the trajectory time `t`.

    Returns
    -------
    pd.DataFrame
        One row per sampling day with columns: `date`, `time` (end of that
        day, in years since the simulation start: (d + 1) / days_per_time_unit
        for the d-th day, d = 0, 1, ...; the first day is 1/365), `incidence`,
        `load` (copies/day arriving at the sampler), `flow` (L/day),
        `true_concentration` (noise-free, copies/L), and for each replicate
        r: `measurement_<r>` (copies/L, NaN if below LOD) and
        `below_lod_<r>` (bool).
    """
    p = p or WastewaterParams()
    rng = np.random.default_rng(seed)
    n = len(incidence)

    load = expected_load(incidence, p, rng)

    flow_sd = np.sqrt(np.log(1 + p.flow_cv ** 2))
    flow = p.flow_mean * rng.lognormal(-0.5 * flow_sd ** 2, flow_sd, size=n)
    conc = load / flow

    s = np.sqrt(np.log(1 + p.meas_cv ** 2))
    noise = rng.lognormal(-0.5 * s ** 2, s, size=(n, p.n_replicates))   # Mean = 1, SD = meas_cv
    meas = conc[:, None] * noise
    censored = meas < p.lod
    meas = np.where(censored, np.nan, meas)

    dates = pd.date_range(start=start_date, periods=n, freq="D")
    time = np.arange(1, n + 1) / days_per_time_unit   # end of each day; set before sample_days_every thinning
    df = pd.DataFrame({"date": dates, "time": time, "incidence": incidence,
                       "load": load, "flow": flow,
                       "true_concentration": conc})
    for r in range(p.n_replicates):
        df[f"measurement_{r+1}"] = meas[:, r]
        df[f"below_lod_{r+1}"] = censored[:, r]

    keep = np.arange(n) % p.sample_days_every == 0
    return df[keep].reset_index(drop=True)


# --------------------------------------------------------------------------
# 3. Export for EpiSewer (R)
# --------------------------------------------------------------------------
def export_for_episewer(df: pd.DataFrame, output_dir: str="./") -> None:
    """
    Write EpiSewer-ready CSV files from the output of `simulate_wastewater`.

    Parameters
    ----------
    df : pd.DataFrame
        Output of `simulate_wastewater`.
    output_dir : str
        Directory; writes `measurements.csv` (columns `date`, `time`,
        `concentration` in gc/mL, one row per replicate, below-LOD
        replicates dropped) and `flows.csv` (columns `date`, `time`,
        `flow` in mL/day).
    """
    rep_cols = [c for c in df.columns if c.startswith("measurement_")]
    meas = (df.melt(id_vars=["date", "time"], value_vars=rep_cols,
                    value_name="concentration")[["date", "time", "concentration"]]
              .dropna().sort_values("date"))
    meas["concentration"] /= 1000      # copies/L -> gc/mL

    flows = df[["date", "time", "flow"]].copy()
    flows["flow"] *= 1000              # L/day -> mL/day

    meas.to_csv(f"{output_dir}/measurements.csv", index=False)
    flows.to_csv(f"{output_dir}/flows.csv", index=False)