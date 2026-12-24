#!/usr/bin/env python3
"""
Fill a BEAST2 / BDMM-Prime XML template with sequences, tip dates and parameters.

Usage:
    python make_beast_xml.py config.toml
    python make_beast_xml.py config.toml -o my_analysis.xml
    python make_beast_xml.py config.toml --fasta other.fasta

Needs Python >= 3.11 (uses the built-in tomllib). No other dependencies.

What it does
  1. Reads sequences + tip names from a FASTA file.
  2. Gets a sampling date for every tip, either parsed from the tip name with a
     regular expression or read from a CSV file (name,date).
  3. Builds the <sequence> elements, the date trait and the (untyped) type trait.
  4. Builds one prior per Re interval (different mean/sigma per interval).
  5. Replaces every {{PLACEHOLDER}} in template.xml and writes the result.
"""
import argparse
import csv
import math
import re
import sys
import tomllib
from pathlib import Path
from xml.sax.saxutils import quoteattr

# Package versions written to the <beast required="..."> attribute.
DEFAULT_REQUIRED = "BEAST.base v2.7.8:BDMM-Prime v2.7.2:SA v2.1.1"
IUPAC = set("ACGTUMRWSYKVHDBNacgtumrwsykvhdbn-?")


# ----------------------------------------------------------------------------
# Input readers
# ----------------------------------------------------------------------------
def read_fasta(path):
    """Return a list of (name, sequence). The name is the header up to the first whitespace."""
    records, name, chunks = [], None, []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(chunks)))
                name = line[1:].split()[0] if line[1:].strip() else ""
                chunks = []
            else:
                if name is None:
                    sys.exit(f"ERROR: {path}: sequence data before the first '>' header")
                chunks.append(line)
    if name is not None:
        records.append((name, "".join(chunks)))
    return records


def read_dates_csv(path):
    """CSV with a header row; first column = tip name, second column = date (decimal year)."""
    out = {}
    with open(path, newline="", encoding="utf-8") as fh:
        rows = list(csv.reader(fh))
    for row in rows[1:]:
        if len(row) >= 2 and row[0].strip():
            out[row[0].strip()] = row[1].strip()
    return out


# ----------------------------------------------------------------------------
# Validation
# ----------------------------------------------------------------------------
def validate_records(records):
    if not records:
        sys.exit("ERROR: no sequences found in the FASTA file")
    names = [n for n, _ in records]
    dup = {n for n in names if names.count(n) > 1}
    if dup:
        sys.exit(f"ERROR: duplicate tip names: {sorted(dup)[:5]}")
    for n in names:
        if not n or re.search(r"[,=\s\"<>&']", n):
            sys.exit(f"ERROR: tip name {n!r} is empty or contains a character that breaks "
                     "BEAST trait strings (comma, '=', whitespace, quotes, <, >, &)")
    lengths = {len(s) for _, s in records}
    if len(lengths) != 1:
        sys.exit(f"ERROR: sequences are not aligned (lengths differ: {sorted(lengths)[:6]} ...)")
    for n, s in records:
        bad = set(s) - IUPAC
        if bad:
            sys.exit(f"ERROR: sequence {n} has non-nucleotide characters: {sorted(bad)}")


def tip_dates(records, cfg):
    names = [n for n, _ in records]
    dcfg = cfg.get("data", {})
    if dcfg.get("dates_csv"):
        table = read_dates_csv(dcfg["dates_csv"])
        missing = [n for n in names if n not in table]
        if missing:
            sys.exit(f"ERROR: no date in {dcfg['dates_csv']} for {len(missing)} tips, e.g. {missing[:3]}")
        for n in names:
            float(table[n])  # raises if not numeric
        return {n: table[n] for n in names}
    rx = re.compile(dcfg.get("date_regex", r"_(\d{4}(?:\.\d+)?)$"))
    out = {}
    for n in names:
        m = rx.search(n)
        if not m:
            sys.exit(f"ERROR: date_regex {rx.pattern!r} does not match tip name {n!r}")
        out[n] = m.group(1)
    return out


# ----------------------------------------------------------------------------
# Block builders
# ----------------------------------------------------------------------------
def fmt(x):
    """Round-trippable number formatting (1 -> '1.0', 30.42 -> '30.42')."""
    return repr(float(x))


def build_sequences(records, indent=8):
    pad = " " * indent
    lines = []
    for n, s in records:
        lines.append(f'{pad}<sequence id="seq_{n}" spec="Sequence" taxon="{n}" '
                     f'totalcount="4" value="{s}"/>')
    return "\n".join(lines)


def _as_list(value):
    return list(value) if isinstance(value, (list, tuple)) else None


def parse_re_prior(cfg, model):
    """
    Read the [re_prior] table and return (intervals, change_times).

    Every field can be a vector (one entry per interval) or a single value that is
    repeated for all intervals. The number of intervals is the length of the vectors,
    or (number of re_change_times + 1) when everything is a single value.
    """
    rp = cfg.get("re_prior")
    if not rp:
        sys.exit("ERROR: the config needs a [re_prior] table (see config_example.toml)")
    for required in ("mean", "sigma"):
        if required not in rp:
            sys.exit(f"ERROR: [re_prior] is missing '{required}'")

    fields = ["distribution", "mean_in_real_space", "mean", "sigma", "initial"]
    lengths = {f: len(rp[f]) for f in fields if f in rp and _as_list(rp[f]) is not None}
    if len(set(lengths.values())) > 1:
        sys.exit(f"ERROR: [re_prior] vectors have different lengths: {lengths}")

    change_times = model.get("re_change_times")
    if lengths:
        n = next(iter(lengths.values()))
    elif change_times is not None:
        n = len(change_times) + 1
    elif model.get("re_interval_length") is not None:
        sys.exit("ERROR: cannot tell the number of intervals from re_interval_length; "
                 "give vectors (mean/sigma/...) in [re_prior]")
    else:
        n = 1  # all single values and no change times -> constant Re
    if n < 1:
        sys.exit("ERROR: [re_prior] vectors must not be empty")

    def expand(name, default=None):
        v = rp.get(name, default)
        if v is None:
            return [None] * n
        return list(v) if isinstance(v, (list, tuple)) else [v] * n

    dists = expand("distribution", "LogNormal")
    real = expand("mean_in_real_space", True)
    means, sigmas, inits = expand("mean"), expand("sigma"), expand("initial")

    intervals = []
    for i in range(n):
        d = str(dists[i])
        if d.lower() == "lognormal":
            d = "LogNormal"
        elif d.lower() == "normal":
            d = "Normal"
        else:
            sys.exit(f"ERROR: interval {i + 1}: unknown distribution {dists[i]!r} "
                     "(use \"LogNormal\" or \"Normal\")")
        m, sg = float(means[i]), float(sigmas[i])
        if sg <= 0:
            sys.exit(f"ERROR: interval {i + 1}: sigma must be > 0")
        rs = bool(real[i]) if d == "LogNormal" else None
        if d == "LogNormal" and rs and m <= 0:
            sys.exit(f"ERROR: interval {i + 1}: mean must be > 0 when mean_in_real_space = true")
        # default starting value: the prior mean (median exp(M) if M is on the log scale)
        if inits[i] is not None:
            init = float(inits[i])
        elif d == "LogNormal" and not rs:
            init = round(math.exp(m), 6)
        else:
            init = m
        intervals.append({"distribution": d, "real_space": rs, "mean": m, "sigma": sg, "initial": init})

    # ---- change times
    if change_times is None:
        step = model.get("re_interval_length")
        if n == 1:
            change_times = []
        elif step is None:
            sys.exit("ERROR: give [model] re_change_times (n-1 values) or re_interval_length")
        else:
            change_times = [round(float(step) * k, 10) for k in range(1, n)]
    change_times = [float(t) for t in change_times]
    if len(change_times) != n - 1:
        sys.exit(f"ERROR: {n} intervals need {n - 1} re_change_times, got {len(change_times)}")
    if any(t <= 0 for t in change_times) or any(b <= a for a, b in zip(change_times, change_times[1:])):
        sys.exit("ERROR: re_change_times must be positive and strictly increasing")
    return intervals, change_times


def parse_sampling(cfg):
    """Read the [sampling] table and describe the sampling-proportion skyline.

    In reality the sampling proportion is not known, so by default it is ESTIMATED with an
    uninformative prior; the values measured from the simulation are only used for evaluating
    and plotting the results, not for the inference.

    Keys (all optional, so an old config keeps working):
      estimate            true (default): the skyline is inferred. false: it is fixed to `values`.
      prior               "uniform" (default): BDMM-Prime's zero-excluding uniform prior, i.e.
                          nothing is assumed about the sampling proportion. "lognormal": one
                          LogNormal prior per interval, centred on `values` (informative - only
                          for a deliberate check against the truth).
      dimension           number of estimated intervals, when `values` is not given (default 1).
      values              one sampling proportion per interval, index 0 = the MOST RECENT
                          interval (ages), as in [re_prior]. Needed for estimate = false and for
                          prior = "lognormal"; ignored with the uniform prior.
      zero_before_window  true: one more interval, the oldest one, fixed to 0, for the time
                          before the sampling window where nothing could be sampled. While the
                          rest is estimated this needs feast's Concatenate, which glues the
                          estimated vector and that fixed 0 together.
      change_times        ages (years back from the most recent sample) of the interval
                          boundaries, strictly increasing: one fewer than the TOTAL number of
                          intervals, the fixed one included.
      sigma               log-scale SD of the LogNormal priors (default: prior_s).
      initial             MCMC starting value(s) of the estimated intervals (default: 0.1, or
                          `values` when the prior is informative).
    """
    samp = cfg.get("sampling", {})
    estimate = bool(samp.get("estimate", True))
    prior = str(samp.get("prior", "uniform")).lower()
    if prior not in ("uniform", "lognormal"):
        sys.exit(f"ERROR: [sampling] prior must be \"uniform\" or \"lognormal\", got {prior!r}")
    zero_before_window = bool(samp.get("zero_before_window", False))

    values = samp.get("values")
    if values is not None:
        values = ([float(v) for v in values] if isinstance(values, (list, tuple))
                  else [float(values)])
        if any(not 0 <= v <= 1 for v in values):
            sys.exit(f"ERROR: [sampling] values must lie in [0, 1]: {values}")
    if not estimate and values is None:
        # an old config without `values`: fall back to the single `initial` proportion
        values = [float(samp.get("initial", 0.1))]
    if not estimate and all(v == 0 for v in values):
        sys.exit("ERROR: [sampling] every value is 0, so no tip could have been sampled")
    if estimate and prior == "lognormal":
        if values is None:
            sys.exit("ERROR: [sampling] prior = \"lognormal\" needs `values` to centre the "
                     "priors on")
        if any(v <= 0 for v in values):
            sys.exit("ERROR: [sampling] a LogNormal prior cannot be centred on 0. Use "
                     "zero_before_window = true for the interval before the sampling window.")

    # how many intervals are estimated, and how many there are in total
    if values is not None:
        n_est = len(values)
    else:
        n_est = int(samp.get("dimension", 1))
    if n_est < 1:
        sys.exit("ERROR: [sampling] there must be at least one sampling interval")
    if not estimate:
        if zero_before_window and values[-1] != 0:
            values = values + [0.0]
        n_est = len(values)
        n_total = n_est
    else:
        n_total = n_est + (1 if zero_before_window else 0)

    change_times = [float(t) for t in samp.get("change_times", [])]
    if len(change_times) != n_total - 1:
        sys.exit(f"ERROR: {n_total} sampling interval(s) need {n_total - 1} [sampling] "
                 f"change_times, got {len(change_times)}")
    if any(t <= 0 for t in change_times) or any(b <= a for a, b in zip(change_times, change_times[1:])):
        sys.exit("ERROR: [sampling] change_times must be positive and strictly increasing")

    def expand(name, default):
        v = samp.get(name, default)
        return ([float(x) for x in v] if isinstance(v, (list, tuple)) else [float(v)] * n_est)

    sigmas = expand("sigma", samp.get("prior_s", 1.25))
    default_initial = values if (prior == "lognormal" and values is not None) else 0.1
    initial = expand("initial", default_initial)
    for lst, what in ((sigmas, "sigma"), (initial, "initial")):
        if len(lst) != n_est:
            sys.exit(f"ERROR: [sampling] {what} needs 1 or {n_est} value(s), got {len(lst)}")
    if estimate:
        if prior == "lognormal" and any(s <= 0 for s in sigmas):
            sys.exit("ERROR: [sampling] sigma must be > 0")
        if any(not 0 < v <= 1 for v in initial):
            sys.exit(f"ERROR: [sampling] initial values must lie in (0, 1]: {initial}")

    return {"estimate": estimate, "prior": prior, "values": values,
            "change_times": change_times, "sigmas": sigmas, "initial": initial,
            "zero_before_window": zero_before_window, "n_est": n_est, "n": n_total}


def build_sampling_blocks(samp, indent_block=24, indent_prior=16):
    """The four XML blocks of the sampling proportion: the state node, the
    <samplingProportion> element, the prior(s) and the operator.

    They go together: when the skyline is fixed there is no state node, no prior and no
    operator, and the values sit inside the <samplingProportion> element itself.
    """
    pad = " " * (indent_block + 4)
    change_times = samp["change_times"]
    times_block = ""
    if change_times:
        times_block = (
            f'\n{pad}<parameter id="samplingProportionChangeTimesEpi.t:sequences" '
            f'spec="parameter.RealParameter" dimension="{len(change_times)}" estimate="false" '
            f'lower="0.0" name="changeTimes">' + " ".join(fmt(t) for t in change_times)
            + "</parameter>")

    common = ('id="samplingProportionSPEpi.t:sequences" '
              'spec="bdmmprime.parameterization.SkylineVectorParameter" '
              'processLength="@processLengthBDMMPrime.t:sequences" timesAreAges="true" '
              'typeSet="@typeSetBDMMPrime.t:sequences"')

    if not samp["estimate"]:
        values = (f'\n{pad}<parameter id="samplingProportionEpi.t:sequences" '
                  f'spec="parameter.RealParameter" dimension="{samp["n"]}" estimate="false" '
                  f'lower="0.0" name="skylineValues" upper="1.0">'
                  + " ".join(fmt(v) for v in samp["values"]) + "</parameter>")
        block = (f'<samplingProportion {common}>{values}{times_block}\n'
                 + " " * indent_block + "</samplingProportion>")
        return {"state": "", "block": block, "priors": "", "operators": ""}

    state = (f'<parameter id="samplingProportionEpi.t:sequences" spec="parameter.RealParameter" '
             f'dimension="{samp["n_est"]}" lower="0.0" name="stateNode" upper="1.0">'
             + " ".join(fmt(v) for v in samp["initial"]) + "</parameter>")

    if samp["zero_before_window"]:
        # the estimated intervals followed by one fixed 0: nothing was sampled before the
        # window, and BDMM-Prime takes any Function as its skyline values
        values = (f'\n{pad}<skylineValues id="samplingProportionValuesEpi.t:sequences" '
                  f'spec="feast.function.Concatenate">\n'
                  f'{pad}    <arg idref="samplingProportionEpi.t:sequences"/>\n'
                  f'{pad}    <arg id="samplingProportionBeforeWindowEpi.t:sequences" '
                  f'spec="parameter.RealParameter" estimate="false" '
                  f'lower="0.0" upper="1.0">0.0</arg>\n'
                  f'{pad}</skylineValues>')
        block = (f'<samplingProportion {common}>{values}{times_block}\n'
                 + " " * indent_block + "</samplingProportion>")
    elif times_block:
        block = (f'<samplingProportion {common} '
                 f'skylineValues="@samplingProportionEpi.t:sequences">{times_block}\n'
                 + " " * indent_block + "</samplingProportion>")
    else:
        block = f'<samplingProportion {common} skylineValues="@samplingProportionEpi.t:sequences"/>'

    pad = " " * indent_prior
    if samp["prior"] == "uniform":
        # BDMM-Prime's own zero-excluding uniform prior: nothing is assumed about the value.
        # It covers the whole estimated vector, whatever its dimension.
        priors = (f'<distribution id="samplingProportionEpiPrior.t:sequences" '
                  f'spec="bdmmprime.util.priors.ZeroExcludingPrior" '
                  f'x="@samplingProportionEpi.t:sequences">\n'
                  f'{pad}    <Uniform id="Uniform.19" name="distr"/>\n'
                  f'{pad}</distribution>')
    else:
        blocks = []
        for i, (value, sigma) in enumerate(zip(samp["values"], samp["sigmas"]), start=1):
            blocks.append(
                f'{pad}<prior id="samplingProportionEpiPrior{i}.t:sequences" name="distribution">\n'
                f'{pad}    <x id="samplingProportionEpiSlice{i}.t:sequences" '
                f'spec="feast.function.Slice" arg="@samplingProportionEpi.t:sequences" '
                f'index="{i - 1}" count="1"/>\n'
                f'{pad}    <LogNormal id="LogNormalSamplingProportionEpi{i}" '
                f'meanInRealSpace="true" name="distr">\n'
                f'{pad}        <parameter id="samplingProportionEpiPriorM{i}" '
                f'spec="parameter.RealParameter" estimate="false" name="M">{fmt(value)}</parameter>\n'
                f'{pad}        <parameter id="samplingProportionEpiPriorS{i}" '
                f'spec="parameter.RealParameter" estimate="false" lower="0.0" upper="5.0" '
                f'name="S">{fmt(sigma)}</parameter>\n'
                f'{pad}    </LogNormal>\n'
                f'{pad}</prior>')
        priors = "\n".join(blocks).lstrip()

    # A ScaleOperator on a vector scales one randomly picked element per proposal, so the weight
    # is per dimension: with one proportion this is the old weight of 3.
    operators = ('<operator id="samplingProportionEpiScaler.t:sequences" spec="ScaleOperator" '
                 f'parameter="@samplingProportionEpi.t:sequences" '
                 f'weight="{fmt(3.0 * samp["n_est"])}"/>')
    return {"state": state, "block": block, "priors": priors, "operators": operators}


def build_re_priors(intervals, indent=16):
    """One <prior> per Re interval, each picking its element of ReEpi with feast's Slice."""
    pad = " " * indent
    blocks = []
    for i, iv in enumerate(intervals, start=1):
        if iv["distribution"] == "LogNormal":
            flag = "true" if iv["real_space"] else "false"
            body = (
                f'{pad}    <LogNormal id="LogNormalReEpi{i}" meanInRealSpace="{flag}" name="distr">\n'
                f'{pad}        <parameter id="ReEpiPriorM{i}" spec="parameter.RealParameter" '
                f'estimate="false" name="M">{fmt(iv["mean"])}</parameter>\n'
                f'{pad}        <parameter id="ReEpiPriorS{i}" spec="parameter.RealParameter" '
                f'estimate="false" lower="0.0" upper="5.0" name="S">{fmt(iv["sigma"])}</parameter>\n'
                f'{pad}    </LogNormal>\n')
        else:  # Normal
            body = (
                f'{pad}    <Normal id="NormalReEpi{i}" name="distr">\n'
                f'{pad}        <parameter id="ReEpiPriorMean{i}" spec="parameter.RealParameter" '
                f'estimate="false" name="mean">{fmt(iv["mean"])}</parameter>\n'
                f'{pad}        <parameter id="ReEpiPriorSigma{i}" spec="parameter.RealParameter" '
                f'estimate="false" lower="0.0" name="sigma">{fmt(iv["sigma"])}</parameter>\n'
                f'{pad}    </Normal>\n')
        blocks.append(
            f'{pad}<prior id="ReEpiPrior{i}.t:sequences" name="distribution">\n'
            f'{pad}    <x id="ReEpiSlice{i}.t:sequences" spec="feast.function.Slice" '
            f'arg="@ReEpi.t:sequences" index="{i - 1}" count="1"/>\n'
            f'{body}'
            f'{pad}</prior>')
    # the template already indents the first line, so strip it here
    return "\n".join(blocks).lstrip()


def describe(iv):
    if iv["distribution"] == "Normal":
        return f"Normal(mean={iv['mean']}, sd={iv['sigma']})"
    if iv["real_space"]:
        return f"LogNormal(mean in real space={iv['mean']}, log-sd={iv['sigma']})"
    return f"LogNormal(M={iv['mean']} on log scale, S={iv['sigma']})"


# ----------------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("config", help="TOML config file")
    ap.add_argument("-o", "--output", help="output XML (overrides config)")
    ap.add_argument("--fasta", help="FASTA file (overrides config)")
    ap.add_argument("--template", help="template XML (overrides config)")
    args = ap.parse_args()

    cfg_path = Path(args.config)
    with open(cfg_path, "rb") as fh:
        cfg = tomllib.load(fh)
    base = cfg_path.parent  # relative paths in the config are relative to the config file

    def path(p):
        p = Path(p)
        return p if p.is_absolute() else base / p

    data, mcmc, model = cfg.get("data", {}), cfg.get("mcmc", {}), cfg.get("model", {})
    subst, clock, samp = cfg.get("substitution", {}), cfg.get("clock", {}), cfg.get("sampling", {})

    # paths given on the command line are relative to the current directory,
    # paths from the config file are relative to the config file
    fasta = Path(args.fasta) if args.fasta else (path(data["fasta"]) if data.get("fasta") else None)
    if not fasta:
        sys.exit("ERROR: no FASTA file given (config [data] fasta, or --fasta)")
    template = Path(args.template) if args.template else path(cfg.get("template", "template.xml"))
    print(str(template).split("/"))
    for label, f in (("FASTA", fasta), ("template", template)):
        if not Path(f).is_file():
            sys.exit(f"ERROR: {label} file not found: {f}")
    out = Path(args.output) if args.output else path(cfg.get("output", "analysis.xml"))
    if data.get("dates_csv"):
        data["dates_csv"] = str(path(data["dates_csv"]))

    # ---- sequences and dates
    records = read_fasta(fasta)
    validate_records(records)
    dates = tip_dates(records, cfg)

    # ---- Re skyline and sampling proportion skyline
    intervals, change_times = parse_re_prior(cfg, model)
    sampling = parse_sampling(cfg)
    sampling_blocks = build_sampling_blocks(sampling)
    n_int = len(intervals)
    re_upper = float(model.get("re_upper", 10.0))
    re_init = [iv["initial"] for iv in intervals]
    if any(not 0 < v <= re_upper for v in re_init):
        sys.exit(f"ERROR: initial Re values must lie in (0, {re_upper}]: {re_init}")

    # ---- sanity warnings
    dnum = [float(v) for v in dates.values()]
    span = max(dnum) - min(dnum)
    origin = float(model.get("origin_initial", 1.0))
    if origin <= span:
        print(f"WARNING: origin_initial ({origin}) <= sampling span ({span:.3f}); "
              "BEAST may fail to initialise the tree. Increase origin_initial.", file=sys.stderr)
    if change_times and origin <= change_times[-1]:
        print(f"WARNING: origin_initial ({origin}) <= last Re change time ({change_times[-1]}).",
              file=sys.stderr)

    required = DEFAULT_REQUIRED
    if cfg.get("feast_version"):
        required += f":feast v{cfg['feast_version']}"

    # ---- placeholder values
    names = [n for n, _ in records]
    values = {
        "REQUIRED": required,
        "SEQUENCES": build_sequences(records),
        "DATE_TRAIT_VALUE": ",".join(f"{n}={dates[n]}" for n in names),
        "TYPE_TRAIT_VALUE": ",".join(f"{n}=NOT_SET" for n in names),
        "CHAIN_LENGTH": int(mcmc.get("chain_length", 30_000_000)),
        "STORE_EVERY": int(mcmc.get("store_every", 5000)),
        "LOG_EVERY": int(mcmc.get("log_every", 1000)),
        "CLOCK_RATE_INITIAL": fmt(clock.get("initial", 1.0)),
        "CLOCK_PRIOR_M": fmt(clock.get("prior_mean", 0.001)),
        "CLOCK_PRIOR_S": fmt(clock.get("prior_sigma", 1.25)),
        "ORIGIN_INITIAL": fmt(origin),
        "RE_DIMENSION": n_int,
        "RE_UPPER": fmt(re_upper),
        "RE_INITIAL": " ".join(fmt(v) for v in re_init),
        "RE_CHANGE_TIMES_BLOCK": (
            '<parameter id="ReChangeTimesEpi.t:sequences" spec="parameter.RealParameter" '
            f'dimension="{len(change_times)}" estimate="false" lower="0.0" name="changeTimes">'
            + " ".join(fmt(t) for t in change_times) + "</parameter>"),
        "RE_PRIORS": build_re_priors(intervals),
        "BECOME_UNINFECTIOUS_RATE": fmt(model["become_uninfectious_rate"]),
        # the old, single-value placeholders, for the templates that still use them
        "SAMPLING_PROPORTION_INITIAL": " ".join(fmt(v) for v in sampling["initial"]),
        "SAMPLING_PRIOR_M": fmt(samp.get("prior_m", 1.0)),
        "SAMPLING_PRIOR_S": fmt(samp.get("prior_s", 1.25)),
        "SAMPLING_PROPORTION_STATE_BLOCK": sampling_blocks["state"],
        "SAMPLING_PROPORTION_BLOCK": sampling_blocks["block"],
        "SAMPLING_PROPORTION_PRIORS": sampling_blocks["priors"],
        "SAMPLING_PROPORTION_OPERATORS": sampling_blocks["operators"],
        "KAPPA": fmt(subst.get("kappa", 3.77)),
        "GAMMA_SHAPE": fmt(subst.get("gamma_shape", 0.5)),
        "GAMMA_CATEGORIES": int(subst.get("gamma_categories", 6)),
    }

    # ---- fill template
    xml = Path(template).read_text(encoding="utf-8")
    if not change_times:  # constant Re: no changeTimes element (same as becomeUninfectiousRate)
        xml = re.sub(r"^[ \t]*\{\{RE_CHANGE_TIMES_BLOCK\}\}[ \t]*\n", "", xml, flags=re.M)
    # a fixed sampling proportion has no state node, no prior and no operator: drop those lines
    for key in ("SAMPLING_PROPORTION_STATE_BLOCK", "SAMPLING_PROPORTION_PRIORS",
                "SAMPLING_PROPORTION_OPERATORS"):
        if not values[key]:
            xml = re.sub(rf"^[ \t]*\{{\{{{key}\}}\}}[ \t]*\n", "", xml, flags=re.M)
    wanted = set(re.findall(r"\{\{(\w+)\}\}", xml))
    missing = wanted - set(values)
    if missing:
        sys.exit(f"ERROR: template has placeholders the script does not know: {sorted(missing)}")
    unused = set(values) - wanted - {
        "RE_CHANGE_TIMES_BLOCK",
        # one of the two ways of writing the sampling proportion is always unused
        "SAMPLING_PROPORTION_INITIAL", "SAMPLING_PRIOR_M", "SAMPLING_PRIOR_S",
        "SAMPLING_PROPORTION_STATE_BLOCK", "SAMPLING_PROPORTION_BLOCK",
        "SAMPLING_PROPORTION_PRIORS", "SAMPLING_PROPORTION_OPERATORS",
    }
    if unused:
        print(f"WARNING: values not used by the template: {sorted(unused)}", file=sys.stderr)
    for key in wanted:
        xml = xml.replace("{{" + key + "}}", str(values[key]))
    assert "{{" not in xml

    out.write_text(xml, encoding="utf-8")

    # ---- summary
    print(f"Wrote {out}")
    print(f"  sequences : {len(records)} x {len(records[0][1])} sites")
    print(f"  tip dates : {min(dnum):.4f} - {max(dnum):.4f} (span {span:.4f})")
    if n_int == 1:
        print("  Re skyline: constant Re (1 interval, no change times)")
    else:
        print(f"  Re skyline: {n_int} intervals, change times (ages) = {change_times}")
    for i, iv in enumerate(intervals, start=1):
        print(f"    interval {i} (index {i - 1}): {describe(iv)}, initial={iv['initial']}")
    if not sampling["estimate"]:
        how = "fixed"
    else:
        how = f"estimated, {sampling['prior']} prior"
    if sampling["n"] == 1:
        print(f"  sampling  : constant sampling proportion, {how}")
    else:
        zero = " (the oldest one fixed to 0)" if sampling["zero_before_window"] else ""
        print(f"  sampling  : {sampling['n']} intervals{zero}, {how}, change times (ages) = "
              f"{sampling['change_times']}")
    if sampling["values"] is not None and (not sampling["estimate"]
                                           or sampling["prior"] == "lognormal"):
        print(f"    values (index 0 = most recent): {sampling['values']}")
    if sampling["estimate"]:
        print(f"    initial: {sampling['initial']}")


if __name__ == "__main__":
    main()
