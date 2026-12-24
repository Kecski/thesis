"""
Create ONE BEAST config file (for make_beast_xml.py) from an EpiSewer summary csv.

Input:  the path to one EpiSewer summary csv (--input_csv)
Output: one config file, output_dir/<output_name>

Choose what goes into the prior with:
  --variable R | growth_rate        which csv variable to use
  --sections sections | whole_period  per-section priors, or the whole_period prior
                                      repeated in every section (same number of sections)

The csv needs the columns: variable, section, mean, sd, start, end.
start / end are in simulation time, i.e. the same time axis as re_change_times in the
xml. The section rows are sorted by start (numerically) and re_change_times are taken
straight from them: the start of every section except the first (= the end of the
previous one). So n sections give n-1 change times and the intervals may have different
lengths. --simulation-length is only an optional override (see below).

The template is edited as text, so comments and formatting are preserved.
If --tree_id is given, the template's tree index in the fasta path (e.g. tree0 or
tree_0) is replaced by it and the output xml name gets a tree suffix. The output xml name
always gets a variable/sections suffix.

Prior tables in the template:
  variable R           -> [re_prior]           (LogNormal conversion by default)
  variable growth_rate -> [growth_rate_prior]  (values written as mean / sd, no conversion;
                                                the table must exist in the template)

Usage:
  python make_beast_configs.py \
      --input_csv  data/wastewater/tree_0/episewer_summary.csv \
      --output_dir configs \
      --config     config_beast_xml_template.toml \
      --tree_id 0 \
      --variable R --sections sections \
      --become-uninfectious-rate 73
"""
import argparse
import csv
import math
import os
import re
import sys
from pathlib import Path

PRIOR_TABLE = {"R": "re_prior", "growth_rate": "growth_rate_prior"}


def read_rows(path, variable, sections):
    """Return (rows, secs).

    secs: the section rows of the csv for this variable, sorted numerically by start
          (simulation time). They define the intervals and the change times.
    rows: one row per section, so the config always has the same number of intervals.
      'sections':     rows is secs.
      'whole_period': the 'whole_period' row repeated once for every section row in the
                      csv, i.e. the same number of sections as 'sections', all with the
                      same mean and sd.
    """
    with open(path, newline="") as f:
        reader = csv.DictReader(f)
        missing = {"variable", "section", "mean", "sd", "start", "end"} - set(reader.fieldnames or [])
        if missing:
            sys.exit(f"{path} is missing column(s): {', '.join(sorted(missing))}")
        rows = [r for r in reader if r["variable"] == variable]
    if not rows:
        sys.exit(f"No rows with variable == '{variable}' in {path}")
    secs = [r for r in rows if r["section"] != "whole_period"]
    if not secs:
        sys.exit(f"No section rows for {variable} in {path}"
                 + (" (needed to know how many sections to write)."
                    if sections == "whole_period" else "."))
    for r in secs:
        for col in ("start", "end"):
            try:
                r[col] = float(r[col])
            except (TypeError, ValueError):
                sys.exit(f"Section '{r['section']}' of {variable} in {path}: "
                         f"'{col}' is not a number ({r[col]!r}).")
    secs.sort(key=lambda r: r["start"])
    if sections == "whole_period":
        whole = [r for r in rows if r["section"] == "whole_period"]
        if not whole:
            sys.exit(f"No 'whole_period' row for {variable} in {path}.")
        return [whole[0]] * len(secs), secs
    return secs, secs


def section_change_times(secs, reverse):
    """Change times from the csv: the start of every section except the first.

    Normally these are used as they are (same time axis as the csv). With --reverse-sections
    the config's index 0 is the most recent interval, so the times are measured back from
    the end of the last section instead and listed in ascending order.
    Returns (list of times, list of warning strings).
    """
    warnings = []
    starts = [r["start"] for r in secs]
    if any(b <= a for a, b in zip(starts, starts[1:])):
        sys.exit("Section start times must be strictly increasing, got: "
                 + ", ".join(f"{s:g}" for s in starts))
    for a, b in zip(secs, secs[1:]):
        if abs(a["end"] - b["start"]) > 1e-6 * max(1.0, abs(b["start"])):
            warnings.append(f"section '{a['section']}' ends at {a['end']:g} but "
                            f"'{b['section']}' starts at {b['start']:g}; "
                            f"using {b['start']:g} as change time.")
    ts = starts[1:]
    if reverse:
        total = secs[-1]["end"]
        ts = sorted(total - t for t in ts)
    return ts, warnings


def to_prior_params(mean, sd, sigma_mode, mean_in_real_space):
    """Convert posterior mean/sd of Re into the (mean, sigma) the config expects."""
    if sigma_mode == "raw":
        sigma = sd
    else:  # "lognormal": moment-match a LogNormal with this mean and SD on the Re scale
        sigma = math.sqrt(math.log(1.0 + (sd / mean) ** 2))
    m = mean if mean_in_real_space else math.log(mean) - sigma ** 2 / 2.0
    return m, sigma


def fmt(values):
    vals = [f"{v:.4f}".rstrip("0").rstrip(".") for v in values]
    return vals[0] if len(vals) == 1 else "[" + ", ".join(vals) + "]"


def fmt_times(ts):
    return "[" + ", ".join(f"{t:.6f}".rstrip("0").rstrip(".") for t in ts) + "]"


def even_change_times(n_intervals, simulation_length):
    """n intervals of equal length over simulation_length -> n-1 change times (ages)."""
    ts = [simulation_length * k / n_intervals for k in range(1, n_intervals)]
    return fmt_times(ts), ts


def replace_key(block, key, new_value, required=True):
    """Replace `key = ...` (keeping any trailing comment)."""
    pat = re.compile(rf"^(\s*{key}\s*=\s*)([^#\n]*?)(\s*(#.*)?)$", re.M)
    if not pat.search(block):
        if required:
            sys.exit(f"Key '{key}' not found in the template.")
        return block
    return pat.sub(lambda m: f"{m.group(1)}{new_value}{m.group(3)}", block, count=1)


def get_string_key(text, key):
    m = re.search(rf'^\s*{key}\s*=\s*"([^"]*)"', text, re.M)
    return m.group(1) if m else None


def split_section(text, header):
    """Return (before, block, after) for the [header] table."""
    m = re.search(rf"^\[{re.escape(header)}\]", text, re.M)
    if not m:
        sys.exit(f"Section [{header}] not found in the template.")
    nxt = re.search(r"^\[", text[m.end():], re.M)
    end = m.end() + nxt.start() if nxt else len(text)
    return text[:m.start()], text[m.start():end], text[end:]


def read_sampling_sections(path):
    """Section rows of a sampling-proportion csv, sorted by start (simulation time)."""
    with open(path, newline="") as f:
        reader = csv.DictReader(f)
        missing = {"section", "start", "end", "mean"} - set(reader.fieldnames or [])
        if missing:
            sys.exit(f"{path} is missing column(s): {', '.join(sorted(missing))}")
        rows = [r for r in reader if r["section"] != "whole_period"]
    if not rows:
        sys.exit(f"No section rows in {path}.")
    for r in rows:
        for col in ("start", "end", "mean"):
            try:
                r[col] = float(r[col])
            except (TypeError, ValueError):
                sys.exit(f"Section '{r['section']}' in {path}: '{col}' is not a number "
                         f"({r[col]!r}).")
        if not 0 <= r["mean"] <= 1:
            sys.exit(f"Section '{r['section']}' in {path}: a sampling proportion must lie "
                     f"in [0, 1] (got {r['mean']}).")
    rows.sort(key=lambda r: r["start"])
    return rows


def sampling_table(secs, mode, zero_before_window, reverse, sigma, initial):
    """The text of the [sampling] table: a sampling proportion skyline over the sections.

    The sampling proportion is not known in reality, so with mode "estimated" (the default) only
    the interval boundaries are taken from the csv and BEAST infers the values themselves with
    an uninformative prior. The measured values are written into the config only for the two
    deliberate exceptions: mode "fixed" (BEAST is told the truth) and mode "informative" (the
    truth becomes the mean of one LogNormal prior per interval).

    The csv is in simulation time, the config in ages (years back from the end of the last
    section), so with --reverse-sections index 0 is the most recent section, exactly like
    [re_prior]. With zero_before_window one more interval is added, the oldest one, fixed to 0
    for the time before the sampling window, where nothing could be sampled.
    """
    values = [r["mean"] for r in secs]
    present = secs[-1]["end"]
    if reverse:
        values = values[::-1]
        times = sorted(present - r["start"] for r in secs[1:])   # ages of the inner boundaries
    else:
        times = [r["start"] for r in secs[1:]]
    if zero_before_window:
        if not reverse:
            sys.exit("The interval before the sampling window needs --reverse-sections (it is "
                     "the last one only when index 0 is the most recent).")
        times = times + [present - secs[0]["start"]]
    if any(b <= a for a, b in zip(times, times[1:])) or any(t <= 0 for t in times):
        sys.exit(f"The sampling change times are not positive and increasing: {times}")

    lines = ["[sampling]",
             "# Sampling proportion skyline, written by make_beast_config.py.",
             "# One interval per section; index 0 is the most recent one (ages), as in [re_prior]."]
    if mode == "fixed":
        lines += ["# Fixed to the proportions measured from the simulation.",
                  "estimate = false",
                  f"values = {fmt_values(values + ([0.0] if zero_before_window else []))}"]
    elif mode == "informative":
        lines += ["# Estimated, with one LogNormal prior per interval centred on the measured",
                  "# proportion. Informative: only for a deliberate check against the truth.",
                  "estimate = true",
                  'prior = "lognormal"',
                  f"values = {fmt_values(values)}",
                  f"sigma = {sigma:g}"]
    else:  # estimated
        lines += ["# Estimated by BEAST with an uninformative (zero-excluding uniform) prior:",
                  "# the sampling proportion is not known in reality. The measured values stay",
                  "# in the sampling-proportion csv, for evaluating and plotting the results.",
                  "estimate = true",
                  'prior = "uniform"',
                  f"dimension = {len(values)}",
                  f"initial = {initial:g}"]
    if zero_before_window:
        lines += ["# The oldest interval is fixed to 0: nothing was sampled before the window.",
                  "zero_before_window = true"]
    lines.append(f"change_times = {fmt_times(times)}")
    return "\n".join(lines) + "\n\n", values, times


def fmt_values(values):
    vals = [f"{v:.8f}".rstrip("0").rstrip(".") or "0" for v in values]
    return "[" + ", ".join(vals) + "]"


def relocate(path, template_dir, new_dir):
    """Re-express a path that was relative to the template's folder so that it is
    relative to the new config's folder."""
    if os.path.isabs(path):
        return path
    return os.path.relpath((template_dir / path).resolve(),
                           new_dir.resolve()).replace(os.sep, "/")


def build(template, template_dir, new_dir, tree_id, tag, prior_table, means, sigmas,
          change_times, set_initial, relocate_paths, become_uninfectious_rate,
          sampling_block=None):
    # prior table
    before, block, after = split_section(template, prior_table)
    block = replace_key(block, "mean", fmt(means))
    block = replace_key(block, "sigma", fmt(sigmas))
    if set_initial:
        block = replace_key(block, "initial", fmt(means), required=False)
    text = before + block + after

    text = replace_key(text, "re_change_times", change_times)

    if sampling_block is not None:
        before, _, after = split_section(text, "sampling")
        text = before + sampling_block + after.lstrip("\n")

    if become_uninfectious_rate is not None:
        text = replace_key(text, "become_uninfectious_rate",
                           f"{become_uninfectious_rate:g}")

    # paths, expressed relative to the template's folder first
    paths = {k: get_string_key(text, k) for k in ("template", "output", "fasta", "dates_csv")}
    if paths["output"]:
        o = Path(paths["output"])
        t = f"_tree{tree_id}" if tree_id is not None else ""
        paths["output"] = (o.parent / f"{o.stem}{t}_{tag}{o.suffix}").as_posix()
    if paths["fasta"] and tree_id is not None:
        # tree0 / tree_0 -> tree{idx} / tree_{idx}
        paths["fasta"] = re.sub(r"(tree_?)\d+", rf"\g<1>{tree_id}", paths["fasta"])
    for k, p in paths.items():
        if p is None:
            continue
        if relocate_paths:
            p = relocate(p, template_dir, new_dir)
        text = replace_key(text, k, f'"{p}"', required=False)
    return text, paths["output"], paths["fasta"]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input_csv", "--input-csv", required=True,
                    help="path to the EpiSewer summary csv")
    ap.add_argument("--output_dir", "--output-dir", required=True,
                    help="folder in which the new config is created")
    ap.add_argument("--config", required=True, help="template config toml")
    ap.add_argument("--tree_id", "--tree-id", type=int, default=None,
                    help="optional tree ID: replaces the tree index in the template's "
                         "fasta path and is added to the output xml name. If omitted, "
                         "the fasta path is left as in the template.")
    ap.add_argument("--variable", choices=list(PRIOR_TABLE), default="R",
                    help="which csv variable to use for the prior (default: R)")
    ap.add_argument("--sections", choices=["sections", "whole_period"], default="sections",
                    help="'sections': one prior per section; 'whole_period': the same "
                         "number of sections, each with the mean and sd of the "
                         "'whole_period' row. Default: sections")
    ap.add_argument("--output_name", "--output-name", default=None,
                    help="file name of the config inside output_dir "
                         "(default: config_beast_xml_<variable>_<sections>.toml)")
    ap.add_argument("--simulation-length", "--simulation_length", type=float, default=None,
                    help="OVERRIDE, normally not needed: if given, the csv start/end are "
                         "ignored and re_change_times are set evenly over this length "
                         "in years (n sections -> n-1 change times, e.g. 3 sections "
                         "and 0.3 -> [0.1, 0.2]). If omitted (default), "
                         "re_change_times come from the csv start column.")
    ap.add_argument("--become-uninfectious-rate", "--become_uninfectious_rate",
                    type=float, default=None,
                    help="per YEAR; overwrites become_uninfectious_rate in the template. "
                         "If omitted, the template value is kept.")
    ap.add_argument("--sigma-mode", choices=["lognormal", "raw"], default="lognormal",
                    help="Only for --variable R. 'lognormal' (default): convert the "
                         "posterior SD of Re into the log-scale sigma by moment matching. "
                         "'raw': write the csv sd as is.")
    ap.add_argument("--keep-initial", action="store_true",
                    help="do not touch the 'initial' MCMC starting values "
                         "(default: set them to the new means)")
    ap.add_argument("--reverse-sections", action="store_true",
                    help="reverse the order of sections (use if index 0 in the config is "
                         "the MOST RECENT interval). The csv change times are then "
                         "measured back from the end of the last section.")
    ap.add_argument("--sampling-csv", "--sampling_csv", default=None,
                    help="csv of per-section sampling proportions (from "
                         "compute_sampling_proportion.py). If given, the [sampling] table is "
                         "rewritten as a skyline with one value per section. Without it the "
                         "template's [sampling] table is left alone.")
    ap.add_argument("--sampling-mode", "--sampling_mode",
                    choices=["estimated", "informative", "fixed"], default="estimated",
                    help="what BEAST is told about the sampling proportion. 'estimated' "
                         "(default): only the interval boundaries come from the csv and the "
                         "values are inferred with an uninformative prior, as in reality they "
                         "are unknown. 'informative': the measured values become the mean of "
                         "one LogNormal prior per interval. 'fixed': the measured values are "
                         "used as they are (estimate = false).")
    ap.add_argument("--sampling-sigma", "--sampling_sigma", type=float, default=0.5,
                    help="log-scale SD of those priors, only used with "
                         "--sampling-mode informative (default: 0.5)")
    ap.add_argument("--sampling-initial", "--sampling_initial", type=float, default=0.1,
                    help="MCMC starting value of every estimated sampling proportion, only "
                         "used with --sampling-mode estimated (default: 0.1). It is a starting "
                         "point, not a prior, so it says nothing about the truth.")
    ap.add_argument("--no-sampling-zero-before-window", "--no_sampling_zero_before_window",
                    action="store_true",
                    help="do not add the extra oldest interval with sampling proportion 0 for "
                         "the time before the sampling window. It is added by default, because "
                         "nothing was sampled before the window and BEAST would otherwise "
                         "assume the window's sampling proportion all the way back to the "
                         "origin. (When the rest is estimated, feast's Concatenate glues the "
                         "estimated vector and that fixed 0 together.)")
    ap.add_argument("--keep-paths", action="store_true",
                    help="do not re-express relative paths (template/output/fasta/dates_csv) "
                         "relative to the new config's folder")
    args = ap.parse_args()

    if args.simulation_length is not None and args.simulation_length <= 0:
        sys.exit("--simulation-length must be positive.")
    if args.become_uninfectious_rate is not None and args.become_uninfectious_rate <= 0:
        sys.exit("--become-uninfectious-rate must be positive.")

    config_path = Path(args.config)
    template = config_path.read_text()
    template_dir = config_path.resolve().parent
    prior_table = PRIOR_TABLE[args.variable]

    # prior settings in the template
    _, prior_block, _ = split_section(template, prior_table)
    mirs = re.search(r"^\s*mean_in_real_space\s*=\s*(\w+)", prior_block, re.M)
    mean_in_real_space = (mirs.group(1).lower() == "true") if mirs else True
    dist = re.search(r'^\s*distribution\s*=\s*"(\w+)"', prior_block, re.M)
    sigma_mode = args.sigma_mode
    if args.variable == "growth_rate":
        # growth rates can be negative: no log-scale conversion
        mean_in_real_space, sigma_mode = True, "raw"
    elif dist and dist.group(1) != "LogNormal":
        print("Warning: template prior is not LogNormal; mean/sigma are written "
              "from the csv without conversion.", file=sys.stderr)
        mean_in_real_space, sigma_mode = True, "raw"

    og = re.search(r"^origin_initial\s*=\s*([\d.eE+-]+)", template, re.M)
    ct = re.search(r"^re_change_times\s*=\s*\[([^\]]*)\]", template, re.M)
    if not ct:
        sys.exit("re_change_times not found in the template.")

    csv_path = Path(args.input_csv)
    if not csv_path.exists():
        sys.exit(f"{csv_path} not found")
    rows, secs = read_rows(csv_path, args.variable, args.sections)
    if args.reverse_sections:
        rows = rows[::-1]

    out = [to_prior_params(float(r["mean"]), float(r["sd"]), sigma_mode, mean_in_real_space)
           for r in rows]
    means, sigmas = [o[0] for o in out], [o[1] for o in out]

    # change times
    if args.simulation_length is not None:
        change_times, ts = even_change_times(len(rows), args.simulation_length)
        times_from = f"even over {args.simulation_length:g}"
    else:
        ts, warnings = section_change_times(secs, args.reverse_sections)
        for w in warnings:
            print(f"Warning: {w}", file=sys.stderr)
        change_times = fmt_times(ts)
        times_from = "csv"
    if ts and og and ts[-1] >= float(og.group(1)):
        print(f"Warning: last change time {ts[-1]} >= "
              f"origin_initial {og.group(1)}; origin_initial must be larger.",
              file=sys.stderr)

    # sampling proportion skyline
    sampling_block = None
    if args.sampling_csv:
        sampling_path = Path(args.sampling_csv)
        if not sampling_path.exists():
            sys.exit(f"{sampling_path} not found")
        zero_before_window = not args.no_sampling_zero_before_window
        sampling_secs = read_sampling_sections(sampling_path)
        sampling_block, sp_values, sp_times = sampling_table(
            sampling_secs, args.sampling_mode, zero_before_window, args.reverse_sections,
            args.sampling_sigma, args.sampling_initial)
        if og and sp_times and sp_times[-1] >= float(og.group(1)):
            print(f"Warning: last sampling change time {sp_times[-1]} >= origin_initial "
                  f"{og.group(1)}; origin_initial must be larger.", file=sys.stderr)

    new_dir = Path(args.output_dir)
    new_dir.mkdir(parents=True, exist_ok=True)
    tag = f"{args.variable}_{args.sections}"

    text, _, fasta = build(template, template_dir, new_dir, args.tree_id, tag, prior_table,
                           means, sigmas, change_times,
                           set_initial=not args.keep_initial,
                           relocate_paths=not args.keep_paths,
                           become_uninfectious_rate=args.become_uninfectious_rate,
                           sampling_block=sampling_block)
    dest = new_dir / (args.output_name or f"config_beast_xml_{tag}.toml")
    dest.write_text(text)
    print(f"{dest}: variable={args.variable} sections={args.sections} "
          f"mean={fmt(means)} sigma={fmt(sigmas)} "
          f"change_times={change_times} ({times_from}) fasta={fasta}")
    if sampling_block is not None:
        measured = (f" measured {fmt_values(sp_values)}" if args.sampling_mode != "estimated"
                    else " (values not written into the config)")
        print(f"  sampling proportion: {args.sampling_mode}, {len(sp_times) + 1} intervals at "
              f"ages {fmt_times(sp_times)},{measured}")


if __name__ == "__main__":
    main()