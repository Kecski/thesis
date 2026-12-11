"""
Create ONE BEAST config file (for make_beast_xml.py) from an EpiSewer summary csv.

Input:  the path to one EpiSewer summary csv (--input_csv)
Output: one config file, output_dir/<output_name>

Choose what goes into the prior with:
  --variable R | growth_rate        which csv variable to use
  --sections sections | whole_period  per-section priors, or the whole_period prior
                                      repeated in every section (same number of sections)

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
      --simulation-length 0.3 \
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
    """Return one row per section, so the config always has the same number of intervals.

    'sections':     the section rows of the csv, sorted by start_date.
    'whole_period': the 'whole_period' row repeated once for every section row in the csv,
                    i.e. the same number of sections as 'sections', all with the same
                    mean and sd.
    """
    with open(path, newline="") as f:
        rows = [r for r in csv.DictReader(f) if r["variable"] == variable]
    if not rows:
        sys.exit(f"No rows with variable == '{variable}' in {path}")
    secs = sorted((r for r in rows if r["section"] != "whole_period"),
                  key=lambda r: r["start_date"])
    if not secs:
        sys.exit(f"No section rows for {variable} in {path}"
                 + (" (needed to know how many sections to write)."
                    if sections == "whole_period" else "."))
    if sections == "whole_period":
        whole = [r for r in rows if r["section"] == "whole_period"]
        if not whole:
            sys.exit(f"No 'whole_period' row for {variable} in {path}.")
        return [whole[0]] * len(secs)
    return secs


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


def even_change_times(n_intervals, simulation_length):
    """n intervals of equal length over simulation_length -> n-1 change times (ages)."""
    ts = [simulation_length * k / n_intervals for k in range(1, n_intervals)]
    return "[" + ", ".join(f"{t:.6f}".rstrip("0").rstrip(".") for t in ts) + "]", ts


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


def relocate(path, template_dir, new_dir):
    """Re-express a path that was relative to the template's folder so that it is
    relative to the new config's folder."""
    if os.path.isabs(path):
        return path
    return os.path.relpath((template_dir / path).resolve(),
                           new_dir.resolve()).replace(os.sep, "/")


def build(template, template_dir, new_dir, tree_id, tag, prior_table, means, sigmas,
          change_times, set_initial, relocate_paths, become_uninfectious_rate):
    # prior table
    before, block, after = split_section(template, prior_table)
    block = replace_key(block, "mean", fmt(means))
    block = replace_key(block, "sigma", fmt(sigmas))
    if set_initial:
        block = replace_key(block, "initial", fmt(means), required=False)
    text = before + block + after

    text = replace_key(text, "re_change_times", change_times)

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
                    help="length of the simulation in years; re_change_times are set "
                         "evenly over it (n sections -> n-1 change "
                         "times, e.g. 3 sections and 0.3 -> [0.1, 0.2]). If omitted, "
                         "the template's re_change_times are kept.")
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
                         "the MOST RECENT interval)")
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
    rows = read_rows(csv_path, args.variable, args.sections)
    if args.reverse_sections:
        rows = rows[::-1]

    out = [to_prior_params(float(r["mean"]), float(r["sd"]), sigma_mode, mean_in_real_space)
           for r in rows]
    means, sigmas = [o[0] for o in out], [o[1] for o in out]

    # change times
    if args.simulation_length is not None:
        change_times, ts = even_change_times(len(rows), args.simulation_length)
        if ts and og and ts[-1] >= float(og.group(1)):
            print(f"Warning: last change time {ts[-1]} >= "
                  f"origin_initial {og.group(1)}; origin_initial must be larger.",
                  file=sys.stderr)
    else:
        n_template = len([x for x in ct.group(1).split(",") if x.strip()]) + 1
        if n_template != len(rows):
            sys.exit(f"The csv has {len(rows)} sections for "
                     f"{args.variable} but the template defines {n_template} intervals "
                     "(re_change_times). Adjust one of them or pass --simulation-length.")
        change_times = "[" + ct.group(1).strip() + "]"

    new_dir = Path(args.output_dir)
    new_dir.mkdir(parents=True, exist_ok=True)
    tag = f"{args.variable}_{args.sections}"

    text, _, fasta = build(template, template_dir, new_dir, args.tree_id, tag, prior_table,
                           means, sigmas, change_times,
                           set_initial=not args.keep_initial,
                           relocate_paths=not args.keep_paths,
                           become_uninfectious_rate=args.become_uninfectious_rate)
    dest = new_dir / (args.output_name or f"config_beast_xml_{tag}.toml")
    dest.write_text(text)
    print(f"{dest}: variable={args.variable} sections={args.sections} "
          f"mean={fmt(means)} sigma={fmt(sigmas)} change_times={change_times} "
          f"fasta={fasta}")


if __name__ == "__main__":
    main()