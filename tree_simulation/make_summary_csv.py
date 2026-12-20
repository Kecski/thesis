"""
Create an EpiSewer-style summary csv (for make_beast_configs.py) from manual values.

Times are in simulation time (years). --start and --end are the first and last time point of the
examined period, which is split into evenly spaced sections: the first section starts at --start
and the last one ends at --end.

Columns: section, variable, start, end, mean, sd
Rows:    section_1 ... section_n (evenly spaced over start -> end),
         then whole_period (mean = average of the means, sd = maximum of the sds).

Usage:
  python make_summary_csv.py \
      --start 0.2 --end 0.7 \
      --num-sections 3 \
      --means 1.2 1.0 0.8 \
      --sds 0.1 0.1 0.15 \
      --variable R \
      --output data/wastewater/tree_0/episewer_summary.csv
"""
import argparse
import csv
import math
import sys
from pathlib import Path


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--start", type=float, required=True,
                    help="start of the examined period in simulation time, in years (e.g. 0.2)")
    ap.add_argument("--end", type=float, required=True,
                    help="end of the examined period in simulation time, in years (e.g. 0.7)")
    ap.add_argument("--num-sections", "--num_sections", type=int, required=True,
                    help="number of evenly spaced sections")
    ap.add_argument("--means", type=float, nargs="+", required=True, metavar="X",
                    help="one mean per section; the first value is section_1")
    ap.add_argument("--sds", type=float, nargs="+", required=True, metavar="X",
                    help="one standard deviation per section; the first value is section_1")
    ap.add_argument("--variable", choices=["R", "growth_rate", "growth-rate"], required=True,
                    help="variable name written in the csv")
    ap.add_argument("--output", default="episewer_summary.csv",
                    help="output csv path (default: episewer_summary.csv)")
    args = ap.parse_args()

    variable = args.variable.replace("-", "_")
    start, end, n = args.start, args.end, args.num_sections
    if not (math.isfinite(start) and math.isfinite(end)):
        sys.exit("--start and --end must be finite numbers.")
    if end <= start:
        sys.exit(f"--end ({end}) must be greater than --start ({start}).")
    if n < 1:
        sys.exit("--num-sections must be at least 1.")
    if len(args.means) != n:
        sys.exit(f"--means needs {n} values (got {len(args.means)}).")
    if len(args.sds) != n:
        sys.exit(f"--sds needs {n} values (got {len(args.sds)}).")
    if any(s < 0 for s in args.sds):
        sys.exit("--sds must be non-negative.")

    # contiguous sections: boundary k is start + (end - start) * k / n. The first and last
    # boundaries are exactly --start and --end; the inner ones are rounded to avoid float noise
    # (e.g. 0.30000000000000004), and each is shared by the neighbouring sections.
    bounds = [start] + [round(start + (end - start) * k / n, 10) for k in range(1, n)] + [end]
    if any(b1 >= b2 for b1, b2 in zip(bounds, bounds[1:])):
        sys.exit(f"Period [{start}, {end}] is too short for {n} sections.")

    rows = [{"section": f"section_{i + 1}", "variable": variable,
             "start": bounds[i], "end": bounds[i + 1],
             "mean": args.means[i], "sd": args.sds[i]} for i in range(n)]
    rows.append({"section": "whole_period", "variable": variable,
                 "start": start, "end": end,
                 "mean": sum(args.means) / n, "sd": max(args.sds)})

    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["section", "variable", "start", "end", "mean", "sd"])
        w.writeheader()
        w.writerows(rows)
    print(f"Wrote {out} ({n} sections + whole_period, variable={variable})")


if __name__ == "__main__":
    main()