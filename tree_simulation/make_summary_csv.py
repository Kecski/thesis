"""
Create an EpiSewer-style summary csv (for make_beast_configs.py) from manual values.

Dates are given as a decimal year (start) and a length in years; the start and end calendar
dates are calculated from them (decimal year d -> Jan 1 of floor(d) + frac(d) * days in that year).

Columns: section, variable, start_date, end_date, mean, sd
Rows:    section_1 ... section_n (evenly spaced over start-date -> end-date),
         then whole_period (mean = average of the means, sd = maximum of the sds).

Usage:
  python make_episewer_csv.py \
      --start-date 2002.0 --simulation-length 0.5 \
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
from datetime import date, timedelta
from pathlib import Path


def decimal_year_to_date(d):
    """2002.25 -> 2002-04-02 (fraction of the year, rounded to whole days)."""
    year = math.floor(d)
    if not 1 <= year <= 9998:
        sys.exit(f"Decimal year {d} is out of range.")
    days_in_year = (date(year + 1, 1, 1) - date(year, 1, 1)).days
    return date(year, 1, 1) + timedelta(days=round((d - year) * days_in_year))


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--start-date", "--start_date", type=float, required=True,
                    help="start of the whole period as a decimal year (e.g. 2002.0, 2002.25)")
    ap.add_argument("--simulation-length", "--simulation_length", type=float, required=True,
                    help="length of the whole period in years (e.g. 0.5 = half a year)")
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
    if args.simulation_length <= 0:
        sys.exit("--simulation-length must be positive.")
    start = decimal_year_to_date(args.start_date)
    end = decimal_year_to_date(args.start_date + args.simulation_length)
    n = args.num_sections
    if end <= start:
        sys.exit("--simulation-length is too short (start and end dates coincide).")
    if n < 1:
        sys.exit("--num-sections must be at least 1.")
    total_days = (end - start).days
    if total_days < n:
        sys.exit(f"Period is only {total_days} days, too short for {n} sections.")
    if len(args.means) != n:
        sys.exit(f"--means needs {n} values (got {len(args.means)}).")
    if len(args.sds) != n:
        sys.exit(f"--sds needs {n} values (got {len(args.sds)}).")
    if any(s < 0 for s in args.sds):
        sys.exit("--sds must be non-negative.")

    # contiguous sections: boundary k is start + round(total_days * k / n) days
    bounds = [start + timedelta(days=round(total_days * k / n)) for k in range(n + 1)]

    rows = [{"section": f"section_{i + 1}", "variable": variable,
             "start_date": bounds[i].isoformat(), "end_date": bounds[i + 1].isoformat(),
             "mean": args.means[i], "sd": args.sds[i]} for i in range(n)]
    rows.append({"section": "whole_period", "variable": variable,
                 "start_date": start.isoformat(), "end_date": end.isoformat(),
                 "mean": sum(args.means) / n, "sd": max(args.sds)})

    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["section", "variable", "start_date",
                                          "end_date", "mean", "sd"])
        w.writeheader()
        w.writerows(rows)
    print(f"Wrote {out} ({n} sections + whole_period, variable={variable})")


if __name__ == "__main__":
    main()