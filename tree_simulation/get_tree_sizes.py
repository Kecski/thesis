#!/usr/bin/env python3
"""Report the size of every tree in a NEXUS .trees file (no dependencies).

Usage: python tree_sizes.py --trees INPUT.trees --output OUTPUT.csv
"""
import argparse, csv, re
from pathlib import Path

def parse_newick(s):
    """Return (n_tips, n_internal, total_branch_length, root_to_tip_max)."""
    s = re.sub(r"\[[^\]]*\]", "", s).strip().rstrip(";")   # drop [&...] annotations
    pos = 0
    stats = {"tips": 0, "internal": 0, "length": 0.0}

    def node():
        nonlocal pos
        depth_below = 0.0
        if s[pos] == "(":
            pos += 1
            stats["internal"] += 1
            while True:
                depth_below = max(depth_below, node())
                if s[pos] == ",":
                    pos += 1
                    continue
                break
            pos += 1                                         # skip ')'
        else:
            stats["tips"] += 1
        m = re.compile(r"[^:,()]*").match(s, pos)            # label (ignored)
        pos = m.end()
        bl = 0.0
        if pos < len(s) and s[pos] == ":":
            m = re.compile(r":([0-9.eE+-]+)").match(s, pos)
            bl = float(m.group(1))
            pos = m.end()
        stats["length"] += bl
        return depth_below + bl

    height = node()
    return stats["tips"], stats["internal"], stats["length"], height

def main():
    ap = argparse.ArgumentParser(description="Write the size of every tree in a NEXUS file to a CSV.")
    ap.add_argument("--trees", nargs="+", required=True,
                    help="input NEXUS trees file(s). With several files (e.g. one sampled tree "
                         "per simulation) the rows are labelled with the file name and the "
                         "trees are written in the order the files are given.")
    ap.add_argument("--output", required=True, help="output CSV path")
    args = ap.parse_args()

    rows = []
    for path in args.trees:
        with open(path) as f:
            text = f.read()
        trees = re.findall(r"^\s*tree\s+(\S+)\s*=\s*(?:\[&[^\]]*\]\s*)?(\(.*;)\s*$",
                           text, flags=re.M | re.I)
        for name, nwk in trees:
            tips, internal, tl, h = parse_newick(nwk)
            label = name if len(args.trees) == 1 else f"{Path(path).parent.name}/{name}"
            rows.append([label, tips, internal, tl, h])
    with open(args.output, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["tree", "tips", "internal_nodes", "total_branch_length", "height"])
        w.writerows(rows)
    print(f"Wrote {len(rows)} trees to {args.output}")

if __name__ == "__main__":
    main()