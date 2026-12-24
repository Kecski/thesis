"""
Build a sampled tree by drawing a few tips per week at random from a full ReMASTER tree.

The full tree contains every individual that was ever removed from the epidemic, so its tips
are the removal events of the process. Sampling is done here, after the simulation, instead of
by a sampling reaction inside ReMASTER: the tips of the full tree whose removal time falls
inside a given week are the candidates for that week, and `--tips-per-week` of them are drawn
uniformly at random (all of them if the week has fewer). The full tree is then pruned to the
drawn tips, which keeps the ages and the topology of the sampled lineages exactly as simulated.

This keeps the sampled tree small and evenly spaced in time even when the epidemic is huge,
which is what makes extreme scenarios feasible for the BEAST inference.

Outputs (all for one tree, chosen with --tree-id):
  --output-tree    the pruned tree, NEXUS, tip labels unchanged (feeds sequence_mutation.py)
  --output-times   csv `name,time,week` with the removal time of every drawn tip, in years
                   since the start of the process (feeds sequence_mutation.py and
                   compute_sampling_proportion.py)
  --output-counts  csv `week,start,end,n_candidates,n_sampled` with one row per week

Time bookkeeping
  Times are years since the start of the process (t = 0 at the origin), the same axis as the
  trajectory file and as `start`/`end` in the Snakemake config. The tree only knows distances
  from its own root, so the root time is recovered from --process-length: the last tip of a
  full tree is the PunctualReaction at the end of the process, hence
  root_time = process_length - max(distance from root).

Example:
    python sample_weekly_tips.py \\
        --full-trees data/remaster_trees/logs/sim.full.trees \\
        --tree-id 0 --process-length 1.0383 \\
        --window-start 0.2 --window-end 0.7 --tips-per-week 5 --seed 42 \\
        --output-tree data/sampled_trees/tree_0/sampled.trees \\
        --output-times data/sampled_trees/tree_0/sampling_times.csv \\
        --output-counts data/sampled_trees/tree_0/weekly_counts.csv
"""

import argparse
import csv
import sys
from pathlib import Path

import dendropy
import numpy as np

DAYS_PER_YEAR = 365
# Largest accepted gap between the deepest tip of the full tree and the end of the process.
PROCESS_END_TOLERANCE = 1e-6


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    p.add_argument("--full-trees", "--full_trees", required=True,
                   help="ReMASTER full tree file (NEXUS, e.g. logs/sim.full.trees)")
    p.add_argument("--tree-id", "--tree_id", type=int, required=True,
                   help="index ([0, N-1]) of the tree in the file; also the trajectory's Sample index")
    p.add_argument("--process-length", "--process_length", type=float, required=True,
                   help="length of the whole simulated process in years, including the "
                        "sequencing delay (the time of the PunctualReaction that ends it)")
    p.add_argument("--window-start", "--window_start", type=float, default=0.0,
                   help="start of the sampling window, in years since the start of the process")
    p.add_argument("--window-end", "--window_end", type=float, required=True,
                   help="end of the sampling window, in years since the start of the process")
    p.add_argument("--tips-per-week", "--tips_per_week", type=int, required=True,
                   help="how many tips to draw per week (all of them if a week has fewer)")
    p.add_argument("--interval-days", "--interval_days", type=float, default=7.0,
                   help="length of one sampling interval in days (default: 7, i.e. weekly)")
    p.add_argument("--seed", type=int, default=42, help="seed of the random draw (default: 42)")
    p.add_argument("--output-tree", "--output_tree", required=True,
                   help="where to write the pruned (sampled) tree")
    p.add_argument("--output-times", "--output_times", required=True,
                   help="where to write the csv with the sampling time of every drawn tip")
    p.add_argument("--output-counts", "--output_counts", default=None,
                   help="optional csv with the number of candidates and draws per week")
    p.add_argument("--tree-schema", "--tree_schema", default="nexus",
                   choices=["nexus", "newick"],
                   help="format of the output tree (default: nexus, like ReMASTER's own files)")
    return p.parse_args()


def validate(args):
    errors = []
    if args.process_length <= 0:
        errors.append(f"--process-length must be positive (got {args.process_length}).")
    if args.window_end <= args.window_start:
        errors.append(f"--window-end ({args.window_end}) must be greater than "
                      f"--window-start ({args.window_start}).")
    if args.window_start < 0:
        errors.append(f"--window-start must not be negative (got {args.window_start}).")
    if args.window_end > args.process_length + PROCESS_END_TOLERANCE:
        errors.append(f"--window-end ({args.window_end}) is after the end of the process "
                      f"(--process-length {args.process_length}).")
    if args.tips_per_week < 1:
        errors.append(f"--tips-per-week must be at least 1 (got {args.tips_per_week}).")
    if args.interval_days <= 0:
        errors.append(f"--interval-days must be positive (got {args.interval_days}).")
    if args.tree_id < 0:
        errors.append(f"--tree-id must not be negative (got {args.tree_id}).")
    if errors:
        sys.exit("Validation Error(s):\n  - " + "\n  - ".join(errors))


def tip_name(leaf) -> str:
    """Tip label with underscores, as sequence_mutation_utils writes them (dendropy turns the
    underscores of the file into spaces when it reads a tree)."""
    return "_".join(leaf.taxon.label.split(" "))


def leaf_times(tree, process_length: float) -> dict:
    """{tip name: time of the tip in years since the start of the process}.

    The tree is rooted at the origin of the process but its root time is not stored in the
    file, so it is recovered from the deepest tip: a full ReMASTER tree ends with the
    PunctualReaction that removes everyone at the end of the process, so the deepest tip
    sits exactly at process_length.
    """
    # one iterative pass instead of leaf.distance_from_root() per leaf: a full tree of an
    # extreme scenario has hundreds of thousands of tips
    distances = {}
    depth = {}
    stack = [tree.seed_node]
    while stack:
        node = stack.pop()
        parent = node.parent_node
        length = node.edge_length or 0.0
        depth[id(node)] = (depth[id(parent)] if parent is not None else 0.0) + length
        if node.child_nodes():
            stack.extend(node.child_nodes())
        else:
            name = tip_name(node)
            if name in distances:
                sys.exit(f"Duplicate tip name in the tree: {name!r}.")
            distances[name] = depth[id(node)]
    if not distances:
        sys.exit("The tree has no tips.")
    root_time = process_length - max(distances.values())
    if root_time < -PROCESS_END_TOLERANCE:
        sys.exit(f"The tree is deeper ({max(distances.values())}) than the process is long "
                 f"({process_length}). Check --process-length and --tree-id.")
    return {name: root_time + d for name, d in distances.items()}


def week_edges(window_start: float, window_end: float, interval_days: float) -> np.ndarray:
    """Interval boundaries over the sampling window. The last interval is shortened if the
    window is not a whole number of intervals long."""
    step = interval_days / DAYS_PER_YEAR
    n = int(np.ceil((window_end - window_start) / step - 1e-9))
    edges = window_start + step * np.arange(n + 1)
    edges[-1] = min(edges[-1], window_end)
    return edges


def draw_weekly(times: dict, edges: np.ndarray, tips_per_week: int, rng) -> tuple[list, list]:
    """Draw up to tips_per_week tips from every interval [edges[k], edges[k+1]).

    The last interval includes its right edge, so a tip exactly at the end of the window can
    still be drawn. Returns (list of (name, time, week index), one count row per interval).
    """
    names = np.array(list(times.keys()))
    values = np.array([times[n] for n in names])
    drawn, counts = [], []
    for k, (lo, hi) in enumerate(zip(edges[:-1], edges[1:])):
        last = k == len(edges) - 2
        in_week = (values >= lo) & (values <= hi if last else values < hi)
        candidates = names[in_week]
        take = min(tips_per_week, len(candidates))
        chosen = rng.choice(candidates, size=take, replace=False) if take else []
        for name in chosen:
            drawn.append((str(name), float(times[str(name)]), k + 1))
        counts.append({"week": k + 1, "start": round(float(lo), 10), "end": round(float(hi), 10),
                       "n_candidates": int(len(candidates)), "n_sampled": int(take)})
    drawn.sort(key=lambda row: row[1])
    return drawn, counts


def prune(tree, keep: list[str]):
    """The subtree induced by the given tips, as a dendropy tree.

    Branch lengths are kept (the lengths of a collapsed chain of single-child nodes are added
    up), so the tips stay at exactly the times they were simulated at and the topology of the
    sampled lineages is the simulated one. The root of the result is the MRCA of the drawn tips,
    as in ReMASTER's own pruned (sampled) trees.

    Written as an explicit, iterative traversal rather than with dendropy's own pruning: a full
    tree of an extreme scenario has hundreds of thousands of nodes and can be very deep, where
    dendropy's recursive copying and repeated pruning are both far too slow.
    """
    wanted = set(keep)
    kept_leaves = [leaf for leaf in tree.leaf_node_iter() if tip_name(leaf) in wanted]
    found = {tip_name(leaf) for leaf in kept_leaves}
    missing = wanted - found
    if missing:
        sys.exit(f"{len(missing)} drawn tip(s) are not in the tree, e.g. {sorted(missing)[:3]}")

    # mark every node on a path from a kept leaf to the root
    keep_node = set()
    for leaf in kept_leaves:
        node = leaf
        while node is not None and id(node) not in keep_node:
            keep_node.add(id(node))
            node = node.parent_node

    def kept_children(node):
        return [c for c in node.child_nodes() if id(c) in keep_node]

    # The chain from the seed node down to the MRCA of the drawn tips has a single kept child
    # all the way, so collapsing it away (below) starts the result at that MRCA.
    root = tree.seed_node

    # iterative post-order, collapsing single-child chains and adding their lengths up
    def collapse(node):
        """Follow a chain of single-child nodes down to the next branching point or tip.
        Returns (that node, the edge lengths passed on the way, its kept children)."""
        extra = 0.0
        children = kept_children(node)
        while len(children) == 1:
            node = children[0]
            extra += node.edge_length or 0.0
            children = kept_children(node)
        return node, extra, children

    # every entry is keyed by the node that was put on the stack, and holds the newick text of
    # its subtree plus the branch length that the collapsed chain below it contributed
    text = {}
    stack = [(root, False)]
    while stack:
        node, expanded = stack.pop()
        end, extra, children = collapse(node)
        if not children:
            text[id(node)] = (tip_name(end), extra)
        elif not expanded:
            stack.append((node, True))
            stack.extend((c, False) for c in children)
        else:
            inner = ",".join(
                f"{text[id(c)][0]}:{(c.edge_length or 0.0) + text[id(c)][1]:.10f}"
                for c in children
            )
            text[id(node)] = (f"({inner})", extra)

    newick = f"{text[id(root)][0]};"
    return dendropy.Tree.get(data=newick, schema="newick", preserve_underscores=True,
                             rooting="force-rooted")


def write_csv(path, fieldnames, rows):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def main():
    args = parse_args()
    validate(args)

    trees = dendropy.TreeList.get(path=args.full_trees, schema="nexus")
    if args.tree_id >= len(trees):
        sys.exit(f"--tree-id {args.tree_id} but {args.full_trees} only has {len(trees)} tree(s).")
    tree = trees[args.tree_id]

    times = leaf_times(tree, args.process_length)
    edges = week_edges(args.window_start, args.window_end, args.interval_days)
    rng = np.random.default_rng(args.seed + args.tree_id)
    drawn, counts = draw_weekly(times, edges, args.tips_per_week, rng)

    if not drawn:
        sys.exit(f"No tip of tree {args.tree_id} falls into the sampling window "
                 f"[{args.window_start}, {args.window_end}]; nothing to sample.")

    pruned = prune(tree, [name for name, _, _ in drawn])
    Path(args.output_tree).parent.mkdir(parents=True, exist_ok=True)
    # unquoted_underscores keeps the tip labels byte-identical to the full tree's
    pruned.write(path=args.output_tree, schema=args.tree_schema, unquoted_underscores=True)

    write_csv(args.output_times, ["name", "time", "week"],
              [{"name": n, "time": f"{t:.10f}", "week": w} for n, t, w in drawn])
    if args.output_counts:
        write_csv(args.output_counts, ["week", "start", "end", "n_candidates", "n_sampled"], counts)

    empty = [c["week"] for c in counts if c["n_sampled"] == 0]
    short = [c["week"] for c in counts if 0 < c["n_sampled"] < args.tips_per_week]
    print(f"Tree {args.tree_id}: {len(times)} tips in the full tree, "
          f"{len(drawn)} drawn over {len(counts)} interval(s) of {args.interval_days:g} day(s) "
          f"in [{args.window_start:g}, {args.window_end:g}]")
    print(f"  wrote {args.output_tree} and {args.output_times}")
    if short:
        print(f"  WARNING: {len(short)} interval(s) had fewer than {args.tips_per_week} "
              f"candidates: {short}", file=sys.stderr)
    if empty:
        print(f"  WARNING: {len(empty)} interval(s) had no candidate at all: {empty}",
              file=sys.stderr)


if __name__ == "__main__":
    main()
