#!/usr/bin/env python3
"""
Birth-death-sampling phylogeny simulator with piecewise-constant birth rate.

Model (time unit = years, all rates are per lineage per year)
------------------------
Every living lineage independently experiences three kinds of events:

* birth     at rate  lambda(t)  -> the lineage splits into two lineages.
                                   lambda(t) is piecewise constant and changes
                                   at user-defined time points.
* death     at rate  mu(t)      -> the lineage ends, unsampled (drawn as "x").
                                   mu is constant during the sampling period and
                                   rises by psi when sampling stops (see below).
* sampling  at rate  psi        -> the lineage is sampled and removed
                                   (drawn as a red filled circle).

psi is constant during the sampling period (default 0.5 years, i.e. half a year).
After that psi is set to 0 and the simulation continues for a further
`reporting_delay` (default 14 days = 14/365 years) that stands in for the reporting
delay. All times and durations are in years; to enter a duration given in days,
write days / 365 (see DAYS_PER_YEAR).

When sampling stops, the death rate is increased by the same amount, mu -> mu + psi
(`death_rate_after_sampling`, which defaults to exactly that). A lineage therefore
still ends at the same total rate and R_t is the same before and after sampling
stops. Set `death_rate_after_sampling` to another value to change this.
Lineages still alive when the simulation stops are the "present" tips
(drawn as open circles).

The simulation is an exact Gillespie simulation. Because every rate is constant
between two change points, the waiting time to the next event is exponential and
the clock is simply restarted at each change point (memorylessness).

Because a single lineage often dies out early, the simulation is repeated until a
run satisfies the conditions in `Params` (at least `min_sampled` sampled tips and,
by default, at least one lineage alive at the present).

Output
------
Three figures are written to the output directory:

    full_tree.png              all lineages, sampled or not (black dot at every tip)
    sampled_tree.png           only the lineages leading to sampled tips
    full_tree_highlighted.png  full tree with the sampled tree highlighted, tip
                               markers, vertical lines at the birth-rate
                               changes, the end of sampling and the present, and
                               R_t and the birth rate of every period along the top

R_t is the effective reproduction number of each period, lambda / (mu + psi):
births per lineage divided by the rate at which a lineage ends (death or sampling,
because a sampled lineage is removed).

Usage
-----
    python birth_death_phylogeny.py
    python birth_death_phylogeny.py --seed 7 --outdir results --show
    python birth_death_phylogeny.py --birth-schedule "0:48,0.14:26,0.33:40"

The model parameters are the defaults of `Params` below; edit them there or
import this file and call `simulate(Params(...), seed=...)` yourself.

Requires: numpy, matplotlib
"""

from __future__ import annotations

import argparse
import bisect
import os
from dataclasses import dataclass, field

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.transforms import ScaledTranslation

# --------------------------------------------------------------------------- #
# Parameters
# --------------------------------------------------------------------------- #

DAYS_PER_YEAR = 365.0


@dataclass
class Params:
    # (start_time, birth_rate) pairs. The rate applies from start_time (in years)
    # until the next entry. The first entry must start at time 0.
    # Rates are per lineage per YEAR.
    birth_schedule: list[tuple[float, float]] = field(
        default_factory=lambda: [(0.0, 12.0), (0.14, 9.0), (0.44, 13.0)]
    )
    death_rate: float = 8.0  # mu: death without sampling, per lineage per year
    sampling_rate: float = 2.0  # psi: constant during the sampling period

    sampling_duration: float = 0.5  # years with sampling on (half a year)
    reporting_delay: float = 14 / DAYS_PER_YEAR  # years with sampling off (14 days)

    # Death rate once sampling has stopped. None means death_rate + sampling_rate, so
    # that the total rate at which a lineage ends, and therefore R_t, does not change.
    death_rate_after_sampling: float | None = None

    # Conditioning (rejection sampling): rerun until these hold.
    min_sampled: int = 10
    require_alive_at_present: bool = True
    max_lineages: int = 20_000  # abort (and rerun) a runaway outbreak
    max_attempts: int = 100_000

    def __post_init__(self) -> None:
        self.birth_schedule = sorted((float(t), float(r)) for t, r in self.birth_schedule)
        if not self.birth_schedule or self.birth_schedule[0][0] != 0.0:
            raise ValueError("birth_schedule must start at time 0, e.g. [(0, 48), ...]")
        if any(r < 0 for _, r in self.birth_schedule):
            raise ValueError("birth rates must be non-negative")
        if self.death_rate_after_sampling is None:
            self.death_rate_after_sampling = self.death_rate + self.sampling_rate
        if min(self.death_rate, self.sampling_rate, self.death_rate_after_sampling) < 0:
            raise ValueError("death and sampling rates must be non-negative")
        if self.sampling_duration <= 0 or self.reporting_delay < 0:
            raise ValueError("sampling_duration must be > 0 and reporting_delay >= 0")
        if self.min_sampled < 1:
            raise ValueError("min_sampled must be at least 1")

    @property
    def t_end(self) -> float:
        """The present: end of sampling period plus reporting delay."""
        return self.sampling_duration + self.reporting_delay

    @property
    def rate_change_times(self) -> list[float]:
        """Times (after 0, before the present) at which the birth rate changes."""
        return [t for t, _ in self.birth_schedule if 0 < t < self.t_end]

    def birth_rate_at(self, t: float) -> float:
        times = [s for s, _ in self.birth_schedule]
        return self.birth_schedule[bisect.bisect_right(times, t) - 1][1]

    def sampling_rate_at(self, t: float) -> float:
        return self.sampling_rate if t < self.sampling_duration else 0.0

    def death_rate_at(self, t: float) -> float:
        return self.death_rate if t < self.sampling_duration else self.death_rate_after_sampling

    @property
    def periods(self) -> list[tuple[float, float, float, float, float, float]]:
        """(start, end, birth, death, sampling, R_t) rates for every stretch of time in
        which all rates are constant, i.e. split at the birth-rate changes and at
        the end of sampling. R_t = birth rate / (death rate + sampling rate)."""
        cuts = sorted({0.0, self.sampling_duration, self.t_end} | set(self.rate_change_times))
        out = []
        for a, b in zip(cuts[:-1], cuts[1:]):
            lam, mu, psi = self.birth_rate_at(a), self.death_rate_at(a), self.sampling_rate_at(a)
            ends = mu + psi  # rate at which a lineage ends
            out.append((a, b, lam, mu, psi, lam / ends if ends > 0 else float("inf")))
        return out


# --------------------------------------------------------------------------- #
# Tree data structure
# --------------------------------------------------------------------------- #


@dataclass(eq=False)
class Node:
    """One branch of the tree (from t_start to t_end) and the event that ends it.

    fate is one of
        "internal"  the branch ends in a birth (it has two children)
        "dead"      the lineage died without being sampled
        "sampled"   the lineage was sampled
        "alive"     the lineage was still alive at the present
    """

    id: int
    parent: "Node | None"
    t_start: float
    t_end: float = float("nan")
    fate: str = "internal"
    children: list["Node"] = field(default_factory=list)
    has_sampled: bool = False  # True if this branch has a sampled descendant (or is sampled)


@dataclass
class Phylogeny:
    nodes: list[Node]  # creation order: a parent always precedes its children
    params: Params
    attempts: int  # simulation runs needed to satisfy the conditioning

    @property
    def tips(self) -> list[Node]:
        return [n for n in self.nodes if not n.children]

    def count(self, fate: str) -> int:
        return sum(1 for n in self.nodes if n.fate == fate)


# --------------------------------------------------------------------------- #
# Simulation
# --------------------------------------------------------------------------- #


def _run_once(p: Params, rng: np.random.Generator) -> list[Node] | None:
    """One Gillespie run starting from a single lineage at time 0.

    Returns the list of nodes, or None if the run exceeded `max_lineages`.
    """
    t_sample_end = p.sampling_duration
    t_end = p.t_end
    change_times = [t for t, _ in p.birth_schedule]
    birth_rates = [r for _, r in p.birth_schedule]

    # Rates are constant between these boundaries.
    boundaries = sorted({t for t in change_times if 0 < t < t_end} | {t_sample_end, t_end})

    root = Node(id=0, parent=None, t_start=0.0)
    nodes = [root]
    active = [root]  # lineages alive right now
    t = 0.0

    for boundary in boundaries:
        if not active:
            break
        lam = birth_rates[bisect.bisect_right(change_times, t) - 1]
        psi = p.sampling_rate if t < t_sample_end else 0.0
        mu = p.death_rate_at(t)
        per_lineage = lam + mu + psi

        while active and per_lineage > 0:
            dt = rng.exponential(1.0 / (len(active) * per_lineage))
            if t + dt >= boundary:
                break  # next event is beyond the change point: redraw there
            t += dt

            idx = int(rng.integers(len(active)))
            node = active[idx]
            node.t_end = t
            u = rng.random() * per_lineage

            if u < lam:  # birth
                c1 = Node(id=len(nodes), parent=node, t_start=t)
                c2 = Node(id=len(nodes) + 1, parent=node, t_start=t)
                node.children = [c1, c2]
                nodes.extend((c1, c2))
                active[idx] = c1
                active.append(c2)
                if len(nodes) > p.max_lineages:
                    return None
            else:
                node.fate = "dead" if u < lam + mu else "sampled"
                active[idx] = active[-1]  # swap-remove
                active.pop()

        t = boundary

    for node in active:  # still alive at the present
        node.t_end = t_end
        node.fate = "alive"
    return nodes


def _mark_sampled_lineages(nodes: list[Node]) -> None:
    """Set has_sampled on every branch that leads to at least one sampled tip."""
    for node in nodes:
        node.has_sampled = node.fate == "sampled"
    for node in reversed(nodes):  # children are processed before their parents
        if node.has_sampled and node.parent is not None:
            node.parent.has_sampled = True


def simulate(p: Params, seed: int | None = None) -> Phylogeny:
    """Simulate until a run satisfies the conditioning described in `Params`."""
    rng = np.random.default_rng(seed)
    for attempt in range(1, p.max_attempts + 1):
        nodes = _run_once(p, rng)
        if nodes is None:
            continue
        if sum(n.fate == "sampled" for n in nodes) < p.min_sampled:
            continue
        if p.require_alive_at_present and not any(n.fate == "alive" for n in nodes):
            continue
        _mark_sampled_lineages(nodes)
        return Phylogeny(nodes=nodes, params=p, attempts=attempt)
    raise RuntimeError(
        f"No run met the conditions in {p.max_attempts} attempts; "
        "relax min_sampled / require_alive_at_present or change the rates."
    )


# --------------------------------------------------------------------------- #
# Tree operations
# --------------------------------------------------------------------------- #


def sampled_subtree(nodes: list[Node]) -> list[Node]:
    """Return the sampled tree as a new list of nodes.

    Branches without sampled descendants are removed and the resulting
    single-child chains are merged into one branch, so every internal node of the
    result is a real coalescence of sampled lineages. The branch above the first
    split (the stem from the origin at time 0) is kept.
    """
    kept_children = {n.id: sum(c.has_sampled for c in n.children) for n in nodes}
    new_nodes: list[Node] = []
    new_of: dict[int, Node] = {}

    for n in nodes:  # parents come before children
        if not n.has_sampled:
            continue
        p = n.parent
        if p is not None and kept_children[p.id] == 1:
            m = new_of[p.id]  # unary node: the parent's branch just continues
        else:
            m = Node(id=len(new_nodes), parent=new_of[p.id] if p else None, t_start=n.t_start)
            if p is not None:
                new_of[p.id].children.append(m)
            new_nodes.append(m)
        new_of[n.id] = m
        m.t_end = n.t_end
        m.fate = n.fate
        m.has_sampled = True
    return new_nodes


def layout(nodes: list[Node], ladderize: bool = True) -> dict[int, float]:
    """y coordinate for every node: tips are evenly spaced, parents sit midway
    between their children. With `ladderize`, smaller clades are drawn first."""
    n_tips: dict[int, int] = {}
    for n in reversed(nodes):
        n_tips[n.id] = sum(n_tips[c.id] for c in n.children) if n.children else 1

    ordered = {
        n.id: sorted(n.children, key=lambda c: n_tips[c.id]) if ladderize else n.children
        for n in nodes
    }

    y: dict[int, float] = {}
    next_row = 0
    stack = [nodes[0]]
    while stack:  # iterative depth-first walk assigning rows to tips
        n = stack.pop()
        if ordered[n.id]:
            stack.extend(reversed(ordered[n.id]))
        else:
            y[n.id] = float(next_row)
            next_row += 1
    for n in reversed(nodes):
        if n.children:
            ys = [y[c.id] for c in n.children]
            y[n.id] = 0.5 * (min(ys) + max(ys))
    return y


# --------------------------------------------------------------------------- #
# Plotting
# --------------------------------------------------------------------------- #

C_TEXT = "#191919"
C_MUTED = "#666666"
C_TREE = "#4d4d4d"  # plain tree
C_UNSAMPLED = "#a6a6a6"  # context branches behind the highlighted sampled tree
C_DEAD = "#4d4d4d"  # x markers
C_SAMPLED = "#ec4647"  # sampled tree and sampled tips
C_RATE_CHANGE = "#257de0"
C_SAMPLING_END = "#f47230"
C_PRESENT = C_TEXT
C_DELAY_SHADE = "#efefef"

plt.rcParams.update(
    {
        "font.size": 10,
        "axes.edgecolor": C_MUTED,
        "axes.labelcolor": C_TEXT,
        "xtick.color": C_MUTED,
        "text.color": C_TEXT,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    }
)


def _segments(nodes: list[Node], y: dict[int, float], only_sampled: bool = False):
    """Rectangular-tree line segments: one horizontal per branch plus one short
    vertical per parent-child link at the parent's split time."""
    segs = []
    for n in nodes:
        if only_sampled and not n.has_sampled:
            continue
        segs.append([(n.t_start, y[n.id]), (n.t_end, y[n.id])])
        for c in n.children:
            if only_sampled and not c.has_sampled:
                continue
            segs.append([(n.t_end, y[n.id]), (n.t_end, y[c.id])])
    return segs


def _new_axes(n_tips: int, p: Params):
    height = float(np.clip(2.6 + 0.06 * n_tips, 4.5, 40))
    fig, ax = plt.subplots(figsize=(11, height))
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.set_yticks([])
    ax.set_xlim(-0.01 * p.t_end, 1.02 * p.t_end)
    ax.set_ylim(-1, n_tips)
    ax.set_xlabel("Time since origin (years)")
    # marker size (pt) that fits the row spacing
    row_pt = (height - 2.6) * 72 / max(n_tips, 1)
    return fig, ax, float(np.clip(0.9 * row_pt, 3.0, 8.0))


def _draw_branches(ax, segs, color, lw, zorder=2):
    ax.add_collection(
        LineCollection(segs, colors=color, linewidths=lw, capstyle="round", zorder=zorder)
    )


def _tips_xy(nodes, y, fate):
    pts = [(n.t_end, y[n.id]) for n in nodes if not n.children and n.fate == fate]
    return ([p[0] for p in pts], [p[1] for p in pts])


def _draw_tip_markers(ax, nodes, y, ms, fates=("dead", "sampled", "alive")):
    if "dead" in fates:  # died without being sampled: X
        ax.plot(*_tips_xy(nodes, y, "dead"), ls="none", marker="x", ms=0.85 * ms,
                color=C_DEAD, mew=0.8, zorder=3)
    if "alive" in fates:  # alive at the present: open circle
        ax.plot(*_tips_xy(nodes, y, "alive"), ls="none", marker="o", ms=ms,
                mfc="white", mec=C_TEXT, mew=0.9, zorder=3)
    if "sampled" in fates:  # sampled: red circle
        ax.plot(*_tips_xy(nodes, y, "sampled"), ls="none", marker="o", ms=ms,
                mfc=C_SAMPLED, mec="white", mew=0.5, zorder=4)


def _draw_black_tip_dots(ax, nodes, y, ms):
    """Plain full-tree plot: one black dot at the end of every lineage."""
    xs = [n.t_end for n in nodes if not n.children]
    ys = [y[n.id] for n in nodes if not n.children]
    ax.plot(xs, ys, ls="none", marker="o", ms=ms, mfc="black", mec="white", mew=0.4, zorder=3)


def _save(fig, path, dpi=200):
    fig.savefig(path, dpi=dpi, bbox_inches="tight")


def plot_full_tree(phy: Phylogeny, y: dict[int, float], path: str):
    """Plot 1: every lineage, sampled or not."""
    p = phy.params
    fig, ax, ms = _new_axes(len(phy.tips), p)
    _draw_branches(ax, _segments(phy.nodes, y), C_TREE, 0.8)
    _draw_black_tip_dots(ax, phy.nodes, y, ms)
    ax.set_title(f"Full tree: all {len(phy.tips)} lineages, sampled or not", loc="left")
    _save(fig, path)
    return fig


def plot_sampled_tree(phy: Phylogeny, sampled_nodes: list[Node], y: dict[int, float], path: str):
    """Plot 2: the tree relating the sampled tips only."""
    p = phy.params
    n_tips = sum(1 for n in sampled_nodes if not n.children)
    fig, ax, ms = _new_axes(n_tips, p)
    _draw_branches(ax, _segments(sampled_nodes, y), C_SAMPLED, 1.4)
    _draw_tip_markers(ax, sampled_nodes, y, ms * 1.2, fates=("sampled",))
    ax.set_title(f"Sampled tree: {n_tips} sampled tips", loc="left")
    _save(fig, path)
    return fig


def plot_highlighted_tree(phy: Phylogeny, y: dict[int, float], path: str):
    """Plot 3: full tree, sampled tree highlighted, markers, vertical lines."""
    p = phy.params
    nodes = phy.nodes
    fig, ax, ms = _new_axes(len(phy.tips), p)

    # reporting delay: sampling is off
    ax.axvspan(p.sampling_duration, p.t_end, color=C_DELAY_SHADE, lw=0, zorder=0)

    # context first, highlight on top
    _draw_branches(ax, _segments(nodes, y), C_UNSAMPLED, 0.7, zorder=2)
    _draw_branches(ax, _segments(nodes, y, only_sampled=True), C_SAMPLED, 1.6, zorder=2.5)
    _draw_tip_markers(ax, nodes, y, ms)

    # vertical lines
    for t in p.rate_change_times:
        ax.axvline(t, color=C_RATE_CHANGE, ls="--", lw=1.2, zorder=1)
    ax.axvline(p.sampling_duration, color=C_SAMPLING_END, ls="--", lw=1.4, zorder=1)
    ax.axvline(p.t_end, color=C_PRESENT, ls="-", lw=1.2, zorder=1)

    # R_t and birth rate of each period, written along the top above a small bracket
    span = p.t_end
    top = ax.get_xaxis_transform()  # x in data units, y in axes fraction
    for a, b, lam, mu, psi, rt in p.periods:
        ax.plot([a + 0.003 * span, b - 0.003 * span], [1, 1], transform=top, clip_on=False,
                color=C_MUTED, lw=1.2, solid_capstyle="butt")
        if b - a < 0.08 * span:  # too narrow to centre a label: start it at the period's left edge
            x, ha = a + 0.003 * span, "left"
        else:
            x, ha = 0.5 * (a + b), "center"
        ax.annotate(f"\u03bb = {lam:g} /yr", (x, 1), xycoords=top, xytext=(0, 4),
                    textcoords="offset points", ha=ha, va="bottom", fontsize=9, color=C_MUTED)
        ax.annotate(rf"$R_t$ = {rt:.2f}", (x, 1), xycoords=top, xytext=(0, 17),
                    textcoords="offset points", ha=ha, va="bottom", fontsize=11, color=C_TEXT)

    n_dead, n_samp, n_alive = phy.count("dead"), phy.count("sampled"), phy.count("alive")
    ax.set_title(
        f"Full tree with sampled tree highlighted: {n_samp} sampled, "
        f"{n_dead} died unsampled, {n_alive} alive at present",
        loc="left", pad=40,
    )

    legend = [
        Line2D([], [], color=C_SAMPLED, lw=1.8, label="Sampled tree"),
        Line2D([], [], color=C_UNSAMPLED, lw=1.2, label="Unsampled lineages"),
        Line2D([], [], ls="none", marker="x", color=C_DEAD, mew=1.0, ms=6,
               label="Died, not sampled"),
        Line2D([], [], ls="none", marker="o", mfc=C_SAMPLED, mec="white", ms=7,
               label="Sampled"),
        Line2D([], [], ls="none", marker="o", mfc="white", mec=C_TEXT, mew=1.0, ms=7,
               label="Alive at present"),
        Line2D([], [], color=C_RATE_CHANGE, ls="--", lw=1.2, label="Birth-rate change"),
        Line2D([], [], color=C_SAMPLING_END, ls="--", lw=1.4,
               label=f"End of sampling (year {p.sampling_duration:.2f})"),
        Line2D([], [], color=C_PRESENT, ls="-", lw=1.2,
               label=f"Present (year {p.t_end:.3f})"),
        Patch(facecolor=C_DELAY_SHADE, label="Reporting delay (sampling off)"),
    ]
    # legend 0.8 inch below the axes, clear of the tick labels and axis label
    below = ax.transAxes + ScaledTranslation(0, -0.8, fig.dpi_scale_trans)
    ax.legend(handles=legend, loc="upper center", bbox_to_anchor=(0.5, 0),
              bbox_transform=below, ncol=3, frameon=False, fontsize=9)
    _save(fig, path)
    return fig


# --------------------------------------------------------------------------- #
# Command line
# --------------------------------------------------------------------------- #


def _parse_schedule(text: str) -> list[tuple[float, float]]:
    """'0:0.13,50:0.07,120:0.11' -> [(0, 0.13), (50, 0.07), (120, 0.11)]"""
    pairs = []
    for item in text.split(","):
        t, r = item.split(":")
        pairs.append((float(t), float(r)))
    return pairs


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--seed", type=int, default=1, help="random seed (default 1)")
    ap.add_argument("--outdir", default=".", help="where to write the figures")
    ap.add_argument("--format", default="png", help="figure file format (png, pdf, svg)")
    ap.add_argument("--show", action="store_true", help="also open the figures in a window")
    ap.add_argument("--birth-schedule", type=_parse_schedule,
                    help="birth rates as year:rate-per-year pairs, e.g. 0:48,0.14:26,0.33:40")
    ap.add_argument("--death-rate", type=float, help="per lineage per year")
    ap.add_argument("--sampling-rate", type=float, help="per lineage per year")
    ap.add_argument("--death-rate-after-sampling", type=float,
                    help="per lineage per year (default: death rate + sampling rate)")
    ap.add_argument("--sampling-duration", type=float, help="years with sampling on (default 0.5)")
    ap.add_argument("--reporting-delay", type=float, help="years after sampling stops (default 14/365)")
    ap.add_argument("--min-sampled", type=int)
    args = ap.parse_args()

    overrides = {
        "birth_schedule": args.birth_schedule,
        "death_rate": args.death_rate,
        "death_rate_after_sampling": args.death_rate_after_sampling,
        "sampling_rate": args.sampling_rate,
        "sampling_duration": args.sampling_duration,
        "reporting_delay": args.reporting_delay,
        "min_sampled": args.min_sampled,
    }
    p = Params(**{k: v for k, v in overrides.items() if v is not None})

    phy = simulate(p, seed=args.seed)
    sampled = sampled_subtree(phy.nodes)
    y_full = layout(phy.nodes)
    y_sampled = layout(sampled)

    n_sampled_tips = sum(1 for n in sampled if not n.children)
    print(f"Simulated {len(phy.tips)} lineages (run {phy.attempts} met the conditions):")
    print(f"  sampled          {phy.count('sampled')}")
    print(f"  died unsampled   {phy.count('dead')}")
    print(f"  alive at present {phy.count('alive')}")
    print(f"  sampled tree: {n_sampled_tips} tips, first split at year {sampled[0].t_end:.3f}")
    print("  R_t = birth rate / (death rate + sampling rate) in each period:")
    for a, b, lam, mu, psi, rt in p.periods:
        print(f"    years {a:.3f}-{b:.3f}: birth {lam:g}, death {mu:g}, sampling {psi:g}"
              f"  ->  R_t = {rt:.2f}")

    os.makedirs(args.outdir, exist_ok=True)
    ext = args.format.lstrip(".")
    paths = {
        "full": os.path.join(args.outdir, f"full_tree.{ext}"),
        "sampled": os.path.join(args.outdir, f"sampled_tree.{ext}"),
        "highlighted": os.path.join(args.outdir, f"full_tree_highlighted.{ext}"),
    }
    plot_full_tree(phy, y_full, paths["full"])
    plot_sampled_tree(phy, sampled, y_sampled, paths["sampled"])
    plot_highlighted_tree(phy, y_full, paths["highlighted"])
    print("Wrote:", *paths.values(), sep="\n  ")

    if args.show:
        plt.show()


if __name__ == "__main__":
    main()
