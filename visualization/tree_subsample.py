import math
import random
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle, Patch


class Node:
    def __init__(self, parent=None):
        self.parent = parent
        self.children = []
        self.time = None       # absolute time (distance from root); branch length = child.time - parent.time
        self.name = None       # only set for tips
        self.sampled = False   # tips only
        self.kind = None       # tips only: "sampled", "extinct" (died unsampled) or "unsampled" (alive at present)


# ---------- 1. Simulate a birth-death-sampling tree ----------
def simulate(T, birth, death, psi, rho, rng):
    """Forward simulation from one lineage until time T (the present).
    Each lineage: splits at rate `birth`, dies unsampled at rate `death`,
    is sampled (and removed) at rate `psi`. At time T each surviving lineage
    is sampled with probability `rho`."""
    root = Node()
    alive, t = [root], 0.0
    rate = birth + death + psi
    while alive:
        t += rng.expovariate(len(alive) * rate)
        if t >= T:
            break
        node = rng.choice(alive)
        alive.remove(node)
        node.time = t
        u = rng.random() * rate
        if u < birth:                              # speciation / transmission
            for _ in range(2):
                child = Node(node)
                node.children.append(child)
                alive.append(child)
        elif u < birth + death:                    # death, never sampled
            node.kind = "extinct"
        else:                                      # sampling event, same rate at all times
            node.kind, node.sampled = "sampled", True
    for node in alive:                             # lineages still alive at the present
        node.time = T
        node.sampled = rng.random() < rho
        node.kind = "sampled" if node.sampled else "unsampled"
    return root


def tips(node):
    if not node.children:
        return [node]
    return [t for c in node.children for t in tips(c)]


def random_tree(T=4.0, birth=1.0, death=0.4, psi=0.12, rho=0.1,
                total=(25, 40), n_sampled=(5, 7), min_past=2, seed=None):
    """Draw trees from the process until one has a manageable size, a small sample,
    and at least `min_past` sampled tips that are not at the present (rejection sampling)."""
    rng = random.Random(seed)
    while True:
        root = simulate(T, birth, death, psi, rho, rng)
        if not root.children:
            continue
        ts = tips(root)
        s = [t for t in ts if t.sampled]
        if (total[0] <= len(ts) <= total[1] and n_sampled[0] <= len(s) <= n_sampled[1]
                and sum(t.time < T for t in s) >= min_past):
            for i, leaf in enumerate(ts, 1):
                leaf.name = f"t{i}"
            return root, T


# ---------- 2. Induced subtree of the sampled tips ----------
def induced_subtree(node):
    """Keep only paths to sampled tips; collapse nodes left with one child.
    Because times are absolute, collapsing automatically sums branch lengths."""
    if not node.children:
        if node.sampled:
            leaf = Node()
            leaf.time, leaf.name, leaf.sampled, leaf.kind = node.time, node.name, True, node.kind
            return leaf
        return None
    kids = [k for k in (induced_subtree(c) for c in node.children) if k]
    if not kids:
        return None
    if len(kids) == 1:                             # collapse unary node
        return kids[0]
    new = Node()
    new.time = node.time
    for k in kids:
        k.parent = new
        new.children.append(k)
    return new


# ---------- 3. Drawing ----------
def assign_y(root):
    for i, t in enumerate(tips(root)):
        t.y = i

    def rec(n):
        if n.children:
            for c in n.children:
                rec(c)
            n.y = sum(c.y for c in n.children) / len(n.children)
    rec(root)


def draw(ax, root, present, base="#bbbbbb", hi="#d62728"):
    """Branches with at least one sampled tip below them are red, the rest gray."""
    assign_y(root)

    def is_hi(n):
        return any(t.sampled for t in tips(n))

    def rec(n):
        for c in n.children:
            col, lw = (hi, 2.2) if is_hi(c) else (base, 1.0)
            ax.plot([n.time, c.time], [c.y, c.y], color=col, lw=lw, solid_capstyle="round")
            ax.plot([n.time, n.time], [n.y, c.y], color=col, lw=lw, solid_capstyle="round")
            rec(c)
    rec(root)

    ax.axvline(present, color="k", ls="--", lw=0.8)
    ax.text(present, 1.01, "present", ha="center", fontsize=8, transform=ax.get_xaxis_transform())

    for t in tips(root):
        if t.sampled:
            ax.plot(t.time, t.y, "o", color=hi, ms=5, zorder=3)
        elif t.kind == "extinct":
            ax.plot(t.time, t.y, "x", color="#888888", ms=5, mew=1.5, zorder=3)
        else:                                      # alive at present, not sampled
            ax.plot(t.time, t.y, "o", mfc="white", mec="#888888", ms=5, zorder=3)
        ax.text(t.time + 0.04, t.y, t.name, va="center", fontsize=8,
                color=hi if t.sampled else "#888888", fontweight="bold" if t.sampled else "normal")
    ax.set_yticks([])
    ax.invert_yaxis()
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.set_xlabel("time from root")


def legend_handles():
    return [
        Line2D([], [], marker="o", color="w", mfc="#d62728", ms=7, label="sampled"),
        Line2D([], [], marker="x", color="#888888", ls="", mew=1.5, label="died, never sampled"),
        Line2D([], [], marker="o", color="w", mfc="white", mec="#888888", ms=7, label="alive at present, not sampled"),
    ]


def save_tree(root, present, path, title, xmax, legend=True, dpi=150):
    """Draw one tree on its own figure and save it as a PNG.
    Figure height grows with the number of tips; `xmax` fixes the x-axis so
    several trees saved with the same value share the same time scale."""
    n = len(tips(root))
    fig, ax = plt.subplots(figsize=(7, max(3.5, 0.25 * n + 1.5)))
    draw(ax, root, present)
    ax.set_title(title)
    ax.set_xlim(0, xmax)
    if legend:
        fig.legend(handles=legend_handles(), loc="lower center", ncol=3, frameon=False, fontsize=8)
        fig.tight_layout(rect=(0, 0.06, 1, 1))
    else:
        fig.tight_layout()
    fig.savefig(path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    
BASES = "ACGT"
NT_COLORS = {"A": "#4daf4a", "C": "#377eb8", "G": "#ff7f00", "T": "#e41a1c"}
 
 
def example_alignment(root, n_sites=30, mu=0.04, seed=None):
    """Placeholder alignment for the tips of `root`, as {tip name: sequence}.
    Random root sequence, then each site mutates along a branch with probability
    1 - exp(-mu * branch length). Replace this with your own sequences if you have them."""
    rng = random.Random(seed)
    seqs = {}
 
    def rec(node, seq):
        if not node.children:
            seqs[node.name] = "".join(seq)
            return
        for c in node.children:
            p = 1 - math.exp(-mu * (c.time - node.time))
            rec(c, [rng.choice([b for b in BASES if b != x]) if rng.random() < p else x for x in seq])
    rec(root, [rng.choice(BASES) for _ in range(n_sites)])
    return seqs
 
 
def plot_tree_with_alignment(root, present, seqs, path, xmax, dpi=150):
    """Tree on the left, alignment on the right, one row per tip (rows share the y-axis)."""
    names = [t.name for t in tips(root)]          # same order as the tree's y positions
    n, L = len(names), len(seqs[names[0]])
    fig, (ax_t, ax_a) = plt.subplots(
        1, 2, figsize=(11, max(3.5, 0.6 * n + 1.8)), sharey=True,
        gridspec_kw={"width_ratios": [1.3, 1], "wspace": 0.04})
 
    draw(ax_t, root, present)
    ax_t.set_xlim(0, xmax)
    ax_t.set_ylim(n - 0.5, -0.5)                  # row i spans i-0.5 .. i+0.5 in both panels
 
    for i, name in enumerate(names):
        for j, b in enumerate(seqs[name]):
            ax_a.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fc=NT_COLORS[b], ec="white", lw=0.8))
            ax_a.text(j, i, b, ha="center", va="center", color="white", fontsize=7, fontweight="bold")
    ax_a.set_xlim(-0.5, L - 0.5)
 
    variable = [j for j in range(L) if len({seqs[nm][j] for nm in names}) > 1]
    ax_a.plot(variable, [-0.75] * len(variable), "v", color="k", ms=3.5, clip_on=False)  # marks variable sites
    ax_a.set_xticks(range(4, L, 5))
    ax_a.set_xticklabels(range(5, L + 1, 5))
    ax_a.set_xlabel("site (\u25bc = variable)")
    ax_a.set_yticks([])
    for sp in ("top", "right", "left"):
        ax_a.spines[sp].set_visible(False)
 
    ax_t.set_title("Sampled tree", pad=18)
    ax_a.set_title("Alignment", pad=18)
    fig.subplots_adjust(left=0.03, right=0.99, top=0.86, bottom=0.2)
    fig.legend(handles=[Patch(fc=c, label=b) for b, c in NT_COLORS.items()],
               loc="lower center", bbox_to_anchor=(0.5, 0.0), ncol=4, frameon=False)
    fig.savefig(path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
 
 
def write_fasta(root, seqs, path):
    """FASTA with the sampling time in the header: >name|time"""
    with open(path, "w") as f:
        for t in tips(root):
            f.write(f">{t.name}|{t.time:.3f}\n{seqs[t.name]}\n")
 



# ---------- Run ----------
if __name__ == "__main__":
    full, present = random_tree(T=4.5, birth=1.0, death=0.4, psi=0.05, rho=0.0, seed=3)
    sub = induced_subtree(full)

    ts = tips(full)
    n_samp = sum(t.sampled for t in ts)
    n_past = sum(t.sampled and t.time < present for t in ts)
    xmax = present * 1.12                          # same time scale for every figure

    out = "."

    # Each tree in its own PNG
    save_tree(full, present, f"{out}/full_tree.png",
              "Full tree", xmax)
    save_tree(sub, present, f"{out}/sampled_tree.png",
              "Sampled tree", xmax, legend=False)

    # Optional: the side-by-side figure as well
    fig, axes = plt.subplots(1, 2, figsize=(12, 6.5), sharex=True)
    draw(axes[0], full, present)
    axes[0].set_title("Full tree")
    draw(axes[1], sub, present)
    axes[1].set_title("Sampled tree")
    axes[0].set_xlim(0, xmax)
    fig.legend(handles=legend_handles(), loc="lower center", ncol=3, frameon=False)
    plt.tight_layout(rect=(0, 0.05, 1, 1))
    plt.savefig(f"{out}/tree_subsample.png", dpi=150)
    plt.close(fig)
    
    # Example alignment for the sampled tips
    seqs = example_alignment(sub, n_sites=30, mu=0.03, seed=5)
    plot_tree_with_alignment(sub, present, seqs, f"{out}/sampled_tree_alignment.png", xmax)
    write_fasta(sub, seqs, f"{out}/sampled_alignment.fasta")