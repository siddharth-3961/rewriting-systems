"""Section 1: The battery problem as a reductive graph rewriting system.

Models n batteries (g of which are good) where a flashlight needs 2 good
batteries. A testing schedule is a graph G = (V, E) with no independent set
of size g (i.e. alpha(G) <= g - 1).

Rules:
  - Rule A (local — dual Zykov symmetrisation):
      Pick an edge (u, v) with N[u] != N[v] and deg(u) <= deg(v), prioritising
      strict deg(u) < deg(v). Replace v's closed neighbourhood with u's:
      N[v] <- N[u].
  - Rule B (global — clique balancing):
      Once G is a disjoint union of <= g - 1 cliques, move one vertex from the
      largest clique to the smallest clique (or an empty slot) whenever their
      sizes differ by at least 2.

Outputs:
  - graphs/outputs/batteries_8_steps.png   (n=8,  g=4 -> K3 + K3 + K2, 7 tests)
  - graphs/outputs/batteries_13_steps.png  (n=13, g=5 -> K4 + K3 + K3 + K3, 15 tests)
"""

from __future__ import annotations

import math
import random
import argparse
from dataclasses import dataclass

import matplotlib.pyplot as plt
import networkx as nx

from common import apply_plot_style, save_figure


@dataclass
class RewriteStep:
    """Snapshot of a single rewrite step."""

    step: int
    rule: str
    graph: nx.Graph
    edges: int
    alpha: int
    highlight_edge: tuple[int, int] | None = None
    highlight_node: int | None = None
    note: str = ""


def closed_neighbourhood(graph: nx.Graph, u: int) -> set[int]:
    """Return N[u] = {u} union N(u)."""
    return set(graph.neighbors(u)) | {u}


def independence_number(graph: nx.Graph) -> int:
    """Exact independence number alpha(G) = clique number of complement(G)."""
    comp = nx.complement(graph)
    return max((len(c) for c in nx.find_cliques(comp)), default=0)


def is_clique_union(graph: nx.Graph) -> bool:
    """True iff every connected component is a complete graph (Rule A normal form)."""
    for comp in nx.connected_components(graph):
        sub = graph.subgraph(comp)
        k = len(comp)
        if sub.number_of_edges() != k * (k - 1) // 2:
            return False
    return True


def clique_signature(graph: nx.Graph) -> str:
    """Format a clique-union graph as e.g. 'K3 + K3 + K2'."""
    sizes = sorted((len(c) for c in nx.connected_components(graph)), reverse=True)
    return " + ".join(f"K{k}" for k in sizes)


def make_random_valid_graph(
    n: int,
    g_good: int,
    edge_prob: float,
    seed: int,
) -> nx.Graph:
    """Sample a tangled, non-clique starting graph satisfying alpha(G) <= g_good - 1."""
    rng = random.Random(seed)
    max_alpha = g_good - 1

    for _ in range(5000):
        g = nx.Graph()
        g.add_nodes_from(range(n))
        for i in range(n):
            for j in range(i + 1, n):
                if rng.random() < edge_prob:
                    g.add_edge(i, j)
        if independence_number(g) <= max_alpha and not is_clique_union(g):
            return g

    raise RuntimeError("Could not sample a valid starting graph; increase edge_prob.")


# ---------------------------------------------------------------------------
# Rule A: Local neighbourhood cloning (dual Zykov symmetrisation)
# ---------------------------------------------------------------------------
def find_rule_a_matches(graph: nx.Graph) -> tuple[list[tuple[int, int]], list[tuple[int, int]]]:
    """Return (strict_matches, equal_matches) as pairs (u, v) where v clones u."""
    strict: list[tuple[int, int]] = []
    equal: list[tuple[int, int]] = []

    for a, b in sorted(graph.edges()):
        if closed_neighbourhood(graph, a) == closed_neighbourhood(graph, b):
            continue
        da, db = graph.degree[a], graph.degree[b]
        if da < db:
            strict.append((a, b))
        elif db < da:
            strict.append((b, a))
        else:
            equal.append((a, b))
            equal.append((b, a))

    return strict, equal


def apply_rule_a(graph: nx.Graph, u: int, v: int) -> nx.Graph:
    """Replace v's closed neighbourhood with u's: N[v] <- N[u]."""
    g = graph.copy()
    target = set(graph.neighbors(u)) - {v}
    current = set(graph.neighbors(v)) - {u}

    for x in current - target:
        g.remove_edge(v, x)
    for x in target - current:
        g.add_edge(v, x)
    return g


# ---------------------------------------------------------------------------
# Rule B: Global clique balancing
# ---------------------------------------------------------------------------
def apply_rule_b_step(graph: nx.Graph, max_cliques: int) -> tuple[nx.Graph, int, str] | None:
    """Move one vertex from the largest clique to the smallest (or empty slot)
    whenever their sizes differ by at least 2.
    """
    comps = sorted(
        (sorted(c) for c in nx.connected_components(graph)),
        key=len,
        reverse=True,
    )
    largest = comps[0]
    smallest = comps[-1] if len(comps) == max_cliques else []

    if len(largest) - len(smallest) < 2:
        return None

    g = graph.copy()
    moved = largest[-1]
    for x in list(g.neighbors(moved)):
        g.remove_edge(moved, x)
    for y in smallest:
        g.add_edge(moved, y)

    note = f"move {moved}: {len(largest)}->{len(largest)-1}, {len(smallest)}->{len(smallest)+1}"
    return g, moved, note


def run_battery_rewrite(
    initial: nx.Graph,
    g_good: int,
    seed: int = 0,
) -> list[RewriteStep]:
    """Run Rule A to normal form, then Rule B to the balanced clique partition."""
    rng = random.Random(seed)
    max_cliques = g_good - 1
    g = initial.copy()

    history = [
        RewriteStep(
            step=0,
            rule="Start",
            graph=g.copy(),
            edges=g.number_of_edges(),
            alpha=independence_number(g),
            note="valid initial graph",
        )
    ]

    step = 0
    while True:
        strict, equal = find_rule_a_matches(g)
        if strict:
            u, v = rng.choice(strict)
            rule_name = "Rule A"
        elif equal:
            u, v = rng.choice(equal)
            rule_name = "Rule A (eq)"
        else:
            break

        g = apply_rule_a(g, u, v)
        step += 1
        history.append(
            RewriteStep(
                step=step,
                rule=rule_name,
                graph=g.copy(),
                edges=g.number_of_edges(),
                alpha=independence_number(g),
                highlight_edge=(u, v),
                note=f"{v} clones {u}",
            )
        )

    while True:
        res = apply_rule_b_step(g, max_cliques=max_cliques)
        if res is None:
            break
        g, moved, note = res
        step += 1
        history.append(
            RewriteStep(
                step=step,
                rule="Rule B",
                graph=g.copy(),
                edges=g.number_of_edges(),
                alpha=independence_number(g),
                highlight_node=moved,
                note=note,
            )
        )

    return history


# ---------------------------------------------------------------------------
# Step-by-step figure generation
# ---------------------------------------------------------------------------
def _circle_layout(n: int) -> dict[int, tuple[float, float]]:
    return {
        i: (math.cos(2 * math.pi * i / n), math.sin(2 * math.pi * i / n))
        for i in range(n)
    }


def _draw_step(
    ax: plt.Axes,
    snap: RewriteStep,
    pos: dict[int, tuple[float, float]],
) -> None:
    palette = ["#2b6cb0", "#2f855a", "#c05621", "#805ad5", "#b83280"]
    g = snap.graph
    cliques = is_clique_union(g)

    if cliques:
        comps = sorted(nx.connected_components(g), key=len, reverse=True)
        color_map = {
            node: palette[idx % len(palette)]
            for idx, comp in enumerate(comps)
            for node in comp
        }
        node_colors = [color_map[u] for u in g.nodes()]
    else:
        node_colors = ["#2b6cb0"] * g.number_of_nodes()

    if snap.highlight_node is not None:
        node_colors = [
            "#dd6b20" if u == snap.highlight_node else c
            for u, c in zip(g.nodes(), node_colors)
        ]

    nx.draw_networkx_edges(g, pos, ax=ax, edge_color="#718096", width=1.1, alpha=0.8)
    if snap.highlight_edge is not None and g.has_edge(*snap.highlight_edge):
        nx.draw_networkx_edges(
            g, pos, edgelist=[snap.highlight_edge], ax=ax, edge_color="#e53e3e", width=2.8
        )

    node_size = 220 if g.number_of_nodes() <= 9 else 165
    font_size = 8 if g.number_of_nodes() <= 9 else 7
    nx.draw_networkx_nodes(
        g, pos, ax=ax, node_color=node_colors, node_size=node_size, edgecolors="white", linewidths=1.0
    )
    nx.draw_networkx_labels(g, pos, ax=ax, font_color="white", font_size=font_size, font_weight="bold")

    header = f"Step {snap.step} ({snap.rule}): {snap.note}"
    footer = f"|E|={snap.edges}, alpha={snap.alpha}"
    if cliques:
        footer += f"  [{clique_signature(g)}]"
    ax.set_title(f"{header}\n{footer}", fontsize=8.5, pad=4)
    ax.set_aspect("equal")
    ax.set_xlim(-1.32, 1.32)
    ax.set_ylim(-1.32, 1.32)
    ax.axis("off")


def plot_all_steps(
    history: list[RewriteStep],
    n: int,
    g_good: int,
    filename: str,
    ncols: int = 4,
) -> None:
    """Render every step of the rewrite sequence in a clean grid."""
    apply_plot_style()
    n_steps = len(history)
    nrows = math.ceil(n_steps / ncols)
    pos = _circle_layout(n)

    fig, axes = plt.subplots(nrows, ncols, figsize=(3.3 * ncols, 3.3 * nrows))
    axes_flat = list(axes.flat) if hasattr(axes, "flat") else [axes]

    for ax, snap in zip(axes_flat, history):
        _draw_step(ax, snap, pos)
    for ax in axes_flat[n_steps:]:
        ax.axis("off")

    final_sig = clique_signature(history[-1].graph)
    fig.suptitle(
        f"{n}-Battery Problem ({g_good} good, alpha <= {g_good - 1}): "
        f"{history[0].edges} -> {history[-1].edges} tests ({final_sig})",
        fontsize=12.5,
        fontweight="bold",
        y=0.99,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    save_figure(fig, filename)


def run_case(
    n: int,
    g_good: int,
    edge_prob: float,
    graph_seed: int,
    rewrite_seed: int,
    filename: str,
    ncols: int = 4,
) -> list[RewriteStep]:
    """Run one (n, g) battery rewrite, print its trace, and save the step grid."""
    initial = make_random_valid_graph(n=n, g_good=g_good, edge_prob=edge_prob, seed=graph_seed)
    history = run_battery_rewrite(initial, g_good=g_good, seed=rewrite_seed)
    plot_all_steps(history, n=n, g_good=g_good, filename=filename, ncols=ncols)

    print(f"\n=== {n} batteries, {g_good} good (alpha <= {g_good - 1}) ===")
    for s in history:
        print(f"  Step {s.step:>2} | {s.rule:<11} | |E|={s.edges:>2} | alpha={s.alpha} | {s.note}")
    print(f"  Normal form: {clique_signature(history[-1].graph)} (|E| = {history[-1].edges})")
    return history


def run_all_batteries(seed: int = 42) -> None:
    """Generate step-by-step figures for 8 batteries (4 good) and 13 batteries (5 good)."""
    run_case(
        n=8,
        g_good=4,
        edge_prob=0.58,
        graph_seed=seed,
        rewrite_seed=seed + 7,
        filename="batteries_8_steps.png",
        ncols=4,
    )
    run_case(
        n=13,
        g_good=5,
        edge_prob=0.52,
        graph_seed=seed + 19,
        rewrite_seed=seed + 3,
        filename="batteries_13_steps.png",
        ncols=4,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Run the battery graph-rewriting experiment.")
    parser.add_argument("--seed", type=int, default=42, help="Random seed (default: 42).")
    args = parser.parse_args()
    run_all_batteries(seed=args.seed)