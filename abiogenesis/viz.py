from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
import networkx as nx
import numpy as np

from experiments import ExperimentOutput


def _plot_colored_phase(ax, x, y, t, xlabel, ylabel, title):
    points = np.array([x, y]).T.reshape(-1, 1, 2)
    segments = np.concatenate([points[:-1], points[1:]], axis=1)
    norm = plt.Normalize(t.min(), t.max())
    lc = LineCollection(segments, cmap="viridis", norm=norm, linewidth=1.6, alpha=0.85)
    lc.set_array(t[:-1])
    ax.add_collection(lc)
    ax.autoscale()
    ax.scatter([x[0]], [y[0]], color="black", s=35, zorder=5, label="Start")
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.grid(True, alpha=0.25)
    cbar = plt.colorbar(lc, ax=ax, pad=0.02)
    cbar.set_label("Time $t$")


def _plot_catalytic_network(ax, exp, node_colors, title):
    g = nx.DiGraph()
    cat_rules = [r for r in exp.ligations if r.catalyst is not None]

    for r in cat_rules:
        g.add_edge(r.x, r.product, kind="substrate")
        g.add_edge(r.y, r.product, kind="substrate")
        g.add_edge(r.catalyst, r.product, kind="catalyst")

    pos = nx.spring_layout(g, seed=12, k=1.4)
    colors = [node_colors.get(n, "#94a3b8") for n in g.nodes()]

    sub_edges = [(u, v) for u, v, d in g.edges(data=True) if d["kind"] == "substrate"]
    cat_edges = [(u, v) for u, v, d in g.edges(data=True) if d["kind"] == "catalyst"]

    nx.draw_networkx_nodes(g, pos, ax=ax, node_color=colors, node_size=1100, edgecolors="#1e293b", linewidths=1.5)
    nx.draw_networkx_labels(g, pos, ax=ax, font_size=10, font_weight="bold", font_color="white")
    nx.draw_networkx_edges(
        g, pos, edgelist=sub_edges, ax=ax, edge_color="#94a3b8", arrows=True,
        arrowsize=14, width=1.4, connectionstyle="arc3,rad=0.08",
    )
    nx.draw_networkx_edges(
        g, pos, edgelist=cat_edges, ax=ax, edge_color="#e11d48", style="dashed",
        arrows=True, arrowsize=16, width=2.0, connectionstyle="arc3,rad=-0.22",
    )
    ax.set_title(title)
    ax.axis("off")


def plot_feast_famine(exp, out_path):
    h = exp.history
    t = h.times
    gen = h.counts["AB"] + h.counts["BA"]
    spec = h.counts["AA"] + h.counts["BB"]
    monomers = h.counts["A"] + h.counts["B"]

    fig = plt.figure(figsize=(13, 8.5), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 1.0])

    ax_ts = fig.add_subplot(gs[0, :])
    for t0, t1 in exp.drought_windows:
        ax_ts.axvspan(t0, t1, color="#fef3c7", alpha=0.65, label="_nolegend_")
    ax_ts.plot(t, gen, color="#2563eb", lw=2.0, label="Generalist (AB + BA)")
    ax_ts.plot(t, spec, color="#059669", lw=2.0, label="Specialist (AA + BB)")
    ax_ts.plot(t, monomers * 0.25, color="#64748b", lw=1.2, ls="--", alpha=0.8, label="Free Monomers (A + B) × 0.25")
    ax_ts.set_xlabel("Time $t$")
    ax_ts.set_ylabel("Molecule Count")
    ax_ts.set_title("Experiment 1: Feast–Famine Ecology (Shaded = Drought)")
    ax_ts.legend(loc="upper right", frameon=True)
    ax_ts.grid(True, alpha=0.25)

    ax_phase = fig.add_subplot(gs[1, 0])
    _plot_colored_phase(
        ax_phase, gen, spec, t,
        xlabel="Generalist (AB + BA)",
        ylabel="Specialist (AA + BB)",
        title="Driven Regime-Shift Phase Portrait",
    )

    ax_net = fig.add_subplot(gs[1, 1])
    _plot_catalytic_network(
        ax_net,
        exp,
        node_colors={
            "A": "#475569", "B": "#475569",
            "AB": "#2563eb", "BA": "#2563eb",
            "AA": "#059669", "BB": "#059669",
        },
        title="Catalytic Network (Dashed Red = Catalysis)",
    )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=160)
    plt.close(fig)


def plot_parasite_cycle(exp, out_path):
    h = exp.history
    t = h.times
    host = h.counts["AB"] + h.counts["BA"]
    parasite = h.counts["ABA"]
    monomers = h.counts["A"] + h.counts["B"]

    fig = plt.figure(figsize=(13, 8.5), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 1.0])

    ax_ts = fig.add_subplot(gs[0, :])
    ax_ts.plot(t, host, color="#2563eb", lw=2.0, label="Host Cycle (AB + BA)")
    ax_ts.plot(t, parasite, color="#dc2626", lw=2.0, label="Molecular Parasite (ABA)")
    ax_ts.plot(t, monomers * 0.25, color="#64748b", lw=1.2, ls="--", alpha=0.8, label="Free Monomers (A + B) × 0.25")
    ax_ts.set_xlabel("Time $t$")
    ax_ts.set_ylabel("Molecule Count")
    ax_ts.set_title("Experiment 2: Autonomous Host–Parasite Limit Cycle (Constant Inflow)")
    ax_ts.legend(loc="upper right", frameon=True)
    ax_ts.grid(True, alpha=0.25)

    ax_phase = fig.add_subplot(gs[1, 0])
    _plot_colored_phase(
        ax_phase, host, parasite, t,
        xlabel="Host (AB + BA)",
        ylabel="Parasite (ABA)",
        title="Lotka–Volterra Phase Portrait",
    )

    ax_net = fig.add_subplot(gs[1, 1])
    _plot_catalytic_network(
        ax_net,
        exp,
        node_colors={
            "A": "#475569", "B": "#475569",
            "AB": "#2563eb", "BA": "#2563eb",
            "ABA": "#dc2626",
        },
        title="Host RAF + Selfish Parasite (Dashed Red = Catalysis)",
    )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=160)
    plt.close(fig)