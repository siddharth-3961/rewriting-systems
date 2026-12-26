"""Section 2: Topological models of crystal defects via local graph rewrites.

1. Triangular lattice (6-coordinated bulk):
   - A 5-7 dislocation core glides across the glide plane via local diagonal
     bond flips, shifting the upper half of the crystal by one lattice spacing.
   - Two opposite-sign cores (5-7 and 7-5) glide toward each other and
     annihilate in a single bond flip, restoring an all-6 interior.

2. Hexagonal lattice (3-coordinated bulk):
   - A single Stone-Wales 90-degree bond rotation converts four hexagons into
     a 5-7-7-5 defect while keeping every vertex 3-coordinated.

Note: Strictly a topological model. Simple spring relaxation is used solely
to produce legible 2D coordinates for plotting, not as an elasticity solver.
"""

from __future__ import annotations

import io
import math
from dataclasses import dataclass

import matplotlib.pyplot as plt
import networkx as nx
from matplotlib.patches import Polygon
from PIL import Image

from common import apply_plot_style, save_figure, save_gif

Node = tuple[int, int]


# ===========================================================================
# Part A: Triangular lattice — 5-7 dislocation glide & annihilation
# ===========================================================================
@dataclass
class DislocationFrame:
    """One snapshot along a bond-flip dislocation trajectory."""

    step: int
    graph: nx.Graph
    pos: dict[Node, tuple[float, float]]
    strip_steps: list[str]
    flipped_edge: tuple[Node, Node] | None
    label: str


def _strip_cross_edges(strip_steps: list[str], r_bot: int, r_top: int) -> list[tuple[Node, Node]]:
    """Decode a step string of 'b' (increment bottom index) and 't' (increment
    top index) into the ordered list of cross-edges between rows r_bot and r_top.
    """
    i = j = 0
    edges: list[tuple[Node, Node]] = [((r_bot, i), (r_top, j))]
    for step in strip_steps:
        if step == "b":
            i += 1
        elif step == "t":
            j += 1
        else:
            raise ValueError(f"Unknown strip step: {step!r}")
        edges.append(((r_bot, i), (r_top, j)))
    return edges


def build_triangular_crystal(
    n_cols: int,
    n_rows_bot: int,
    n_rows_top: int,
    strip_steps: list[str],
) -> tuple[nx.Graph, dict[Node, tuple[float, float]]]:
    """Build a 2D triangular lattice split into a bottom block (rows 0..r_bot)
    and a top block (rows r_top..R-1) joined across the glide plane by
    `strip_steps`.
    """
    g = nx.Graph()
    r_bot = n_rows_bot - 1
    r_top = n_rows_bot
    total_rows = n_rows_bot + n_rows_top
    dy = math.sqrt(3.0) / 2.0

    # Add nodes and horizontal row edges
    for r in range(total_rows):
        for c in range(n_cols):
            g.add_node((r, c))
            if c + 1 < n_cols:
                g.add_edge((r, c), (r, c + 1))

    # Internal triangulation within the bottom block (rows 0 .. r_bot)
    # Row r_bot sits at x = c; row r_bot - 1 sits at x = c + 0.5, alternating down.
    for r in range(r_bot):
        dist_from_glide = r_bot - r
        if dist_from_glide % 2 == 1:
            # row r is shifted +0.5 relative to row r+1
            for c in range(n_cols):
                g.add_edge((r, c), (r + 1, c))
                if c + 1 < n_cols:
                    g.add_edge((r, c), (r + 1, c + 1))
        else:
            # row r is shifted -0.5 relative to row r+1
            for c in range(n_cols):
                g.add_edge((r, c), (r + 1, c))
                if c - 1 >= 0:
                    g.add_edge((r, c), (r + 1, c - 1))

    # Internal triangulation within the top block (rows r_top .. total_rows - 1)
    # Row r_top+1 sits +0.5 relative to row r_top, alternating up.
    for r in range(r_top, total_rows - 1):
        dist_from_glide = r - r_top
        if dist_from_glide % 2 == 0:
            # row r+1 is shifted +0.5 relative to row r
            for c in range(n_cols):
                g.add_edge((r, c), (r + 1, c))
                if c - 1 >= 0:
                    g.add_edge((r + 1, c - 1), (r, c))
        else:
            # row r+1 is shifted -0.5 relative to row r
            for c in range(n_cols):
                g.add_edge((r, c), (r + 1, c))
                if c + 1 < n_cols:
                    g.add_edge((r + 1, c + 1), (r, c))

    # Cross-edges across the glide plane
    for u, v in _strip_cross_edges(strip_steps, r_bot=r_bot, r_top=r_top):
        g.add_edge(u, v)

    # Initial geometric positions (before gentle visual relaxation)
    pos: dict[Node, tuple[float, float]] = {}
    for r in range(n_rows_bot):
        x_off = 0.5 if ((r_bot - r) % 2 == 1) else 0.0
        for c in range(n_cols):
            pos[(r, c)] = (c + x_off, r * dy)

    # Estimate horizontal offset of each top-row atom from its glide-plane neighbours
    top_x_shift: dict[int, float] = {}
    for c in range(n_cols):
        bot_nbrs = [b[1] for b in g.neighbors((r_top, c)) if b[0] == r_bot]
        top_x_shift[c] = (sum(bot_nbrs) / len(bot_nbrs)) - c

    for r in range(r_top, total_rows):
        x_off = 0.5 if ((r - r_top) % 2 == 1) else 0.0
        for c in range(n_cols):
            pos[(r, c)] = (c + top_x_shift[c] + x_off, r * dy)

    return g, pos


def relax_layout(
    graph: nx.Graph,
    pos: dict[Node, tuple[float, float]],
    pinned: set[Node],
    rest_length: float = 1.0,
    iterations: int = 80,
    step_size: float = 0.14,
) -> dict[Node, tuple[float, float]]:
    """Simple unit-spring relaxation strictly for readable 2D visualisation."""
    coords = {u: [p[0], p[1]] for u, p in pos.items()}
    for _ in range(iterations):
        forces = {u: [0.0, 0.0] for u in graph.nodes()}
        for u, v in graph.edges():
            dx = coords[v][0] - coords[u][0]
            dy = coords[v][1] - coords[u][1]
            dist = math.hypot(dx, dy)
            if dist < 1e-9:
                continue
            stretch = dist - rest_length
            fx = stretch * dx / dist
            fy = stretch * dy / dist
            forces[u][0] += fx
            forces[u][1] += fy
            forces[v][0] -= fx
            forces[v][1] -= fy
        for u in graph.nodes():
            if u not in pinned:
                coords[u][0] += step_size * forces[u][0]
                coords[u][1] += step_size * forces[u][1]
    return {u: (c[0], c[1]) for u, c in coords.items()}


def flip_strip_step(
    graph: nx.Graph,
    strip_steps: list[str],
    idx: int,
    r_bot: int,
    r_top: int,
) -> tuple[nx.Graph, list[str], tuple[Node, Node]]:
    """Perform a single local bond flip at position `idx` in `strip_steps`,
    swapping 't', 'b' -> 'b', 't' (or 'b', 't' -> 't', 'b').

    In graph terms, this replaces the diagonal of one diamond across the glide
    plane with the opposite diagonal, conserving total edges and sum(6 - deg).
    """
    a, b = strip_steps[idx], strip_steps[idx + 1]
    if a == b:
        raise ValueError(f"Cannot flip identical consecutive steps {a!r}, {b!r} at idx={idx}")

    old_edges = _strip_cross_edges(strip_steps, r_bot=r_bot, r_top=r_top)
    old_diag = old_edges[idx + 1]

    new_steps = list(strip_steps)
    new_steps[idx], new_steps[idx + 1] = b, a
    new_edges = _strip_cross_edges(new_steps, r_bot=r_bot, r_top=r_top)
    new_diag = new_edges[idx + 1]

    g = graph.copy()
    g.remove_edge(*old_diag)
    g.add_edge(*new_diag)
    return g, new_steps, new_diag


def interior_defects(graph: nx.Graph, n_cols: int, total_rows: int) -> tuple[list[Node], list[Node]]:
    """Return (deg_5_nodes, deg_7_nodes) strictly in the interior of the crystal."""
    deg5: list[Node] = []
    deg7: list[Node] = []
    for r, c in graph.nodes():
        if r == 0 or r == total_rows - 1 or c == 0 or c == n_cols - 1:
            continue
        d = graph.degree[(r, c)]
        if d == 5:
            deg5.append((r, c))
        elif d == 7:
            deg7.append((r, c))
    return deg5, deg7


def simulate_dislocation_glide(
    n_cols: int = 9,
    n_rows_bot: int = 3,
    n_rows_top: int = 3,
) -> list[DislocationFrame]:
    """Glide a single 5-7 dislocation from the left edge to the right edge via
    sequential local bond flips, shifting the upper half right by +1 spacing.
    """
    r_bot = n_rows_bot - 1
    r_top = n_rows_bot
    pinned = {(0, c) for c in range(n_cols)}

    # Start in the unshifted perfect crystal: alternating t, b, t, b, ...
    steps = ["t", "b"] * (n_cols - 1)
    g, pos = build_triangular_crystal(n_cols, n_rows_bot, n_rows_top, steps)
    pos = relax_layout(g, pos, pinned=pinned, iterations=60)

    frames = [
        DislocationFrame(
            step=0,
            graph=g.copy(),
            pos=dict(pos),
            strip_steps=list(steps),
            flipped_edge=None,
            label="Perfect crystal (before glide)",
        )
    ]

    # Flip positions 0, 2, 4, ..., 2*(n_cols - 2) in order: each swaps (t, b) -> (b, t)
    for k in range(n_cols - 1):
        flip_idx = 2 * k
        g, steps, new_diag = flip_strip_step(g, steps, flip_idx, r_bot=r_bot, r_top=r_top)
        pos = relax_layout(g, pos, pinned=pinned, iterations=90)
        if k == 0:
            label = "Flip 1: 5-7 core enters from left"
        elif k == n_cols - 2:
            label = f"Flip {k + 1}: core exits right (+1 lattice shift)"
        else:
            label = f"Flip {k + 1}: 5-7 core glides right"
        frames.append(
            DislocationFrame(
                step=k + 1,
                graph=g.copy(),
                pos=dict(pos),
                strip_steps=list(steps),
                flipped_edge=new_diag,
                label=label,
            )
        )

    return frames


def simulate_dislocation_annihilation(
    left_pad: int = 2,
    mid_pairs: int = 7,
    right_pad: int = 2,
    n_rows_bot: int = 4,
    n_rows_top: int = 4,
) -> tuple[list[DislocationFrame], int]:
    """Start with two well-separated opposite-sign cores (5-7 on left, 7-5 on right)
    on a larger board, glide them toward each other, and annihilate them in one flip.

    Returns (frames, n_cols).
    """
    # Construct a balanced strip with exactly one 't,t' (5-7) and one 'b,b' (7-5):
    #   Left:   ['b','t'] * left_pad          -> left_pad b, left_pad t
    #   Core 1: ['t']                         -> creates 't,t'
    #   Middle: ['b','t'] * mid_pairs + ['b'] -> mid_pairs + 1 b, mid_pairs t
    #   Core 2: ['b']                         -> creates 'b,b'
    #   Right:  ['t','b'] * right_pad + ['t'] -> right_pad b, right_pad + 1 t
    steps = (
        ["b", "t"] * left_pad
        + ["t"]
        + ["b", "t"] * mid_pairs
        + ["b"]
        + ["b"]
        + ["t", "b"] * right_pad
        + ["t"]
    )
    n_cols = steps.count("b") + 1  # = left_pad + mid_pairs + right_pad + 3 (= 14 by default)
    assert steps.count("b") == steps.count("t") == n_cols - 1

    r_bot = n_rows_bot - 1
    r_top = n_rows_bot
    pinned = {(0, c) for c in range(n_cols)}

    g, pos = build_triangular_crystal(n_cols, n_rows_bot, n_rows_top, steps)
    pos = relax_layout(g, pos, pinned=pinned, iterations=90)

    frames = [
        DislocationFrame(
            step=0,
            graph=g.copy(),
            pos=dict(pos),
            strip_steps=list(steps),
            flipped_edge=None,
            label="Opposite cores: 5-7 (left) & 7-5 (right)",
        )
    ]

    step_num = 0
    while True:
        tt = next((i for i in range(len(steps) - 1) if steps[i] == "t" and steps[i + 1] == "t"), None)
        bb = next((i for i in range(len(steps) - 1) if steps[i] == "b" and steps[i + 1] == "b"), None)
        if tt is None or bb is None:
            break

        if tt + 2 == bb:
            flip_idx = tt + 1
            desc = "Annihilation flip: all interior atoms deg 6"
        elif step_num % 2 == 0:
            flip_idx = tt + 1
            desc = "5-7 core glides right"
        else:
            flip_idx = bb - 1
            desc = "7-5 core glides left"

        g, steps, new_diag = flip_strip_step(g, steps, flip_idx, r_bot=r_bot, r_top=r_top)
        pos = relax_layout(g, pos, pinned=pinned, iterations=90)
        step_num += 1
        frames.append(
            DislocationFrame(
                step=step_num,
                graph=g.copy(),
                pos=dict(pos),
                strip_steps=list(steps),
                flipped_edge=new_diag,
                label=f"Flip {step_num}: {desc}",
            )
        )

    return frames, n_cols


def render_annihilation_gif(
    frames: list[DislocationFrame],
    n_cols: int,
    n_rows_bot: int,
    n_rows_top: int,
    filename: str = "dislocation_annihilation.gif",
) -> None:
    """Export an animated GIF showing 5-7 and 7-5 cores gliding together and annihilating."""
    apply_plot_style()
    pil_frames: list[Image.Image] = []

    for frame in frames:
        fig, ax = plt.subplots(figsize=(9.2, 4.8))
        _draw_dislocation_frame(
            ax, frame, n_cols=n_cols, n_rows_bot=n_rows_bot, n_rows_top=n_rows_top, ref_col=None
        )
        fig.suptitle(
            "5-7 and 7-5 Dislocation Annihilation via Local Bond Flips (Topological Model)",
            fontsize=11.5,
            fontweight="bold",
            y=0.97,
        )
        fig.text(
            0.5,
            0.02,
            "Orange: deg 5  |  Red: deg 7  |  Blue: opposite extra half-planes  |  Gold: flipped bond",
            ha="center",
            fontsize=8.5,
            color="#4a5568",
        )
        buf = io.BytesIO()
        fig.savefig(buf, format="png", dpi=140, bbox_inches="tight")
        plt.close(fig)
        buf.seek(0)
        pil_frames.append(Image.open(buf).convert("RGB"))

    padded = [pil_frames[0]] + pil_frames + [pil_frames[-1], pil_frames[-1]]
    save_gif(padded, filename, duration_ms=650)

def _draw_dislocation_frame(
    ax: plt.Axes,
    frame: DislocationFrame,
    n_cols: int,
    n_rows_bot: int,
    n_rows_top: int,
    ref_col: int | None = None,
) -> None:
    g = frame.graph
    pos = frame.pos
    total_rows = n_rows_bot + n_rows_top
    r_bot = n_rows_bot - 1
    r_top = n_rows_bot
    deg5, deg7 = interior_defects(g, n_cols=n_cols, total_rows=total_rows)
    deg5_set, deg7_set = set(deg5), set(deg7)

    # Glide-plane guide line
    y_glide = 0.5 * (pos[(r_bot, 0)][1] + pos[(r_top, 0)][1])
    ax.axhline(y_glide, color="#a0aec0", ls="--", lw=0.9, zorder=0)

    # Base lattice edges
    nx.draw_networkx_edges(g, pos, ax=ax, edge_color="#718096", width=1.0, alpha=0.85)

    # Highlight reference column (tracks the +1 lattice spacing shift during glide)
    if ref_col is not None:
        ref_edges = [
            ((r, ref_col), (r + 1, ref_col))
            for r in range(total_rows - 1)
            if g.has_edge((r, ref_col), (r + 1, ref_col))
        ]
        nx.draw_networkx_edges(g, pos, edgelist=ref_edges, ax=ax, edge_color="#2f855a", width=2.4, alpha=0.8)

    # Highlight extra half-plane above any top-row deg-5 atom (and below any bottom-row deg-5 atom)
    half_plane_edges: list[tuple[Node, Node]] = []
    for r, c in deg5:
        if r == r_top:
            for rr in range(r_top, total_rows - 1):
                if g.has_edge((rr, c), (rr + 1, c)):
                    half_plane_edges.append(((rr, c), (rr + 1, c)))
        elif r == r_bot:
            for rr in range(r_bot, 0, -1):
                if g.has_edge((rr, c), (rr - 1, c)):
                    half_plane_edges.append(((rr, c), (rr - 1, c)))
    if half_plane_edges:
        nx.draw_networkx_edges(g, pos, edgelist=half_plane_edges, ax=ax, edge_color="#2b6cb0", width=3.0)

    # Highlight the bond that was just flipped
    if frame.flipped_edge is not None and g.has_edge(*frame.flipped_edge):
        nx.draw_networkx_edges(
            g, pos, edgelist=[frame.flipped_edge], ax=ax, edge_color="#d69e2e", width=3.2
        )

    # Node colours: deg-5 = orange, deg-7 = red, regular = slate
    node_colors = []
    node_sizes = []
    for u in g.nodes():
        if u in deg5_set:
            node_colors.append("#dd6b20")
            node_sizes.append(135)
        elif u in deg7_set:
            node_colors.append("#e53e3e")
            node_sizes.append(135)
        elif ref_col is not None and u[1] == ref_col:
            node_colors.append("#2f855a")
            node_sizes.append(65)
        else:
            node_colors.append("#2d3748")
            node_sizes.append(48)

    nx.draw_networkx_nodes(
        g, pos, ax=ax, node_color=node_colors, node_size=node_sizes, edgecolors="white", linewidths=0.7
    )

    # Label 5 and 7 directly on defect atoms
    defect_labels = {u: "5" for u in deg5} | {u: "7" for u in deg7}
    if defect_labels:
        nx.draw_networkx_labels(
            g, pos, labels=defect_labels, ax=ax, font_color="white", font_size=7.5, font_weight="bold"
        )

    ax.set_title(frame.label, fontsize=9.0, pad=5)
    ax.set_aspect("equal")
    ax.set_xlim(-1.0, n_cols + 0.6)
    ax.set_ylim(-0.6, (total_rows - 1) * (math.sqrt(3.0) / 2.0) + 0.7)
    ax.axis("off")


def render_glide_gif(
    frames: list[DislocationFrame],
    n_cols: int,
    n_rows_bot: int,
    n_rows_top: int,
    filename: str = "dislocation_glide.gif",
) -> None:
    """Export an animated GIF showing the 5-7 core gliding across the crystal."""
    apply_plot_style()
    pil_frames: list[Image.Image] = []

    for frame in frames:
        fig, ax = plt.subplots(figsize=(7.2, 4.4))
        _draw_dislocation_frame(
            ax, frame, n_cols=n_cols, n_rows_bot=n_rows_bot, n_rows_top=n_rows_top, ref_col=4
        )
        fig.suptitle(
            "5-7 Dislocation Glide via Local Bond Flips (Topological Model)",
            fontsize=11.5,
            fontweight="bold",
            y=0.97,
        )
        fig.text(
            0.5,
            0.02,
            "Orange: deg 5  |  Red: deg 7  |  Blue: extra half-plane  |  Gold: flipped bond  |  Green: reference column",
            ha="center",
            fontsize=8.0,
            color="#4a5568",
        )
        buf = io.BytesIO()
        fig.savefig(buf, format="png", dpi=140, bbox_inches="tight")
        plt.close(fig)
        buf.seek(0)
        pil_frames.append(Image.open(buf).convert("RGB"))

    # Hold first and last frame slightly longer so the +1 shift is easy to inspect
    padded = [pil_frames[0]] + pil_frames + [pil_frames[-1], pil_frames[-1]]
    save_gif(padded, filename, duration_ms=650)


def plot_glide_and_annihilation(
    glide_frames: list[DislocationFrame],
    annih_frames: list[DislocationFrame],
    n_cols_glide: int,
    n_cols_annih: int,
    n_rows_bot: int,
    n_rows_top: int,
    filename: str = "dislocation_glide_and_annihilation.png",
) -> None:
    """2x4 multi-panel README figure: top = single glide, bottom = 5-7 / 7-5 annihilation."""
    apply_plot_style()
    fig, axes = plt.subplots(2, 4, figsize=(15.0, 6.8))

    g_idxs = [0, 2, len(glide_frames) // 2 + 1, len(glide_frames) - 1]
    for ax, idx in zip(axes[0], g_idxs):
        _draw_dislocation_frame(
            ax, glide_frames[idx], n_cols=n_cols_glide, n_rows_bot=n_rows_bot, n_rows_top=n_rows_top, ref_col=4
        )

    a_idxs = [0, 1, len(annih_frames) - 2, len(annih_frames) - 1]
    for ax, idx in zip(axes[1], a_idxs):
        _draw_dislocation_frame(
            ax, annih_frames[idx], n_cols=n_cols_annih, n_rows_bot=n_rows_bot, n_rows_top=n_rows_top, ref_col=None
        )

    axes[0, 0].set_ylabel("Single-core glide", fontsize=10, fontweight="bold")
    axes[1, 0].set_ylabel("Pair annihilation", fontsize=10, fontweight="bold")

    fig.suptitle(
        "Triangular Lattice: 5-7 Dislocation Glide (top) and 5-7 / 7-5 Annihilation (bottom)",
        fontsize=12.5,
        fontweight="bold",
        y=0.98,
    )
    fig.text(
        0.5,
        0.01,
        "Orange: deg 5  |  Red: deg 7  |  Blue: extra half-plane  |  Gold: flipped bond  |  Green: reference column (shifts +1 spacing)",
        ha="center",
        fontsize=9.0,
        color="#4a5568",
    )
    fig.tight_layout(rect=(0, 0.03, 1, 0.95))
    save_figure(fig, filename)


# ===========================================================================
# Part B: Hexagonal lattice — Iterated Stone-Wales (nucleation + dipole glide)
# ===========================================================================
@dataclass
class StoneWalesFrame:
    """Snapshot of one Stone-Wales bond rotation on a hexagonal sheet."""

    step: int
    graph: nx.Graph
    pos: dict[Node, tuple[float, float]]
    rotated_edge: tuple[Node, Node] | None
    label: str


def extract_bounded_faces(
    graph: nx.Graph, pos: dict[Node, tuple[float, float]]
) -> list[list[Node]]:
    """Extract all bounded polygonal faces of a planar embedded graph via
    half-edge traversal (discarding the single outer face).
    """
    ccw_nbrs: dict[Node, list[Node]] = {}
    for u in graph.nodes():
        ux, uy = pos[u]
        ccw_nbrs[u] = sorted(
            graph.neighbors(u),
            key=lambda v: math.atan2(pos[v][1] - uy, pos[v][0] - ux),
        )

    visited: set[tuple[Node, Node]] = set()
    faces: list[list[Node]] = []

    for u in graph.nodes():
        for v in ccw_nbrs[u]:
            if (u, v) in visited:
                continue
            face: list[Node] = []
            curr_u, curr_v = u, v
            while (curr_u, curr_v) not in visited:
                visited.add((curr_u, curr_v))
                face.append(curr_u)
                nbrs = ccw_nbrs[curr_v]
                idx = nbrs.index(curr_u)
                next_w = nbrs[(idx - 1) % len(nbrs)]  # clockwise from curr_u
                curr_u, curr_v = curr_v, next_w

            # Shoelace signed area > 0 means bounded CCW face; < 0 is outer face
            area2 = 0.0
            for k in range(len(face)):
                x1, y1 = pos[face[k]]
                x2, y2 = pos[face[(k + 1) % len(face)]]
                area2 += x1 * y2 - x2 * y1
            if area2 > 1e-6:
                faces.append(face)

    return faces


def apply_stone_wales(
    graph: nx.Graph,
    pos: dict[Node, tuple[float, float]],
    u: Node,
    v: Node,
) -> tuple[nx.Graph, dict[Node, tuple[float, float]]]:
    """Rotate interior bond (u, v) by +90 degrees while keeping every vertex
    degree equal to 3. Side faces lose 1 edge; endpoint faces gain 1 edge.
    """
    ux, uy = pos[u]
    vx, vy = pos[v]
    dx, dy = vx - ux, vy - uy

    def side(anchor: tuple[float, float], node: Node) -> float:
        nx_, ny_ = pos[node]
        return dx * (ny_ - anchor[1]) - dy * (nx_ - anchor[0])

    u_other = [w for w in graph.neighbors(u) if w != v]
    v_other = [w for w in graph.neighbors(v) if w != u]

    a = max(u_other, key=lambda w: side((ux, uy), w))
    d = min(v_other, key=lambda w: side((vx, vy), w))

    g_new = graph.copy()
    g_new.remove_edge(u, a)
    g_new.remove_edge(v, d)
    g_new.add_edge(u, d)
    g_new.add_edge(v, a)

    mx, my = 0.5 * (ux + vx), 0.5 * (uy + vy)
    pos_new = dict(pos)
    pos_new[u] = (mx - (uy - my), my + (ux - mx))
    pos_new[v] = (mx - (vy - my), my + (vx - mx))

    pinned = {node for node in g_new.nodes() if g_new.degree[node] < 3}
    pos_new = relax_layout(g_new, pos_new, pinned=pinned, rest_length=1.0, iterations=100, step_size=0.10)
    return g_new, pos_new


def _find_sw_glide_edges(
    graph: nx.Graph,
    pos: dict[Node, tuple[float, float]],
) -> list[tuple[Node, Node, float, float]]:
    """Find all interior bonds whose Stone-Wales rotation glides a 5-7 core:
      - side faces (sharing the bond): sizes {6, 7} -> become {5, 6}
      - end faces (touching u and v):  sizes {5, 6} -> become {6, 7}

    Returns list of (u, v, mid_x, mid_y).
    """
    faces = extract_bounded_faces(graph, pos)
    node_to_faces: dict[Node, list[int]] = {n: [] for n in graph.nodes()}
    for f_idx, face in enumerate(faces):
        for n in face:
            node_to_faces[n].append(f_idx)

    candidates: list[tuple[Node, Node, float, float]] = []
    for u, v in graph.edges():
        if graph.degree[u] != 3 or graph.degree[v] != 3:
            continue
        # Keep away from the outer rim so all 4 affected faces stay bounded
        if any(graph.degree[w] < 3 for w in graph.neighbors(u)) or any(
            graph.degree[w] < 3 for w in graph.neighbors(v)
        ):
            continue

        fu = set(node_to_faces[u])
        fv = set(node_to_faces[v])
        side_ids = list(fu & fv)
        end_ids = list((fu ^ fv))
        if len(side_ids) != 2 or len(end_ids) != 2:
            continue

        side_sizes = sorted(len(faces[i]) for i in side_ids)
        end_sizes = sorted(len(faces[i]) for i in end_ids)
        if side_sizes == [6, 7] and end_sizes == [5, 6]:
            mx = 0.5 * (pos[u][0] + pos[v][0])
            my = 0.5 * (pos[u][1] + pos[v][1])
            candidates.append((u, v, mx, my))

    return candidates


def simulate_stone_wales_glide(
    n_rows: int = 7,
    n_cols: int = 11,
    glide_steps: int = 8,
) -> list[StoneWalesFrame]:
    """Iterated Stone-Wales rewriting:
      Step 1: nucleate a 5-7-7-5 dipole at the sheet centre.
      Steps 2+: repeatedly apply the same local bond rotation to split the
                dipole into two 5-7 dislocations and glide them apart.
    """
    g = nx.hexagonal_lattice_graph(n_rows, n_cols, with_positions=True)
    pos: dict[Node, tuple[float, float]] = nx.get_node_attributes(g, "pos")

    cx = sum(p[0] for p in pos.values()) / len(pos)
    cy = sum(p[1] for p in pos.values()) / len(pos)

    frames = [
        StoneWalesFrame(
            step=0,
            graph=g.copy(),
            pos=dict(pos),
            rotated_edge=None,
            label="Step 0: Pristine hexagonal lattice",
        )
    ]

    # Step 1: nucleate 5-7-7-5 on the horizontal-ish interior bond closest to centre
    interior_edges = [
        (u, v) for u, v in g.edges() if g.degree[u] == 3 and g.degree[v] == 3
    ]
    u0, v0 = min(
        interior_edges,
        key=lambda e: math.hypot(
            0.5 * (pos[e[0]][0] + pos[e[1]][0]) - cx,
            0.5 * (pos[e[0]][1] + pos[e[1]][1]) - cy,
        ),
    )
    g, pos = apply_stone_wales(g, pos, u0, v0)
    frames.append(
        StoneWalesFrame(
            step=1,
            graph=g.copy(),
            pos=dict(pos),
            rotated_edge=(u0, v0),
            label="Step 1: 1st SW rotation -> 5-7-7-5 core",
        )
    )

    # Steps 2+: alternate gliding the left and right 5-7 cores outward from centre
    for k in range(2, glide_steps + 2):
        cands = _find_sw_glide_edges(g, pos)
        if not cands:
            break

        # Alternate left half (mx < cx) and right half (mx >= cx) for symmetric separation
        want_left = (k % 2 == 0)
        side_cands = [c for c in cands if (c[2] < cx) == want_left]
        pool = side_cands if side_cands else cands

        # Pick the outward-moving bond (furthest from the centre)
        u_g, v_g, _, _ = max(pool, key=lambda c: math.hypot(c[2] - cx, c[3] - cy))
        g, pos = apply_stone_wales(g, pos, u_g, v_g)

        desc = "dipole splits into two 5-7s" if k == 2 else "5-7 cores glide apart"
        frames.append(
            StoneWalesFrame(
                step=k,
                graph=g.copy(),
                pos=dict(pos),
                rotated_edge=(u_g, v_g),
                label=f"Step {k}: {desc}",
            )
        )

    return frames


def _draw_stone_wales_frame(
    ax: plt.Axes,
    frame: StoneWalesFrame,
    xlim: tuple[float, float],
    ylim: tuple[float, float],
) -> None:
    faces = extract_bounded_faces(frame.graph, frame.pos)
    face_colors = {5: ("#feebc8", "#c05621"), 7: ("#fed7d7", "#c53030")}

    for face in faces:
        k = len(face)
        fc, tc = face_colors.get(k, ("#edf2f7", "#4a5568"))
        poly = Polygon([frame.pos[n] for n in face], closed=True, facecolor=fc, edgecolor="none", zorder=0)
        ax.add_patch(poly)
        if k in face_colors:
            fx = sum(frame.pos[n][0] for n in face) / k
            fy = sum(frame.pos[n][1] for n in face) / k
            ax.text(fx, fy, str(k), ha="center", va="center", fontsize=8.5, fontweight="bold", color=tc)

    nx.draw_networkx_edges(frame.graph, frame.pos, ax=ax, edge_color="#4a5568", width=1.0)
    if frame.rotated_edge is not None and frame.graph.has_edge(*frame.rotated_edge):
        nx.draw_networkx_edges(
            frame.graph, frame.pos, edgelist=[frame.rotated_edge], ax=ax, edge_color="#d69e2e", width=3.0
        )

    ax.set_title(frame.label, fontsize=9.2, pad=5)
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_aspect("equal")
    ax.axis("off")


def plot_stone_wales_sequence(
    frames: list[StoneWalesFrame],
    filename: str = "stone_wales.png",
) -> None:
    """2x2 figure showing nucleation (5-7-7-5) and iterated SW dipole separation."""
    apply_plot_style()
    xs = [p[0] for p in frames[0].pos.values()]
    ys = [p[1] for p in frames[0].pos.values()]
    xlim = (min(xs) - 0.5, max(xs) + 0.5)
    ylim = (min(ys) - 0.5, max(ys) + 0.5)

    # Pick 4 key frames: pristine, 5-7-7-5 nucleation, mid separation, wide separation
    idxs = [0, 1, min(4, len(frames) - 1), len(frames) - 1]
    fig, axes = plt.subplots(2, 2, figsize=(13.0, 7.6))
    for ax, idx in zip(axes.flat, idxs):
        _draw_stone_wales_frame(ax, frames[idx], xlim=xlim, ylim=ylim)

    fig.suptitle(
        "Iterated Stone-Wales Rewriting: Nucleating a 5-7-7-5 Core & Gliding Two 5-7 Dislocations Apart",
        fontsize=12.2,
        fontweight="bold",
        y=0.98,
    )
    fig.text(
        0.5,
        0.01,
        "Orange: 5-gon  |  Red: 7-gon  |  Gold: most recent 90° Stone-Wales bond rotation (all interior vertices stay deg 3)",
        ha="center",
        fontsize=9.0,
        color="#4a5568",
    )
    fig.tight_layout(rect=(0, 0.03, 1, 0.95))
    save_figure(fig, filename)


def render_stone_wales_gif(
    frames: list[StoneWalesFrame],
    filename: str = "stone_wales.gif",
) -> None:
    """Export an animated GIF of Stone-Wales dipole nucleation and glide."""
    apply_plot_style()
    xs = [p[0] for p in frames[0].pos.values()]
    ys = [p[1] for p in frames[0].pos.values()]
    xlim = (min(xs) - 0.5, max(xs) + 0.5)
    ylim = (min(ys) - 0.5, max(ys) + 0.5)

    pil_frames: list[Image.Image] = []
    for frame in frames:
        fig, ax = plt.subplots(figsize=(7.6, 4.8))
        _draw_stone_wales_frame(ax, frame, xlim=xlim, ylim=ylim)
        fig.suptitle(
            "Iterated Stone-Wales Bond Rotations: 5-7-7-5 Nucleation & Dislocation Glide",
            fontsize=11.0,
            fontweight="bold",
            y=0.97,
        )
        fig.text(
            0.5,
            0.02,
            "Orange: 5-gon  |  Red: 7-gon  |  Gold: rotated bond  |  Every interior vertex stays degree 3",
            ha="center",
            fontsize=8.3,
            color="#4a5568",
        )
        buf = io.BytesIO()
        fig.savefig(buf, format="png", dpi=140, bbox_inches="tight")
        plt.close(fig)
        buf.seek(0)
        pil_frames.append(Image.open(buf).convert("RGB"))

    padded = [pil_frames[0]] + pil_frames + [pil_frames[-1], pil_frames[-1]]
    save_gif(padded, filename, duration_ms=700)


def run_all_defects() -> None:
    """Run all Stage 2 simulations and generate PNGs + GIFs."""
    n_cols_glide = 9
    n_rows = 4

    glide = simulate_dislocation_glide(
        n_cols=n_cols_glide, n_rows_bot=n_rows, n_rows_top=n_rows
    )
    annih, n_cols_annih = simulate_dislocation_annihilation(
        left_pad=2, mid_pairs=7, right_pad=2, n_rows_bot=n_rows, n_rows_top=n_rows
    )
    sw_frames = simulate_stone_wales_glide(n_rows=7, n_cols=11, glide_steps=8)

    render_glide_gif(glide, n_cols=n_cols_glide, n_rows_bot=n_rows, n_rows_top=n_rows)
    render_annihilation_gif(annih, n_cols=n_cols_annih, n_rows_bot=n_rows, n_rows_top=n_rows)
    plot_glide_and_annihilation(
        glide,
        annih,
        n_cols_glide=n_cols_glide,
        n_cols_annih=n_cols_annih,
        n_rows_bot=n_rows,
        n_rows_top=n_rows,
    )
    plot_stone_wales_sequence(sw_frames)
    render_stone_wales_gif(sw_frames)

    print(f"Dislocation glide: {len(glide) - 1} local bond flips -> +1 lattice spacing shift.")
    print(f"Dislocation annihilation: {len(annih) - 1} flips on {n_cols_annih}x{2 * n_rows} lattice.")
    print(f"Stone-Wales glide: {len(sw_frames) - 1} local bond rotations -> 5-7-7-5 split into 2 gliding 5-7s.")


if __name__ == "__main__":
    run_all_defects()