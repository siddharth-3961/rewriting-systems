"""Section 3: 2D foam / grain coarsening via boundary-energy relaxation,
T1 neighbour swaps, and T2 grain disappearance on a periodic torus.

Energy rule:
    E = sum_{e in edges} length(e)
Vertices move by gradient descent along -grad(E). On a periodic torus of
fixed area Lx * Ly, grains with n < 6 sides shrink and grains with n > 6
sides grow. Short edges trigger local T1 neighbour swaps; shrinking 3-sided
grains vanish via T2 rewrites.

Outputs:
    - graphs/outputs/foam_coarsening.png  (4 snapshots + 3 macroscopic curves)
    - graphs/outputs/foam_coarsening.gif  (animated coarsening)
"""

from __future__ import annotations

import io
import math
import random
import argparse
from dataclasses import dataclass

import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
from PIL import Image

from common import apply_plot_style, save_figure, save_gif


@dataclass
class FoamSnapshot:
    """Immutable snapshot of the cellular network at one point in time."""

    step: int
    pos: dict[int, tuple[float, float]]
    cells: dict[int, list[int]]
    n_grains: int
    mean_area: float
    total_length: float
    t1_count: int
    t2_count: int


class PeriodicFoam:
    """3-valent 2D cellular network on a periodic torus [0, lx) x [0, ly)."""

    def __init__(self, nx_cells: int = 8, ny_cells: int = 8) -> None:
        if ny_cells % 2 != 0:
            raise ValueError("ny_cells must be even for clean vertical torus wrapping.")

        self.lx = nx_cells * math.sqrt(3.0)
        self.ly = ny_cells * 1.5
        self.pos: dict[int, tuple[float, float]] = {}
        self.cells: dict[int, list[int]] = {}
        self.next_vertex_id = 0
        self.t1_count = 0
        self.t2_count = 0

        self._build_honeycomb(nx_cells, ny_cells)

    def _build_honeycomb(self, nx_cells: int, ny_cells: int) -> None:
        """Initialise an exact periodic hexagonal tiling (V = 2N, E = 3N, F = N)."""
        coord_to_vid: dict[tuple[int, int], int] = {}
        angles_deg = [-90, -30, 30, 90, 150, 210]  # CCW order around each hexagon

        cid = 0
        for r in range(ny_cells):
            for c in range(nx_cells):
                cx = (c + 0.5 * (r % 2)) * math.sqrt(3.0)
                cy = r * 1.5
                verts: list[int] = []
                for deg in angles_deg:
                    rad = math.radians(deg)
                    vx = (cx + math.cos(rad)) % self.lx
                    vy = (cy + math.sin(rad)) % self.ly
                    # Snap near-boundary coordinates to 0 so periodic duplicates merge
                    if abs(vx - self.lx) < 1e-6:
                        vx = 0.0
                    if abs(vy - self.ly) < 1e-6:
                        vy = 0.0
                    key = (round(vx * 10000), round(vy * 10000))
                    if key not in coord_to_vid:
                        vid = self.next_vertex_id
                        self.next_vertex_id += 1
                        coord_to_vid[key] = vid
                        self.pos[vid] = (vx, vy)
                    verts.append(coord_to_vid[key])
                self.cells[cid] = verts
                cid += 1

    # -----------------------------------------------------------------------
    # Periodic geometry helpers
    # -----------------------------------------------------------------------
    def min_vec(self, u: int, v: int) -> tuple[float, float]:
        """Minimum-image displacement vector from vertex u to vertex v."""
        dx = self.pos[v][0] - self.pos[u][0]
        dy = self.pos[v][1] - self.pos[u][1]
        dx -= self.lx * round(dx / self.lx)
        dy -= self.ly * round(dy / self.ly)
        return dx, dy

    def edge_length(self, u: int, v: int) -> float:
        dx, dy = self.min_vec(u, v)
        return math.hypot(dx, dy)

    def wrap(self, x: float, y: float) -> tuple[float, float]:
        return x % self.lx, y % self.ly

    def unwrapped_polygon(self, verts: list[int]) -> list[tuple[float, float]]:
        """Unwrap a cell's vertex loop relative to its first vertex."""
        x0, y0 = self.pos[verts[0]]
        pts = [(x0, y0)]
        cx, cy = x0, y0
        for k in range(1, len(verts)):
            dx, dy = self.min_vec(verts[k - 1], verts[k])
            cx += dx
            cy += dy
            pts.append((cx, cy))
        return pts

    def cell_area(self, verts: list[int]) -> float:
        """Signed shoelace area of a CCW cell polygon."""
        pts = self.unwrapped_polygon(verts)
        area2 = 0.0
        n = len(pts)
        for i in range(n):
            x1, y1 = pts[i]
            x2, y2 = pts[(i + 1) % n]
            area2 += x1 * y2 - x2 * y1
        return 0.5 * area2

    def directed_edge_map(self) -> dict[tuple[int, int], int]:
        """Map each directed boundary edge (u, v) -> cell_id on its left."""
        edge_to_cell: dict[tuple[int, int], int] = {}
        for cid, verts in self.cells.items():
            n = len(verts)
            for i in range(n):
                edge_to_cell[(verts[i], verts[(i + 1) % n])] = cid
        return edge_to_cell

    def unique_edges(self) -> list[tuple[int, int]]:
        """Return all undirected edges (u < v)."""
        edges: set[tuple[int, int]] = set()
        for verts in self.cells.values():
            n = len(verts)
            for i in range(n):
                u, v = verts[i], verts[(i + 1) % n]
                edges.add((u, v) if u < v else (v, u))
        return sorted(edges)

    def total_boundary_length(self) -> float:
        """Explicit boundary energy E = sum_{e} length(e)."""
        return sum(self.edge_length(u, v) for u, v in self.unique_edges())

    def snapshot(self, step: int) -> FoamSnapshot:
        n_grains = len(self.cells)
        return FoamSnapshot(
            step=step,
            pos=dict(self.pos),
            cells={cid: list(v) for cid, v in self.cells.items()},
            n_grains=n_grains,
            mean_area=(self.lx * self.ly) / n_grains,
            total_length=self.total_boundary_length(),
            t1_count=self.t1_count,
            t2_count=self.t2_count,
        )

    # -----------------------------------------------------------------------
    # Explicit boundary-energy gradient descent
    # -----------------------------------------------------------------------
    def relax_step(self, dt: float = 0.03, max_disp: float = 0.06) -> None:
        """Move every vertex along -grad(E), where E = sum_e length(e)."""
        forces: dict[int, list[float]] = {v: [0.0, 0.0] for v in self.pos}
        for u, v in self.unique_edges():
            dx, dy = self.min_vec(u, v)
            dist = math.hypot(dx, dy)
            if dist < 1e-9:
                continue
            ux, uy = dx / dist, dy / dist
            forces[u][0] += ux
            forces[u][1] += uy
            forces[v][0] -= ux
            forces[v][1] -= uy

        for v, (fx, fy) in forces.items():
            dx, dy = dt * fx, dt * fy
            step_len = math.hypot(dx, dy)
            if step_len > max_disp:
                scale = max_disp / step_len
                dx *= scale
                dy *= scale
            self.pos[v] = self.wrap(self.pos[v][0] + dx, self.pos[v][1] + dy)

    # -----------------------------------------------------------------------
    # Local topological rewrites: T1 neighbour swap & T2 grain disappearance
    # -----------------------------------------------------------------------
    def try_t1_swap(self, u: int, v: int, new_len: float = 0.24) -> bool:
        """Rotate shared edge (u, v) by +90 deg CCW so flanking grains C, D meet
        and grains A, B detach. Returns True if applied.
        """
        e_map = self.directed_edge_map()
        if (u, v) not in e_map or (v, u) not in e_map:
            return False

        cell_a = e_map[(u, v)]  # left of u -> v
        cell_b = e_map[(v, u)]  # right of u -> v
        if cell_a == cell_b:
            return False
        if len(self.cells[cell_a]) < 4 or len(self.cells[cell_b]) < 4:
            return False

        va = self.cells[cell_a]
        vb = self.cells[cell_b]
        idx_u_a = va.index(u)
        idx_v_b = vb.index(v)

        p_a = va[(idx_u_a - 1) % len(va)]  # precedes u in A
        n_a = va[(idx_u_a + 2) % len(va)]  # follows v in A
        p_b = vb[(idx_v_b - 1) % len(vb)]  # precedes v in B
        n_b = vb[(idx_v_b + 2) % len(vb)]  # follows u in B

        # Cell C touches u (contains edge n_b -> u -> p_a)
        # Cell D touches v (contains edge n_a -> v -> p_b)
        if (n_b, u) not in e_map or (n_a, v) not in e_map:
            return False
        cell_c = e_map[(n_b, u)]
        cell_d = e_map[(n_a, v)]

        if len({cell_a, cell_b, cell_c, cell_d}) < 4:
            return False

        # Guard: C and D must not already share an edge (avoids creating a 2-gon)
        vc, vd = self.cells[cell_c], self.cells[cell_d]
        if set(vc) & set(vd):
            return False

        # Update vertex loops (CCW order preserved)
        self.cells[cell_a] = [x for x in va if x != u]
        self.cells[cell_b] = [x for x in vb if x != v]
        idx_u_c = vc.index(u)
        vc.insert(idx_u_c + 1, v)
        idx_v_d = vd.index(v)
        vd.insert(idx_v_d + 1, u)

        # Rotate edge (u, v) by +90 deg CCW around its midpoint
        dx, dy = self.min_vec(u, v)
        dist = math.hypot(dx, dy)
        if dist < 1e-9:
            nx_u, ny_u = 0.0, 1.0
        else:
            nx_u, ny_u = -dy / dist, dx / dist  # +90 deg CCW unit vector

        mx = self.pos[u][0] + 0.5 * dx
        my = self.pos[u][1] + 0.5 * dy
        self.pos[v] = self.wrap(mx + 0.5 * new_len * nx_u, my + 0.5 * new_len * ny_u)
        self.pos[u] = self.wrap(mx - 0.5 * new_len * nx_u, my - 0.5 * new_len * ny_u)

        self.t1_count += 1
        return True

    def try_t2_remove(self, cid: int) -> bool:
        """Collapse a 3-sided grain `cid` to a single vertex at its centroid."""
        verts = self.cells.get(cid)
        if verts is None or len(verts) != 3:
            return False

        v0, v1, v2 = verts
        e_map = self.directed_edge_map()
        nbr_edges = [(v1, v0), (v2, v1), (v0, v2)]
        if any(e not in e_map for e in nbr_edges):
            return False

        nbrs = [e_map[e] for e in nbr_edges]
        if len(set(nbrs)) != 3 or cid in nbrs:
            return False
        if any(len(self.cells[n]) < 4 for n in nbrs):
            return False

        # Place new vertex at unwrapped centroid of the shrinking triangle
        pts = self.unwrapped_polygon(verts)
        cx = sum(p[0] for p in pts) / 3.0
        cy = sum(p[1] for p in pts) / 3.0
        v_new = self.next_vertex_id
        self.next_vertex_id += 1
        self.pos[v_new] = self.wrap(cx, cy)

        # Replace each shared edge (a, b) in the 3 neighbouring cells with v_new
        for n_cid, (a, b) in zip(nbrs, nbr_edges):
            nv = self.cells[n_cid]
            idx_a = nv.index(a)
            assert nv[(idx_a + 1) % len(nv)] == b
            nv[idx_a] = v_new
            nv.remove(b)

        del self.cells[cid]
        for old_v in (v0, v1, v2):
            del self.pos[old_v]

        self.t2_count += 1
        return True

    def disorder_initial_state(self, n_swaps: int = 55, seed: int = 42) -> None:
        """Apply random T1 swaps + small relaxation to create a disordered foam."""
        rng = random.Random(seed)
        applied = 0
        attempts = 0
        while applied < n_swaps and attempts < n_swaps * 15:
            attempts += 1
            edges = self.unique_edges()
            u, v = rng.choice(edges)
            if self.try_t1_swap(u, v, new_len=0.75):
                applied += 1
                for _ in range(4):
                    self.relax_step(dt=0.03, max_disp=0.06)

        # Reset counters so reported T1/T2 counts reflect coarsening only
        self.t1_count = 0
        self.t2_count = 0
        for _ in range(15):
            self.relax_step(dt=0.03, max_disp=0.06)


# ---------------------------------------------------------------------------
# Simulation loop
# ---------------------------------------------------------------------------
def simulate_foam_coarsening(
    nx_cells: int = 8,
    ny_cells: int = 8,
    total_steps: int = 1600,
    min_grains: int = 12,
    t1_thresh: float = 0.16,
    t2_edge_thresh: float = 0.30,
    t2_area_thresh: float = 0.16,
    record_every: int = 25,
    seed: int = 42,
) -> tuple[PeriodicFoam, list[FoamSnapshot], list[dict[str, float]], list[tuple[int, float]]]:
    """Run boundary-energy coarsening with T1 and T2 local rewrites.

    Also records (n_sides, dA/dt) samples across pure relaxation steps so the
    von Neumann-Mullins slope can be plotted cleanly.
    """
    foam = PeriodicFoam(nx_cells=nx_cells, ny_cells=ny_cells)
    foam.disorder_initial_state(n_swaps=55, seed=seed)

    dt = 0.03
    snapshots: list[FoamSnapshot] = [foam.snapshot(step=0)]
    metrics: list[dict[str, float]] = [
        {
            "step": 0,
            "n_grains": len(foam.cells),
            "mean_area": (foam.lx * foam.ly) / len(foam.cells),
            "total_length": foam.total_boundary_length(),
            "t1": 0,
            "t2": 0,
        }
    ]
    rate_samples: list[tuple[int, float]] = []

    for step in range(1, total_steps + 1):
        if len(foam.cells) <= min_grains:
            break

        # Sample per-grain dA/dt across a single pure relaxation step (fixed topology)
        sample_now = step >= 40 and step % 20 == 0
        if sample_now:
            areas_before = {cid: foam.cell_area(v) for cid, v in foam.cells.items()}

        foam.relax_step(dt=dt, max_disp=0.06)

        if sample_now:
            for cid, verts in foam.cells.items():
                d_area = (foam.cell_area(verts) - areas_before[cid]) / dt
                rate_samples.append((len(verts), d_area))

        # 1. T2 disappearance for shrinking 3-sided grains
        for cid in list(foam.cells.keys()):
            verts = foam.cells.get(cid)
            if verts is None or len(verts) != 3:
                continue
            min_e = min(foam.edge_length(verts[i], verts[(i + 1) % 3]) for i in range(3))
            if min_e < t2_edge_thresh or foam.cell_area(verts) < t2_area_thresh:
                foam.try_t2_remove(cid)

        # 2. T1 neighbour swaps for short edges
        short_edges = [
            (foam.edge_length(u, v), u, v)
            for u, v in foam.unique_edges()
            if foam.edge_length(u, v) < t1_thresh
        ]
        short_edges.sort()
        for _, u, v in short_edges:
            if u in foam.pos and v in foam.pos and foam.edge_length(u, v) < t1_thresh:
                foam.try_t1_swap(u, v, new_len=0.26)

        if step % 10 == 0:
            metrics.append(
                {
                    "step": step,
                    "n_grains": len(foam.cells),
                    "mean_area": (foam.lx * foam.ly) / len(foam.cells),
                    "total_length": foam.total_boundary_length(),
                    "t1": foam.t1_count,
                    "t2": foam.t2_count,
                }
            )
        if step % record_every == 0:
            snapshots.append(foam.snapshot(step=step))

    if snapshots[-1].step != metrics[-1]["step"]:
        snapshots.append(foam.snapshot(step=int(metrics[-1]["step"])))

    return foam, snapshots, metrics, rate_samples


# ---------------------------------------------------------------------------
# Visualisation (periodic polygon drawing, multi-panel PNG, animated GIF)
# ---------------------------------------------------------------------------
def _grain_color(n_sides: int) -> str:
    """Colour by side count to highlight von Neumann's law (n<6 shrinks, n>6 grows)."""
    if n_sides <= 4:
        return "#f6ad55"  # warm amber (shrinking fast)
    if n_sides == 5:
        return "#feebc8"  # light peach (shrinking)
    if n_sides == 6:
        return "#edf2f7"  # neutral light grey (near equilibrium)
    if n_sides == 7:
        return "#bee3f8"  # light blue (growing)
    return "#63b3ed"      # deeper blue (n >= 8, growing fast)


def _draw_foam_snapshot(ax: plt.Axes, snap: FoamSnapshot, lx: float, ly: float) -> None:
    """Draw a periodic 2D foam clipped cleanly to [0, lx] x [0, ly]."""
    for verts in snap.cells.values():
        # Unwrap polygon relative to its first vertex
        x0, y0 = snap.pos[verts[0]]
        pts = [(x0, y0)]
        cx, cy = x0, y0
        for k in range(1, len(verts)):
            dx = snap.pos[verts[k]][0] - snap.pos[verts[k - 1]][0]
            dy = snap.pos[verts[k]][1] - snap.pos[verts[k - 1]][1]
            dx -= lx * round(dx / lx)
            dy -= ly * round(dy / ly)
            cx += dx
            cy += dy
            pts.append((cx, cy))

        xs = [p[0] for p in pts]
        ys = [p[1] for p in pts]
        min_x, max_x = min(xs), max(xs)
        min_y, max_y = min(ys), max(ys)

        fc = _grain_color(len(verts))
        for sx in (-1, 0, 1):
            if max_x + sx * lx < 0.0 or min_x + sx * lx > lx:
                continue
            for sy in (-1, 0, 1):
                if max_y + sy * ly < 0.0 or min_y + sy * ly > ly:
                    continue
                shifted = [(x + sx * lx, y + sy * ly) for x, y in pts]
                poly = Polygon(shifted, closed=True, facecolor=fc, edgecolor="#2d3748", linewidth=1.1)
                ax.add_patch(poly)

    ax.set_xlim(0.0, lx)
    ax.set_ylim(0.0, ly)
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_title(
        f"t={snap.step}  |  N={snap.n_grains} grains\n"
        f"<A>={snap.mean_area:.2f}, E={snap.total_length:.1f}  (T1={snap.t1_count}, T2={snap.t2_count})",
        fontsize=8.8,
        pad=5,
    )

def plot_foam_coarsening(
    snapshots: list[FoamSnapshot],
    metrics: list[dict[str, float]],
    lx: float,
    ly: float,
    filename: str = "foam_coarsening.png",
) -> None:
    """2-row figure: top = 4 foam snapshots; bottom = N(t), <A>(t), and E(t)."""
    apply_plot_style()
    fig = plt.figure(figsize=(14.0, 7.6))
    gs = fig.add_gridspec(2, 12, height_ratios=[1.25, 1.0], hspace=0.32, wspace=0.55)

    # Top row: 4 evenly spaced snapshots
    idxs = [0, len(snapshots) // 3, (2 * len(snapshots)) // 3, len(snapshots) - 1]
    for k, idx in enumerate(idxs):
        ax = fig.add_subplot(gs[0, 3 * k : 3 * (k + 1)])
        _draw_foam_snapshot(ax, snapshots[idx], lx, ly)

    # Bottom row: 3 macroscopic curves
    steps = [m["step"] for m in metrics]
    n_grains = [m["n_grains"] for m in metrics]
    mean_area = [m["mean_area"] for m in metrics]
    total_len = [m["total_length"] for m in metrics]

    ax1 = fig.add_subplot(gs[1, 0:4])
    ax1.plot(steps, n_grains, color="#2b6cb0", lw=2.0)
    ax1.set_title("Number of Grains N(t)")
    ax1.set_xlabel("Relaxation step")
    ax1.set_ylabel("N(t)")

    ax2 = fig.add_subplot(gs[1, 4:8])
    ax2.plot(steps, mean_area, color="#2f855a", lw=2.0)
    ax2.set_title("Mean Grain Area <A>(t)")
    ax2.set_xlabel("Relaxation step")
    ax2.set_ylabel("<A>(t)")

    ax3 = fig.add_subplot(gs[1, 8:12])
    ax3.plot(steps, total_len, color="#c05621", lw=2.0)
    ax3.set_title("Total Boundary Length E(t)")
    ax3.set_xlabel("Relaxation step")
    ax3.set_ylabel("E(t)")

    fig.suptitle(
        "2D Foam / Grain Coarsening via Boundary-Energy Relaxation + T1 / T2 Local Rewrites",
        fontsize=12.5,
        fontweight="bold",
        y=0.98,
    )
    fig.text(
        0.5,
        0.01,
        "Grain colours by side count:  amber/peach = n < 6 (shrinking)  |  grey = n = 6  |  blue = n > 6 (growing)",
        ha="center",
        fontsize=9.0,
        color="#4a5568",
    )
    save_figure(fig, filename)


def render_foam_gif(
    snapshots: list[FoamSnapshot],
    lx: float,
    ly: float,
    filename: str = "foam_coarsening.gif",
) -> None:
    """Export an animated GIF of the coarsening foam."""
    apply_plot_style()
    # Subsample to ~35 smooth frames if there are many snapshots
    stride = max(1, len(snapshots) // 35)
    selected = snapshots[::stride]
    if selected[-1] is not snapshots[-1]:
        selected.append(snapshots[-1])

    pil_frames: list[Image.Image] = []
    for snap in selected:
        fig, ax = plt.subplots(figsize=(5.4, 5.2))
        _draw_foam_snapshot(ax, snap, lx, ly)
        fig.suptitle("2D Foam Coarsening (T1 Swaps + T2 Disappearance)", fontsize=11, fontweight="bold", y=0.97)
        fig.text(
            0.5,
            0.02,
            "Amber/peach: n < 6 (shrinking)  |  Grey: n = 6  |  Blue: n > 6 (growing)",
            ha="center",
            fontsize=8.0,
            color="#4a5568",
        )
        buf = io.BytesIO()
        fig.savefig(buf, format="png", dpi=130, bbox_inches="tight")
        plt.close(fig)
        buf.seek(0)
        pil_frames.append(Image.open(buf).convert("RGB"))

    padded = [pil_frames[0]] + pil_frames + [pil_frames[-1], pil_frames[-1]]
    save_gif(padded, filename, duration_ms=160)

def plot_foam_results(
    metrics: list[dict[str, float]],
    rate_samples: list[tuple[int, float]],
    filename: str = "foam_results.png",
) -> None:
    """Two-panel results plot: mean area <A>(t) and dA/dt vs. (n - 6)."""
    apply_plot_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.6, 4.2))

    # Left: mean grain area <A> against time
    steps = [m["step"] for m in metrics]
    mean_area = [m["mean_area"] for m in metrics]
    ax1.plot(steps, mean_area, color="#2f855a", lw=2.2)
    ax1.set_title("Mean Grain Area <A>(t)")
    ax1.set_xlabel("Relaxation step")
    ax1.set_ylabel("Mean area <A>")

    # Right: per-grain area change rate dA/dt against (n - 6)
    by_diff: dict[int, list[float]] = {}
    for n_sides, rate in rate_samples:
        if 4 <= n_sides <= 9:
            by_diff.setdefault(n_sides - 6, []).append(rate)

    xs_all = [n - 6 for n, _ in rate_samples if 4 <= n <= 9]
    ys_all = [r for n, r in rate_samples if 4 <= n <= 9]
    ax2.scatter(xs_all, ys_all, color="#a0aec0", alpha=0.22, s=12, linewidths=0, label="Individual grains")

    diffs = sorted(by_diff.keys())
    means = [sum(by_diff[d]) / len(by_diff[d]) for d in diffs]
    # Simple least-squares slope through the bin means
    mx = sum(diffs) / len(diffs)
    my = sum(means) / len(means)
    slope = sum((x - mx) * (y - my) for x, y in zip(diffs, means)) / sum((x - mx) ** 2 for x in diffs)
    intercept = my - slope * mx
    fit_x = [min(diffs) - 0.3, max(diffs) + 0.3]
    fit_y = [slope * x + intercept for x in fit_x]

    ax2.axhline(0.0, color="#718096", ls=":", lw=1.0)
    ax2.axvline(0.0, color="#718096", ls=":", lw=1.0)
    ax2.plot(fit_x, fit_y, color="#c05621", ls="--", lw=1.8, label=f"Linear fit (slope = {slope:.2f})")
    ax2.plot(diffs, means, "o", color="#2b6cb0", markersize=7, label="Mean per side count")

    ax2.set_title("Area Growth Rate vs. (n - 6)")
    ax2.set_xlabel("n - 6  (grain sides minus 6)")
    ax2.set_ylabel("dA / dt")
    ax2.set_xticks(diffs)
    ax2.legend(loc="upper left", fontsize=8.5, frameon=True)

    fig.tight_layout()
    save_figure(fig, filename)

def run_all_coarsening(seed: int = 42) -> None:
    """Run Stage 3 foam coarsening, print summary, and generate PNGs + GIF."""
    foam, snapshots, metrics, rate_samples = simulate_foam_coarsening(seed=seed)
    plot_foam_coarsening(snapshots, metrics, foam.lx, foam.ly)
    plot_foam_results(metrics, rate_samples)
    render_foam_gif(snapshots, foam.lx, foam.ly)

    s0, sf = snapshots[0], snapshots[-1]
    print(
        f"Foam coarsening ({sf.step} steps, seed={seed}): "
        f"grains {s0.n_grains} -> {sf.n_grains}, "
        f"mean area {s0.mean_area:.2f} -> {sf.mean_area:.2f}, "
        f"boundary length {s0.total_length:.1f} -> {sf.total_length:.1f} "
        f"(T1={sf.t1_count}, T2={sf.t2_count})"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Run 2D foam coarsening simulation.")
    parser.add_argument("--seed", type=int, default=42, help="Random seed (default: 42).")
    args = parser.parse_args()
    run_all_coarsening(seed=args.seed)