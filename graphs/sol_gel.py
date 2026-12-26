"""Section 4: Sol-gel transition via off-lattice polymer cross-linking.

Physical picture (vulcanisation / polymer gelation):
  - Start with flexible polymer chains drifting in a 2D box (Brownian motion,
    harmonic backbone springs, and soft-core repulsion).
  - Local rewrite rule: each bead has one free cross-link site (max total
    degree 3). Whenever two unbonded beads with free sites drift within
    capture radius r_c, they form a cross-link spring with probability p_react.

Macroscopic quantities tracked vs. cross-link density (cross-links per chain):
  1. Giant-component fraction S_max / N (sol -> gel order parameter).
  2. Mean finite cluster size chi (peaks sharply at the gel point).
  3. Cumulative bridging bonds (merge two clusters) vs. internal loop bonds
     (stiffen an existing cluster).

Outputs:
  - graphs/outputs/sol_gel.png  (4 polymer-network snapshots + 2 transition plots)
  - graphs/outputs/sol_gel.gif  (animated 2D polymer gelation)
"""

from __future__ import annotations

import io
import argparse
from dataclasses import dataclass

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection
from PIL import Image

from common import apply_plot_style, save_figure, save_gif


class UnionFind:
    """Disjoint-set structure tracking connected polymer clusters."""

    def __init__(self, n: int) -> None:
        self.n = n
        self.parent = list(range(n))
        self.size = [1] * n
        self.max_size = 1

    def find(self, x: int) -> int:
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, a: int, b: int) -> bool:
        """Merge clusters of a and b. Returns True if they were previously separate."""
        ra, rb = self.find(a), self.find(b)
        if ra == rb:
            return False
        if self.size[ra] < self.size[rb]:
            ra, rb = rb, ra
        self.parent[rb] = ra
        self.size[ra] += self.size[rb]
        if self.size[ra] > self.max_size:
            self.max_size = self.size[ra]
        return True

    def component_sizes(self) -> list[int]:
        return [self.size[i] for i in range(self.n) if self.parent[i] == i]

    def mean_finite_cluster_size(self) -> float:
        """Weight-averaged cluster size excluding the single largest component."""
        sizes = self.component_sizes()
        if len(sizes) <= 1:
            return 0.0
        max_s = max(sizes)
        removed_max = False
        num = 0
        den = 0
        for s in sizes:
            if not removed_max and s == max_s:
                removed_max = True
                continue
            num += s * s
            den += s
        return (num / den) if den > 0 else 0.0

    def largest_roots(self, k: int = 3) -> list[int]:
        roots = [i for i in range(self.n) if self.parent[i] == i]
        roots.sort(key=lambda r: self.size[r], reverse=True)
        return roots[:k]


@dataclass
class PolymerSnapshot:
    """Immutable snapshot of the 2D polymer solution."""

    step: int
    pos: np.ndarray
    backbone: list[tuple[int, int]]
    crosslinks: list[tuple[int, int]]
    node_roots: list[int]
    top_roots: list[int]
    links_per_chain: float
    s_max_frac: float
    chi: float


def _init_chains(
    n_chains: int,
    chain_len: int,
    box_size: float,
    bond_len: float,
    rng: np.random.Generator,
) -> tuple[np.ndarray, list[tuple[int, int]], np.ndarray]:
    """Place flexible random-walk chains inside [0.8, box_size - 0.8]^2."""
    n_beads = n_chains * chain_len
    pos = np.zeros((n_beads, 2), dtype=float)
    backbone: list[tuple[int, int]] = []
    excluded = np.eye(n_beads, dtype=bool)

    margin = 0.8
    for c in range(n_chains):
        base = c * chain_len
        x = rng.uniform(margin, box_size - margin)
        y = rng.uniform(margin, box_size - margin)
        theta = rng.uniform(0.0, 2.0 * np.pi)
        pos[base] = (x, y)

        for k in range(1, chain_len):
            # Gentle random bend so chains look like flexible polymers
            theta += rng.normal(0.0, 0.55)
            nx_ = pos[base + k - 1, 0] + bond_len * np.cos(theta)
            ny_ = pos[base + k - 1, 1] + bond_len * np.sin(theta)
            # Reflect inside box walls
            if nx_ < margin or nx_ > box_size - margin:
                theta = np.pi - theta
                nx_ = np.clip(pos[base + k - 1, 0] + bond_len * np.cos(theta), margin, box_size - margin)
            if ny_ < margin or ny_ > box_size - margin:
                theta = -theta
                ny_ = np.clip(pos[base + k - 1, 1] + bond_len * np.sin(theta), margin, box_size - margin)
            pos[base + k] = (nx_, ny_)
            backbone.append((base + k - 1, base + k))

        # Prevent immediate local folding (beads <= 2 apart along the same chain)
        for i in range(chain_len):
            for j in range(chain_len):
                if abs(i - j) <= 2:
                    excluded[base + i, base + j] = True

    return pos, backbone, excluded


def simulate_polymer_gelation(
    n_chains: int = 45,
    chain_len: int = 6,
    box_size: float = 15.0,
    n_steps: int = 340,
    record_every: int = 8,
    seed: int = 42,
) -> tuple[list[PolymerSnapshot], list[dict[str, float]]]:
    """Simulate off-lattice Brownian polymer chains undergoing local cross-linking."""
    rng = np.random.default_rng(seed)
    n_beads = n_chains * chain_len
    bond_len = 0.72
    rep_diam = 0.68
    capture_r = 1.00
    p_react = 0.012
    dt = 0.025
    k_spring = 18.0
    k_rep = 22.0
    noise_amp = 0.14

    pos, backbone, excluded = _init_chains(n_chains, chain_len, box_size, bond_len, rng)
    uf = UnionFind(n_beads)
    for u, v in backbone:
        uf.union(u, v)

    crosslinks: list[tuple[int, int]] = []
    has_crosslink = np.zeros(n_beads, dtype=bool)
    bridge_count = 0
    loop_count = 0

    def _make_snapshot(step: int) -> PolymerSnapshot:
        return PolymerSnapshot(
            step=step,
            pos=pos.copy(),
            backbone=list(backbone),
            crosslinks=list(crosslinks),
            node_roots=[uf.find(i) for i in range(n_beads)],
            top_roots=uf.largest_roots(3),
            links_per_chain=len(crosslinks) / n_chains,
            s_max_frac=uf.max_size / n_beads,
            chi=uf.mean_finite_cluster_size(),
        )

    def _relax_physics(all_bonds: list[tuple[int, int]], thermal: bool = True) -> None:
        nonlocal pos
        forces = np.zeros_like(pos)

        # 1. Soft-core repulsion between overlapping beads
        diff = pos[:, None, :] - pos[None, :, :]  # (N, N, 2)
        dist = np.linalg.norm(diff, axis=2)
        mask = (dist > 1e-6) & (dist < rep_diam)
        i_idx, j_idx = np.where(mask)
        if len(i_idx) > 0:
            d_ij = dist[i_idx, j_idx]
            f_mag = k_rep * (rep_diam - d_ij) / d_ij
            f_vec = diff[i_idx, j_idx] * f_mag[:, None]
            np.add.at(forces, i_idx, f_vec)

        # 2. Harmonic springs along backbone and cross-link bonds
        if all_bonds:
            b_arr = np.asarray(all_bonds, dtype=int)
            u_idx, v_idx = b_arr[:, 0], b_arr[:, 1]
            b_diff = pos[v_idx] - pos[u_idx]
            b_dist = np.linalg.norm(b_diff, axis=1)
            valid = b_dist > 1e-6
            u_idx, v_idx = u_idx[valid], v_idx[valid]
            b_diff, b_dist = b_diff[valid], b_dist[valid]
            f_spring = b_diff * (k_spring * (b_dist - bond_len) / b_dist)[:, None]
            np.add.at(forces, u_idx, f_spring)
            np.add.at(forces, v_idx, -f_spring)

        # 3. Overdamped Brownian update with step clamp and reflecting walls
        disp = dt * forces
        if thermal:
            disp += rng.normal(0.0, noise_amp, size=pos.shape)
        step_norm = np.linalg.norm(disp, axis=1)
        too_big = step_norm > 0.28
        if np.any(too_big):
            disp[too_big] *= (0.28 / step_norm[too_big])[:, None]

        pos = np.clip(pos + disp, 0.45, box_size - 0.45)

    # Brief thermal equilibration before turning on cross-linking
    for _ in range(25):
        _relax_physics(backbone, thermal=True)

    snapshots: list[PolymerSnapshot] = [_make_snapshot(0)]
    history: list[dict[str, float]] = [
        {
            "step": 0,
            "links_per_chain": 0.0,
            "s_max_frac": uf.max_size / n_beads,
            "chi": uf.mean_finite_cluster_size(),
            "bridges": 0.0,
            "loops": 0.0,
        }
    ]

    for step in range(1, n_steps + 1):
        _relax_physics(backbone + crosslinks, thermal=True)

        # Local rewrite rule: form cross-links between nearby beads with free sites
        diff = pos[:, None, :] - pos[None, :, :]
        dist = np.linalg.norm(diff, axis=2)
        free_mask = ~has_crosslink
        eligible = (
            (dist < capture_r)
            & (~excluded)
            & free_mask[:, None]
            & free_mask[None, :]
            & np.triu(np.ones((n_beads, n_beads), dtype=bool), k=1)
        )
        cand_i, cand_j = np.where(eligible)
        if len(cand_i) > 0:
            order = rng.permutation(len(cand_i))
            for idx in order:
                u, v = int(cand_i[idx]), int(cand_j[idx])
                if has_crosslink[u] or has_crosslink[v]:
                    continue
                if rng.random() < p_react:
                    has_crosslink[u] = True
                    has_crosslink[v] = True
                    crosslinks.append((u, v))
                    if uf.union(u, v):
                        bridge_count += 1
                    else:
                        loop_count += 1

        history.append(
            {
                "step": float(step),
                "links_per_chain": len(crosslinks) / n_chains,
                "s_max_frac": uf.max_size / n_beads,
                "chi": uf.mean_finite_cluster_size(),
                "bridges": float(bridge_count) / n_chains,
                "loops": float(loop_count) / n_chains,
            }
        )
        if step % record_every == 0:
            snapshots.append(_make_snapshot(step))

    if snapshots[-1].step != n_steps:
        snapshots.append(_make_snapshot(n_steps))

    return snapshots, history


def _average_histories(
    histories: list[list[dict[str, float]]],
    max_lpc: float = 2.4,
    n_grid: int = 80,
) -> dict[str, list[float]]:
    """Interpolate ensemble runs onto a common cross-links-per-chain grid."""
    grid = [max_lpc * i / (n_grid - 1) for i in range(n_grid)]
    keys = ["s_max_frac", "chi", "bridges", "loops"]
    avg = {k: [0.0] * n_grid for k in keys}

    for hist in histories:
        idx = 0
        for g_i, x_target in enumerate(grid):
            while idx + 1 < len(hist) and hist[idx + 1]["links_per_chain"] <= x_target:
                idx += 1
            for k in keys:
                avg[k][g_i] += hist[idx][k]

    m = len(histories)
    out = {"lpc": grid}
    for k in keys:
        out[k] = [v / m for v in avg[k]]
    return out


# ---------------------------------------------------------------------------
# Visualisation (2D polymer solution snapshots, multi-panel PNG, animated GIF)
# ---------------------------------------------------------------------------
def _draw_polymer_snapshot(
    ax: plt.Axes,
    snap: PolymerSnapshot,
    box_size: float,
) -> None:
    """Draw flexible polymer chains coloured by cluster, with cross-links in gold."""
    top = snap.top_roots
    r1 = top[0] if len(top) > 0 else -1
    r2 = top[1] if len(top) > 1 else -1
    r3 = top[2] if len(top) > 2 else -1

    bg_segs, c3_segs, c2_segs, c1_segs = [], [], [], []
    for u, v in snap.backbone:
        root = snap.node_roots[u]
        seg = (snap.pos[u], snap.pos[v])
        if root == r1 and snap.s_max_frac > 0.06:
            c1_segs.append(seg)
        elif root == r2 and snap.links_per_chain > 0.05:
            c2_segs.append(seg)
        elif root == r3 and snap.links_per_chain > 0.05:
            c3_segs.append(seg)
        else:
            bg_segs.append(seg)

    if bg_segs:
        ax.add_collection(LineCollection(bg_segs, colors="#a0aec0", linewidths=1.5, capstyle="round", zorder=1))
    if c3_segs:
        ax.add_collection(LineCollection(c3_segs, colors="#38a169", linewidths=1.9, capstyle="round", zorder=2))
    if c2_segs:
        ax.add_collection(LineCollection(c2_segs, colors="#3182ce", linewidths=2.0, capstyle="round", zorder=3))
    if c1_segs:
        ax.add_collection(LineCollection(c1_segs, colors="#c53030", linewidths=2.2, capstyle="round", zorder=4))

    # Draw cross-link bridges + junction beads in bright gold so local rewrites stand out
    if snap.crosslinks:
        xl_segs = [(snap.pos[u], snap.pos[v]) for u, v in snap.crosslinks]
        ax.add_collection(LineCollection(xl_segs, colors="#d69e2e", linewidths=2.2, zorder=5))
        xl_nodes = sorted({u for pair in snap.crosslinks for u in pair})
        ax.scatter(
            snap.pos[xl_nodes, 0],
            snap.pos[xl_nodes, 1],
            c="#ecc94b",
            edgecolors="#744210",
            s=18,
            linewidths=0.6,
            zorder=6,
        )

    ax.set_xlim(0.0, box_size)
    ax.set_ylim(0.0, box_size)
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])

    phase = "gel" if snap.s_max_frac >= 0.45 else "sol"
    ax.set_title(
        f"links/chain = {snap.links_per_chain:.2f} ({phase})\n"
        f"S_max / N = {snap.s_max_frac:.2f}  |  chi = {snap.chi:.1f}",
        fontsize=8.8,
        pad=5,
    )


def plot_sol_gel(
    snapshots: list[PolymerSnapshot],
    avg: dict[str, list[float]],
    box_size: float,
    filename: str = "sol_gel.png",
) -> None:
    """2-row figure: top = 4 polymer snapshots; bottom = transition curves."""
    apply_plot_style()
    fig = plt.figure(figsize=(14.0, 7.6))
    gs = fig.add_gridspec(2, 4, height_ratios=[1.25, 1.0], hspace=0.34, wspace=0.28)

    # Pick 4 snapshots spanning sol -> near gel point -> spanning gel
    targets = [0.0, 0.55, 1.05, 2.00]
    chosen: list[PolymerSnapshot] = []
    for t in targets:
        best = min(snapshots, key=lambda s: abs(s.links_per_chain - t))
        chosen.append(best)

    for k, snap in enumerate(chosen):
        ax = fig.add_subplot(gs[0, k])
        _draw_polymer_snapshot(ax, snap, box_size=box_size)

    lpc = avg["lpc"]
    peak_idx = max(range(len(lpc)), key=lambda i: avg["chi"][i])
    lpc_c = lpc[peak_idx]

    # Bottom-left: S_max / N and chi (twin y-axis)
    ax1 = fig.add_subplot(gs[1, 0:2])
    ln1 = ax1.plot(lpc, avg["s_max_frac"], color="#c53030", lw=2.2, label="Giant component S_max / N")
    ax1.axvline(lpc_c, color="#4a5568", ls="--", lw=1.2, alpha=0.8, label=f"Gel point (~{lpc_c:.2f} links/chain)")
    ax1.set_xlabel("Cross-links per chain")
    ax1.set_ylabel("Giant-component fraction S_max / N", color="#c53030")
    ax1.set_ylim(-0.03, 1.05)

    ax1_r = ax1.twinx()
    ln2 = ax1_r.plot(lpc, avg["chi"], color="#2b6cb0", lw=2.0, ls="-.", label="Mean finite cluster size chi")
    ax1_r.set_ylabel("Mean finite cluster size chi", color="#2b6cb0")
    ax1_r.grid(False)

    lines = ln1 + ln2 + [ax1.lines[1]]
    ax1.legend(lines, [l.get_label() for l in lines], loc="center right", fontsize=8.3, frameon=True)
    ax1.set_title("Sol-Gel Transition (10-run average)")

    # Bottom-right: Bridging vs. internal loop cross-links
    ax2 = fig.add_subplot(gs[1, 2:4])
    ax2.plot(lpc, avg["bridges"], color="#2f855a", lw=2.2, label="Inter-cluster bridges (grow clusters)")
    ax2.plot(lpc, avg["loops"], color="#d69e2e", lw=2.2, label="Intra-cluster loops (stiffen gel)")
    ax2.axvline(lpc_c, color="#4a5568", ls="--", lw=1.2, alpha=0.8)
    ax2.set_title("Where Local Bonds Go: Bridging vs. Internal Loops")
    ax2.set_xlabel("Cross-links per chain")
    ax2.set_ylabel("Cumulative bonds per chain")
    ax2.legend(loc="upper left", fontsize=8.5, frameon=True)

    fig.suptitle(
        "Sol-Gel Transition: Local Cross-Linking Turns Diffusing Polymer Chains into a Spanning Gel",
        fontsize=12.5,
        fontweight="bold",
        y=0.98,
    )
    fig.text(
        0.5,
        0.01,
        "Red: largest cluster (gel)  |  Blue / green: 2nd & 3rd clusters  |  Grey: free sol chains  |  Gold: cross-link junctions",
        ha="center",
        fontsize=9.0,
        color="#4a5568",
    )
    save_figure(fig, filename)

def plot_sol_gel_results(
    avg: dict[str, list[float]],
    filename: str = "sol_gel_results.png",
) -> None:
    """Focused results plot: giant-cluster fraction S_max/N and chi vs. cross-link density."""
    apply_plot_style()
    fig, ax1 = plt.subplots(figsize=(6.0, 4.8))

    lpc = avg["lpc"]
    peak_idx = max(range(len(lpc)), key=lambda i: avg["chi"][i])
    lpc_c = lpc[peak_idx]

    ln1 = ax1.plot(lpc, avg["s_max_frac"], color="#c53030", lw=2.3, label="Largest cluster S_max / N")
    ln_v = ax1.axvline(lpc_c, color="#4a5568", ls="--", lw=1.3, alpha=0.85, label=f"Threshold (~{lpc_c:.2f} links/chain)")
    ax1.set_xlabel("Cross-links per chain")
    ax1.set_ylabel("Fraction of beads in largest cluster (S_max / N)", color="#c53030")
    ax1.set_ylim(-0.03, 1.05)

    ax2 = ax1.twinx()
    ln2 = ax2.plot(lpc, avg["chi"], color="#2b6cb0", lw=2.0, ls="-.", label="Mean finite cluster size chi")
    ax2.set_ylabel("Mean finite cluster size chi", color="#2b6cb0")
    ax2.grid(False)

    lines = ln1 + ln2 + [ln_v]
    ax1.legend(lines, [l.get_label() for l in lines], loc="center right", fontsize=8.5, frameon=True)
    ax1.set_title("Sol-Gel Threshold (10-run average)")

    fig.tight_layout()
    save_figure(fig, filename)

def render_sol_gel_gif(
    snapshots: list[PolymerSnapshot],
    box_size: float,
    filename: str = "sol_gel.gif",
) -> None:
    """Export an animated GIF of the diffusing chains cross-linking into a gel."""
    apply_plot_style()
    pil_frames: list[Image.Image] = []
    for snap in snapshots:
        fig, ax = plt.subplots(figsize=(5.4, 5.4))
        _draw_polymer_snapshot(ax, snap, box_size=box_size)
        fig.suptitle(
            "2D Polymer Gelation via Local Cross-Linking",
            fontsize=11.2,
            fontweight="bold",
            y=0.97,
        )
        fig.text(
            0.5,
            0.02,
            "Red: largest cluster  |  Blue / green: 2nd & 3rd  |  Grey: sol chains  |  Gold: cross-links",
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
    save_gif(padded, filename, duration_ms=130)


def run_all_sol_gel(seed: int = 42) -> None:
    """Run Stage 4 polymer gelation, print summary, and generate PNGs + GIF."""
    box_size = 15.0
    n_runs = 10

    snapshots, hist0 = simulate_polymer_gelation(box_size=box_size, seed=seed)
    histories = [hist0] + [
        simulate_polymer_gelation(box_size=box_size, record_every=9999, seed=seed + 100 + r)[1]
        for r in range(n_runs - 1)
    ]
    max_lpc = min(h[-1]["links_per_chain"] for h in histories)
    avg = _average_histories(histories, max_lpc=max_lpc)

    plot_sol_gel(snapshots, avg, box_size=box_size)
    plot_sol_gel_results(avg)
    render_sol_gel_gif(snapshots, box_size=box_size)

    peak_idx = max(range(len(avg["lpc"])), key=lambda i: avg["chi"][i])
    print(
        f"Polymer sol-gel transition (45 chains x 6 beads, {n_runs}-run average, seed={seed}):\n"
        f"  Gel point (peak chi): ~{avg['lpc'][peak_idx]:.2f} cross-links/chain\n"
        f"  Final giant component S_max / N = {avg['s_max_frac'][-1]:.2f}"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Run 2D polymer sol-gel transition simulation.")
    parser.add_argument("--seed", type=int, default=42, help="Random seed (default: 42).")
    args = parser.parse_args()
    run_all_sol_gel(seed=args.seed)