"""
Tonnetz + synchronized treble-clef musical stave visualizer (matplotlib).

Exports:
  - Single progression PNG (Tonnetz lattice on top, voice-leading stave below)
  - 2x2 multi-panel demo overview PNG for the README
  - Animated GIF showing the triad flipping across the lattice with a stave playhead
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")  # Headless rendering for CLI/scripts
import matplotlib.animation as animation
from matplotlib.patches import Circle, Ellipse, Polygon
import matplotlib.pyplot as plt

from lattice import LatticeTriangle, grid_pc, grid_to_xy, lift_path, local_lattice_window
from theory import PC_NAMES_FLAT, RewriteStep, Triad, realize_voicings

# Clean, modern palette
BG_COLOR = "#FAF9F6"
GRID_EDGE = "#D6D3CD"
NODE_FILL = "#FFFFFF"
NODE_EDGE = "#6B7280"
TEXT_DARK = "#1F2937"
TEXT_MUTED = "#6B7280"
MOVE_COLOR = "#E63946"   # Coral red for the single moving voice / active flip
HOLD_COLOR = "#334155"   # Slate for held common tones
TIE_COLOR = "#CBD5E1"    # Subtle gray for common-tone ties

# Map pitch class (0..11) to (diatonic step within octave C=0..B=6, accidental string)
PC_TO_DIATONIC = {
    0: (0, ""),
    1: (1, "b"),
    2: (1, ""),
    3: (2, "b"),
    4: (2, ""),
    5: (3, ""),
    6: (4, "b"),
    7: (4, ""),
    8: (5, "b"),
    9: (5, ""),
    10: (6, "b"),
    11: (6, ""),
}


def _midi_to_staff_pos(midi):
    """
    Convert MIDI pitch to (diatonic_step_above_C4, accidental).
    Treble staff lines sit at steps: E4=2, G4=4, B4=6, D5=8, F5=10.
    Middle C (C4, MIDI 60) sits at step 0 (first ledger line below).
    """
    octave = (midi // 12) - 1
    pc = midi % 12
    base_step, acc = PC_TO_DIATONIC[pc]
    return (octave - 4) * 7 + base_step, acc


def _triad_color(index, total):
    """Smooth blue-to-teal-to-amber progression gradient for triangles."""
    cmap = plt.get_cmap("YlGnBu")
    t = 0.25 + 0.65 * (index / max(total - 1, 1))
    r, g, b, _ = cmap(t)
    return (r, g, b, 0.55)


def draw_tonnetz_ax(
    ax,
    triangles,
    steps,
    title="",
    active_index=None,
    compact=False,
):
    """Render an unrolled Tonnetz path onto a Matplotlib Axes."""
    ax.set_facecolor(BG_COLOR)
    nodes, edges = local_lattice_window(triangles, pad=1)

    # 1. Background triangular lattice
    for p1, p2 in edges:
        x1, y1 = grid_to_xy(*p1)
        x2, y2 = grid_to_xy(*p2)
        ax.plot([x1, x2], [y1, y2], color=GRID_EDGE, lw=1.0, zorder=1)

    # Determine how many triangles to reveal (all for PNG, up to active_index for GIF)
    limit = len(triangles) if active_index is None else active_index + 1

    # 2. Shaded triad triangles
    for idx in range(limit):
        tri = triangles[idx]
        is_active = active_index is not None and idx == active_index
        facecolor = (0.90, 0.22, 0.27, 0.72) if is_active else _triad_color(idx, len(triangles))
        edgecolor = MOVE_COLOR if is_active else "#1E3A5F"
        lw = 2.4 if is_active else 1.2
        poly = Polygon(
            tri.xy_vertices, closed=True, facecolor=facecolor, edgecolor=edgecolor, lw=lw, zorder=2
        )
        ax.add_patch(poly)

        # Label chord name at triangle centroid
        cx, cy = tri.centroid
        label = str(tri.triad)
        if idx == 0:
            label = f"{label}\n(start)" if not compact else label
        elif idx == len(triangles) - 1 and tri.triad == triangles[0].triad and len(triangles) > 1:
            label = f"{label}\n(mod 12)" if not compact else f"{label}*"
        ax.text(
            cx, cy, label,
            ha="center", va="center",
            fontsize=8 if compact else 9,
            fontweight="bold" if (tri.is_waypoint or is_active) else "normal",
            color="#FFFFFF" if is_active else TEXT_DARK,
            zorder=5,
        )

    # 3. Path arrows between consecutive triangle centroids, labeled with P / L / R
    for idx in range(min(limit - 1, len(steps))):
        c1 = triangles[idx].centroid
        c2 = triangles[idx + 1].centroid
        step = steps[idx]
        is_latest = active_index is not None and idx == active_index - 1
        color = MOVE_COLOR if is_latest else "#0F172A"
        ax.annotate(
            "",
            xy=c2, xytext=c1,
            arrowprops=dict(
                arrowstyle="-|>", color=color, lw=2.0 if is_latest else 1.2,
                shrinkA=10, shrinkB=10, mutation_scale=11,
            ),
            zorder=6,
        )
        mx, my = (c1[0] + c2[0]) / 2.0, (c1[1] + c2[1]) / 2.0
        ax.text(
            mx, my, step.op,
            ha="center", va="center",
            fontsize=7.5 if compact else 8.5,
            fontweight="bold",
            color=MOVE_COLOR if is_latest else "#1D4ED8",
            bbox=dict(boxstyle="circle,pad=0.18", fc="#FFFFFF", ec="none", alpha=0.88),
            zorder=7,
        )

    # 4. Pitch-class vertex circles
    used_nodes = {v for tri in triangles[:limit] for v in tri.vertices}
    node_radius = 0.14 if compact else 0.16
    for u, v in nodes:
        x, y = grid_to_xy(u, v)
        used = (u, v) in used_nodes
        circle = Circle(
            (x, y), radius=node_radius,
            facecolor=NODE_FILL,
            edgecolor="#1E293B" if used else NODE_EDGE,
            lw=1.3 if used else 0.7,
            zorder=4,
        )
        ax.add_patch(circle)
        ax.text(
            x, y, PC_NAMES_FLAT[grid_pc(u, v)],
            ha="center", va="center",
            fontsize=7 if compact else 8,
            fontweight="bold" if used else "normal",
            color=TEXT_DARK if used else TEXT_MUTED,
            zorder=5,
        )

    # Fit viewport cleanly
    xs = [grid_to_xy(u, v)[0] for (u, v) in nodes]
    ys = [grid_to_xy(u, v)[1] for (u, v) in nodes]
    ax.set_xlim(min(xs) - 0.45, max(xs) + 0.45)
    ax.set_ylim(min(ys) - 0.45, max(ys) + 0.45)
    ax.set_aspect("equal")
    ax.axis("off")
    if title:
        ax.set_title(title, fontsize=11 if compact else 13, fontweight="bold", color=TEXT_DARK, pad=8)


def draw_stave_ax(
    ax,
    start,
    steps,
    voicings,
    active_index=None,
):
    """
    Render a clean treble-clef musical stave showing parsimonious voice leading:
      - Gray horizontal ties connect held common tones.
      - Coral-red noteheads and sloped lines highlight the single moving pitch.
    """
    ax.set_facecolor(BG_COLOR)
    n_chords = len(voicings)
    chords = [start] + [s.target for s in steps]
    x_positions = [1.4 + i * 1.35 for i in range(n_chords)]
    x_right = x_positions[-1] + 0.9

    # 1. Five treble staff lines: E4=2, G4=4, B4=6, D5=8, F5=10
    for y in (2, 4, 6, 8, 10):
        ax.plot([0.2, x_right], [y, y], color="#94A3B8", lw=0.9, zorder=1)
    # Barlines at start and end
    ax.plot([0.2, 0.2], [2, 10], color=TEXT_DARK, lw=1.4, zorder=2)
    ax.plot([x_right, x_right], [2, 10], color=TEXT_DARK, lw=1.8, zorder=2)

    # Clean, font-independent Treble (G4) clef indicator on the G4 line (y=4)
    ax.text(
        0.55, 4.0, "G",
        ha="center", va="center", fontsize=14, fontweight="bold", color=TEXT_DARK,
        bbox=dict(boxstyle="circle,pad=0.22", fc=BG_COLOR, ec=TEXT_DARK, lw=1.1),
        zorder=3,
    )
    ax.text(0.55, 1.0, "Treble", ha="center", va="top", fontsize=7, color=TEXT_MUTED)

    # Active chord highlight band (used in animated GIF)
    if active_index is not None:
        ax.axvspan(
            x_positions[active_index] - 0.5,
            x_positions[active_index] + 0.5,
            color="#FEE2E2", alpha=0.55, zorder=0,
        )

    # 2. Voice-leading connectors (between chord i-1 and chord i)
    for i, step in enumerate(steps, start=1):
        prev_v = voicings[i - 1]
        curr_v = voicings[i]
        x0, x1 = x_positions[i - 1], x_positions[i]

        # Match unchanged MIDI notes (held tones) vs. the moving tone
        prev_set, curr_set = set(prev_v), set(curr_v)
        held = prev_set & curr_set
        moved_out = list(prev_set - held)
        moved_in = list(curr_set - held)

        for midi in held:
            y, _ = _midi_to_staff_pos(midi)
            ax.plot([x0 + 0.18, x1 - 0.18], [y, y], color=TIE_COLOR, lw=1.6, ls="--", zorder=2)

        if len(moved_out) == 1 and len(moved_in) == 1:
            y0, _ = _midi_to_staff_pos(moved_out[0])
            y1, _ = _midi_to_staff_pos(moved_in[0])
            ax.plot([x0 + 0.18, x1 - 0.18], [y0, y1], color=MOVE_COLOR, lw=2.0, zorder=3)

        # Operator & semitone shift badge between chords
        sign = "+" if step.delta > 0 else ""
        ax.text(
            (x0 + x1) / 2.0, -2.1,
            f"{step.op} ({sign}{step.delta})",
            ha="center", va="center", fontsize=8, fontweight="bold", color="#1D4ED8",
        )

    # 3. Draw chords (noteheads, accidentals, ledger lines, chord symbols)
    for i, (chord, voicing) in enumerate(zip(chords, voicings)):
        x = x_positions[i]
        moved_to_pc = steps[i - 1].moved_to if i > 0 else None

        # Chord symbol above the stave
        ax.text(
            x, 12.6, str(chord),
            ha="center", va="bottom",
            fontsize=9.5,
            fontweight="bold" if (active_index == i or i == 0) else "semibold",
            color=MOVE_COLOR if active_index == i else TEXT_DARK,
        )

        for midi in voicing:
            y, acc = _midi_to_staff_pos(midi)
            is_moving = (moved_to_pc is not None) and (midi % 12 == moved_to_pc)
            color = MOVE_COLOR if is_moving else HOLD_COLOR

            # Ledger lines if above F5 (10) or below E4 (2)
            if y <= 0:
                for ly in range(0, y - 1, -2):
                    ax.plot([x - 0.28, x + 0.28], [ly, ly], color="#64748B", lw=1.0, zorder=2)
            elif y >= 12:
                for ly in range(12, y + 1, 2):
                    ax.plot([x - 0.28, x + 0.28], [ly, ly], color="#64748B", lw=1.0, zorder=2)

            # Elliptical notehead
            head = Ellipse((x, y), width=0.34, height=0.82, angle=20, facecolor=color, edgecolor="none", zorder=4)
            ax.add_patch(head)

            if acc:
                ax.text(
                    x - 0.30, y, acc,
                    ha="right", va="center", fontsize=9.5, fontweight="bold", color=color, zorder=5
                )

    ax.set_xlim(0.0, x_right + 0.2)
    ax.set_ylim(-3.2, 14.5)
    ax.axis("off")


def render_progression_png(
    title,
    start,
    steps,
    out_path,
):
    """Save a 2-panel figure: unrolled Tonnetz lattice (top) + voice-leading stave (bottom)."""
    triangles = lift_path(start, steps)
    voicings = realize_voicings(start, steps)

    fig_w = max(8.5, 1.15 * len(voicings))
    fig, (ax_top, ax_bot) = plt.subplots(
        2, 1, figsize=(fig_w, 7.2), gridspec_kw={"height_ratios": [2.2, 1.0]}
    )
    fig.patch.set_facecolor(BG_COLOR)

    draw_tonnetz_ax(ax_top, triangles, steps, title=title)
    draw_stave_ax(ax_bot, start, steps, voicings)

    fig.tight_layout(pad=1.2)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=180, facecolor=BG_COLOR)
    plt.close(fig)
    return out_path


def render_overview_png(
    panels,
    out_path,
):
    """Save a clean 2x2 multi-panel Tonnetz overview comparing 4 progressions/cycles."""
    fig, axes = plt.subplots(2, 2, figsize=(13, 9.5))
    fig.patch.set_facecolor(BG_COLOR)

    for ax, (title, start, steps) in zip(axes.flat, panels):
        triangles = lift_path(start, steps)
        draw_tonnetz_ax(ax, triangles, steps, title=title, compact=True)

    fig.suptitle(
        "Neo-Riemannian Rewriting on the Unrolled Tonnetz",
        fontsize=15, fontweight="bold", color=TEXT_DARK, y=0.98,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=180, facecolor=BG_COLOR)
    plt.close(fig)
    return out_path


def render_progression_gif(
    title,
    start,
    steps,
    out_path,
    fps=1.25,
):
    """Animate a triad flipping step-by-step across the Tonnetz with a synced stave playhead."""
    triangles = lift_path(start, steps)
    voicings = realize_voicings(start, steps)

    fig, (ax_top, ax_bot) = plt.subplots(
        2, 1, figsize=(8.8, 6.8), gridspec_kw={"height_ratios": [2.1, 1.0]}
    )
    fig.patch.set_facecolor(BG_COLOR)

    def update(frame):
        ax_top.clear()
        ax_bot.clear()
        step_label = f"Start: {start}" if frame == 0 else f"Step {frame}: {steps[frame - 1].describe()}"
        draw_tonnetz_ax(ax_top, triangles, steps, title=f"{title}\n{step_label}", active_index=frame)
        draw_stave_ax(ax_bot, start, steps, voicings, active_index=frame)

    anim = animation.FuncAnimation(fig, update, frames=len(triangles), repeat=True)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    anim.save(out_path, writer=animation.PillowWriter(fps=fps), dpi=130)
    plt.close(fig)
    return out_path