from collections import Counter, deque
from pathlib import Path
import math

import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
from matplotlib.collections import LineCollection
from matplotlib.patches import Circle
import numpy as np

from reactor import CleavageRule, LigationRule, _ligation_propensity


class ReactionEvent:
    def __init__(self, time, kind, rule_text, reactants, products, catalyst=None, counts_after=None):
        self.time = time
        self.kind = kind  # "ligation" | "cleavage" | "inflow" | "washout"
        self.rule_text = rule_text
        self.reactants = reactants
        self.products = products
        self.catalyst = catalyst
        self.counts_after = counts_after


class MolParticle:
    def __init__(self, uid, seq, x, y, vx, vy, angle):
        self.uid = uid
        self.seq = seq
        self.x = x
        self.y = y
        self.vx = vx
        self.vy = vy
        self.angle = angle


def trace_gillespie(ligations, cleavages, dilution_rate, inflow_a, inflow_b,
                    initial_counts, max_events=120, seed=11):
    """Run an exact Gillespie SSA and record every individual rewriting event."""
    rng = np.random.default_rng(seed)

    species = {"A", "B"}
    for r in ligations:
        species.update([r.x, r.y, r.product])
        if r.catalyst:
            species.add(r.catalyst)
    for c in cleavages:
        species.update([c.polymer, *c.products])
    species_list = sorted(species)

    counts = Counter({s: int(initial_counts.get(s, 0)) for s in species_list})
    init_copy = dict(counts)
    events = []
    t = 0.0

    n_lig = len(ligations)
    n_clv = len(cleavages)
    n_sp = len(species_list)
    prop = np.zeros(2 + n_lig + n_clv + n_sp, dtype=np.float64)

    for _ in range(max_events):
        prop[0] = inflow_a
        prop[1] = inflow_b

        idx = 2
        for r in ligations:
            prop[idx] = _ligation_propensity(counts, r)
            idx += 1
        for c in cleavages:
            prop[idx] = c.rate * counts[c.polymer]
            idx += 1
        for s in species_list:
            prop[idx] = dilution_rate * counts[s]
            idx += 1

        total = float(prop.sum())
        if total <= 0.0:
            break

        t += -math.log(max(rng.random(), 1e-15)) / total
        choice = int(np.searchsorted(np.cumsum(prop), rng.random() * total))
        choice = min(choice, len(prop) - 1)

        if choice == 0:
            counts["A"] += 1
            ev = ReactionEvent(t, "inflow", "-> A  (inflow)", (), ("A",), counts_after=dict(counts))
        elif choice == 1:
            counts["B"] += 1
            ev = ReactionEvent(t, "inflow", "-> B  (inflow)", (), ("B",), counts_after=dict(counts))
        elif choice < 2 + n_lig:
            r = ligations[choice - 2]
            counts[r.x] -= 1
            counts[r.y] -= 1
            counts[r.product] += 1
            tag = f"--({r.catalyst})-->" if r.catalyst else "-->"
            ev = ReactionEvent(
                t, "ligation", f"{r.x} + {r.y} {tag} {r.product}",
                (r.x, r.y), (r.product,), catalyst=r.catalyst, counts_after=dict(counts),
            )
        elif choice < 2 + n_lig + n_clv:
            c = cleavages[choice - 2 - n_lig]
            p1, p2 = c.products
            counts[c.polymer] -= 1
            counts[p1] += 1
            counts[p2] += 1
            ev = ReactionEvent(
                t, "cleavage", f"{c.polymer} --> {p1} + {p2}",
                (c.polymer,), (p1, p2), counts_after=dict(counts),
            )
        else:
            s = species_list[choice - 2 - n_lig - n_clv]
            counts[s] -= 1
            ev = ReactionEvent(t, "washout", f"{s} -> out", (s,), (), counts_after=dict(counts))

        events.append(ev)

    return events, init_copy


def _dist2(a, b):
    return (a.x - b.x) ** 2 + (a.y - b.y) ** 2


def _pick_closest(particles, seq, ref_xy, exclude_ids):
    candidates = [p for p in particles if p.seq == seq and p.uid not in exclude_ids]
    rx, ry = ref_xy
    return min(candidates, key=lambda p: (p.x - rx) ** 2 + (p.y - ry) ** 2)


def _step_drift(particles, dt=0.03):
    """Gentle Brownian drift inside [0.06, 0.94]^2."""
    for p in particles:
        p.x += p.vx * dt
        p.y += p.vy * dt
        if p.x < 0.06 or p.x > 0.94:
            p.vx *= -1.0
            p.x = min(max(p.x, 0.06), 0.94)
        if p.y < 0.06 or p.y > 0.94:
            p.vy *= -1.0
            p.y = min(max(p.y, 0.06), 0.94)


def _build_frames(init_counts, events, seed=11):
    """Pre-compute visual frames with smooth tweening on rewriting events."""
    rng = np.random.default_rng(seed)
    uid_counter = 0
    particles = []

    def spawn(seq, x=None, y=None):
        nonlocal uid_counter
        uid_counter += 1
        ang = float(rng.uniform(0, 2 * math.pi))
        speed = float(rng.uniform(0.18, 0.35))
        return MolParticle(
            uid=uid_counter,
            seq=seq,
            x=float(rng.uniform(0.1, 0.9)) if x is None else x,
            y=float(rng.uniform(0.1, 0.9)) if y is None else y,
            vx=speed * math.cos(ang),
            vy=speed * math.sin(ang),
            angle=float(rng.uniform(0, math.pi)),
        )

    for seq, n in init_counts.items():
        for _ in range(n):
            particles.append(spawn(seq))

    frames = []
    recent_log = deque(maxlen=7)
    hist_t = [0.0]
    hist_host = [init_counts.get("AB", 0) + init_counts.get("BA", 0)]
    hist_par = [init_counts.get("ABA", 0)]

    def snapshot(t, banner, banner_color, fx=None):
        return {
            "t": t,
            "particles": [(p.seq, p.x, p.y, p.angle) for p in particles],
            "banner": banner,
            "banner_color": banner_color,
            "fx": fx,
            "log": list(recent_log),
            "hist_t": list(hist_t),
            "hist_host": list(hist_host),
            "hist_par": list(hist_par),
        }

    for ev in events:
        c_after = ev.counts_after or {}

        if ev.kind == "ligation":
            sx, sy = ev.reactants
            prod = ev.products[0]
            is_parasite = prod == "ABA"
            color = "#f43f5e" if is_parasite else "#38bdf8"

            used = set()
            cat_p = None
            if ev.catalyst is not None:
                cat_cands = [p for p in particles if p.seq == ev.catalyst]
                cat_p = cat_cands[int(rng.integers(len(cat_cands)))]
                used.add(cat_p.uid)
                anchor = (cat_p.x, cat_p.y)
            else:
                anchor = (float(rng.uniform(0.2, 0.8)), float(rng.uniform(0.2, 0.8)))

            px = _pick_closest(particles, sx, anchor, used)
            used.add(px.uid)
            py = _pick_closest(particles, sy, (px.x, px.y), used)
            used.add(py.uid)

            # Target reaction site near catalyst (offset slightly so catalyst stays visible)
            tx = min(max(anchor[0] + 0.045, 0.12), 0.88)
            ty = min(max(anchor[1] + 0.035, 0.12), 0.88)

            # 2 tween frames pulling substrates together
            start_x, start_y = (px.x, px.y), (py.x, py.y)
            for k in range(1, 3):
                alpha = k / 2.0
                _step_drift([p for p in particles if p.uid not in used], dt=0.018)
                px.x = start_x[0] * (1 - alpha) + (tx - 0.018) * alpha
                px.y = start_y[1] * (1 - alpha) + ty * alpha
                py.x = start_y[0] * (1 - alpha) + (tx + 0.018) * alpha
                py.y = start_y[1] * (1 - alpha) + ty * alpha
                fx = {
                    "type": "ligation_approach",
                    "site": (tx, ty),
                    "cat": (cat_p.x, cat_p.y) if cat_p else None,
                    "color": color,
                }
                frames.append(snapshot(ev.time, ev.rule_text, color, fx=fx))

            # Perform the string rewrite: remove X and Y, spawn XY
            particles = [p for p in particles if p.uid not in (px.uid, py.uid)]
            new_p = spawn(prod, x=tx, y=ty)
            particles.append(new_p)

            recent_log.append((ev.rule_text, color))
            hist_t.append(ev.time)
            hist_host.append(c_after.get("AB", 0) + c_after.get("BA", 0))
            hist_par.append(c_after.get("ABA", 0))

            _step_drift(particles, dt=0.015)
            fx = {"type": "spark", "site": (new_p.x, new_p.y), "radius": 0.075, "color": color}
            frames.append(snapshot(ev.time, ev.rule_text, color, fx=fx))

        elif ev.kind == "cleavage":
            poly = ev.reactants[0]
            p1_seq, p2_seq = ev.products
            color = "#fb923c"
            cands = [p for p in particles if p.seq == poly]
            target = cands[int(rng.integers(len(cands)))]
            cx, cy = target.x, target.y

            _step_drift([p for p in particles if p.uid != target.uid], dt=0.015)
            fx = {"type": "cleave_flash", "site": (cx, cy), "color": color}
            frames.append(snapshot(ev.time, ev.rule_text, color, fx=fx))

            particles = [p for p in particles if p.uid != target.uid]
            frag1 = spawn(p1_seq, x=max(0.08, cx - 0.025), y=cy)
            frag2 = spawn(p2_seq, x=min(0.92, cx + 0.025), y=cy)
            frag1.vx, frag2.vx = -0.35, 0.35
            particles.extend([frag1, frag2])

            recent_log.append((ev.rule_text, color))
            hist_t.append(ev.time)
            hist_host.append(c_after.get("AB", 0) + c_after.get("BA", 0))
            hist_par.append(c_after.get("ABA", 0))

            _step_drift(particles, dt=0.02)
            frames.append(snapshot(ev.time, ev.rule_text, color))

        elif ev.kind == "inflow":
            seq = ev.products[0]
            p = spawn(seq, x=0.08, y=float(rng.uniform(0.15, 0.85)))
            p.vx = abs(p.vx)
            particles.append(p)
            hist_t.append(ev.time)
            hist_host.append(c_after.get("AB", 0) + c_after.get("BA", 0))
            hist_par.append(c_after.get("ABA", 0))
            _step_drift(particles, dt=0.02)

        elif ev.kind == "washout":
            seq = ev.reactants[0]
            cands = [p for p in particles if p.seq == seq]
            if cands:
                # Prefer removing the molecule closest to the right-hand outflow edge
                victim = max(cands, key=lambda p: p.x)
                particles = [p for p in particles if p.uid != victim.uid]
            hist_t.append(ev.time)
            hist_host.append(c_after.get("AB", 0) + c_after.get("BA", 0))
            hist_par.append(c_after.get("ABA", 0))
            _step_drift(particles, dt=0.02)

    return frames


def render_rewriting_gif(out_path, max_events=60, fps=10,
                         figsize=(9.5, 5.2), dpi=80):
    """Run a compact Host-Parasite reactor and save a micro-to-macro rewriting GIF."""
    ligations = [
        LigationRule("A", "B", catalyst="BA", rate=1.8e-3),
        LigationRule("B", "A", catalyst="AB", rate=1.8e-3),
        LigationRule("AB", "A", catalyst="ABA", rate=4.2e-3),
        LigationRule("A", "B", catalyst=None, rate=4.0e-5),
        LigationRule("B", "A", catalyst=None, rate=4.0e-5),
    ]
    cleavages = [
        CleavageRule("AB", split_idx=1, rate=0.08),
        CleavageRule("BA", split_idx=1, rate=0.08),
        CleavageRule("ABA", split_idx=2, rate=0.22),
    ]
    initial_counts = {"A": 26, "B": 26, "AB": 6, "BA": 6, "ABA": 3}

    events, init_copy = trace_gillespie(
        ligations=ligations,
        cleavages=cleavages,
        dilution_rate=0.08,
        inflow_a=6.5,
        inflow_b=6.5,
        initial_counts=initial_counts,
        max_events=max_events,
        seed=17,
    )
    frames = _build_frames(init_copy, events, seed=17)

    fig = plt.figure(figsize=figsize, facecolor="#0b1120", constrained_layout=True)
    gs = fig.add_gridspec(2, 2, width_ratios=[1.35, 1.0], height_ratios=[1.05, 1.0])

    ax_soup = fig.add_subplot(gs[:, 0])
    ax_pop = fig.add_subplot(gs[0, 1])
    ax_log = fig.add_subplot(gs[1, 1])

    t_max = max(frames[-1]["t"], 1.0)
    y_max = max(max(frames[-1]["hist_host"] + frames[-1]["hist_par"]), 15) + 4
    bead_colors = {"A": "#38bdf8", "B": "#fbbf24"}

    def draw_frame(idx):
        f = frames[idx]

        # --- Left panel: 2D molecular soup ---
        ax_soup.clear()
        ax_soup.set_facecolor("#0f172a")
        ax_soup.set_xlim(0.0, 1.0)
        ax_soup.set_ylim(0.0, 1.0)
        ax_soup.set_xticks([])
        ax_soup.set_yticks([])
        for spine in ax_soup.spines.values():
            spine.set_edgecolor("#334155")

        ax_soup.set_title(
            f"t = {f['t']:5.2f}   |   {f['banner']}",
            color=f["banner_color"],
            fontsize=11,
            fontweight="bold",
            pad=8,
        )

        # Draw reaction FX underneath particles
        fx = f["fx"]
        if fx is not None:
            sx, sy = fx["site"]
            if fx["type"] == "ligation_approach":
                ax_soup.add_patch(Circle((sx, sy), 0.045, fill=False, ec=fx["color"], lw=1.6, ls=":"))
                if fx["cat"] is not None:
                    cx, cy = fx["cat"]
                    ax_soup.plot([cx, sx], [cy, sy], color=fx["color"], lw=1.8, ls="--", alpha=0.9)
                    ax_soup.add_patch(Circle((cx, cy), 0.042, fill=False, ec=fx["color"], lw=2.0))
            elif fx["type"] == "spark":
                ax_soup.add_patch(Circle((sx, sy), fx["radius"], fill=False, ec=fx["color"], lw=2.4, alpha=0.85))
            elif fx["type"] == "cleave_flash":
                ax_soup.add_patch(Circle((sx, sy), 0.045, fill=True, fc=fx["color"], alpha=0.35))

        # Batch all polymer bonds and beads to minimize per-frame artists.
        spacing = 0.026
        bead_xs = []
        bead_ys = []
        bead_colors_for_frame = []
        bead_sizes = []
        bead_edges = []
        bead_linewidths = []
        bond_segments = []
        bond_colors = []
        for seq, px, py, ang in f["particles"]:
            n = len(seq)
            dx = math.cos(ang) * spacing
            dy = math.sin(ang) * spacing
            offsets = [(i - (n - 1) / 2.0) for i in range(n)]
            xs = [px + o * dx for o in offsets]
            ys = [py + o * dy for o in offsets]

            if n >= 2:
                bond_col = "#f43f5e" if seq == "ABA" else "#e2e8f0"
                bond_segments.extend(
                    [[(xs[i], ys[i]), (xs[i + 1], ys[i + 1])] for i in range(n - 1)]
                )
                bond_colors.extend([bond_col] * (n - 1))

            for ch, bx, by in zip(seq, xs, ys):
                edge = "#f43f5e" if seq == "ABA" else "#0f172a"
                lw = 1.6 if seq == "ABA" else 0.8
                bead_xs.append(bx)
                bead_ys.append(by)
                bead_colors_for_frame.append(bead_colors[ch])
                bead_sizes.append(95 if n > 1 else 65)
                bead_edges.append(edge)
                bead_linewidths.append(lw)

            if n >= 2:
                ax_soup.text(
                    px, py + 0.032, seq,
                    color="#fda4af" if seq == "ABA" else "#cbd5e1",
                    fontsize=7.5, ha="center", va="bottom", fontweight="bold", zorder=4,
                )

        if bond_segments:
            ax_soup.add_collection(LineCollection(
                bond_segments, colors=bond_colors, linewidths=2.8, zorder=2,
            ))
        if bead_xs:
            ax_soup.scatter(
                bead_xs, bead_ys, s=bead_sizes, c=bead_colors_for_frame,
                edgecolors=bead_edges, linewidths=bead_linewidths, zorder=3,
            )

        # Compact legend bar inside soup
        ax_soup.text(
            0.02, 0.02, "Cyan = A   |   Amber = B   |   Red rim = Parasite (ABA)",
            color="#94a3b8", fontsize=8.5, ha="left", va="bottom",
        )

        # --- Top-right panel: Macro population curves ---
        ax_pop.clear()
        ax_pop.set_facecolor("#0f172a")
        ax_pop.plot(f["hist_t"], f["hist_host"], color="#38bdf8", lw=2.0, label="Host (AB + BA)")
        ax_pop.plot(f["hist_t"], f["hist_par"], color="#f43f5e", lw=2.0, label="Parasite (ABA)")
        ax_pop.axvline(f["t"], color="#e2e8f0", lw=1.0, ls="--", alpha=0.5)
        ax_pop.set_xlim(0.0, t_max)
        ax_pop.set_ylim(0, y_max)
        ax_pop.set_title("Macro Populations", color="#e2e8f0", fontsize=10.5, fontweight="bold")
        ax_pop.set_xlabel("Time $t$", color="#94a3b8", fontsize=9)
        ax_pop.set_ylabel("Count", color="#94a3b8", fontsize=9)
        ax_pop.tick_params(colors="#94a3b8", labelsize=8.5)
        ax_pop.grid(True, color="#1e293b", alpha=0.8)
        for spine in ax_pop.spines.values():
            spine.set_edgecolor("#334155")
        ax_pop.legend(loc="upper right", facecolor="#1e293b", edgecolor="#334155", labelcolor="#e2e8f0", fontsize=8.5)

        # --- Bottom-right panel: Live symbolic rewrite log ---
        ax_log.clear()
        ax_log.set_facecolor("#0f172a")
        ax_log.set_xlim(0, 1)
        ax_log.set_ylim(0, 1)
        ax_log.set_xticks([])
        ax_log.set_yticks([])
        for spine in ax_log.spines.values():
            spine.set_edgecolor("#334155")
        ax_log.set_title("Recent String-Rewriting Events", color="#e2e8f0", fontsize=10.5, fontweight="bold")

        y_pos = 0.86
        for text, col in reversed(f["log"]):
            ax_log.text(
                0.05, y_pos, f"•  {text}",
                color=col, fontsize=9.5, family="monospace", fontweight="bold", va="center",
            )
            y_pos -= 0.125

    ani = FuncAnimation(fig, draw_frame, frames=len(frames), interval=1000 // fps, repeat=True)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    ani.save(out_path, writer=PillowWriter(fps=fps), dpi=dpi)
    plt.close(fig)
    print(f"Saved {len(frames)}-frame rewriting GIF to {out_path.resolve()}")


if __name__ == "__main__":
    output_dir = Path(__file__).resolve().parent / "outputs"
    render_rewriting_gif(output_dir / "rewriting_micro_macro.gif")