#!/usr/bin/env python3
"""
CLI entry point for the Neo-Riemannian Tonnetz Rewriting System.

Examples:
  python tonnetz.py --verify
  python tonnetz.py --demo
  python tonnetz.py --analyze "C E Ab C" --png outputs/custom.png --wav outputs/custom.wav
  python tonnetz.py --cycle C PL 6 --gif outputs/hexatonic.gif
"""

import argparse
from pathlib import Path

from demos import build_demos
from lattice import grid_pc, lift_path
from synth import synthesize_voicings
from theory import (
    RewriteStep,
    Triad,
    all_triads,
    analyze_progression,
    apply_primitive,
    apply_sequence,
    parse_chord,
    realize_voicings,
    shortest_path,
)
from visualisation import render_overview_png, render_progression_gif, render_progression_png

TONNETZ_DIR = Path(__file__).resolve().parent


def print_trace(title, start, steps):
    ops = "".join(s.op for s in steps)
    total_st = sum(abs(s.delta) for s in steps)
    print(f"\n=== {title} ===")
    print(f"Start: {start} | Path: {ops} ({len(steps)} steps, {total_st} total semitones)")
    for i, step in enumerate(steps, start=1):
        marker = " *" if not step.is_waypoint else ""
        print(f"  {i:>2}. {step.describe()}{marker}")


def run_verify():
    """Lightweight mathematical invariant check (no external test runner needed)."""
    triads = all_triads()
    assert len(triads) == 24

    for t in triads:
        for op in ("P", "L", "R"):
            s1 = apply_primitive(t, op)
            s2 = apply_primitive(s1.target, op)
            # 1. Involutions: P^2 = L^2 = R^2 = id
            assert s2.target == t, f"{op}^2 failed on {t}"
            # 2. Parsimonious voice leading: exactly 1 pitch moves by 1 or 2 semitones
            assert len(t.pc_set & s1.target.pc_set) == 2
            assert abs(s1.delta) in (1, 2)
            assert (s1.moved_from + s1.delta) % 12 == s1.moved_to

    # 3. Classic cycle lengths
    c_maj = parse_chord("C")
    for pattern, expected_len in (("PL", 6), ("PR", 8), ("LR", 24)):
        cur = c_maj
        for step_idx in range(1, expected_len + 1):
            cur = apply_primitive(cur, pattern[(step_idx - 1) % 2]).target
            if step_idx < expected_len:
                assert cur != c_maj, f"{pattern} closed early at step {step_idx}"
        assert cur == c_maj, f"{pattern} did not close at step {expected_len}"

    # 4. Compound operators are involutions and match shortest-path lengths
    for comp in ("N", "S", "H"):
        res = apply_sequence(c_maj, comp)[-1].target
        back = apply_sequence(res, comp)[-1].target
        assert back == c_maj, f"Compound op {comp} is not an involution"
        assert len(shortest_path(c_maj, res)) == 3

    # 5. Lattice lifting consistency on full 24-step LR cycle
    lr_steps = apply_sequence(c_maj, "LR" * 12)
    lifted = lift_path(c_maj, lr_steps)
    for tri in lifted:
        assert {grid_pc(*v) for v in tri.vertices} == tri.triad.pc_set

    print("All invariants passed: 24 triads, involutions, 1-2 st moves, cycles (6/8/24), compound ops, and lattice lifting.")


def run_demos(out_dir):
    demos = build_demos()
    overview_panels = []

    for demo in demos:
        print_trace(demo.title, demo.start, demo.steps)
        png_path = render_progression_png(
            demo.title, demo.start, demo.steps, out_dir / f"{demo.slug}.png"
        )
        voicings = realize_voicings(demo.start, demo.steps)
        wav_path = synthesize_voicings(voicings, out_dir / f"{demo.slug}.wav")
        print(f"  -> Saved {png_path} and {wav_path}")
        overview_panels.append((demo.title, demo.start, demo.steps))

    overview_path = render_overview_png(overview_panels, out_dir / "tonnetz_overview.png")
    hex_demo = demos[0]
    gif_path = render_progression_gif(
        hex_demo.title, hex_demo.start, hex_demo.steps, out_dir / "hexatonic_flip.gif"
    )
    print(f"\nSaved README overview figure: {overview_path}")
    print(f"Saved animated Tonnetz GIF:   {gif_path}")


def main():
    parser = argparse.ArgumentParser(
        description="Neo-Riemannian Tonnetz Rewriting System (P/L/R + Stave + Audio)"
    )
    parser.add_argument("--verify", action="store_true", help="Verify Neo-Riemannian mathematical invariants")
    parser.add_argument("--demo", action="store_true", help="Run all 4 built-in demos (PNGs, GIF, WAVs)")
    parser.add_argument("--analyze", type=str, help='Chord progression to analyze, e.g. "C Am F Dm"')
    parser.add_argument(
        "--cycle", nargs=3, metavar=("START", "OPS", "STEPS"),
        help='Apply repeating ops from START for STEPS moves, e.g. --cycle C PL 6',
    )
    parser.add_argument("--png", type=Path, help="Export Tonnetz + stave figure to PNG")
    parser.add_argument("--gif", type=Path, help="Export animated Tonnetz + stave GIF")
    parser.add_argument("--wav", type=Path, help="Export parsimonious audio realization to WAV")
    parser.add_argument("--out-dir", type=Path, default=TONNETZ_DIR / "outputs", help="Output directory for --demo")

    args = parser.parse_args()

    if args.verify:
        run_verify()
        if not (args.demo or args.analyze or args.cycle):
            return

    if args.demo:
        run_demos(args.out_dir)
        return

    if args.analyze:
        chords = [parse_chord(tok) for tok in args.analyze.replace("->", " ").split()]
        if len(chords) < 2:
            parser.error("--analyze needs at least 2 chords.")
        start = chords[0]
        steps = analyze_progression(chords)
        title = " -> ".join(str(c) for c in chords)
    elif args.cycle:
        start_tok, ops_pattern, n_str = args.cycle
        start = parse_chord(start_tok)
        n_steps = int(n_str)
        # Repeat pattern until we have n_steps primitive ops
        repeated = (ops_pattern * (n_steps // max(len(ops_pattern), 1) + 2))[:n_steps]
        steps = apply_sequence(start, repeated)
        title = f"Cycle from {start}: {repeated}"
    else:
        parser.print_help()
        return

    print_trace(title, start, steps)
    if args.png:
        print(f"Saved PNG: {render_progression_png(title, start, steps, args.png)}")
    if args.gif:
        print(f"Saved GIF: {render_progression_gif(title, start, steps, args.gif)}")
    if args.wav:
        voicings = realize_voicings(start, steps)
        print(f"Saved WAV: {synthesize_voicings(voicings, args.wav)}")


if __name__ == "__main__":
    main()