"""Regenerate all PNG figures and GIFs for graphs/.

Usage (from inside graphs/):
    python make_figures.py
    python make_figures.py --only defects
"""

from __future__ import annotations

import argparse
import time

from batteries import run_all_batteries
from coarsening import run_all_coarsening
from defects import run_all_defects
from sol_gel import run_all_sol_gel

SECTIONS = {
    "batteries": ("Section 1: Battery problem (reductive rewriting)", run_all_batteries),
    "defects": ("Section 2: Dislocations & Stone-Wales defects", run_all_defects),
    "coarsening": ("Section 3: 2D foam / grain coarsening", run_all_coarsening),
    "sol_gel": ("Section 4: Polymer sol-gel transition", run_all_sol_gel),
}


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate all figures and GIFs for graphs/.")
    parser.add_argument(
        "--only",
        choices=list(SECTIONS.keys()),
        help="Run only one section instead of all four.",
    )
    parser.add_argument("--seed", type=int, default=42, help="Random seed for stochastic scripts (default: 42).")
    args = parser.parse_args()

    seeded = {"batteries", "coarsening", "sol_gel"}
    keys = [args.only] if args.only else list(SECTIONS.keys())
    t0 = time.perf_counter()

    for key in keys:
        title, runner = SECTIONS[key]
        print(f"\n{'=' * 60}\n{title}\n{'=' * 60}")
        s0 = time.perf_counter()
        if key in seeded:
            runner(seed=args.seed)
        else:
            runner()
        print(f"Done in {time.perf_counter() - s0:.1f}s")

    print(f"\nAll requested figures saved to graphs/outputs/ ({time.perf_counter() - t0:.1f}s total).")


if __name__ == "__main__":
    main()