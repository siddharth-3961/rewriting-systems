import argparse
import sys

from formulae import find_countermodel
from parser import ParseError, parse_formula, parse_sequent
from prover import Step, Subproof, prove


RULE_ASCII = {
    "∧I": "&I",
    "∧E": "&E",
    "∨I": "|I",
    "∨E": "|E",
    "→I": "->I",
    "↔I": "<->I",
    "↔E": "<->E",
    "¬I": "~I",
    "¬E": "~E",
    "⊥E": "_|_E",
}

def _assign_numbers(proof):
    """Assign 1-based line numbers to every Step and (start, end) spans to every Subproof."""
    step_num = {}
    sub_span = {}
    counter = [0]

    def next_num(step):
        counter[0] += 1
        step_num[id(step)] = counter[0]
        return counter[0]

    def walk(items):
        for item in items:
            if isinstance(item, Step):
                next_num(item)
            elif isinstance(item, Subproof):
                start = next_num(item.assumption)
                walk(item.items)
                end = counter[0]
                sub_span[id(item)] = (start, end)

    for p in proof.premises:
        next_num(p)
    walk(proof.items)
    return step_num, sub_span, counter[0]


def _format_refs(refs, step_num, sub_span, dash="-"):
    parts = []
    for ref in refs:
        if isinstance(ref, Step):
            parts.append(str(step_num[id(ref)]))
        elif isinstance(ref, Subproof):
            start, end = sub_span[id(ref)]
            parts.append("%d%s%d" % (start, dash, end))
    return ", ".join(parts)


def render_terminal(proof, unicode=True):
    step_num, sub_span, total = _assign_numbers(proof)
    num_w = max(2, len(str(total)))

    bar = "│" if unicode else "|"
    tee = "├" if unicode else "+"
    horiz = "─" if unicode else "-"

    rows = []

    def add_step(step, depth):
        prefix = (bar + " ") * depth
        expr = step.formula.pretty(unicode)
        rule = step.rule if unicode else RULE_ASCII.get(step.rule, step.rule)
        refs = _format_refs(step.refs, step_num, sub_span, dash="-")
        just = "%s %s" % (rule, refs) if refs else rule
        rows.append((step_num[id(step)], prefix + expr, just))

    def add_bar(depth):
        prefix = (bar + " ") * (depth - 1) + tee
        rows.append((None, prefix, None))

    def walk(items, depth):
        for item in items:
            if isinstance(item, Step):
                add_step(item, depth)
            elif isinstance(item, Subproof):
                add_step(item.assumption, depth + 1)
                add_bar(depth + 1)
                walk(item.items, depth + 1)

    for p in proof.premises:
        add_step(p, 1)
    if proof.premises:
        add_bar(1)
    walk(proof.items, 1)

    max_left = max(len(left) for _, left, _ in rows) + 3
    lines = []
    for num, left, just in rows:
        if num is None:
            pad_len = max(4, max_left - len(left) - 2)
            lines.append("%s %s%s" % (" " * num_w, left, horiz * pad_len))
        else:
            lines.append("%*d %s%s" % (num_w, num, left.ljust(max_left), just))
    return "\n".join(lines)


DEMOS = [
    ("Constructive: Contraposition", "(P -> Q) -> (~Q -> ~P)", False),
    ("Constructive: Disjunctive Syllogism + Modus Tollens", "P | Q, Q -> R, ~R |- P", False),
    ("Classical-only: Law of Excluded Middle (LEM)", "P | ~P", True),
    ("Classical-only: Peirce's Law", "((P -> Q) -> P) -> P", True),
    ("Invalid: Affirming the Consequent", "P -> Q, Q |- P", False),
]


def solve_and_print(premises, conclusion, classical=True, unicode=True):
    cm = find_countermodel(premises, conclusion)
    if cm is not None:
        assign = ", ".join("%s = %s" % (k, "T" if v else "F") for k, v in cm.items())
        print("INVALID — Countermodel: %s" % assign)
        return

    proof = prove(premises, conclusion, classical=classical)
    if proof is None:
        if not classical:
            print("NOT PROVABLE IN INTUITIONISTIC LOGIC (classically valid, no Boolean countermodel).")
        else:
            print("Classically valid, but no proof found within the search depth limit.")
        return

    print(render_terminal(proof, unicode=unicode))


def run_demos(unicode=True):
    for title, seq, show_intuitionistic_contrast in DEMOS:
        print("=== %s ===" % title)
        print("Sequent: %s" % seq)
        premises, conclusion = parse_sequent(seq)
        if show_intuitionistic_contrast:
            print("[Intuitionistic mode]")
            solve_and_print(premises, conclusion, classical=False, unicode=unicode)
            print("[Classical mode]")
            solve_and_print(premises, conclusion, classical=True, unicode=unicode)
        else:
            solve_and_print(premises, conclusion, classical=True, unicode=unicode)
        print()


def main():
    ap = argparse.ArgumentParser(
        description="Fitch-style natural deduction prover for propositional logic."
    )
    ap.add_argument(
        "sequent",
        nargs="?",
        help='Argument to prove, e.g. "P -> Q, P |- Q" or theorem "P | ~P".',
    )
    ap.add_argument("-p", "--premise", action="append", default=[], help="Add a premise formula.")
    ap.add_argument("-c", "--conclusion", help="Target conclusion formula.")
    ap.add_argument(
        "-i",
        "--intuitionistic",
        action="store_true",
        help="Disable classical rules (DNE, RAA, classical De Morgan).",
    )
    ap.add_argument("--ascii", action="store_true", help="Use ASCII symbols instead of Unicode.")
    ap.add_argument("--demo", action="store_true", help="Run built-in demo theorems and puzzles.")
    args = ap.parse_args()

    unicode = not args.ascii

    if args.demo:
        run_demos(unicode=unicode)
        return

    try:
        if args.conclusion:
            premises = [parse_formula(p) for p in args.premise]
            conclusion = parse_formula(args.conclusion)
        elif args.sequent:
            premises, conclusion = parse_sequent(args.sequent)
        else:
            ap.print_help()
            sys.exit(1)
    except ParseError as err:
        print("Parse error: %s" % err, file=sys.stderr)
        sys.exit(1)

    solve_and_print(
        premises,
        conclusion,
        classical=not args.intuitionistic,
        unicode=unicode,
    )


if __name__ == "__main__":
    main()