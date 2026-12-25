"""
Neo-Riemannian triadic rewriting engine on Z_12.

Represents the 24 major/minor triads, implements the three local rewrite rules
(P, L, R) plus compound operations (N, S, H), finds shortest parsimonious paths,
and tracks concrete MIDI voicings so common tones stay fixed in register.
"""

import heapq
import re

# Pitch-class display spellings (minimal-accidental default: flats for black keys except F#)
PC_NAMES_FLAT = ["C", "Db", "D", "Eb", "E", "F", "Gb", "G", "Ab", "A", "Bb", "B"]
PC_NAMES_SHARP = ["C", "C#", "D", "D#", "E", "F", "F#", "G", "G#", "A", "A#", "B"]

# Friendly default spelling for triad roots (avoids clunky keys like G# major or Gb minor)
DEFAULT_MAJOR_NAMES = ["C", "Db", "D", "Eb", "E", "F", "F#", "G", "Ab", "A", "Bb", "B"]
DEFAULT_MINOR_NAMES = ["C", "C#", "D", "Eb", "E", "F", "F#", "G", "G#", "A", "Bb", "B"]

NOTE_TO_PC = {
    "C": 0, "B#": 0,
    "C#": 1, "DB": 1,
    "D": 2,
    "D#": 3, "EB": 3,
    "E": 4, "FB": 4,
    "F": 5, "E#": 5,
    "F#": 6, "GB": 6,
    "G": 7,
    "G#": 8, "AB": 8,
    "A": 9,
    "A#": 10, "BB": 10,
    "B": 11, "CB": 11,
}

# Compound Neo-Riemannian operations as left-to-right compositions of P, L, R
COMPOUND_OPS = {
    "N": "RLP",  # Nebenverwandt: C <-> Fm
    "S": "LPR",  # Slide:         C <-> C#m (shares the third)
    "H": "LPL",  # Hexatonic pole: C <-> Abm (all 3 voices move by 1 semitone)
}


class Triad:
    """A major ('M') or minor ('m') triad in Z_12."""

    def __init__(self, root, quality):
        if not (0 <= root < 12):
            raise ValueError(f"Root must be in 0..11, got {root}")
        if quality not in ("M", "m"):
            raise ValueError(f"Quality must be 'M' or 'm', got {quality}")
        self.root = root
        self.quality = quality

    def __setattr__(self, name, value):
        if hasattr(self, name):
            raise AttributeError("Triad instances are immutable")
        object.__setattr__(self, name, value)

    def __eq__(self, other):
        return isinstance(other, Triad) and self.root == other.root and self.quality == other.quality

    def __hash__(self):
        return hash((self.root, self.quality))

    def __lt__(self, other):
        if not isinstance(other, Triad):
            return NotImplemented
        return (self.root, self.quality) < (other.root, other.quality)

    @property
    def pcs(self):
        """Pitch classes as (root, third, fifth) mod 12."""
        third = (self.root + (4 if self.quality == "M" else 3)) % 12
        fifth = (self.root + 7) % 12
        return (self.root, third, fifth)

    @property
    def pc_set(self):
        return frozenset(self.pcs)

    def name(self, use_sharps=None):
        if use_sharps is True:
            root_str = PC_NAMES_SHARP[self.root]
        elif use_sharps is False:
            root_str = PC_NAMES_FLAT[self.root]
        else:
            table = DEFAULT_MAJOR_NAMES if self.quality == "M" else DEFAULT_MINOR_NAMES
            root_str = table[self.root]
        return root_str if self.quality == "M" else f"{root_str}m"

    def __str__(self):
        return self.name()


class RewriteStep:
    """One primitive P, L, or R rewrite step with exact voice-leading metadata."""

    def __init__(self, op, source, target, moved_from, moved_to, delta, common_tones, is_waypoint=True):
        self.op = op
        self.source = source
        self.target = target
        self.moved_from = moved_from
        self.moved_to = moved_to
        self.delta = delta
        self.common_tones = common_tones
        self.is_waypoint = is_waypoint

    def __setattr__(self, name, value):
        if hasattr(self, name):
            raise AttributeError("RewriteStep instances are immutable")
        object.__setattr__(self, name, value)

    def __eq__(self, other):
        return isinstance(other, RewriteStep) and (
            self.op,
            self.source,
            self.target,
            self.moved_from,
            self.moved_to,
            self.delta,
            self.common_tones,
            self.is_waypoint,
        ) == (
            other.op,
            other.source,
            other.target,
            other.moved_from,
            other.moved_to,
            other.delta,
            other.common_tones,
            other.is_waypoint,
        )

    def __hash__(self):
        return hash((
            self.op,
            self.source,
            self.target,
            self.moved_from,
            self.moved_to,
            self.delta,
            self.common_tones,
            self.is_waypoint,
        ))

    def describe(self):
        sign = "+" if self.delta > 0 else ""
        src_note = PC_NAMES_FLAT[self.moved_from]
        dst_note = PC_NAMES_FLAT[self.moved_to]
        held = ", ".join(PC_NAMES_FLAT[p] for p in self.common_tones)
        return (
            f"{str(self.source):<4} --[{self.op}]--> {str(self.target):<4} | "
            f"{src_note:<2} -> {dst_note:<2} ({sign}{self.delta} st)  "
            f"[held: {held}]"
        )


def all_triads():
    """Return all 24 major and minor triads."""
    return [Triad(r, q) for r in range(12) for q in ("M", "m")]


def parse_chord(token):
    """
    Parse flexible chord shorthand: C, Cm, C#, Db, F#m, Bbmin, Emaj, etc.
    """
    raw = token.strip()
    m = re.fullmatch(r"([A-Ga-g])([#b]?)(maj|min|m|M)?", raw, flags=re.IGNORECASE)
    if not m:
        raise ValueError(f"Could not parse chord '{token}'. Examples: C, Cm, F#m, Bb, Eb.")

    letter, accidental, qual_raw = m.group(1).upper(), m.group(2), m.group(3) or ""
    pc = NOTE_TO_PC[letter + accidental.upper()]

    # Distinguish lowercase 'm' / 'min' from uppercase 'M' / 'maj'
    if qual_raw == "M" or qual_raw.lower() == "maj" or qual_raw == "":
        quality = "M"
    elif qual_raw.lower() in ("m", "min"):
        quality = "m"
    else:
        raise ValueError(f"Unsupported chord quality '{qual_raw}' in '{token}'.")

    return Triad(pc, quality)


def apply_primitive(triad, op):
    """
    Apply a single Neo-Riemannian involution (P, L, or R) to a triad.
    Every primitive holds two pitch classes fixed and moves the third by 1 or 2 semitones.
    """
    op = op.upper()
    r, third, fifth = triad.pcs

    if op == "P":
        # Parallel: swap mode, move the third by ±1 semitone
        if triad.quality == "M":
            target = Triad(r, "m")
            return RewriteStep("P", triad, target, third, (third - 1) % 12, -1, (r, fifth))
        target = Triad(r, "M")
        return RewriteStep("P", triad, target, third, (third + 1) % 12, +1, (r, fifth))

    if op == "L":
        # Leading-tone exchange: move root down 1 st (major) or fifth up 1 st (minor)
        if triad.quality == "M":
            target = Triad((r + 4) % 12, "m")
            return RewriteStep("L", triad, target, r, (r - 1) % 12, -1, (third, fifth))
        target = Triad((r - 4) % 12, "M")
        return RewriteStep("L", triad, target, fifth, (fifth + 1) % 12, +1, (r, third))

    if op == "R":
        # Relative: move fifth up 2 st (major) or root down 2 st (minor)
        if triad.quality == "M":
            target = Triad((r - 3) % 12, "m")
            return RewriteStep("R", triad, target, fifth, (fifth + 2) % 12, +2, (r, third))
        target = Triad((r + 3) % 12, "M")
        return RewriteStep("R", triad, target, r, (r - 2) % 12, -2, (third, fifth))

    raise ValueError(f"Unknown primitive operator '{op}'. Use P, L, or R.")


def expand_ops(op_string):
    """Expand compound operators (N, S, H) into primitive P, L, R sequences."""
    out = []
    for ch in op_string.upper().replace(" ", "").replace("-", ""):
        if ch in ("P", "L", "R"):
            out.append(ch)
        elif ch in COMPOUND_OPS:
            out.append(COMPOUND_OPS[ch])
        else:
            raise ValueError(f"Unknown operator '{ch}'. Supported: P, L, R, N, S, H.")
    return "".join(out)


def apply_sequence(start, op_string):
    """Apply a sequence of P/L/R/N/S/H operators left-to-right."""
    primitives = expand_ops(op_string)
    steps = []
    current = start
    for op in primitives:
        step = apply_primitive(current, op)
        steps.append(step)
        current = step.target
    return steps


def shortest_path(start, target):
    """
    Find the shortest P/L/R rewrite path from `start` to `target`.

    Minimizes:
      1. Number of P/L/R steps (graph distance),
      2. Total semitone displacement (preferring 1-semitone P/L over 2-semitone R),
      3. Deterministic lexicographic order ('P' < 'L' < 'R') for reproducible output.
    """
    if start == target:
        return []

    op_rank = {"P": 0, "L": 1, "R": 2}
    # Priority queue items: (num_steps, total_semitones, rank_tuple, triad, path)
    pq = [
        (0, 0, (), start, [])
    ]
    best_cost = {start: (0, 0, ())}

    while pq:
        n_steps, semitones, ranks, curr, path = heapq.heappop(pq)
        if curr == target:
            return path
        if (n_steps, semitones, ranks) > best_cost[curr]:
            continue

        for op in ("P", "L", "R"):
            step = apply_primitive(curr, op)
            cost = (n_steps + 1, semitones + abs(step.delta), ranks + (op_rank[op],))
            nxt = step.target
            if nxt not in best_cost or cost < best_cost[nxt]:
                best_cost[nxt] = cost
                heapq.heappush(pq, (cost[0], cost[1], cost[2], nxt, path + [step]))

    raise RuntimeError(f"Unreachable triad {target} from {start} (should never happen).")


def analyze_progression(chords):
    """
    Compute the concatenated shortest P/L/R rewrite trace across a chord sequence.
    Intermediate bridge chords (when consecutive chords are >1 step apart) are flagged
    with `is_waypoint=False` so plots and logs can distinguish them.
    """
    if len(chords) < 2:
        return []

    all_steps = []
    for src, dst in zip(chords[:-1], chords[1:]):
        segment = shortest_path(src, dst)
        for i, step in enumerate(segment):
            all_steps.append(
                RewriteStep(
                    op=step.op,
                    source=step.source,
                    target=step.target,
                    moved_from=step.moved_from,
                    moved_to=step.moved_to,
                    delta=step.delta,
                    common_tones=step.common_tones,
                    is_waypoint=(i == len(segment) - 1),
                )
            )
    return all_steps


def realize_voicings(start, steps):
    """
    Realize concrete MIDI voicings (sorted low-to-high) that honor parsimonious voice
    leading: the two common tones stay at their exact MIDI pitches while only the
    single moving voice shifts by ±1 or ±2 semitones.

    If a long cycle drifts outside a comfortable treble-stave range (G3..G5), the
    voicing gently recenters by an octave.
    """
    # Place the initial triad in close position around middle C (C4 = MIDI 60)
    r = start.root
    base_root = 60 + r if r <= 6 else 48 + r  # keeps initial root in F#3..F#4
    third = base_root + (4 if start.quality == "M" else 3)
    fifth = base_root + 7
    current = [base_root, third, fifth]
    voicings = [tuple(sorted(current))]

    for step in steps:
        # Locate the voice carrying `step.moved_from` and shift it by `step.delta`
        idx = next(i for i, midi in enumerate(current) if midi % 12 == step.moved_from)
        current[idx] += step.delta

        # Keep comfortably readable on a treble stave (avoid drifting off the page)
        mean_midi = sum(current) / 3.0
        if mean_midi < 59:
            current = [m + 12 for m in current]
        elif mean_midi > 74:
            current = [m - 12 for m in current]

        voicings.append(tuple(sorted(current)))

    return voicings