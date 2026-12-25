"""
Curated Neo-Riemannian demonstrations for the `--demo` CLI flag.
"""

from theory import RewriteStep, Triad, analyze_progression, apply_sequence, parse_chord


class DemoSpec:
    def __init__(self, slug, title, description, start, steps):
        object.__setattr__(self, "slug", slug)
        object.__setattr__(self, "title", title)
        object.__setattr__(self, "description", description)
        object.__setattr__(self, "start", start)
        object.__setattr__(self, "steps", steps)

    def __setattr__(self, name, value):
        if hasattr(self, name):
            raise AttributeError("DemoSpec instances are immutable")
        object.__setattr__(self, name, value)

    def __eq__(self, other):
        return isinstance(other, DemoSpec) and (
            self.slug,
            self.title,
            self.description,
            self.start,
            self.steps,
        ) == (
            other.slug,
            other.title,
            other.description,
            other.start,
            other.steps,
        )

    def __hash__(self):
        return hash((self.slug, self.title, self.description, self.start, tuple(self.steps)))


def build_demos():
    """Return 4 recognizable progressions and cycles spanning P, L, R, and H."""
    # 1. Maximally smooth 6-step hexatonic loop (1 semitone per step)
    hex_start = parse_chord("C")
    hex_steps = apply_sequence(hex_start, "PLPLPL")

    # 2. 8-step octatonic loop (alternating 1 and 2 semitones)
    oct_start = parse_chord("C")
    oct_steps = apply_sequence(oct_start, "PRPRPRPR")

    # 3. Beethoven's 9th Symphony, Scherzo (famous RL-alternating descent)
    beet_chords = [parse_chord(c) for c in ("C", "Am", "F", "Dm", "Bb", "Gm", "Eb", "Cm")]
    beet_steps = analyze_progression(beet_chords)

    # 4. Wagner's Tarnhelm & Chromatic Mediants (LP, L, and Hexatonic Pole H = LPL)
    tarn_chords = [parse_chord(c) for c in ("G#m", "Em", "G#m", "E", "C", "Abm")]
    tarn_steps = analyze_progression(tarn_chords)

    return [
        DemoSpec(
            slug="hexatonic_pl",
            title="Hexatonic Cycle (PL × 3)",
            description="6-step maximally smooth loop: every single move shifts 1 voice by 1 semitone.",
            start=hex_start,
            steps=hex_steps,
        ),
        DemoSpec(
            slug="octatonic_pr",
            title="Octatonic Cycle (PR × 4)",
            description="8-step loop cycling minor thirds (C -> Eb -> Gb -> A -> C).",
            start=oct_start,
            steps=oct_steps,
        ),
        DemoSpec(
            slug="beethoven_9th",
            title="Beethoven 9th Scherzo (RL Chain)",
            description="Iconic alternating R-L descent walking straight across the Tonnetz.",
            start=beet_chords[0],
            steps=beet_steps,
        ),
        DemoSpec(
            slug="tarnhelm_mediants",
            title="Tarnhelm & Chromatic Mediants",
            description="Uncanny chromatic mediants ending on a C -> Abm Hexatonic Pole (H = LPL).",
            start=tarn_chords[0],
            steps=tarn_steps,
        ),
    ]