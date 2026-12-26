# `tonnetz/`: neo-Riemannian harmony as a local rewriting system

This project treats chord progressions as strings of three rewrite rules (`P`, `L`, `R`) acting on the 24 major and minor triads, and draws them on the Tonnetz with matching voice-leading staves and audio.

![Neo-Riemannian Tonnetz Overview](outputs/tonnetz_overview.png)

---

## Background

Functional harmony describes a chord by its role relative to a tonic (tonic, predominant, dominant), measures distance with Roman numerals, and modulates through chords shared between closely related keys. A lot of 19th-century music (Schubert, Liszt, Wagner, and later film composers like John Williams and Howard Shore) uses triadic progressions that sound smooth without any tonic–dominant pull. Examples are **C major** → **E major** → **A♭ major** → **C major**, which divides the octave into equal major thirds, and Wagner's *Tarnhelm* motif, which moves from **G♯ minor** to **E minor**. Roman numerals don't explain these well: there's no V–I cadence, and the keys are far apart on the circle of fifths.

Neo-Riemannian theory (from Hugo Riemann's 19th-century work, formalised in the 1990s by David Lewin, Richard Cohn and others) asks a different question:

> How cheaply can one triad be turned into another by moving a single voice?

### `P`, `L` and `R`

A triad has three pitch classes. Keep two of them as common tones and move the third by a semitone or a tone, and there are exactly three ways to land on another major or minor triad. These are the three rewrite rules:

| Rule | Name | What Moves | Semitone Shift | Major → Minor | Minor → Major |
| :--- | :--- | :--- | :---: | :--- | :--- |
| **P** | **Parallel** | The 3rd shifts by a semitone | $\pm 1$ | `C` (`C–E–G`) → `Cm` (`C–E♭–G`) | `Cm` → `C` |
| **L** | **Leading-tone exchange** | Major root falls a semitone / minor 5th rises a semitone | $\pm 1$ | `C` (`C–E–G`) → `Em` (`B–E–G`) | `Em` → `C` |
| **R** | **Relative** | Major 5th rises a tone / minor root falls a tone | $\pm 2$ | `C` (`C–E–G`) → `Am` (`C–E–A`) | `Am` → `C` |

Some properties that make these behave like a proper rewriting system:

1. Each rule is an involution. Applying the same rule twice gets you back where you started ($P^2 = L^2 = R^2 = \text{id}$), and each rule flips the mode (major ↔ minor).
2. Famous chromatic moves are short words in `P`, `L` and `R`:
   - **N** (*Nebenverwandt*, `RLP`): a major triad to its minor subdominant (`C` ↔ `Fm`).
   - **S** (*Slide*, `LPR`): two triads that share only their third (`C` ↔ `C♯m`, both containing `E`).
   - **H** (*Hexatonic Pole*, `LPL`): two triads with no common tones, where all three voices move by a semitone (`C` ↔ `A♭m`: `C→C♭/B`, `E→E♭`, `G→A♭`). It shows up in a lot of eerie moments in Wagner and film scores.
3. Alternating two rules gives closed cycles:
   - **`PL`** (hexatonic, length 6): `C → Cm → A♭ → A♭m → E → Em → C`. Every step moves one note by one semitone, and the cycle divides the octave into three major thirds.
   - **`PR`** (octatonic, length 8): `C → Cm → E♭ → E♭m → G♭ → F♯m → A → Am → C`. This divides the octave into four minor thirds.
   - **`LR`** (length 24): visits all 24 major and minor triads in one chain. The Scherzo of Beethoven's 9th Symphony runs this `R–L–R–L` track for 19 bars.

---

## The Tonnetz

The Tonnetz (*tone-network*, first sketched by Euler in 1739) puts the 12 pitch classes on a triangular lattice:

- right: up a perfect fifth ($+7$ semitones)
- up-right: up a major third ($+4$ semitones)
- down-right: up a minor third ($+3$ semitones)

Every major triad is an upward-pointing triangle and every minor triad is a downward-pointing one. Applying `P`, `L` or `R` flips the triangle across one of its three edges, and the two vertices of that edge are the two held common tones.

![Animated Hexatonic Cycle on the Tonnetz](outputs/hexatonic_flip.gif)

### Unrolling the torus

Pitch classes wrap modulo 12 (three major thirds, four minor thirds or twelve fifths all land back on the same pitch class), so the real Tonnetz is a torus. If you draw it on a fixed 12-node rectangle, any progression that crosses an edge has to jump across the plot and the lines get tangled.

Instead, `lattice.py` lifts each progression onto the infinite plane ($\mathbb{Z}^2$) by reflecting across the shared edge:

$$v_{\text{new}} = v_{\text{fixed}, 1} + v_{\text{fixed}, 2} - v_{\text{old}}$$

Each step lands on an adjacent triangle with no wrapping. When a closed cycle like `PLPLPL` returns to C major, it lands on a translated copy of `C` labelled `C (mod 12)`, which shows how equal temperament folds the infinite plane into a torus.

---

## Demos

`python tonnetz.py --demo` makes four demos. Each one is a PNG with the Tonnetz next to a treble-clef voice-leading stave, plus a `.wav` written in pure Python. On the stave, dashed grey ties follow the held common tones, and red noteheads and lines show the single moving voice.

| Demo | Transformation Pattern | Visual (Tonnetz + Stave) | Audio |
| :--- | :--- | :--- | :--- |
| **Hexatonic Cycle** | `PLPLPL` (6 steps, 1 st each) | [View PNG](outputs/hexatonic_pl.png) · [Animated GIF](outputs/hexatonic_flip.gif) | [Download WAV](outputs/hexatonic_pl.wav) |
| **Octatonic Cycle** | `PRPRPRPR` (8 steps) | [View PNG](outputs/octatonic_pr.png) | [Download WAV](outputs/octatonic_pr.wav) |
| **Beethoven 9th Scherzo** | `RLRLRLR` descent | [View PNG](outputs/beethoven_9th.png) | [Download WAV](outputs/beethoven_9th.wav) |
| **Tarnhelm & Mediants** | `LP`, `L`, and Hexatonic Pole `H` (`LPL`) | [View PNG](outputs/tarnhelm_mediants.png) | [Download WAV](outputs/tarnhelm_mediants.wav) |

![Beethoven 9th Scherzo Tonnetz and Stave](outputs/beethoven_9th.png)

---

## Usage

```bash
cd tonnetz
pip install -r requirements.txt

# 1. Verify mathematical invariants (involutions, 1-2 st moves, cycle orders 6/8/24)
python tonnetz.py --verify

# 2. Generate all 4 built-in demos (PNGs, 2x2 overview, GIF, and WAVs)
python tonnetz.py --demo

# 3. Analyze any custom chord progression (shortest P/L/R path + voice-leading trace)
python tonnetz.py --analyze "C E Ab C" --png outputs/mediants.png --wav outputs/mediants.wav

# 4. Animate any repeating operator cycle
python tonnetz.py --cycle C PR 8 --gif outputs/octatonic.gif
```

### Example output

`python tonnetz.py --analyze "C E Ab C"` finds the shortest `P`/`L`/`R` path between each consecutive pair of chords, breaking ties by the smallest total semitone movement. A `*` marks an intermediate bridge triad.

```text
=== C -> E -> Ab -> C ===
Start: C | Path: LPLPLP (6 steps, 6 total semitones)
   1. C    --[L]--> Em   | C  -> B  (-1 st)  [held: E, G] *
   2. Em   --[P]--> E    | G  -> Ab (+1 st)  [held: E, B]
   3. E    --[L]--> Abm  | E  -> Eb (-1 st)  [held: Ab, B] *
   4. Abm  --[P]--> Ab   | B  -> C  (+1 st)  [held: Ab, Eb]
   5. Ab   --[L]--> Cm   | Ab -> G  (-1 st)  [held: C, Eb] *
   6. Cm   --[P]--> C    | Eb -> E  (+1 st)  [held: C, G]
```

---

## Limitations

- Triads only: the 24 major and minor triads in 12-tone equal temperament. No seventh chords, diminished or augmented triads, or inversions.
- Enharmonic spelling: pitch classes are computed modulo 12 and spelled from a fixed lookup table with minimal accidentals, not respelled according to key, so `G♯` may show up as `A♭` on the stave.
- No functional analysis: it measures voice-leading distance, not Roman-numeral tonal syntax.

## Future work

- Seventh chords and Cube Dance: augmented triads as bridges between the four hexatonic systems (Douthett and Steinbach's *Cube Dance*), and parsimonious voice leading for dominant and half-diminished sevenths (*Power Towers*).
- A browser version: an HTML/JS Tonnetz where clicking a triangle's edge does a `P`, `L` or `R` flip with live WebAudio playback.