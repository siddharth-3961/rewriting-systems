# Rewriting systems

<table>
  <tr>
    <td align="center" width="33%">
      <img src="graphs/outputs/foam_coarsening.gif" alt="2D foam coarsening via local T1 and T2 rewrites" width="100%">
      <br>
      <em><a href="graphs/README.md">graphs/</a>: 2D foam coarsening</em>
    </td>
    <td align="center" width="34%">
      <img src="abiogenesis/outputs/rewriting_micro_macro.gif" alt="Stochastic autocatalytic polymer reactor" width="100%">
      <br>
      <em><a href="abiogenesis/README.md">abiogenesis/</a>: host–parasite soup</em>
    </td>
    <td align="center" width="33%">
      <img src="tonnetz/outputs/hexatonic_flip.gif" alt="Hexatonic cycle on the Tonnetz" width="100%">
      <br>
      <em><a href="tonnetz/README.md">tonnetz/</a>: hexatonic P/L flips</em>
    </td>
  </tr>
</table>

Five small, self-contained projects built around one question: what happens if you write down a few local, mechanical rewrite rules and let them run? Depending on the folder, the answer is a crystal defect gliding across a lattice, a chemical soup that oscillates, a chord progression traced across the Tonnetz, a natural deduction proof, or a line of Virgil scanned into feet.

Each folder has its own explicit rules instead of relying on a generic rewriting framework, so you can follow how a local move leads to the large-scale result. The first three are visual and shown above. `logic/` and `scansion/` print text, so they are illustrated with sample output further down.

---

## Projects

| Folder | Domain | Local rewrite rule | What comes out |
| :--- | :--- | :--- | :--- |
| [`graphs/`](graphs/README.md) | Combinatorics and physics | Neighbourhood cloning, bond flips, Stone–Wales rotations, T1/T2 swaps, polymer cross-linking | Turán cliques, dislocation glide and annihilation, von Neumann–Mullins coarsening, sol–gel percolation |
| [`abiogenesis/`](abiogenesis/README.md) | Prebiotic chemistry | Stochastic ligation (`X + Y → XY`) and cleavage (`XY → X + Y`), with catalysis | Feast–famine regime shifts and autonomous Lotka–Volterra host–parasite limit cycles |
| [`tonnetz/`](tonnetz/README.md) | Music theory | Neo-Riemannian `P`, `L`, `R` triad flips on an unrolled $\mathbb{Z}^2$ lattice | Shortest voice-leading paths, Tonnetz plots and GIFs, treble-clef staves, `.wav` audio |
| [`logic/`](logic/README.md) | Formal logic | Goal-splitting and forward-chaining inference rules | Fitch-style proofs (classical or intuitionistic) or truth-table countermodels |
| [`scansion/`](scansion/README.md) | Classical languages | Unicode NFD phonological passes (elision, diphthongs, weight by position, synizesis) | Hexameter scansion, caesura detection, rewrite traces and hoverable HTML for Virgil and Homer |

---

## A closer look

### [`graphs/`](graphs/README.md): graph rewriting experiments

Four small experiments on networks that change only through local moves. `batteries.py` reduces any valid 8- or 13-battery testing graph to Turán's optimal cliques, using a dual form of Zykov symmetrisation. `defects.py` glides and annihilates 5–7 crystal dislocations and runs Stone–Wales rotations on a honeycomb sheet. `coarsening.py` coarsens a 2D soap froth on a torus. `sol_gel.py` cross-links diffusing polymer chains through the sol–gel percolation threshold.

### [`abiogenesis/`](abiogenesis/README.md): autocatalytic polymer chemistry

A Kauffman-style open chemostat, simulated exactly with the Gillespie algorithm as string rewriting over $\{A, B\}$, alongside Hordijk and Steel's `maxRAF` algorithm for finding autocatalytic sets. Strict atom conservation turns simple ligation and cleavage rules into ecology. Alternating droughts flip dominance between a fast generalist and a hardy specialist, and adding one selfish polymer (`AB + A → ABA`) produces self-sustained host–parasite oscillations under constant inflow.

### [`tonnetz/`](tonnetz/README.md): neo-Riemannian harmony

Chromatic triad progressions treated as words in three involutions, `P`, `L` and `R`. Each one moves a single note of a triad by a semitone or a tone and holds the other two fixed. On the Tonnetz each is a triangle flip across a shared edge, on the same kind of triangular lattice used in `graphs/`. The folder includes a shortest-path progression analyser, unrolled lattice plots, voice-leading staves and pure-Python `.wav` synthesis.

### [`logic/`](logic/README.md): Fitch-style natural deduction

A propositional prover using only the standard library, which treats inference rules as local rewrites of the proof state. It works backwards on open goals (`→I`, `¬I`, `∨E`, `RAA`) and forwards on derived facts (`MP`, `MT`, `DS`, `DeM`), then prunes unused lines to leave a clean Fitch-style proof. An `--intuitionistic` flag separates constructive from classical theorems, and invalid arguments get a truth-table countermodel. Below is Peirce's law, which needs `RAA` and so only holds classically:

```text
 1 │ │ (P → Q) → P       Assump
   │ ├────────────────
 2 │ │ │ ¬P              Assump
   │ │ ├──────────────
 3 │ │ │ │ P             Assump
   │ │ │ ├────────────
 4 │ │ │ │ ⊥             ¬E 3, 2
 5 │ │ │ │ Q             ⊥E 4
 6 │ │ │ P → Q           →I 3-5
 7 │ │ │ P               MP 1, 6
 8 │ │ │ ⊥               ¬E 7, 2
 9 │ │ P                 RAA 2-8
10 │ ((P → Q) → P) → P   →I 1-9
```

### [`scansion/`](scansion/README.md): classical dactylic hexameter

Scans macronized Latin (Virgil) and polytonic Homeric Greek (Homer) without a morphological dictionary. Each language runs a short pipeline of local phonological rewrites over Unicode NFD segments, marking syllables heavy (`¯`), light (`˘`) or ambiguous (`?`). A shared backtracking matcher then fits the six feet, resolves *muta cum liquida* and epic correption, and marks the main caesura. Below is *Aeneid* 2.663, where `S` is a spondee, `D` a dactyl and `X` the free final syllable:

```text
¯     ¯     |   ¯    ˘  ˘  |   ¯   || ¯  |  ¯      ¯     |  ¯    ˘  ˘  | ¯  ×
nā-t(um) an | t(e) ō-ra pa | tris, || pa | trem qu(ī) ob | trun-cat ad | ā-rās
Pattern: S D S S D X  |  Caesura: penthemimeral (foot 3)
```

---

## Usage

Each project runs from inside its own folder and needs Python 3.10+. There is no root `requirements.txt`, so install dependencies only for the folders you want. `logic/` and `scansion/` use only the standard library, so they run with nothing installed. `python fitch.py --demo` is the quickest way to see something working.

```bash
# graphs: all PNGs and GIFs into graphs/outputs/
(cd graphs && pip install -r requirements.txt && python make_figures.py --seed 42)

# abiogenesis: PNGs and a GIF into abiogenesis/outputs/
(cd abiogenesis && pip install -r requirements.txt && python run.py)

# tonnetz: checks invariants, then builds PNGs, a GIF and WAVs in tonnetz/outputs/
(cd tonnetz && pip install -r requirements.txt && python tonnetz.py --demo)

# logic: Fitch prover (standard library only)
(cd logic && python fitch.py --demo)

# scansion: Latin and Homeric Greek hexameter (standard library only)
(cd scansion && python scan.py --demo)
```

Each folder's own `README.md` has the full command-line options, custom inputs, the maths and the known limitations.

---

## Future work

- **Term rewriting (`rewriting/`):** a small computer algebra system covering simplification, Peano arithmetic and symbolic differentiation, written in both Python and Haskell and starting from a shunting-yard parser.
- **Protocells in `abiogenesis/`:** run the host–parasite chemistry inside dividing compartments, to see whether membranes suppress molecular free-riders.
- **Browser demos:** clickable triangle flips with WebAudio for `tonnetz/`, and step-by-step Fitch proof checking for `logic/`.