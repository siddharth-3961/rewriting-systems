# `scansion/`: classical dactylic hexameter via local rewrite rules

Scans dactylic hexameter for macronized Latin (Virgil) and polytonic Homeric Greek (Homer). Each language has a short pipeline of local rewrite rules that turns raw text into syllables with weights, and a single shared matcher then fits those syllables to the hexameter. It uses no morphological dictionary and nothing outside the standard library.

**[View the rendered Virgil & Homer demo sheet](https://siddharth-3961.github.io/rewriting-systems/scansion.html)** — generated directly by `--html`, with book-style aligned marks, hover tooltips, and collapsible rewrite traces for each line.

## Usage

Requires Python 3.8+ (standard library only, no install step). Run commands from the repo root.

Run the built-in 11-line Virgil and Homer demo:

```bash
python scansion/scan.py --demo
```

Scan a single line (language is auto-detected from the script):

```bash
python scansion/scan.py "Arma virumque canō, Trōiae quī prīmus ab ōrīs"
python scansion/scan.py "Μῆνιν ἄειδε, θεά, Πηληϊάδεω Ἀχιλῆος"
```

Inspect the step-by-step rewrite passes and per-syllable weight ledger:

```bash
python scansion/scan.py --trace "nātum ante ōra patris, patrem quī obtruncat ad ārās"
```

Generate a standalone HTML scansion sheet:

```bash
python scansion/scan.py --demo --html docs/scansion.html
```

**Input tips:**
- **Latin:** use standard Unicode macrons (`ā, ē, ī, ō, ū, ȳ`), or type ASCII underscores instead (`a_` → `ā`), e.g. `"Arma virumque cano_, Tro_iae qui_ pri_mus ab o_ri_s"`.
- **Greek:** paste standard polytonic Unicode directly (e.g. from Perseus or Wikipedia). Unmarked `α, ι, υ` don't need macrons—the matcher resolves them from the meter.

**CLI flags:**

| Flag | What it does |
| :--- | :--- |
| `--demo` | Scan the built-in 11-line Virgil & Homer corpus |
| `--trace` | Print every local rewrite pass and the per-syllable weight ledger |
| `--all` | Show all valid parses when a line is metrically ambiguous |
| `--lang {auto,latin,greek}` | Override automatic language detection |
| `--ascii` | Use `- / u / x` instead of `¯ / ˘ / ×` (handy if your terminal font clips macrons) |
| `--html FILE` | Write a self-contained HTML scansion page to `FILE` |

## Example output

### *Aeneid* 2.663: elision and *muta cum liquida*

In this line `patris` scans with a light first syllable and `patrem` with a heavy one. The Latin pipeline marks both as `?` (`muta cum liquida: t+r`), and the hexameter matcher resolves them in opposite directions:

```text
=== Virgil, Aeneid 2.663 (muta cum liquida) ===
¯        ¯  |      ¯ ˘  ˘  |   ¯   || ¯  |  ¯         ¯  |  ¯    ˘  ˘  | ¯  × 
nā-t(um) an | t(e) ō-ra pa | tris, || pa | trem qu(ī) ob | trun-cat ad | ā-rās
Pattern: S D S S D X  |  Caesura: penthemimeral (foot 3)

--- Rewrite Trace ---
1. [tokenize] Decompose Unicode macrons & classify V/C
     n[ā]t[u]m [a]nt[e] [ō]r[a] p[a]tr[i]s p[a]tr[e]m q[u][ī] [o]btr[u]nc[a]t [a]d [ā]r[ā]s
2. [labiovelar] Merged 1 qu/gu cluster(s)
     n[ā]t[u]m [a]nt[e] [ō]r[a] p[a]tr[i]s p[a]tr[e]m qu[ī] [o]btr[u]nc[a]t [a]d [ā]r[ā]s
3. [elision] Elided: (um) before ante, (e) before ōra, (ī) before obtruncat
     n[ā]t(um) [a]nt(e) [ō]r[a] p[a]tr[i]s p[a]tr[e]m qu(ī) [o]btr[u]nc[a]t [a]d [ā]r[ā]s
4. [syllabify] Produced 14 syllables
     nā(¯) t(um) an(¯) t(e) ō(¯) ra(˘) pa(?) tris(¯) pa(?) trem(¯) qu(ī) ob(¯) trun(¯) cat(˘) ad(˘) ā(¯) rās(¯)
```

### *Iliad* 1.1 and *Odyssey* 1.1: synizesis and epic correption

```text
=== Homer, Iliad 1.1 (synizesis -εω) ===
¯   ˘  ˘ | ¯   ˘  ˘  | ¯  || ¯  | ¯  ˘ ˘ |  ¯  ˘ ˘  | ¯  × 
Μῆ-νιν ἄ | ει-δε, θε | ά, || Πη | λη-ϊ-ά | δεω Ἀ-χι | λῆ-ος
Pattern: D D S D D X  |  Caesura: penthemimeral (foot 3)

=== Homer, Odyssey 1.1 (epic correption) ===
¯   ˘   ˘  | ¯  ˘   ˘  |  ¯   ˘  || ˘  | ¯   ˘   ˘   | ¯  ˘  ˘  |  ¯  × 
Ἄν-δρα μοι | ἔν-νε-πε, | Μοῦ-σα, || πο | λύ-τρο-πον, | ὃς μά-λα | πολ-λὰ
Pattern: D D D D D X  |  Caesura: trochaic (foot 3)
```

## How it works

The code is four small Python files, standard library only:

- `latin.py`: local phonological rewrite pipeline for macronized Latin
- `greek.py`: local phonological rewrite pipeline for polytonic Homeric Greek
- `hexameter.py`: the shared hexameter matcher, caesura detector, and output formatters
- `scan.py`: CLI entry point and a built-in Virgil and Homer demo corpus

### Stage 1: local phonological rewriting (`latin.py`, `greek.py`)

Both front ends turn the text into a flat stream of vowel (`V`) and consonant (`C`) segments, apply a fixed sequence of local rewrite rules, and only then group the segments into syllables.

Instead of matching precomposed codepoints with regexes, both pipelines decompose each character with Unicode NFD (`unicodedata.normalize("NFD", ch)`). This splits every letter into a base letter and its combining marks, so Latin macrons (`\u0304`), Greek circumflexes (`\u0342`), iota subscripts (`\u0345`), breathings, and diaereses (`\u0308`) can all be inspected directly.

**Latin passes (`latin.py`):**
1. Tokenize and classify: expands optional ASCII macrons (`a_` becomes `ā`), marks `x` and `z` as double consonants, and treats `h` as metrically silent.
2. Labiovelars: rewrites `qu` + vowel (and `ngu` + vowel) as a single consonant unit, so the `u` doesn't count as a vowel.
3. Consonantal `i`: rewrites word-initial `i` before a vowel (`Iūnōnis`) as a consonant, and intervocalic `i` (`Trōiae`) as a double consonant.
4. Diphthongs: merges `ae`, `au`, `oe`, `eu` (and `ui` in `cui` and `huic`) into single long vowels.
5. Elision: elides word-final vowels and `-Vm` before a word that starts with a vowel or `h` + vowel. The elided text stays in parentheses for display (e.g. `mul-t(um) il`), with the metrical mark aligned over the sounded syllable.
6. Syllabify and weigh: gives each syllable a local weight:
   - `¯` (heavy): a long vowel or diphthong by nature, or a vowel followed by two or more consonants (or one double consonant) by position.
   - `˘` (light): a short vowel followed by zero or one consonant.
   - `?` (ambiguous): a short vowel followed by a *muta cum liquida* cluster (a stop plus `l` or `r`, like `t+r` in `patris` and `patrem`), which poets can scan either way.

**Homeric Greek passes (`greek.py`):**
1. Tokenize and classify: marks `η`, `ω`, circumflexed vowels, and iota-subscript vowels as long; `ε` and `ο` as short; unmarked `α`, `ι`, `υ` (*dichrona*) as `None`; and `ζ`, `ξ`, `ψ` as double consonants.
2. Elided particles: attaches vowelless elided words (`δ’`, `τ’`, etc.) to the onset of the following word.
3. Diphthongs: merges the standard Greek diphthongs, unless a diaeresis (`Ἄϊδι`, `Πηληϊάδεω`) or a breathing or accent on the first vowel blocks it.
4. Syllabify and weigh: applies the rules of nature, position, and *muta cum liquida*, plus two Homeric sources of ambiguity:
   - Dichrona (`α`, `ι`, `υ`) are emitted as `?` when the syllable is open and the vowel isn't circumflexed.
   - Epic correption: a word-final long vowel or diphthong before a vowel-initial word (e.g. `μοι ἔννεπε`) is emitted as `?`, so it can shorten if the meter needs it to.
5. Synizesis fallback: if the standard pass gives no valid hexameter parse, the pipeline looks for candidate synizesis sites (`-εω`, `-εα`, `-εοι`, `-εου`) and tries merging subsets of size 1, then 2, and so on, stopping at the first subset that parses. This is how `-εω` in `Πηληϊάδεω` gets merged without touching `θεά` in *Iliad* 1.1.

### Stage 2: global metrical constraint (`hexameter.py`)

The shared matcher knows nothing about Latin or Greek. It takes a list of syllables with weights in `{¯, ˘, ?}` and backtracks to split them into six feet:
- Feet 1 to 5: a dactyl (`¯ ˘ ˘`) or a spondee (`¯ ¯`)
- Foot 6: the final foot (`¯ ×`, where `×` is *brevis in longo*, i.e. anceps)

Every `?` syllable is resolved by the backtracking itself. When more than one parse is valid, they're ranked by three preferences, in this order: a dactylic fifth foot, a caesura in foot 3, and leaving epic correption heavy unless the meter forces it. Finally, `_find_caesura` locates the main word break inside a foot, preferring the foot-3 penthemimeral, then the foot-3 trochaic, then the foot-4 hephthemimeral.

## Known limitations and future work

This part of the project sticks to local surface rewrite rules and has no lexicon, so a few things are out of reach:

- Homeric digamma (`ϝ`): the original initial *w-* isn't written in standard Greek text. Lines where it blocks elision or correption, or makes a syllable long by position, can't be handled without a word list.
- Unmarked Greek dichrona: when unmarked `α`, `ι`, `υ` in adjacent syllables leave more than one valid parse (e.g. `ψυχὰς` in *Iliad* 1.3), both parses are shown with `--all` instead of guessing from a dictionary.
- Hiatus and metrical lengthening (ectasis) that nothing in the surface form signals, e.g. Homer scanning the initial `ἀ-` of `ἀθάνατος` as heavy.
- Unmacronized Latin: recovering vowel length from bare Latin needs morphological analysis.

**Future work:**
- Elegiac couplets, by adding a dactylic pentameter matcher alongside `match_hexameter`.
- An optional small wordlist toggle for Homeric digamma.
- Live in-browser input on the GitHub Pages demo (e.g. via Pyodide).

## References

The rules implemented here follow standard Classical grammars and scansion guides:

- **Latin prosody & hexameter:**
  - J. H. Allen & J. B. Greenough, *New Latin Grammar* on Dickinson College Commentaries: [Quantity of Syllables](https://dcc.dickinson.edu/grammar/latin/quantity-syllables) (nature, position, `x`/`z`, `h`, `qu`/`gu`, consonantal `i`, *muta cum liquida*) and [General Rules of Quantity](https://dcc.dickinson.edu/grammar/latin/general-rules-quantity).
- **Homeric Greek prosody & hexameter:**
  - D. B. Monro, *A Grammar of the Homeric Dialect* on Dickinson College Commentaries: [Hexameter](https://dcc.dickinson.edu/grammar/monro/hexameter), [Elision, Crasis, Synizesis](https://dcc.dickinson.edu/grammar/monro/elision-crasis-synizesis), [Hiatus](https://dcc.dickinson.edu/grammar/monro/hiatus), and [Summary of Evidence for ϝ](https://dcc.dickinson.edu/grammar/monro/summary-evidence-%CF%9D).
  - Dickinson College Commentaries, [The Dactylic Hexameter (Greek)](https://dcc.dickinson.edu/dactylic-hexameter-greek).