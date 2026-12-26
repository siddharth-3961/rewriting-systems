# `logic/`: Fitch-style natural deduction prover

A small Python prover for propositional Fitch-style natural deduction, using only the standard library. Give it some premises and a conclusion and it searches for a proof, which it prints in the terminal. If the argument is invalid, it prints a truth-table countermodel instead.

The rewriting happens on the proof state. Each inference rule is a local rewrite that looks only at the shape of formulas. It either splits an open goal into simpler ones (`Γ ⊢ A → B` becomes `Γ, A ⊢ B`) or adds a new fact derived from the ones already proved (`A → B, A ↦ B`). A proof is a run of these rewrites that ends with no goals left.

## Usage

```bash
cd logic

# Prove a sequent
python fitch.py "P | Q, Q -> R, ~R |- P"

# Prove a theorem (no premises)
python fitch.py "((P -> Q) -> P) -> P"

# Disable classical rules to test constructive provability
python fitch.py --intuitionistic "P | ~P"

# Use ASCII output instead of Unicode
python fitch.py --ascii "P -> Q, ~Q |- ~P"

# Run the built-in showcase
python fitch.py --demo
```

## Syntax

ASCII and Unicode connectives are both accepted:

| Connective | ASCII | Unicode | Precedence (high → low) |
| :--- | :--- | :--- | :--- |
| Falsum | `_\|_` | `⊥` | Highest (atom) |
| Negation | `~` | `¬` | 1 (right-assoc) |
| Conjunction | `&` | `∧` | 2 (left-assoc) |
| Disjunction | `\|` | `∨` | 3 (left-assoc) |
| Conditional | `->` | `→` | 4 (right-assoc) |
| Biconditional | `<->` | `↔` | 5 (right-assoc) |

## Example outputs

### 1. A multi-premise puzzle

```bash
python fitch.py "A -> B, D | E, (B & ~C) | (~B & C), (C & D) | (~C & ~D), E -> A & D |- ~A & ~B & C & D & ~E"
```

```text
 1 │ A → B                  Premise
 2 │ D ∨ E                  Premise
 3 │ B ∧ ¬C ∨ ¬B ∧ C        Premise
 4 │ C ∧ D ∨ ¬C ∧ ¬D        Premise
 5 │ E → A ∧ D              Premise
   ├──────────────────────
 6 │ │ D                    Assump
   │ ├────────────────────
 7 │ │ D                    R 6
 8 │ │ E                    Assump
   │ ├────────────────────
 9 │ │ A ∧ D                MP 5, 8
10 │ │ D                    ∧E 9
11 │ D                      ∨E 2, 6-7, 8-10
12 │ │ C ∧ D                Assump
   │ ├────────────────────
13 │ │ C                    ∧E 12
14 │ │ ¬C ∧ ¬D              Assump
   │ ├────────────────────
15 │ │ ¬D                   ∧E 14
16 │ │ ⊥                    ¬E 11, 15
17 │ │ C                    ⊥E 16
18 │ C                      ∨E 4, 12-13, 14-17
19 │ │ B ∧ ¬C               Assump
   │ ├────────────────────
20 │ │ ¬C                   ∧E 19
21 │ │ ⊥                    ¬E 18, 20
22 │ │ ¬B                   ⊥E 21
23 │ │ ¬B ∧ C               Assump
   │ ├────────────────────
24 │ │ ¬B                   ∧E 23
25 │ ¬B                     ∨E 3, 19-22, 23-24
26 │ ¬A                     MT 1, 25
27 │ │ E                    Assump
   │ ├────────────────────
28 │ │ A ∧ D                MP 5, 27
29 │ │ A                    ∧E 28
30 │ │ ⊥                    ¬E 29, 26
31 │ ¬E                     ¬I 27-30
32 │ ¬A ∧ ¬B                ∧I 26, 25
33 │ ¬A ∧ ¬B ∧ C            ∧I 32, 18
34 │ ¬A ∧ ¬B ∧ C ∧ D        ∧I 33, 11
35 │ ¬A ∧ ¬B ∧ C ∧ D ∧ ¬E   ∧I 34, 31
```

### 2. Intuitionistic vs classical mode (Peirce's law)

```bash
python fitch.py --intuitionistic "((P -> Q) -> P) -> P"
```

```text
NOT PROVABLE IN INTUITIONISTIC LOGIC (classically valid, no Boolean countermodel).
```

```bash
python fitch.py "((P -> Q) -> P) -> P"
```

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

### 3. An invalid argument (countermodel)

```bash
python fitch.py "P -> Q, Q |- P"
```

```text
INVALID — Countermodel: P = F, Q = T
```

## How it works

Each inference rule is a local rewrite on the proof state, and the prover uses them in two directions:

- **Goals, working backwards.** A rule replaces an open goal with simpler ones, e.g. `Γ ⊢ A → B` becomes `Γ, A ⊢ B` (that's `→I` opening a subproof). `¬I`, `∨E` and `RAA` do the same kind of thing.
- **Facts, working forwards.** A rule matches a pattern among the facts already proved and adds a new one: Modus Ponens (`A → B, A ↦ B`), De Morgan (`¬(A ∨ B) ↦ ¬A ∧ ¬B`), Double Negation Elimination (`¬¬A ↦ A`). Nothing is removed, so the set of facts only grows.

The rules only look at the shape of formulas, never at truth values. As with a CAS, the rules say what's allowed and a separate strategy decides what to try next, so different orders give different proofs of the same sequent and plenty of orders go nowhere. The numbered lines in the output are the successful sequence of rewrites, each citing the rule that produced it.

The search runs in three stages:

1. **Truth-table check (`formulae.py`).** It tries every assignment first. If some row makes all the premises true and the conclusion false, that row is returned as the countermodel and the search never starts.
2. **Forward closure and goal-directed search (`prover.py`).** At each subproof level a bounded BFS applies the non-branching rules (`∧E`, `MP`, `MT`, `DS`, `DeM`, `DNE`, `¬E`, `↔E`). If that doesn't reach the goal, the prover opens subproofs (`→I`, `¬I`, `∨E`, `RAA`). When the goal is a conjunction, it flattens the conjuncts and, on each depth pass, goes for the shortest one it can prove, so what it has already derived stays in scope for the rest.
3. **Pruning.** Before rendering, a backward pass from the final line drops any derived lines that nothing uses, along with redundant trailing reiterations.

The rule set:

- Constructive / intuitionistic: `MP` (Modus Ponens), `MT` (Modus Tollens), `DS` (Disjunctive Syllogism), `DeM` (constructive De Morgan), `∧I`, `∧E`, `∨I`, `∨E`, `→I`, `↔I`, `↔E`, `¬I`, `¬E`, `⊥E`, `R` (Reiteration).
- Classical only (switched off by `--intuitionistic`): `DNE` (Double Negation Elimination), `RAA` (Reductio ad Absurdum), and classical De Morgan (`¬(A ∧ B) ⊢ ¬A ∨ ¬B`).

The code is four files: `formulae.py` (formula AST, pretty-printing, countermodel search), `parser.py` (tokenizer and recursive-descent parser for the syntax above), `prover.py` (the search) and `fitch.py` (CLI).

## Limitations

- **Depth-bounded search.** The prover uses a finite depth and BFS budget instead of a contraction-free calculus, so very deeply nested formulas can hit the limit even when they're classically valid. In intuitionistic mode a failed search only means no proof was found within the budget. It isn't a formal Kripke refutation.
- **No independent proof checker.** Validity is checked semantically with truth tables, not by a separate Fitch scope checker.
- **Truth-table scaling.** The countermodel search tries all 2^n assignments. That's instant for classroom-sized problems (n ≤ 15) but grows exponentially with the number of variables.

## Future work

- First-order logic: quantifiers (`∀`, `∃`) and terms.
- An interactive proof checker where you enter your own Fitch proof line by line and get immediate feedback on rules and subproof scope.